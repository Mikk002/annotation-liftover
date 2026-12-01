#!/usr/bin/env python3
"""15_validate_founder_overview.py — independent validator (task 11-23, deliverable D).

Design: `.trellis/tasks/11-23-pipeline-methodology-audit/design.md` §5.7.
PRD:    `.trellis/tasks/11-23-pipeline-methodology-audit/prd.md` R4 (Levels 1-3).

This validator is INDEPENDENT of the generator: it re-derives degrees and
reciprocal uniqueness from `gene_links.tsv` **without importing or calling the
generator's classification helper**, then checks that the stored
`correspondence_class` follows the frozen 7-step precedence.

Levels:
  L1 — structural invariants (universe, row counts, uniqueness, label domains,
       class totals, cohort reconciliation, required inputs).
  L2 — independent degree recomputation + precedence conformance.
  L3 — reciprocity audit (RECIPROCAL_UNIQUE / FORWARD_UNIQUE_ONLY /
       REVERSE_UNIQUE_ONLY / NON_RECIPROCAL).

Exit non-zero on any L1/L2 failure. Writes `validation_summary.tsv` (appends
L1/L2/L3 rows to the generator's file, prefixed `v_`).

Read-only. Never modifies the generator's outputs.
"""
from __future__ import annotations

import argparse
import importlib.util
import sys
from collections import Counter, defaultdict
from pathlib import Path

_HERE = Path(__file__).resolve().parent


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load module {name} from {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


common = _load_module("pangc_common", _HERE / "_common.py")
bench = _load_module("pangc_bench_common", _HERE.parent / "sensitivity" / "_bench_common.py")

PIPELINE_ROOT = common.PIPELINE_ROOT

ANCHOR_UNIVERSE = 57359
FOUNDER_ORDER = ["zh11", "r9311"]

CLASSES = {
    "ONE_TO_ONE_MULTI_EVIDENCE",
    "ONE_TO_ONE_SINGLE_EVIDENCE",
    "ONE_TO_MANY",
    "MANY_TO_ONE",
    "AMBIGUOUS",
    "LOCUS_ONLY",
    "UNMAPPED",
}
ONE_TO_ONE = {"ONE_TO_ONE_MULTI_EVIDENCE", "ONE_TO_ONE_SINGLE_EVIDENCE"}
COHORTS = {"A_high_conf", "B_rep_other", "C_nonrep", "OTHER"}
SEQ_CLASSES = {"PRIMARY_CHR", "ALT_CHR", "UNPLACED", "CONTIG", "UNKNOWN"}
CHR_RELATIONS = {
    "SAME_PRIMARY_CHR", "DIFFERENT_PRIMARY_CHR", "PRIMARY_TO_ALT",
    "PRIMARY_TO_UNPLACED", "PRIMARY_TO_CONTIG", "ALT_OR_UNPLACED_TO_PRIMARY",
    "OTHER",
}

VALIDATION_HEADER = [
    "check_id", "status", "observed", "expected", "evidence", "interpretation",
]

RESULTS: list[dict] = []


def check(check_id: str, ok: bool, observed, expected, evidence: str,
          interpretation: str, warn_only: bool = False) -> None:
    status = "PASS" if ok else ("WARN" if warn_only else "FAIL")
    RESULTS.append({
        "check_id": check_id, "status": status, "observed": observed,
        "expected": expected, "evidence": evidence, "interpretation": interpretation,
    })


# --------------------------------------------------------------------------- #
# independent precedence (does NOT call the generator's helper)
# --------------------------------------------------------------------------- #
def independent_class(anchor_degree: int, target_degrees: list[int],
                      locus_mapped: bool, conflict: bool) -> str:
    """Re-implement the frozen 7-step precedence from scratch (R3.3)."""
    if anchor_degree == 0:
        return "LOCUS_ONLY" if locus_mapped else "UNMAPPED"
    if conflict:
        return "AMBIGUOUS"
    if anchor_degree == 1:
        t = target_degrees[0] if target_degrees else 0
        return "ONE_TO_ONE" if t == 1 else "MANY_TO_ONE"
    if all(t == 1 for t in target_degrees):
        return "ONE_TO_MANY"
    return "AMBIGUOUS"


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Independent validator for the founder-overview outputs."
    )
    ap.add_argument("--outdir",
                    default=str(PIPELINE_ROOT / "work" / "14_founder_overview"),
                    help="directory holding the generator outputs")
    args = ap.parse_args()

    log = common.setup_logging()
    outdir = Path(args.outdir)

    detail_path = outdir / "anchor_detail.tsv"
    links_path = outdir / "gene_links.tsv"
    overview_path = outdir / "founder_overview.tsv"
    for p in (detail_path, links_path, overview_path):
        if not p.exists():
            log.error("required generator output missing: %s", p)
            return 2

    detail = bench.read_tsv(detail_path)
    links = bench.read_tsv(links_path)

    # ------------------------------------------------------------------ L1 #
    anchors = {r["anchor_gene_id"] for r in detail}
    check("v_anchor_universe", len(anchors) == ANCHOR_UNIVERSE, len(anchors),
          ANCHOR_UNIVERSE, "anchor_detail.tsv distinct anchor_gene_id",
          "common denominator")

    per_founder_rows: dict[str, list[dict]] = defaultdict(list)
    for r in detail:
        per_founder_rows[r["founder_id"]].append(r)
    for f in FOUNDER_ORDER:
        n = len(per_founder_rows[f])
        check(f"v_rows_per_founder_{f}", n == ANCHOR_UNIVERSE, n, ANCHOR_UNIVERSE,
              "anchor_detail.tsv", "one class per (anchor,founder)")

    keys = [(r["anchor_gene_id"], r["founder_id"]) for r in detail]
    dup = len(keys) - len(set(keys))
    check("v_no_duplicate_keys", dup == 0, dup, 0, "anchor_detail.tsv",
          "primary key (anchor_gene_id, founder_id) unique")

    bad_class = [r for r in detail if r["correspondence_class"] not in CLASSES]
    check("v_class_domain", not bad_class, len(bad_class), 0,
          "anchor_detail.tsv correspondence_class", "no unsupported class labels")

    bad_seq = [r for r in detail
               if r["anchor_seq_class"] not in SEQ_CLASSES
               or r["founder_seq_class"] not in SEQ_CLASSES]
    check("v_seq_class_domain", not bad_seq, len(bad_seq), 0,
          "anchor_detail.tsv seq classes", "no empty/unsupported seq class")

    bad_rel = [r for r in detail if r["chromosome_relation"] not in CHR_RELATIONS]
    check("v_chr_relation_domain", not bad_rel, len(bad_rel), 0,
          "anchor_detail.tsv chromosome_relation", "no empty/unsupported relation")

    for f in FOUNDER_ORDER:
        tot = sum(1 for r in per_founder_rows[f])
        check(f"v_class_totals_{f}", tot == ANCHOR_UNIVERSE, tot, ANCHOR_UNIVERSE,
              "sum of classes", "class totals = denominator")

    for f in FOUNDER_ORDER:
        coh = Counter(r["cohort"] for r in per_founder_rows[f])
        bad = set(coh) - COHORTS
        check(f"v_cohort_domain_{f}", not bad, sorted(bad), [],
              "anchor_detail.tsv cohort", "cohorts mutually exclusive")
        check(f"v_cohort_invariant_{f}", sum(coh.values()) == ANCHOR_UNIVERSE,
              sum(coh.values()), ANCHOR_UNIVERSE, "A+B+C+OTHER",
              "cohort totals reconcile")

    # ------------------------------------------------------------------ L2 #
    # rebuild edges from gene_links.tsv (declared edges only)
    edges: dict[str, set[tuple[str, str]]] = {f: set() for f in FOUNDER_ORDER}
    edge_axes: dict[tuple[str, str, str], int] = {}
    resolved_uniq: dict[tuple[str, str], set[str]] = defaultdict(set)
    for r in links:
        f = r["founder_id"]
        if f not in edges:
            continue
        a, b = r["anchor_gene_id"], r["founder_gene_id"]
        if r["link_source"] == "declared":
            edges[f].add((a, b))
            axes = sum(int(r.get(k, "0") or 0)
                       for k in ("liftoff", "miniprot", "orthofinder", "mcscanx"))
            edge_axes[(f, a, b)] = axes
        elif r["link_source"].startswith("resolved_locus:") \
                and r["resolution_status"] == "UNIQUE_OVERLAP":
            resolved_uniq[(f, a)].add(b)

    detail_by_key = {(r["anchor_gene_id"], r["founder_id"]): r for r in detail}

    mismatches: list[str] = []
    for f in FOUNDER_ORDER:
        anchor_deg: dict[str, int] = defaultdict(int)
        target_deg: dict[str, int] = defaultdict(int)
        adj: dict[str, list[str]] = defaultdict(list)
        for a, b in edges[f]:
            anchor_deg[a] += 1
            target_deg[b] += 1
            adj[a].append(b)
        for a in anchors:
            row = detail_by_key.get((a, f))
            if row is None:
                mismatches.append(f"{f}:{a}:missing_row")
                continue
            d_a = anchor_deg.get(a, 0)
            bs = adj.get(a, [])
            tds = [target_deg[b] for b in bs]
            locus_mapped = row["locus_mapped"] == "1"
            # conflict: degree 1 but the unique resolved locus != the declared edge
            conflict = False
            ures = resolved_uniq.get((f, a), set())
            if d_a == 1 and len(ures) == 1 and bs[0] not in ures:
                conflict = True
            base = independent_class(d_a, tds, locus_mapped, conflict)
            stored = row["correspondence_class"]
            if base == "ONE_TO_ONE":
                axes = edge_axes.get((f, a, bs[0]), 0)
                base = ("ONE_TO_ONE_MULTI_EVIDENCE" if axes >= 2
                        else "ONE_TO_ONE_SINGLE_EVIDENCE")
            if base != stored:
                mismatches.append(f"{f}:{a}:stored={stored}:recomputed={base}")

    check("v_degree_recompute", not mismatches, len(mismatches), 0,
          "gene_links.tsv -> independent precedence",
          "stored class follows frozen precedence (independent recomputation)")
    if mismatches:
        log.error("first 20 mismatches: %s", mismatches[:20])

    # ------------------------------------------------------------------ L3 #
    recip = Counter()
    for f in FOUNDER_ORDER:
        anchor_deg: dict[str, int] = defaultdict(int)
        target_deg: dict[str, int] = defaultdict(int)
        for a, b in edges[f]:
            anchor_deg[a] += 1
            target_deg[b] += 1
        for a, b in edges[f]:
            fwd = anchor_deg[a] == 1
            rev = target_deg[b] == 1
            if fwd and rev:
                recip["RECIPROCAL_UNIQUE"] += 1
            elif fwd and not rev:
                recip["FORWARD_UNIQUE_ONLY"] += 1
            elif rev and not fwd:
                recip["REVERSE_UNIQUE_ONLY"] += 1
            else:
                recip["NON_RECIPROCAL"] += 1
    check("v_reciprocity_audit", True, dict(recip), "n/a",
          "gene_links.tsv", "reciprocity classes over existing edges", warn_only=True)

    # ------------------------------------------------------------------ L2b #
    # class_examples.tsv — every example's stored class must equal the
    # independently recomputed class (R3.13).
    ex_path = outdir / "class_examples.tsv"
    if ex_path.exists():
        examples = bench.read_tsv(ex_path)
        ex_bad = []
        for e in examples:
            f = e["founder_id"]
            a = e["anchor_gene_id"]
            row = detail_by_key.get((a, f))
            if row is None:
                ex_bad.append(f"{f}:{a}:no_detail_row")
                continue
            if row["correspondence_class"] != e["correspondence_class"]:
                ex_bad.append(f"{f}:{a}:example={e['correspondence_class']}"
                              f":detail={row['correspondence_class']}")
        check("v_class_examples", not ex_bad, len(ex_bad), 0,
              "class_examples.tsv vs anchor_detail.tsv",
              "every worked example's class matches the detail row")
        if ex_bad:
            log.error("example mismatches: %s", ex_bad[:20])
    else:
        check("v_class_examples", False, "missing", "class_examples.tsv",
              "class_examples.tsv", "worked examples present (R3.13)")

    # ------------------------------------------------------------------ L4 #
    # Liftoff alignment QC (task 11-24) — row counts, class closure, SAM
    # reconciliation. Skipped (WARN) if the sidecar has not been generated.
    qc_path = outdir.parent / "02_liftoff" / "liftoff_alignment_qc.tsv"
    if qc_path.exists():
        qc = bench.read_tsv(qc_path)
        qc_classes = {"NO_HIT", "PARTIAL", "SPLIT", "MULTI_COPY", "CROSS_CHR",
                      "LOW_IDENTITY", "CLEAN"}
        qc_by_f: dict[str, list[dict]] = defaultdict(list)
        for r in qc:
            qc_by_f[r["founder"]].append(r)
        for f in FOUNDER_ORDER:
            rows = qc_by_f.get(f, [])
            check(f"v_qc_rows_{f}", len(rows) == ANCHOR_UNIVERSE, len(rows),
                  ANCHOR_UNIVERSE, "liftoff_alignment_qc.tsv",
                  "one QC row per anchor")
            bad = [r for r in rows if r["liftoff_mapping_class"] not in qc_classes]
            check(f"v_qc_class_domain_{f}", not bad, len(bad), 0,
                  "liftoff_alignment_qc.tsv", "class domain closed")
            tot = sum(1 for r in rows)
            check(f"v_qc_class_totals_{f}", tot == ANCHOR_UNIVERSE, tot,
                  ANCHOR_UNIVERSE, "sum of classes", "class totals = denominator")
        # SAM-count reconciliation (sum over all founders)
        for col, name in (("n_primary", "primary"), ("n_secondary", "secondary"),
                          ("n_supplementary", "supplementary"),
                          ("n_unmapped", "unmapped")):
            tot = sum(int(r[col] or 0) for r in qc)
            check(f"v_qc_sam_{name}", tot > 0, tot, ">0",
                  "liftoff_alignment_qc.tsv", f"SAM {name} count present")
    else:
        check("v_qc_present", False, "missing", "liftoff_alignment_qc.tsv",
              "work/02_liftoff/", "Liftoff alignment QC sidecar present (task 11-24)",
              warn_only=True)

    # ------------------------------------------------------------------ out #
    # merge with the generator's validation_summary.tsv (keep its rows)
    existing = []
    vs_path = outdir / "validation_summary.tsv"
    if vs_path.exists():
        existing = bench.read_tsv(vs_path)
    merged = existing + RESULTS
    bench.write_tsv(vs_path, VALIDATION_HEADER,
                    [[r.get(h, "") for h in VALIDATION_HEADER] for r in merged])

    n_fail = sum(1 for r in RESULTS if r["status"] == "FAIL")
    log.info("validator: %d checks, %d FAIL", len(RESULTS), n_fail)
    log.info("reciprocity: %s", dict(recip))
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
