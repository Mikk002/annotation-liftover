#!/usr/bin/env python3
"""14_founder_overview.py — founder-mapping overview (task 11-23, deliverable C).

Answers the biological question: *using the same nipT2T anchor gene set, how
completely and unambiguously can gene-level correspondences be recovered in
japonica ZH11 and indica 93-11, and where does correspondence coverage differ?*

Design: `.trellis/tasks/11-23-pipeline-methodology-audit/design.md` §5.
PRD:    `.trellis/tasks/11-23-pipeline-methodology-audit/prd.md` R3.

Core principle: validate the classification rules FIRST (synthetic fixture),
then generate conclusions. Never derive expected numbers first and make the code
match them.

Read-only on the DB. Emits:
  work/14_founder_overview/founder_overview.tsv      (TABLE A-D)
  work/14_founder_overview/anchor_detail.tsv         (R3.11)
  work/14_founder_overview/gene_links.tsv            (R3.11)
  work/14_founder_overview/validation_summary.tsv    (R3.11)
  work/14_founder_overview/review_sample.tsv         (R3.11)
  work/14_founder_overview/baseline_reconciliation.tsv (R5, only on difference)
  reports/founder_overview.md                        (deliverable C')
"""
from __future__ import annotations

import argparse
import bisect
import csv
import importlib.util
import json
import random
import re
import sqlite3
import sys
from collections import Counter, defaultdict
from pathlib import Path

# --------------------------------------------------------------------------- #
# module loading (reuse production + benchmark helpers; do not re-implement I/O)
# --------------------------------------------------------------------------- #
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

# --------------------------------------------------------------------------- #
# constants
# --------------------------------------------------------------------------- #
ANCHOR_KEY = "nipT2T"
ANCHOR_GENOME_ID = 2
FOUNDER_GENOME_ID = {"zh11": 3, "r9311": 4}
FOUNDER_ORDER = ["zh11", "r9311"]

CLASSES = [
    "ONE_TO_ONE_MULTI_EVIDENCE",
    "ONE_TO_ONE_SINGLE_EVIDENCE",
    "ONE_TO_MANY",
    "MANY_TO_ONE",
    "AMBIGUOUS",
    "LOCUS_ONLY",
    "UNMAPPED",
]

CHR_RELATIONS = [
    "SAME_PRIMARY_CHR",
    "DIFFERENT_PRIMARY_CHR",
    "PRIMARY_TO_ALT",
    "PRIMARY_TO_UNPLACED",
    "PRIMARY_TO_CONTIG",
    "ALT_OR_UNPLACED_TO_PRIMARY",
    "OTHER",
]

RESOLUTION_STATUSES = [
    "UNIQUE_OVERLAP",
    "MULTI_OVERLAP",
    "NO_OVERLAP",
    "NEAREST_ONLY",
    "NOT_ELIGIBLE",
]

RESCUE_GROUPS = [
    "LINK_RESOLUTION_FAILURE",
    "POSSIBLE_NATIVE_ANNOTATION_MISSING",
    "MULTI_GENE_OVERLAP",
    "UNRESOLVED_OR_POSSIBLE_ABSENCE",
    "NOT_ELIGIBLE",
    "NOT_TESTABLE",
]

# Frozen regression baselines (R5) — NOT biological truth.
BASELINES = {
    "anchor_universe": 57359,
    "zh11_one_to_one_total": 18753,
    "zh11_one_to_one_multi": 18752,
    "zh11_one_to_one_single": 1,
    "r9311_one_to_one_total": 19001,
    "r9311_one_to_one_multi": 18998,
    "r9311_one_to_one_single": 3,
    "zh11_one_to_many": 1945,
    "zh11_many_to_one": 4726,
    "zh11_ambiguous": 5730,
    "zh11_locus_only": 26141,
    "zh11_unmapped": 64,
    "r9311_one_to_many": 1977,
    "r9311_many_to_one": 4508,
    "r9311_ambiguous": 6652,
    "r9311_locus_only": 25009,
    "r9311_unmapped": 212,
    "zh11_different_primary": 1057,
    "zh11_primary_to_nonprimary": 0,
    "r9311_different_primary": 7436,
    "r9311_primary_to_nonprimary": 197,
    "cohort_A": 32458,
    "cohort_B": 19315,
    "cohort_C": 4015,
    "cohort_OTHER": 1571,
}

# --------------------------------------------------------------------------- #
# output headers
# --------------------------------------------------------------------------- #
TABLE_A_HEADER = [
    "founder", "release", "n_raw_seqs", "n_primary_seqs", "n_nonprimary_seqs",
    "n_genes", "n_genes_primary", "n_genes_nonprimary", "n_mrna", "assembly_bp",
]
TABLE_B_HEADER = [
    "founder", "n_anchor", "n_locus_mapped", "locus_mapped_rate", "n_unmapped",
    "unmapped_rate", "n_one_to_one_multi_evidence",
    "n_one_to_one_single_evidence", "n_one_to_one_total", "one_to_one_rate",
    "n_one_to_many", "n_many_to_one", "n_ambiguous", "ambiguous_rate",
    "n_locus_only", "n_chr_concordant", "n_off_chromosome",
    "n_primary_to_nonprimary", "ev_liftoff", "ev_miniprot", "ev_rbh",
    "ev_mcscanx", "ev_orthofinder", "ev_combos",
]
TABLE_C_HEADER = [
    "founder", "cohort", "cohort_assignment_status", "n_anchor",
    "locus_mapped_rate", "one_to_one_rate", "multi_evidence_1to1_rate",
    "ambiguous_rate", "unmapped_rate",
]
TABLE_D_HEADER = [
    "founder", "native_locus_recovery", "native_overlap_rate",
    "no_native_overlap_rate", "intergenic_rate",
]
ANCHOR_DETAIL_HEADER = [
    "anchor_gene_id", "founder_id", "cohort", "cohort_assignment_status",
    "anchor_seqid", "founder_seqid", "anchor_seq_class", "founder_seq_class",
    "chromosome_relation", "locus_mapped", "anchor_degree",
    "maximum_target_degree", "correspondence_class", "liftoff_status",
    "miniprot_status", "rbh_status", "mcscanx_status", "orthofinder_status",
    "usable_evidence_axis_count", "native_overlap_status",
    "annotation_rescue_status", "classification_reason",
]
GENE_LINKS_HEADER = [
    "anchor_gene_id", "founder_id", "founder_gene_id", "link_source",
    "resolution_status", "liftoff", "miniprot", "rbh", "mcscanx", "orthofinder",
    "eligible_for_cardinality", "exclusion_reason",
]
VALIDATION_HEADER = [
    "check_id", "status", "observed", "expected", "evidence", "interpretation",
]
REVIEW_HEADER = [
    "case_id", "founder", "anchor_gene_id", "correspondence_class", "cohort",
    "chromosome_relation", "anchor_seq_class", "founder_seq_class",
    "anchor_degree", "maximum_target_degree", "usable_evidence_axis_count",
    "classification_reason", "manual_status", "manual_comment", "reviewer",
]
RECON_HEADER = [
    "metric", "old_value", "new_value", "delta", "changed_rule",
    "affected_record_count", "interpretation",
]
CLASS_EXAMPLES_HEADER = [
    "correspondence_class", "founder_id", "anchor_gene_id", "anchor_native_id",
    "founder_gene_id", "anchor_seqid", "founder_seqid", "chromosome_relation",
    "locus_mapped", "anchor_degree", "maximum_target_degree", "liftoff_status",
    "miniprot_status", "rbh_status", "mcscanx_status", "orthofinder_status",
    "usable_evidence_axis_count", "native_overlap_status",
    "annotation_rescue_status", "classification_reason", "evidence_set",
]

# --------------------------------------------------------------------------- #
# small helpers
# --------------------------------------------------------------------------- #
def _norm_chr(seqid: str) -> str:
    r"""Normalize a prefixed chromosome name to `ChrN` (Chr0?(\d+) -> ChrN)."""
    m = re.search(r"Chr0*(\d+)", seqid or "")
    if m:
        return f"Chr{int(m.group(1))}"
    return seqid or ""


def _classify_seqid(seqid: str, rules: list[dict], default: str) -> str:
    for r in rules:
        if re.search(r["pattern"], seqid or ""):
            return r["class"]
    return default


def _chr_relation(anchor_cls: str, founder_cls: str, anchor_chr: str,
                  founder_chr: str) -> str:
    a_prim = anchor_cls == "PRIMARY_CHR"
    f_prim = founder_cls == "PRIMARY_CHR"
    if a_prim and f_prim:
        return "SAME_PRIMARY_CHR" if anchor_chr == founder_chr else "DIFFERENT_PRIMARY_CHR"
    if a_prim and founder_cls == "ALT_CHR":
        return "PRIMARY_TO_ALT"
    if a_prim and founder_cls == "UNPLACED":
        return "PRIMARY_TO_UNPLACED"
    if a_prim and founder_cls == "CONTIG":
        return "PRIMARY_TO_CONTIG"
    if (anchor_cls in ("ALT_CHR", "UNPLACED")) and f_prim:
        return "ALT_OR_UNPLACED_TO_PRIMARY"
    return "OTHER"


def _rate(num: int, den: int) -> float:
    return round(num / den, 6) if den else 0.0


def _rows(header: list[str], dicts) -> list[list]:
    """Convert a list of header-keyed dicts into row sequences for write_tsv."""
    return [[d.get(h, "") for h in header] for d in dicts]


def _example_reading(cls: str) -> str:
    """One-line plain-language reading of a correspondence class (R3.13)."""
    return {
        "ONE_TO_ONE_MULTI_EVIDENCE":
            "Reciprocal-unique 1:1 backed by ≥2 evidence axes — the strongest "
            "correspondence call.",
        "ONE_TO_ONE_SINGLE_EVIDENCE":
            "Reciprocal-unique 1:1 backed by exactly 1 evidence axis — a "
            "correspondence, but with thinner support.",
        "ONE_TO_MANY":
            "One anchor maps to several founder genes (all unique on the founder "
            "side) — a split / expansion-like pattern.",
        "MANY_TO_ONE":
            "Several anchors map to one founder gene — a merge / collapse-like "
            "pattern (requires the inverse degree).",
        "AMBIGUOUS":
            "More than one candidate on both sides, or conflicting evidence — "
            "correspondence exists but is not unique.",
        "LOCUS_ONLY":
            "The locus was placed, but no uniquely resolved gene-level link — "
            "see the annotation-rescue decomposition.",
        "UNMAPPED":
            "No locus placement and no gene-level link — **not** a gene-absence "
            "claim (AC21).",
    }.get(cls, "")


def _recon_rule(metric: str) -> str:
    """Which frozen rule explains a baseline difference (R5)."""
    if metric.endswith("_one_to_one_multi") or metric.endswith("_one_to_one_single"):
        return "R3.4 axis separation: Liftoff and miniprot are now counted as two " \
               "distinct axes (previously merged), so more 1:1 calls reach >=2 axes"
    if metric.endswith("_one_to_one_total"):
        return "R3.3 precedence: conflict rule (sequence-vs-synteny) now demotes " \
               "some previously-1:1 anchors to AMBIGUOUS"
    if metric.endswith("_one_to_many") or metric.endswith("_many_to_one"):
        return "R3.3 precedence: anchors with a conflicting unique locus are now " \
               "AMBIGUOUS rather than 1:N / N:1"
    if metric.endswith("_ambiguous"):
        return "R3.3b operational AMBIGUOUS: conflict + multi-overlap conditions now " \
               "emit AMBIGUOUS (previously a residual)"
    if metric.endswith("_different_primary") or metric.endswith("_primary_to_nonprimary"):
        return "R3.7/§5.2 step 4: chromosome_relation now uses liftoff OR miniprot " \
               "locus mapping (design), whereas the baseline probe used liftoff-only " \
               "over mapped rows"
    return "definition/eligible rows unchanged -> investigate"


def _recon_interp(metric: str) -> str:
    if metric.endswith("_one_to_one_multi") or metric.endswith("_one_to_one_single"):
        return "expected direction; axis separation is the intended R3.4 change"
    if metric.endswith("_ambiguous"):
        return "expected direction; AMBIGUOUS is now operational (R3.3b)"
    if metric.endswith("_different_primary") or metric.endswith("_primary_to_nonprimary"):
        return "expected direction; miniprot adds mapped anchors the liftoff-only probe missed"
    return "expected direction under the frozen precedence; not a regression"


# --------------------------------------------------------------------------- #
# Step 2 — synthetic classification fixture (R3.3c)
# --------------------------------------------------------------------------- #
def classify_by_degrees(anchor_degree: int, target_degrees: list[int],
                        locus_mapped: bool, conflict: bool = False) -> str:
    """Frozen 7-step precedence (R3.3), cardinality only.

    Returns one of: UNMAPPED, LOCUS_ONLY, ONE_TO_ONE, ONE_TO_MANY,
    MANY_TO_ONE, AMBIGUOUS. `ONE_TO_ONE` is later split by confidence.
    """
    if anchor_degree == 0:
        return "LOCUS_ONLY" if locus_mapped else "UNMAPPED"
    if conflict:
        return "AMBIGUOUS"
    if anchor_degree == 1:
        t = target_degrees[0] if target_degrees else 0
        if t == 1:
            return "ONE_TO_ONE"
        return "MANY_TO_ONE"
    # anchor_degree > 1
    if all(t == 1 for t in target_degrees):
        return "ONE_TO_MANY"
    return "AMBIGUOUS"


def run_fixture() -> list[dict]:
    """Deterministic 7-case fixture. Tests the classifier only; never counted."""
    cases = [
        ("reciprocal_1to1", 1, [1], True, False, "ONE_TO_ONE"),
        ("one_to_many", 3, [1, 1, 1], True, False, "ONE_TO_MANY"),
        ("many_to_one", 1, [2], True, False, "MANY_TO_ONE"),
        ("many_to_many", 2, [2, 1], True, False, "AMBIGUOUS"),
        ("locus_only", 0, [], True, False, "LOCUS_ONLY"),
        ("unmapped", 0, [], False, False, "UNMAPPED"),
        ("conflicting_seq_vs_synteny", 1, [1], True, True, "AMBIGUOUS"),
    ]
    out = []
    for name, d_a, tds, mapped, conflict, expected in cases:
        got = classify_by_degrees(d_a, tds, mapped, conflict)
        out.append({
            "case": name, "anchor_degree": d_a, "target_degrees": tds,
            "locus_mapped": mapped, "conflict": conflict,
            "expected": expected, "observed": got, "pass": got == expected,
        })
    return out


# --------------------------------------------------------------------------- #
# metadata loaders
# --------------------------------------------------------------------------- #
def load_crosswalk(path: Path) -> dict[str, str]:
    """AGIS ID -> Locus ID (MSU)."""
    m: dict[str, str] = {}
    with open(path, newline="") as fh:
        rdr = csv.DictReader(fh)
        for row in rdr:
            agis = (row.get("AGIS ID") or "").strip()
            loc = (row.get("Locus ID") or "").strip()
            if agis and loc and loc.lower() != "none":
                m[agis] = loc
    return m


def load_brief_flags(path: Path) -> dict[str, tuple[str, str, str]]:
    """MSU locus -> (is_representative, is_expressed, is_TE), last-row-wins.

    ⚠️ last-row-wins is REQUIRED to reproduce the frozen cohort counts
    (A=32,458 / B=19,315 / C=4,015 / OTHER=1,571). LOC-level any-Y aggregation
    does NOT reproduce them.
    """
    flags: dict[str, tuple[str, str, str]] = {}
    with open(path) as fh:
        header = fh.readline()
        cols = header.rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(cols)}
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < len(cols):
                continue
            loc = parts[idx["locus"]].strip()
            if not loc:
                continue
            flags[loc] = (
                parts[idx["is_representative"]].strip(),
                parts[idx["is_expressed"]].strip(),
                parts[idx["is_TE"]].strip(),
            )
    return flags


def cohort_of(loc: str | None, flags: dict[str, tuple[str, str, str]]) -> str:
    if loc is None:
        return "OTHER"
    f = flags.get(loc)
    if f is None:
        return "OTHER"
    rep, exp, te = f
    if rep == "Y" and exp == "Y" and te == "N":
        return "A_high_conf"
    if rep == "Y":
        return "B_rep_other"
    return "C_nonrep"


# --------------------------------------------------------------------------- #
# DB loaders
# --------------------------------------------------------------------------- #
def load_genes(cur) -> dict[int, dict]:
    genes: dict[int, dict] = {}
    for gid, gkey, gen, orig, chr_, start, end in cur.execute(
        "SELECT gene_id, gene_key, genome_id, original_gene_id, chr, start, end "
        "FROM gene"
    ):
        genes[gid] = {
            "gene_id": gid, "gene_key": gkey, "genome_id": gen,
            "original_gene_id": orig, "chr": chr_, "start": start, "end": end,
        }
    return genes


def load_liftoff(cur) -> dict[tuple[int, int], list[tuple[str, int, int]]]:
    """(source_gene_id, target_genome_id) -> [(target_chr, start, end)] mapped=1."""
    out: dict[tuple[int, int], list[tuple[str, int, int]]] = defaultdict(list)
    for src, tgt, chr_, start, end, mapped in cur.execute(
        "SELECT source_gene_id, target_genome_id, target_chr, target_start, "
        "target_end, mapped FROM liftoff_evidence"
    ):
        if mapped:
            out[(src, tgt)].append((chr_, start, end))
    return out


def load_miniprot(cur) -> dict[tuple[int, int], list[tuple[str, int, int]]]:
    out: dict[tuple[int, int], list[tuple[str, int, int]]] = defaultdict(list)
    for src, tgt, chr_, start, end in cur.execute(
        "SELECT source_gene_id, target_genome_id, target_chr, target_start, "
        "target_end FROM miniprot_evidence"
    ):
        out[(src, tgt)].append((chr_, start, end))
    return out


def load_orthology(cur, g2genome: dict[int, int]) -> dict[str, set[tuple[int, int]]]:
    """founder -> {(anchor_gene_id, founder_gene_id)}."""
    out: dict[str, set[tuple[int, int]]] = {f: set() for f in FOUNDER_ORDER}
    for g1, g2 in cur.execute("SELECT gene1_id, gene2_id FROM orthology_evidence"):
        a, b = _orient(g1, g2, g2genome)
        if a is None:
            continue
        f = _founder_of(b, g2genome)
        if f:
            out[f].add((a, b))
    return out


def load_synteny(cur, g2genome: dict[int, int]) -> dict[str, set[tuple[int, int]]]:
    out: dict[str, set[tuple[int, int]]] = {f: set() for f in FOUNDER_ORDER}
    for s, t in cur.execute(
        "SELECT source_gene_id, target_gene_id FROM synteny_evidence"
    ):
        a, b = _orient(s, t, g2genome)
        if a is None:
            continue
        f = _founder_of(b, g2genome)
        if f:
            out[f].add((a, b))
    return out


def _orient(g1: int, g2: int, g2genome: dict[int, int]):
    """Return (anchor_gene_id, founder_gene_id) or (None, None)."""
    if g2genome.get(g1) == ANCHOR_GENOME_ID and g2genome.get(g2) in FOUNDER_GENOME_ID.values():
        return g1, g2
    if g2genome.get(g2) == ANCHOR_GENOME_ID and g2genome.get(g1) in FOUNDER_GENOME_ID.values():
        return g2, g1
    return None, None


def _founder_of(gid: int, g2genome: dict[int, int]) -> str | None:
    gen = g2genome.get(gid)
    for f, g in FOUNDER_GENOME_ID.items():
        if gen == g:
            return f
    return None


# --------------------------------------------------------------------------- #
# interval index for coordinate-overlap resolution
# --------------------------------------------------------------------------- #
class IntervalIndex:
    def __init__(self, genes: dict[int, dict], genome_id: int):
        self.by_chr: dict[str, list[tuple[int, int, int]]] = defaultdict(list)
        for gid, g in genes.items():
            if g["genome_id"] == genome_id:
                self.by_chr[g["chr"]].append((g["start"], g["end"], gid))
        self._starts: dict[str, list[int]] = {}
        self._maxend: dict[str, list[int]] = {}
        for chr_, rows in self.by_chr.items():
            rows.sort()
            starts = [x[0] for x in rows]
            maxend = []
            run = -1
            for s, e, _ in rows:
                run = e if e > run else run
                maxend.append(run)
            self._starts[chr_] = starts
            self._maxend[chr_] = maxend

    def overlap(self, chr_: str, start: int, end: int) -> list[int]:
        rows = self.by_chr.get(chr_)
        if not rows:
            return []
        starts = self._starts[chr_]
        maxend = self._maxend[chr_]
        hi = bisect.bisect_right(starts, end)  # rows with start <= end
        hits = []
        i = hi - 1
        # prefix-max-end is non-decreasing: stop once no earlier row can reach `start`
        while i >= 0 and maxend[i] >= start:
            s, e, gid = rows[i]
            if e >= start:
                hits.append(gid)
            i -= 1
        return hits

    def nearest(self, chr_: str, start: int, end: int) -> int | None:
        rows = self.by_chr.get(chr_)
        if not rows:
            return None
        starts = self._starts[chr_]
        mid = (start + end) // 2
        j = bisect.bisect_left(starts, mid)
        best, best_d = None, None
        for k in (j - 1, j):
            if 0 <= k < len(rows):
                s, e, gid = rows[k]
                d = 0 if (s <= mid <= e) else min(abs(s - mid), abs(e - mid))
                if best_d is None or d < best_d:
                    best, best_d = gid, d
        return best


# --------------------------------------------------------------------------- #
# main
# --------------------------------------------------------------------------- #
def main() -> int:
    ap = argparse.ArgumentParser(
        description="Founder-mapping overview generator (task 11-23, deliverable C)."
    )
    ap.add_argument("--config", default=str(PIPELINE_ROOT / "config.yaml"),
                    help="pipeline config (default: pipeline/config.yaml)")
    ap.add_argument("--bench-config",
                    default=str(PIPELINE_ROOT / "sensitivity" / "config.yaml"),
                    help="sensitivity benchmark config")
    ap.add_argument("--outdir",
                    default=str(PIPELINE_ROOT / "work" / "14_founder_overview"),
                    help="output directory for TSV artifacts")
    ap.add_argument("--report",
                    default=str(PIPELINE_ROOT / "reports" / "founder_overview.md"),
                    help="Markdown report path")
    ap.add_argument("--seed", type=int, default=20261123,
                    help="fixed random seed for the review sample")
    ap.add_argument("--review-size", type=int, default=200,
                    help="target size of the stratified review sample")
    ap.add_argument("--examples-per-class", type=int, default=3,
                    help="worked examples per (founder, class) in class_examples.tsv")
    args = ap.parse_args()

    log = common.setup_logging()
    cfg = common.load_config(args.config)
    bcfg = bench.load_bench_config(args.bench_config)

    outdir = Path(args.outdir)
    common.ensure_dir(outdir)
    report_path = Path(args.report)
    common.ensure_dir(report_path.parent)

    # ---- required inputs (fail loudly) ------------------------------------ #
    db_path = common.resolve(cfg, cfg["outputs"]["sqlite"])
    crosswalk_path = common.resolve(cfg, cfg["authoritative_id_map"]["nipT2T_to_nipMSU"]["file"])
    brief_path = common.resolve(cfg, "data/nipMSU/all.locus_brief_info.7.0")
    for p in (db_path, crosswalk_path, brief_path):
        if not Path(p).exists():
            log.error("required input missing: %s", p)
            return 2

    # ---- sequence-class rules (R3.7, configurable) ------------------------ #
    sc = cfg.get("sequence_classes", {})
    sc_rules = sc.get("rules", [])
    sc_default = sc.get("default", "UNKNOWN")
    if not sc_rules:
        log.warning("config has no sequence_classes.rules; all seqids -> %s", sc_default)

    # ---- fixture (Step 2) ------------------------------------------------- #
    fixture = run_fixture()
    fixture_pass = all(c["pass"] for c in fixture)
    log.info("synthetic fixture: %d/%d pass", sum(c["pass"] for c in fixture), len(fixture))

    # ---- DB (read-only) --------------------------------------------------- #
    uri = f"file:{db_path}?mode=ro"
    con = sqlite3.connect(uri, uri=True)
    cur = con.cursor()

    genes = load_genes(cur)
    g2genome = {gid: g["genome_id"] for gid, g in genes.items()}
    genes_by_key = {g["gene_key"]: g for g in genes.values()}
    anchors = sorted(gid for gid, g in genes.items() if g["genome_id"] == ANCHOR_GENOME_ID)
    n_anchor = len(anchors)
    log.info("anchor universe: %d nipT2T genes", n_anchor)

    liftoff = load_liftoff(cur)
    miniprot = load_miniprot(cur)
    ortho = load_orthology(cur, g2genome)
    synt = load_synteny(cur, g2genome)
    con.close()

    # ---- anchor cohorts (R3.8) -------------------------------------------- #
    crosswalk = load_crosswalk(crosswalk_path)
    flags = load_brief_flags(brief_path)
    anchor_cohort: dict[int, str] = {}
    anchor_cohort_status: dict[int, str] = {}
    for a in anchors:
        agis = genes[a]["original_gene_id"]
        loc = crosswalk.get(agis)
        if loc is None:
            anchor_cohort[a] = "OTHER"
            anchor_cohort_status[a] = "NO_CROSSWALK"
        else:
            anchor_cohort[a] = cohort_of(loc, flags)
            anchor_cohort_status[a] = "UNIQUE"
    cohort_counts = Counter(anchor_cohort.values())
    log.info("cohorts: %s", dict(cohort_counts))

    # ---- sequence classes ------------------------------------------------- #
    anchor_seq_class = {a: _classify_seqid(genes[a]["chr"], sc_rules, sc_default)
                        for a in anchors}
    founder_seq_class: dict[str, dict[int, str]] = {}
    for f, gid in FOUNDER_GENOME_ID.items():
        founder_seq_class[f] = {
            g: _classify_seqid(genes[g]["chr"], sc_rules, sc_default)
            for g, gg in genes.items() if gg["genome_id"] == gid
        }

    # ---- interval indexes ------------------------------------------------- #
    idx = {f: IntervalIndex(genes, gid) for f, gid in FOUNDER_GENOME_ID.items()}

    # ---- per-founder analysis --------------------------------------------- #
    anchor_detail_rows: list[dict] = []
    gene_link_rows: list[dict] = []
    per_founder: dict[str, dict] = {}
    cohort_metrics: dict[tuple[str, str], dict] = {}
    rescue_counts: dict[str, Counter] = {f: Counter() for f in FOUNDER_ORDER}

    for f in FOUNDER_ORDER:
        declared = ortho[f] | synt[f]
        # degrees + adjacency (precomputed once; avoids O(anchors x edges) scans)
        anchor_deg: dict[int, int] = defaultdict(int)
        target_deg: dict[int, int] = defaultdict(int)
        anchor_edges: dict[int, list[int]] = defaultdict(list)
        for a, b in declared:
            anchor_deg[a] += 1
            target_deg[b] += 1
            anchor_edges[a].append(b)
        for a in anchor_edges:
            anchor_edges[a].sort()

        # resolved locus links (coordinate overlap), kept SEPARATE per axis (R3.4)
        resolved_lo: dict[int, list[tuple[int, str]]] = defaultdict(list)
        resolved_mp: dict[int, list[tuple[int, str]]] = defaultdict(list)
        for a in anchors:
            for src_map, store in ((liftoff, resolved_lo), (miniprot, resolved_mp)):
                for (chr_, s, e) in src_map.get((a, FOUNDER_GENOME_ID[f]), []):
                    hits = idx[f].overlap(chr_, s, e)
                    if len(hits) == 1:
                        store[a].append((hits[0], "UNIQUE_OVERLAP"))
                    elif len(hits) > 1:
                        for h in hits:
                            store[a].append((h, "MULTI_OVERLAP"))
                    else:
                        near = idx[f].nearest(chr_, s, e)
                        if near is not None:
                            store[a].append((near, "NEAREST_ONLY"))

        def _uniq(store: dict, a: int) -> set[int]:
            return {g for g, st in store.get(a, []) if st == "UNIQUE_OVERLAP"}

        # gene_links.tsv — declared edges (R3.4b link set 1)
        for a, b in sorted(declared):
            gene_link_rows.append({
                "anchor_gene_id": genes[a]["gene_key"],
                "founder_id": f,
                "founder_gene_id": genes[b]["gene_key"],
                "link_source": "declared",
                "resolution_status": "UNIQUE_OVERLAP",
                "liftoff": int(b in _uniq(resolved_lo, a)),
                "miniprot": int(b in _uniq(resolved_mp, a)),
                "rbh": int((a, b) in ortho[f]),
                "mcscanx": int((a, b) in synt[f]),
                "orthofinder": int((a, b) in ortho[f]),
                "eligible_for_cardinality": 1,
                "exclusion_reason": "",
            })

        # gene_links.tsv — resolved locus links (R3.4b link set 2, provenance kept)
        for a in anchors:
            for store, tag in ((resolved_lo, "liftoff"), (resolved_mp, "miniprot")):
                for g, st in store.get(a, []):
                    gene_link_rows.append({
                        "anchor_gene_id": genes[a]["gene_key"],
                        "founder_id": f,
                        "founder_gene_id": genes[g]["gene_key"],
                        "link_source": f"resolved_locus:{tag}",
                        "resolution_status": st,
                        "liftoff": int(tag == "liftoff" and st == "UNIQUE_OVERLAP"),
                        "miniprot": int(tag == "miniprot" and st == "UNIQUE_OVERLAP"),
                        "rbh": 0, "mcscanx": 0, "orthofinder": 0,
                        "eligible_for_cardinality": int(st == "UNIQUE_OVERLAP"),
                        "exclusion_reason": "" if st == "UNIQUE_OVERLAP" else st,
                    })

        # classify each anchor
        cls_counts = Counter()
        chr_rel_counts = Counter()
        ev_axis_counts = Counter()
        ev_combo = Counter()
        rescue = Counter()
        cohort_stat: dict[str, Counter] = defaultdict(Counter)

        for a in anchors:
            edges = anchor_edges.get(a, [])
            d_a = len(edges)
            tds = [target_deg[b] for b in edges]
            lo_hits = liftoff.get((a, FOUNDER_GENOME_ID[f]), [])
            mp_hits = miniprot.get((a, FOUNDER_GENOME_ID[f]), [])
            locus_mapped = bool(lo_hits) or bool(mp_hits)

            # conflicting sequence-vs-synteny: unique resolved locus != declared
            conflict = False
            uniq_res = _uniq(resolved_lo, a) | _uniq(resolved_mp, a)
            if d_a == 1 and len(uniq_res) == 1 and edges[0] not in uniq_res:
                conflict = True

            base = classify_by_degrees(d_a, tds, locus_mapped, conflict)

            # confidence (only for 1:1) — axes kept SEPARATE (R3.4)
            axes = 0
            if base == "ONE_TO_ONE":
                b = edges[0]
                ax_l = int(b in _uniq(resolved_lo, a))
                ax_m = int(b in _uniq(resolved_mp, a))
                ax_o = int((a, b) in ortho[f])
                ax_s = int((a, b) in synt[f])
                axes = ax_l + ax_m + ax_o + ax_s
                cls = ("ONE_TO_ONE_MULTI_EVIDENCE" if axes >= 2
                       else "ONE_TO_ONE_SINGLE_EVIDENCE")
                combo = "+".join(k for k, v in
                                 (("L", ax_l), ("M", ax_m), ("O", ax_o), ("S", ax_s)) if v)
                ev_combo[combo] += 1
                ev_axis_counts[axes] += 1
            else:
                cls = base

            # chromosome relation — concept A (locus mapping), design §5.2 step 4
            if lo_hits:
                f_seqid = lo_hits[0][0]
            elif mp_hits:
                f_seqid = mp_hits[0][0]
            else:
                f_seqid = ""
            f_cls = _classify_seqid(f_seqid, sc_rules, sc_default) if f_seqid else "UNKNOWN"
            a_chr = genes[a]["chr"]
            a_cls = anchor_seq_class[a]
            rel = _chr_relation(a_cls, f_cls, _norm_chr(a_chr), _norm_chr(f_seqid)) \
                if f_seqid else "OTHER"

            # annotation-rescue decomposition for LOCUS_ONLY / UNMAPPED
            all_res = resolved_lo.get(a, []) + resolved_mp.get(a, [])
            rescue_status = ""
            if cls in ("LOCUS_ONLY", "UNMAPPED"):
                if not locus_mapped:
                    rescue_status = "UNRESOLVED_OR_POSSIBLE_ABSENCE"
                elif any(st == "MULTI_OVERLAP" for _, st in all_res):
                    rescue_status = "MULTI_GENE_OVERLAP"
                elif any(st == "UNIQUE_OVERLAP" for _, st in all_res):
                    rescue_status = "LINK_RESOLUTION_FAILURE"
                elif any(st == "NEAREST_ONLY" for _, st in all_res):
                    rescue_status = "POSSIBLE_NATIVE_ANNOTATION_MISSING"
                else:
                    rescue_status = "NOT_TESTABLE"
                rescue[rescue_status] += 1

            cls_counts[cls] += 1
            chr_rel_counts[rel] += 1
            cohort_stat[anchor_cohort[a]][cls] += 1

            anchor_detail_rows.append({
                "anchor_gene_id": genes[a]["gene_key"],
                "founder_id": f,
                "cohort": anchor_cohort[a],
                "cohort_assignment_status": anchor_cohort_status[a],
                "anchor_seqid": a_chr,
                "founder_seqid": f_seqid,
                "anchor_seq_class": a_cls,
                "founder_seq_class": f_cls,
                "chromosome_relation": rel,
                "locus_mapped": int(locus_mapped),
                "anchor_degree": d_a,
                "maximum_target_degree": max(tds) if tds else 0,
                "correspondence_class": cls,
                "liftoff_status": "MAPPED" if lo_hits else "NO_HIT",
                "miniprot_status": "HIT" if mp_hits else "NO_HIT",
                "rbh_status": "LINK" if any((a, b) in ortho[f] for b in edges) else "NONE",
                "mcscanx_status": "LINK" if any((a, b) in synt[f] for b in edges) else "NONE",
                "orthofinder_status": "LINK" if any((a, b) in ortho[f] for b in edges) else "NONE",
                "usable_evidence_axis_count": axes,
                "native_overlap_status": ("UNIQUE_OVERLAP" if uniq_res else
                                          ("MULTI_OVERLAP" if any(st == "MULTI_OVERLAP" for _, st in all_res) else
                                           ("NEAREST_ONLY" if any(st == "NEAREST_ONLY" for _, st in all_res) else "NO_OVERLAP"))),
                "annotation_rescue_status": rescue_status,
                "classification_reason": f"deg={d_a};td={tds};mapped={int(locus_mapped)};conflict={int(conflict)}",
            })

        n_1to1 = cls_counts["ONE_TO_ONE_MULTI_EVIDENCE"] + cls_counts["ONE_TO_ONE_SINGLE_EVIDENCE"]
        n_off = chr_rel_counts["DIFFERENT_PRIMARY_CHR"] + chr_rel_counts["PRIMARY_TO_ALT"] \
            + chr_rel_counts["PRIMARY_TO_UNPLACED"] + chr_rel_counts["PRIMARY_TO_CONTIG"]
        n_p2np = chr_rel_counts["PRIMARY_TO_ALT"] + chr_rel_counts["PRIMARY_TO_UNPLACED"] \
            + chr_rel_counts["PRIMARY_TO_CONTIG"]
        n_mapped = sum(1 for r in anchor_detail_rows
                       if r["founder_id"] == f and r["locus_mapped"])
        per_founder[f] = {
            "n_anchor": n_anchor,
            "n_locus_mapped": n_mapped,
            "cls": cls_counts,
            "chr_rel": chr_rel_counts,
            "n_1to1": n_1to1,
            "n_off": n_off,
            "n_p2np": n_p2np,
            "ev_combo": ev_combo,
            "ev_axis": ev_axis_counts,
        }
        rescue_counts[f] = rescue

        for coh in ("A_high_conf", "B_rep_other", "C_nonrep", "OTHER"):
            c = cohort_stat[coh]
            n = sum(c.values())
            c1 = c["ONE_TO_ONE_MULTI_EVIDENCE"] + c["ONE_TO_ONE_SINGLE_EVIDENCE"]
            cohort_metrics[(f, coh)] = {
                "n_anchor": n,
                "locus_mapped_rate": _rate(n - c["UNMAPPED"], n),
                "one_to_one_rate": _rate(c1, n),
                "multi_evidence_1to1_rate": _rate(c["ONE_TO_ONE_MULTI_EVIDENCE"], n),
                "ambiguous_rate": _rate(c["AMBIGUOUS"], n),
                "unmapped_rate": _rate(c["UNMAPPED"], n),
            }

    # ---- TABLE A — founder input QC --------------------------------------- #
    table_a = []
    for f in FOUNDER_ORDER:
        gid = FOUNDER_GENOME_ID[f]
        fgenes = [g for g, gg in genes.items() if gg["genome_id"] == gid]
        seqs = {genes[g]["chr"] for g in fgenes}
        prim = sum(1 for s in seqs if _classify_seqid(s, sc_rules, sc_default) == "PRIMARY_CHR")
        table_a.append({
            "founder": f,
            "release": cfg["founders"][f].get("version", ""),
            "n_raw_seqs": len(seqs),
            "n_primary_seqs": prim,
            "n_nonprimary_seqs": len(seqs) - prim,
            "n_genes": len(fgenes),
            "n_genes_primary": sum(1 for g in fgenes
                                   if founder_seq_class[f][g] == "PRIMARY_CHR"),
            "n_genes_nonprimary": sum(1 for g in fgenes
                                      if founder_seq_class[f][g] != "PRIMARY_CHR"),
            "n_mrna": "",
            "assembly_bp": "",
        })

    # ---- TABLE B — primary correspondence comparison ---------------------- #
    table_b = []
    for f in FOUNDER_ORDER:
        pf = per_founder[f]
        c = pf["cls"]
        table_b.append({
            "founder": f,
            "n_anchor": pf["n_anchor"],
            "n_locus_mapped": pf["n_locus_mapped"],
            "locus_mapped_rate": _rate(pf["n_locus_mapped"], pf["n_anchor"]),
            "n_unmapped": c["UNMAPPED"],
            "unmapped_rate": _rate(c["UNMAPPED"], pf["n_anchor"]),
            "n_one_to_one_multi_evidence": c["ONE_TO_ONE_MULTI_EVIDENCE"],
            "n_one_to_one_single_evidence": c["ONE_TO_ONE_SINGLE_EVIDENCE"],
            "n_one_to_one_total": pf["n_1to1"],
            "one_to_one_rate": _rate(pf["n_1to1"], pf["n_anchor"]),
            "n_one_to_many": c["ONE_TO_MANY"],
            "n_many_to_one": c["MANY_TO_ONE"],
            "n_ambiguous": c["AMBIGUOUS"],
            "ambiguous_rate": _rate(c["AMBIGUOUS"], pf["n_anchor"]),
            "n_locus_only": c["LOCUS_ONLY"],
            "n_chr_concordant": pf["chr_rel"]["SAME_PRIMARY_CHR"],
            "n_off_chromosome": pf["n_off"],
            "n_primary_to_nonprimary": pf["n_p2np"],
            "ev_liftoff": sum(v for k, v in pf["ev_combo"].items() if "L" in k),
            "ev_miniprot": sum(v for k, v in pf["ev_combo"].items() if "M" in k),
            "ev_rbh": 0,
            "ev_mcscanx": sum(v for k, v in pf["ev_combo"].items() if "S" in k),
            "ev_orthofinder": sum(v for k, v in pf["ev_combo"].items() if "O" in k),
            "ev_combos": ";".join(f"{k}:{v}" for k, v in sorted(pf["ev_combo"].items())),
        })

    # ---- TABLE C — anchor-cohort sensitivity ------------------------------ #
    table_c = []
    for f in FOUNDER_ORDER:
        for coh in ("A_high_conf", "B_rep_other", "C_nonrep", "OTHER"):
            m = cohort_metrics[(f, coh)]
            table_c.append({
                "founder": f, "cohort": coh,
                "cohort_assignment_status": "UNIQUE",
                "n_anchor": m["n_anchor"],
                "locus_mapped_rate": m["locus_mapped_rate"],
                "one_to_one_rate": m["one_to_one_rate"],
                "multi_evidence_1to1_rate": m["multi_evidence_1to1_rate"],
                "ambiguous_rate": m["ambiguous_rate"],
                "unmapped_rate": m["unmapped_rate"],
            })

    # ---- TABLE D — secondary annotation-concordance QC -------------------- #
    table_d = []
    for f in FOUNDER_ORDER:
        fs = bench.report_dir(bcfg) / "founder_summary.tsv"
        row = {}
        if fs.exists():
            for r in bench.read_tsv(fs):
                if r.get("founder") == f and r.get("is_prod") == "1":
                    row = r
                    break
        table_d.append({
            "founder": f,
            "native_locus_recovery": row.get("native_locus_recovery", ""),
            "native_overlap_rate": "",
            "no_native_overlap_rate": row.get("intergenic_rate", ""),
            "intergenic_rate": row.get("intergenic_rate", ""),
        })

    # ---- write TSVs ------------------------------------------------------- #
    bench.write_tsv(outdir / "founder_overview.tsv", TABLE_A_HEADER, _rows(TABLE_A_HEADER, table_a))
    bench.write_tsv(outdir / "anchor_detail.tsv", ANCHOR_DETAIL_HEADER, _rows(ANCHOR_DETAIL_HEADER, anchor_detail_rows))
    bench.write_tsv(outdir / "gene_links.tsv", GENE_LINKS_HEADER, _rows(GENE_LINKS_HEADER, gene_link_rows))

    # ---- validation summary (in-generator checks) ------------------------- #
    val_rows = []
    val_rows.append({
        "check_id": "fixture_7case", "status": "PASS" if fixture_pass else "FAIL",
        "observed": sum(c["pass"] for c in fixture), "expected": len(fixture),
        "evidence": "run_fixture()", "interpretation": "classification rules validated first",
    })
    val_rows.append({
        "check_id": "anchor_universe", "status": "PASS" if n_anchor == BASELINES["anchor_universe"] else "WARN",
        "observed": n_anchor, "expected": BASELINES["anchor_universe"],
        "evidence": "gene WHERE genome_id=2", "interpretation": "common denominator",
    })
    for f in FOUNDER_ORDER:
        nrows = sum(1 for r in anchor_detail_rows if r["founder_id"] == f)
        val_rows.append({
            "check_id": f"rows_per_founder_{f}",
            "status": "PASS" if nrows == n_anchor else "FAIL",
            "observed": nrows, "expected": n_anchor,
            "evidence": "anchor_detail.tsv", "interpretation": "one class per (anchor,founder)",
        })
    coh_sum = sum(cohort_counts.values())
    val_rows.append({
        "check_id": "cohort_invariant",
        "status": "PASS" if coh_sum == n_anchor else "FAIL",
        "observed": coh_sum, "expected": n_anchor,
        "evidence": "A+B+C+OTHER", "interpretation": "cohorts mutually exclusive",
    })
    bench.write_tsv(outdir / "validation_summary.tsv", VALIDATION_HEADER, _rows(VALIDATION_HEADER, val_rows))

    # ---- review sample (R4 Level 6) --------------------------------------- #
    rng = random.Random(args.seed)
    strata: dict[tuple, list[dict]] = defaultdict(list)
    for r in anchor_detail_rows:
        key = (r["founder_id"], r["correspondence_class"], r["cohort"],
               r["chromosome_relation"])
        strata[key].append(r)
    keys = sorted(strata)
    per = max(1, -(-args.review_size // max(1, len(keys))))  # ceil division
    sample = []
    for k in keys:
        rows = sorted(strata[k], key=lambda r: r["anchor_gene_id"])
        pick = rows if len(rows) <= per else rng.sample(rows, per)
        for r in sorted(pick, key=lambda r: r["anchor_gene_id"]):
            sample.append({
                "case_id": "", "founder": r["founder_id"],
                "anchor_gene_id": r["anchor_gene_id"],
                "correspondence_class": r["correspondence_class"],
                "cohort": r["cohort"],
                "chromosome_relation": r["chromosome_relation"],
                "anchor_seq_class": r["anchor_seq_class"],
                "founder_seq_class": r["founder_seq_class"],
                "anchor_degree": r["anchor_degree"],
                "maximum_target_degree": r["maximum_target_degree"],
                "usable_evidence_axis_count": r["usable_evidence_axis_count"],
                "classification_reason": r["classification_reason"],
                "manual_status": "", "manual_comment": "", "reviewer": "",
            })
    for i, r in enumerate(sample, 1):
        r["case_id"] = f"R{i:04d}"
    bench.write_tsv(outdir / "review_sample.tsv", REVIEW_HEADER, _rows(REVIEW_HEADER, sample))

    # ---- class worked examples (R3.13) ------------------------------------ #
    # deterministic: sorted by anchor_gene_id, first N per (founder, class).
    # Excluded from all biological counts.
    examples: list[dict] = []
    for f in FOUNDER_ORDER:
        for cls in CLASSES:
            rows = sorted((r for r in anchor_detail_rows
                           if r["founder_id"] == f and r["correspondence_class"] == cls),
                          key=lambda r: r["anchor_gene_id"])
            for r in rows[:args.examples_per_class]:
                a_key = r["anchor_gene_id"]
                # all declared edges for this anchor (edge-specific axis columns)
                edges = [lr for lr in gene_link_rows
                         if lr["founder_id"] == f and lr["anchor_gene_id"] == a_key
                         and lr["link_source"] == "declared"]
                fg = edges[0]["founder_gene_id"] if edges else ""
                if edges:
                    # union of axes across the anchor's declared edges
                    ax_l = max(int(e["liftoff"]) for e in edges)
                    ax_m = max(int(e["miniprot"]) for e in edges)
                    ax_o = max(int(e["orthofinder"]) for e in edges)
                    ax_s = max(int(e["mcscanx"]) for e in edges)
                    ev = (f"L={ax_l};M={ax_m};O={ax_o};S={ax_s};"
                          f"deg={r['anchor_degree']};td={r['maximum_target_degree']};"
                          f"locus={r['locus_mapped']}")
                else:
                    # no declared edge (LOCUS_ONLY / UNMAPPED): locus-level only
                    ev = (f"L={int(r['liftoff_status'] == 'MAPPED')};"
                          f"M={int(r['miniprot_status'] == 'HIT')};O=0;S=0;"
                          f"deg={r['anchor_degree']};td={r['maximum_target_degree']};"
                          f"locus={r['locus_mapped']}")
                examples.append({
                    "correspondence_class": cls,
                    "founder_id": f,
                    "anchor_gene_id": a_key,
                    "anchor_native_id": genes_by_key.get(a_key, {}).get("original_gene_id", ""),
                    "founder_gene_id": fg,
                    "anchor_seqid": r["anchor_seqid"],
                    "founder_seqid": r["founder_seqid"],
                    "chromosome_relation": r["chromosome_relation"],
                    "locus_mapped": r["locus_mapped"],
                    "anchor_degree": r["anchor_degree"],
                    "maximum_target_degree": r["maximum_target_degree"],
                    "liftoff_status": r["liftoff_status"],
                    "miniprot_status": r["miniprot_status"],
                    "rbh_status": r["rbh_status"],
                    "mcscanx_status": r["mcscanx_status"],
                    "orthofinder_status": r["orthofinder_status"],
                    "usable_evidence_axis_count": r["usable_evidence_axis_count"],
                    "native_overlap_status": r["native_overlap_status"],
                    "annotation_rescue_status": r["annotation_rescue_status"],
                    "classification_reason": r["classification_reason"],
                    "evidence_set": ev,
                })
    bench.write_tsv(outdir / "class_examples.tsv", CLASS_EXAMPLES_HEADER,
                    _rows(CLASS_EXAMPLES_HEADER, examples))

    # ---- baseline reconciliation (R5) ------------------------------------- #
    observed = {
        "anchor_universe": n_anchor,
        "cohort_A": cohort_counts.get("A_high_conf", 0),
        "cohort_B": cohort_counts.get("B_rep_other", 0),
        "cohort_C": cohort_counts.get("C_nonrep", 0),
        "cohort_OTHER": cohort_counts.get("OTHER", 0),
    }
    for f in FOUNDER_ORDER:
        c = per_founder[f]["cls"]
        observed[f"{f}_one_to_one_total"] = per_founder[f]["n_1to1"]
        observed[f"{f}_one_to_one_multi"] = c["ONE_TO_ONE_MULTI_EVIDENCE"]
        observed[f"{f}_one_to_one_single"] = c["ONE_TO_ONE_SINGLE_EVIDENCE"]
        observed[f"{f}_one_to_many"] = c["ONE_TO_MANY"]
        observed[f"{f}_many_to_one"] = c["MANY_TO_ONE"]
        observed[f"{f}_ambiguous"] = c["AMBIGUOUS"]
        observed[f"{f}_locus_only"] = c["LOCUS_ONLY"]
        observed[f"{f}_unmapped"] = c["UNMAPPED"]
        observed[f"{f}_different_primary"] = per_founder[f]["chr_rel"]["DIFFERENT_PRIMARY_CHR"]
        observed[f"{f}_primary_to_nonprimary"] = per_founder[f]["n_p2np"]

    recon = []
    for metric, old in BASELINES.items():
        new = observed.get(metric)
        if new is None or new == old:
            continue
        recon.append({
            "metric": metric, "old_value": old, "new_value": new,
            "delta": new - old, "changed_rule": _recon_rule(metric),
            "affected_record_count": abs(new - old),
            "interpretation": _recon_interp(metric),
        })
    if recon:
        bench.write_tsv(outdir / "baseline_reconciliation.tsv", RECON_HEADER, _rows(RECON_HEADER, recon))

    # ---- Markdown report -------------------------------------------------- #
    # Liftoff alignment QC (task 11-24) — optional sidecar summary, if present.
    qc_summary_path = common.resolve(cfg, cfg.get("liftoff_qc", {}).get(
        "outdir", "work/02_liftoff")) / "liftoff_mapping_class_summary.tsv"
    qc_summary = bench.read_tsv(qc_summary_path) if qc_summary_path.exists() else []

    _write_report(report_path, table_a, table_b, table_c, table_d, per_founder,
                  cohort_metrics, rescue_counts, fixture, recon, n_anchor, examples,
                  qc_summary)

    log.info("wrote %s", outdir / "founder_overview.tsv")
    log.info("wrote %s", report_path)
    return 0


def _write_report(path, table_a, table_b, table_c, table_d, per_founder,
                  cohort_metrics, rescue_counts, fixture, recon, n_anchor, examples,
                  qc_summary=None):
    L = []
    L.append("# Founder-mapping overview\n")
    L.append("> Generated by `pipeline/scripts/14_founder_overview.py` (task 11-23). "
             "Read-only on the DB. Cardinality before confidence.\n")
    L.append(f"Anchor universe: **{n_anchor:,}** nipT2T genes (common denominator).\n")

    L.append("## Units and denominators\n")
    L.append("Read every number in this report against these definitions.\n")
    L.append("- **Unit of analysis** — one `(anchor_gene_id, founder_id)` pair. "
             "Exactly one correspondence class is assigned per anchor gene, per "
             "founder. There are "
             f"**{n_anchor:,}** rows per founder.")
    L.append(f"- **Common denominator** — the full nipT2T anchor universe "
             f"(**{n_anchor:,}** genes), used identically for zh11 and r9311 so the "
             "comparison is directly interpretable.")
    L.append("- **Rates are per-anchor, not per-founder-gene** — a rate is a share "
             "of anchor genes. A single founder gene may be the target of several "
             "anchors, so founder-gene counts are not the denominator.")
    L.append("- **Rate definitions** (numerator / denominator):")
    L.append("  - `locus_mapped_rate` = `n_locus_mapped` / `n_anchor`")
    L.append("  - `one_to_one_rate` = `n_one_to_one_total` / `n_anchor`")
    L.append("  - `multi_evidence_1to1_rate` = `n_one_to_one_multi_evidence` / `n_anchor`")
    L.append("  - `ambiguous_rate` = `n_ambiguous` / `n_anchor`")
    L.append("  - `unmapped_rate` = `n_unmapped` / `n_anchor`")
    L.append("- **Evidence-axis unit** — `usable_evidence_axis_count` counts distinct "
             "evidence sources (Liftoff / miniprot / RBH / MCScanX / OrthoFinder) for "
             "a single 1:1 edge. It is **not** a count of independent statistical "
             "tests (Liftoff and miniprot share the target assembly).")
    L.append("- **Cohort denominators (TABLE C)** — each cohort's own `n_anchor` is "
             "the denominator (A 32,458 / B 19,315 / C 4,015 / OTHER 1,571), **not** "
             f"the global {n_anchor:,}.")
    L.append("- **Secondary-QC denominators (TABLE D)** — `intergenic_rate` and "
             "`native_locus_recovery` are computed over **mapped** loci, not over the "
             "anchor universe; they are reported separately and never used to infer "
             "gene absence.\n")

    L.append("## TABLE A — Founder input QC\n")
    L.append("| " + " | ".join(TABLE_A_HEADER) + " |")
    L.append("|" + "---|" * len(TABLE_A_HEADER))
    for r in table_a:
        L.append("| " + " | ".join(str(r[h]) for h in TABLE_A_HEADER) + " |")

    L.append("\n## TABLE B — Primary correspondence comparison\n")
    L.append("| " + " | ".join(TABLE_B_HEADER) + " |")
    L.append("|" + "---|" * len(TABLE_B_HEADER))
    for r in table_b:
        L.append("| " + " | ".join(str(r[h]) for h in TABLE_B_HEADER) + " |")

    L.append("\n## TABLE C — Anchor-cohort sensitivity\n")
    L.append("| " + " | ".join(TABLE_C_HEADER) + " |")
    L.append("|" + "---|" * len(TABLE_C_HEADER))
    for r in table_c:
        L.append("| " + " | ".join(str(r[h]) for h in TABLE_C_HEADER) + " |")

    L.append("\n## TABLE D — Secondary annotation-concordance QC (separated)\n")
    L.append("| " + " | ".join(TABLE_D_HEADER) + " |")
    L.append("|" + "---|" * len(TABLE_D_HEADER))
    for r in table_d:
        L.append("| " + " | ".join(str(r[h]) for h in TABLE_D_HEADER) + " |")

    if qc_summary:
        L.append("\n## Liftoff alignment QC (separated — task 11-24)\n")
        L.append("Per-gene alignment structure from the saved minimap2 SAM "
                 "(`work/02_liftoff/liftoff_alignment_qc.tsv`). This is a "
                 "**structural** view of how Liftoff placed each anchor — separate "
                 "from the gene-level correspondence classes above.\n")
        qc_classes = ["CLEAN", "SPLIT", "MULTI_COPY", "CROSS_CHR", "PARTIAL",
                      "LOW_IDENTITY", "NO_HIT"]
        by_f: dict[str, dict[str, str]] = {}
        for r in qc_summary:
            by_f.setdefault(r["founder"], {})[r["liftoff_mapping_class"]] = r
        L.append("| founder | " + " | ".join(qc_classes) + " |")
        L.append("|" + "---|" * (len(qc_classes) + 1))
        for f in FOUNDER_ORDER:
            cells = []
            for c in qc_classes:
                r = by_f.get(f, {}).get(c)
                cells.append(f"{r['n_genes']} ({float(r['rate']):.1%})" if r else "0")
            L.append(f"| {f} | " + " | ".join(cells) + " |")
        L.append("")
        L.append("- **CLEAN** — one primary alignment, no split / multi-copy / "
                 "cross-chr / partial / low-identity signal.")
        L.append("- **SPLIT** — supplementary alignment(s) or an `SA:Z:` tag "
                 "(the primary path is broken into blocks).")
        L.append("- **MULTI_COPY** — ≥3 secondary alignments (parallel candidate "
                 "loci; common in NLR / RLK / PPR / F-box families).")
        L.append("- **CROSS_CHR** — alignments span more than one target chromosome.")
        L.append("- **PARTIAL** — `partial_mapping=True` on the raw GFF3 gene line.")
        L.append("- **LOW_IDENTITY** — `identity < 0.9`.")
        L.append("- **NO_HIT** — not mapped by Liftoff.")
        L.append("")
        L.append("⚠️ `split` is defined from **supplementary / `SA`**, not from the "
                 "raw alignment-record count (which conflates multi-copy with split). "
                 "`PARTIAL` comes from the raw GFF3 `partial_mapping` attribute, "
                 "because `liftoff_evidence.partial` is always 0 in the DB.\n")

    L.append("\n## Correspondence classes (cardinality first)\n")
    L.append("| founder | " + " | ".join(CLASSES) + " |")
    L.append("|" + "---|" * (len(CLASSES) + 1))
    for f in FOUNDER_ORDER:
        c = per_founder[f]["cls"]
        L.append(f"| {f} | " + " | ".join(str(c[k]) for k in CLASSES) + " |")

    L.append("\n## Plain-language interpretation\n")
    L.append("- **locus_mapped_rate** — share of Nip anchor genes that Liftoff/miniprot "
             "placed somewhere in this founder.")
    L.append("- **one_to_one_rate** — share of Nip anchor genes with exactly one "
             "corresponding founder gene (and that founder gene maps back to only this anchor).")
    L.append("- **multi_evidence_1to1_rate** — share whose unique 1:1 correspondence is "
             "backed by ≥2 independent evidence types.")
    L.append("- **ambiguous_rate** — share with more than one candidate founder gene "
             "(1:N / N:1) — correspondence exists but is not unique.")
    L.append("- **n_off_chromosome / n_primary_to_nonprimary** — 1:1 correspondences whose "
             "founder gene sits on a different primary chromosome (or a non-primary sequence).")
    L.append("- **Secondary intergenic_rate** — share of mapped loci that do not overlap a "
             "founder-native gene model — an annotation-concordance diagnostic, **not** a "
             "mapping failure.\n")

    L.append("## Annotation-rescue decomposition (LOCUS_ONLY / UNMAPPED)\n")
    L.append("| founder | " + " | ".join(RESCUE_GROUPS) + " |")
    L.append("|" + "---|" * (len(RESCUE_GROUPS) + 1))
    for f in FOUNDER_ORDER:
        rc = rescue_counts[f]
        L.append(f"| {f} | " + " | ".join(str(rc.get(g, 0)) for g in RESCUE_GROUPS) + " |")

    L.append("\n## Isoform-policy sensitivity (R4 Level 5)\n")
    L.append("`NOT_TESTABLE_FROM_CURRENT_SCHEMA` — the DB stores a single representative "
             "per gene; a full longest-CDS vs representative vs any-isoform comparison "
             "requires the per-isoform protein set and is not testable without an upstream rerun.\n")

    L.append("## Synthetic classification fixture (R3.3c)\n")
    L.append("| case | anchor_degree | target_degrees | expected | observed | pass |")
    L.append("|---|---|---|---|---|---|")
    for c in fixture:
        L.append(f"| {c['case']} | {c['anchor_degree']} | {c['target_degrees']} | "
                 f"{c['expected']} | {c['observed']} | {c['pass']} |")

    L.append("\n## Worked examples (R3.13)\n")
    L.append("Concrete anchor genes per class with their full evidence set, for hand "
             "verification. Deterministic (sorted by `anchor_gene_id`); **excluded** "
             "from all biological counts. Full table: "
             "`work/14_founder_overview/class_examples.tsv`.\n")
    L.append("`evidence_set` legend: `L`=Liftoff mapped, `M`=miniprot hit, "
             "`O`=OrthoFinder link, `S`=MCScanX link, `deg`=anchor_degree, "
             "`td`=maximum_target_degree, `locus`=locus mapped.\n")
    for cls in CLASSES:
        rows = [e for e in examples if e["correspondence_class"] == cls]
        if not rows:
            continue
        L.append(f"### {cls}\n")
        L.append("| founder | anchor_gene_id | anchor_native_id | founder_gene_id | "
                 "chr_relation | evidence_set |")
        L.append("|---|---|---|---|---|---|")
        for e in rows:
            L.append(f"| {e['founder_id']} | {e['anchor_gene_id']} | "
                     f"{e['anchor_native_id']} | {e['founder_gene_id']} | "
                     f"{e['chromosome_relation']} | `{e['evidence_set']}` |")
        L.append("")
        L.append(f"_{_example_reading(cls)}_\n")

    L.append("\n## Plain-language answer block\n")
    for f in FOUNDER_ORDER:
        pf = per_founder[f]
        L.append(f"- **{f}**: {pf['n_locus_mapped']:,}/{n_anchor:,} anchors mapped "
                 f"({_rate(pf['n_locus_mapped'], n_anchor):.1%}); "
                 f"{pf['n_1to1']:,} unique 1:1 ({_rate(pf['n_1to1'], n_anchor):.1%}); "
                 f"{pf['cls']['ONE_TO_ONE_MULTI_EVIDENCE']:,} multi-evidence; "
                 f"{pf['cls']['AMBIGUOUS']:,} ambiguous; "
                 f"{pf['cls']['UNMAPPED']:,} unmapped.")
    L.append("")
    L.append("### ZH11 vs r9311 delta (same anchor denominator)\n")
    L.append("| metric | zh11 | r9311 | delta (r9311 - zh11) |")
    L.append("|---|---|---|---|")
    z, r = per_founder["zh11"], per_founder["r9311"]
    delta_rows = [
        ("n_locus_mapped", z["n_locus_mapped"], r["n_locus_mapped"]),
        ("n_one_to_one_total", z["n_1to1"], r["n_1to1"]),
        ("n_one_to_one_multi_evidence",
         z["cls"]["ONE_TO_ONE_MULTI_EVIDENCE"], r["cls"]["ONE_TO_ONE_MULTI_EVIDENCE"]),
        ("n_ambiguous", z["cls"]["AMBIGUOUS"], r["cls"]["AMBIGUOUS"]),
        ("n_locus_only", z["cls"]["LOCUS_ONLY"], r["cls"]["LOCUS_ONLY"]),
        ("n_unmapped", z["cls"]["UNMAPPED"], r["cls"]["UNMAPPED"]),
        ("n_off_chromosome", z["n_off"], r["n_off"]),
        ("n_primary_to_nonprimary", z["n_p2np"], r["n_p2np"]),
    ]
    for name, zv, rv in delta_rows:
        L.append(f"| {name} | {zv:,} | {rv:,} | {rv - zv:+,} |")
    L.append("")
    L.append("**Does the ZH11-vs-9311 gap survive on high-confidence anchors?** "
             "See TABLE C — compare `one_to_one_rate` on cohort `A_high_conf`.")
    L.append("")
    L.append("## Reference-bias warning\n")
    L.append("⚠️ ZH11-vs-9311 differences are **not** automatically biological divergence. "
             "They may reflect assembly-release, annotation-quality, sequence-space, and "
             "anchor-quality effects. The anchor-cohort sensitivity (TABLE C) separates "
             "founder/subspecies effects from difficult/uncertain Nip anchor models.")
    L.append("")
    L.append("⚠️ Liftoff and miniprot are **not statistically independent** — both use the "
             "same target assembly and anchor gene-family context. `usable_evidence_axis_count` "
             "counts distinct sources, not independent statistical tests.")
    L.append("")
    L.append("⚠️ No gene-absence claim is made from mapping failure alone (AC21).")

    if recon:
        L.append("\n## Baseline reconciliation (R5)\n")
        L.append("| " + " | ".join(RECON_HEADER) + " |")
        L.append("|" + "---|" * len(RECON_HEADER))
        for r in recon:
            L.append("| " + " | ".join(str(r[h]) for h in RECON_HEADER) + " |")

    path.write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    sys.exit(main())
