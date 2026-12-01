#!/usr/bin/env python3
"""18_validate_liftoff_qc_viz.py — independent validator (task 11-24-viz).

PRD: `.trellis/tasks/11-24-liftoff-alignment-qc-visualization/prd.md` R6 + AC1-AC12.

This validator is INDEPENDENT of the visualization generator: it re-reads the
QC TSVs and the generated plot-ready tables / figure specs / report fragment and
re-derives every invariant from scratch (it never imports the generator).

Levels:
  L1 — structural invariants (row counts, denominators, class closure, figure
       presence, four explanation blocks, offline constraint, read-only inputs).
  L2 — arithmetic reconciliation (rates sum to 1; delta recomputed from rates;
       scatter points ≤ mapped rows; chromosome denominators consistent).
  L3 — safety / claim audit (no orthology / duplication / inversion / gene-loss
       claim from Liftoff QC alone; V6 explicitly deferred).

Exit non-zero on any L1/L2/L3 failure. Writes `validation_summary.tsv` into the
viz outdir. Read-only: never modifies the generator's outputs or the DB.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import re
import sys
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

FOUNDER_ORDER = ["zh11", "r9311"]
CLASSES = ["CLEAN", "LOW_IDENTITY", "SPLIT", "MULTI_COPY", "CROSS_CHR",
           "PARTIAL", "NO_HIT"]
ANCHOR_UNIVERSE = 57359
FIG_IDS = ["V1", "V2", "V3", "V4", "V5", "V6"]
EXPECTED_TRACES = {"V1": 7, "V2": 1, "V3": 12, "V4": 4, "V5": 4}

# Forbidden claims: Liftoff QC alone cannot establish these. Negative
# lookbehind excludes the intended disclaimers ("not confirmed duplication",
# "no proof of orthology", …).
FORBIDDEN = [
    (r"(?<!not )(?<!no )\bproves? ortholog", "orthology proof"),
    (r"(?<!not )(?<!no )\bconfirms? (a )?duplication", "confirmed duplication"),
    (r"(?<!not )(?<!no )\bconfirmed (inversion|translocation|rearrangement)",
     "confirmed rearrangement"),
    (r"(?<!not )(?<!no )\bgene loss\b", "gene-loss claim"),
    (r"(?<!not )(?<!no )\borthologs? (are|is) (lost|absent)", "ortholog-loss claim"),
]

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


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Independent validator for the Liftoff QC visualization.")
    ap.add_argument("--config", default=str(PIPELINE_ROOT / "config.yaml"))
    ap.add_argument("--qc-dir", default=None)
    ap.add_argument("--viz-dir", default=None)
    ap.add_argument("--report-site", default=None)
    args = ap.parse_args()

    log = common.setup_logging()
    cfg = common.load_config(args.config)
    qc_cfg = cfg.get("liftoff_qc", {})
    viz_cfg = cfg.get("liftoff_qc_viz", {})

    qc_dir = Path(args.qc_dir) if args.qc_dir else common.resolve(
        cfg, qc_cfg.get("outdir", "work/02_liftoff"))
    viz_dir = Path(args.viz_dir) if args.viz_dir else common.resolve(
        cfg, viz_cfg.get("outdir", "work/02_liftoff/viz"))
    site = Path(args.report_site) if args.report_site else (
        PIPELINE_ROOT / "report_site")

    qc_table = qc_dir / "liftoff_alignment_qc.tsv"
    summary = qc_dir / "liftoff_mapping_class_summary.tsv"
    rates_p = viz_dir / "mapping_class_rates.tsv"
    delta_p = viz_dir / "mapping_class_delta.tsv"
    chr_p = viz_dir / "chromosome_class_rates.tsv"
    figs_p = viz_dir / "figures.json"
    frag_p = viz_dir / "liftoff_qc_section.html"
    inputs_p = viz_dir / "inputs.txt"

    # ------------------------------------------------------------------ #
    # L1 — structural invariants
    # ------------------------------------------------------------------ #
    for p in (qc_table, summary, rates_p, delta_p, figs_p, frag_p):
        check(f"L1.exists.{p.name}", p.is_file(), p.is_file(), True,
              str(p), "required input/output present")

    if not all(p.is_file() for p in (qc_table, summary, rates_p, delta_p,
                                     figs_p, frag_p)):
        log.error("missing required files; aborting")
        _write(viz_dir, log)
        return 1

    qc_rows = read_tsv(qc_table)
    summary_rows = read_tsv(summary)
    rates = read_tsv(rates_p)
    delta = read_tsv(delta_p)
    figs = json.loads(figs_p.read_text())
    frag = frag_p.read_text()

    # QC table = 2 founders × anchor universe
    check("L1.qc.rowcount", len(qc_rows) == 2 * ANCHOR_UNIVERSE,
          len(qc_rows), 2 * ANCHOR_UNIVERSE, str(qc_table),
          "QC table has one row per (founder, Nip gene)")

    founders = sorted({r["founder"] for r in qc_rows})
    check("L1.qc.founders", founders == sorted(FOUNDER_ORDER), founders,
          sorted(FOUNDER_ORDER), str(qc_table),
          "exactly the two expected founders")

    # class closure
    qc_classes = {r["liftoff_mapping_class"] for r in qc_rows}
    check("L1.qc.class_closure", qc_classes <= set(CLASSES),
          sorted(qc_classes - set(CLASSES)), "[]", str(qc_table),
          "no class outside the frozen taxonomy")

    # rates table shape
    check("L1.rates.rowcount", len(rates) == 2 * len(CLASSES),
          len(rates), 2 * len(CLASSES), str(rates_p),
          "one rate row per (founder, class)")

    # denominators all = anchor universe
    dens = {int(r["denominator"]) for r in rates}
    check("L1.rates.denominator", dens == {ANCHOR_UNIVERSE}, sorted(dens),
          [ANCHOR_UNIVERSE], str(rates_p),
          "every class rate uses the full Nip gene universe as denominator")

    # counts match the QC summary
    summ = {(r["founder"], r["liftoff_mapping_class"]): int(r["n_genes"])
            for r in summary_rows}
    rate_counts = {(r["founder"], r["class"]): int(r["count"]) for r in rates}
    check("L1.rates.counts_match_summary", rate_counts == summ,
          "mismatch" if rate_counts != summ else "match", "match",
          f"{summary.name} vs {rates_p.name}",
          "plot-ready counts equal the QC summary counts")

    # ------------------------------------------------------------------ #
    # L2 — arithmetic reconciliation
    # ------------------------------------------------------------------ #
    # rates sum to 1 per founder (± rounding)
    for f in FOUNDER_ORDER:
        s = sum(float(r["rate"]) for r in rates if r["founder"] == f)
        check(f"L2.rates.sum.{f}", abs(s - 1.0) <= 1e-4, round(s, 6), 1.0,
              str(rates_p), "class rates are a complete partition")

    # delta recomputed from rates matches displayed
    rate_map = {(r["founder"], r["class"]): float(r["rate"]) for r in rates}
    delta_ok = True
    worst = 0.0
    for r in delta:
        cls = r["class"]
        exp = 100.0 * (rate_map[("r9311", cls)] - rate_map[("zh11", cls)])
        got = float(r["delta_percentage_points"])
        worst = max(worst, abs(exp - got))
        if abs(exp - got) > 0.01:
            delta_ok = False
    check("L2.delta.recompute", delta_ok, round(worst, 6), "<= 0.01",
          str(delta_p), "delta = 100 × (rate_r9311 − rate_zh11)")

    # scatter points ≤ mapped-gene rows (rows with coverage AND identity)
    mapped_rows = sum(1 for r in qc_rows
                      if r.get("coverage") not in ("", None)
                      and r.get("identity") not in ("", None))
    v3_pts = sum(len(t.get("x", [])) for t in figs["en"]["V3"]["data"])
    check("L2.v3.points_le_mapped", v3_pts <= mapped_rows, v3_pts, f"<= {mapped_rows}",
          str(figs_p), "scatter uses only rows with coverage+identity")

    # chromosome denominators consistent with QC best_chr counts
    if chr_p.is_file():
        chr_rows = read_tsv(chr_p)
        # per (founder, chromosome) denominator must be constant across classes
        den_by_key: dict[tuple, set] = {}
        for r in chr_rows:
            den_by_key.setdefault((r["founder"], r["chromosome"]), set()).add(
                int(r["denominator"]))
        multi = {k: sorted(v) for k, v in den_by_key.items() if len(v) > 1}
        check("L2.chr.denominator_consistent", not multi, multi or "consistent",
              "one denominator per (founder, chromosome)", str(chr_p),
              "class rates on a chromosome share one denominator")
        # chromosome denominators sum to the number of genes with a best_chr
        for f in FOUNDER_ORDER:
            n_chr = sum(1 for r in qc_rows
                        if r["founder"] == f and r.get("best_chr") not in ("", None))
            den_sum = sum(int(r["denominator"]) for r in chr_rows
                          if r["founder"] == f and r["class"] == CLASSES[0])
            check(f"L2.chr.denominator_sum.{f}", den_sum == n_chr, den_sum, n_chr,
                  str(chr_p), "chromosome denominators cover all placed genes")
    else:
        check("L2.chr.present", False, "missing", "present", str(chr_p),
              "chromosome table expected when best_chr is populated",
              warn_only=True)

    # ------------------------------------------------------------------ #
    # L3 — figure presence, explanation blocks, claim audit
    # ------------------------------------------------------------------ #
    check("L3.figs.langs", set(figs) == {"en", "zh"}, sorted(figs),
          ["en", "zh"], str(figs_p), "bilingual figure specs (en + zh)")

    for lang in ("en", "zh"):
        check(f"L3.figs.keys.{lang}", set(figs[lang]) == set(FIG_IDS),
              sorted(figs[lang]), FIG_IDS, str(figs_p),
              f"all six {lang} figure specs present")

    for fid, n in EXPECTED_TRACES.items():
        for lang in ("en", "zh"):
            got = len(figs[lang][fid].get("data", []))
            check(f"L3.figs.traces.{fid}.{lang}", got == n, got, n, str(figs_p),
                  f"{fid} {lang} trace count")

    # V6 explicitly deferred (no invented data) in both languages
    for lang in ("en", "zh"):
        v6 = figs[lang]["V6"]
        check(f"L3.v6.deferred.{lang}",
              v6.get("deferred") is True and not v6.get("data"),
              {"deferred": v6.get("deferred"), "n_data": len(v6.get("data", []))},
              {"deferred": True, "n_data": 0}, str(figs_p),
              f"V6 {lang} has no fabricated gene-order data")

    # zh figure specs actually differ from en (localization happened)
    zh_diff = sum(1 for fid in FIG_IDS
                  if figs["zh"][fid].get("layout", {}).get("title")
                  != figs["en"][fid].get("layout", {}).get("title"))
    check("L3.figs.zh_localized", zh_diff >= 5, zh_diff, ">= 5", str(figs_p),
          "zh figure titles are localized (not English fallback)")

    # four explanation blocks per figure in the fragment
    blocks = ["What am I looking at?", "How to read it?",
              "When should I investigate?", "Data note:"]
    for b in blocks:
        n = frag.count(b)
        check(f"L3.frag.block.{b[:12]}", n >= 6, n, ">= 6", str(frag_p),
              "each figure carries the four human-readable blocks")

    # bilingual fragment: paired en/zh spans + a data-source table
    n_en = frag.count('class="i18n-en"')
    n_zh = frag.count('class="i18n-zh"')
    check("L3.frag.bilingual_pairs", n_en == n_zh and n_en >= 20,
          {"en": n_en, "zh": n_zh}, "equal and >= 20", str(frag_p),
          "every English block has a Chinese counterpart")
    check("L3.frag.source_table", frag.count('class="src-table"') == 2,
          frag.count('class="src-table"'), 2, str(frag_p),
          "data-source table present in both languages")
    for cls in CLASSES:
        check(f"L3.frag.source_row.{cls}", f">{cls}" in frag or cls in frag,
              cls in frag, True, str(frag_p),
              f"source table covers {cls}")

    check("L3.frag.percentage_points", "percentage point" in frag.lower(),
          "percentage point" in frag.lower(), True, str(frag_p),
          "founder-rate differences use 'percentage points'")

    # V1 data note must use the PER-FOUNDER denominator, not the total row count
    m = re.search(r"n = ([\d,]+) Nip genes per founder", frag)
    got_n = int(m.group(1).replace(",", "")) if m else None
    check("L3.frag.per_founder_denominator", got_n == ANCHOR_UNIVERSE, got_n,
          ANCHOR_UNIVERSE, str(frag_p),
          "V1 note uses the per-founder gene count (not 2× founders)")

    # claim audit — no forbidden orthology/duplication/rearrangement claims
    low = frag.lower()
    hits = [label for pat, label in FORBIDDEN if re.search(pat, low)]
    check("L3.frag.no_forbidden_claims", not hits, hits or "none", "none",
          str(frag_p), "Liftoff QC alone makes no orthology/duplication claim")

    # offline constraint — no CDN / network reference in the site
    index = (site / "static" / "index.html").read_text()
    appjs = (site / "static" / "app.js").read_text()
    cdn = re.findall(r"https?://[^\s\"'<>]+", index + appjs)
    cdn = [u for u in cdn if "127.0.0.1" not in u and "localhost" not in u]
    check("L3.site.no_cdn", not cdn, cdn or "none", "none",
          f"{site}/static/", "report site makes no external request")
    check("L3.site.plotly_vendored",
          (site / "static" / "plotly.min.js").is_file(),
          (site / "static" / "plotly.min.js").is_file(), True,
          f"{site}/static/plotly.min.js", "Plotly is vendored locally")
    check("L3.site.liftoff_tab", "tab-liftoff" in index and "pane-liftoff" in index,
          "tab-liftoff" in index, True, f"{site}/static/index.html",
          "Liftoff QC tab wired into the report site")

    # read-only inputs — QC TSVs unchanged vs the frozen inputs.txt
    if inputs_p.is_file():
        frozen = inputs_p.read_text()
        for name, path in (("liftoff_alignment_qc.tsv", qc_table),
                           ("liftoff_mapping_class_summary.tsv", summary)):
            digest = sha256(path)
            check(f"L3.readonly.{name}", digest in frozen, digest[:16],
                  "matches inputs.txt", str(inputs_p),
                  "QC input unchanged since the viz run")

    # DB untouched (sha256 recorded by the QC task)
    db = PIPELINE_ROOT / "work" / "10_query" / "pangc.sqlite"
    if db.is_file():
        check("L3.db.present", True, sha256(db)[:16], "recorded",
              str(db), "DB present (read-only; no write performed here)",
              warn_only=True)

    n_fail = sum(1 for r in RESULTS if r["status"] == "FAIL")
    log.info("validator: %d checks, %d FAIL", len(RESULTS), n_fail)
    _write(viz_dir, log)
    return 1 if n_fail else 0


def _write(outdir: Path, log) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    path = outdir / "validation_summary.tsv"
    bench.write_tsv(path, VALIDATION_HEADER,
                    [[r[h] for h in VALIDATION_HEADER] for r in RESULTS])
    log.info("wrote %s", path)


if __name__ == "__main__":
    sys.exit(main())
