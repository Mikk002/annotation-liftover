#!/usr/bin/env python3
"""
05b_validate.py — acceptance checks (A1–A10) for the conflict-classification step.

Reads the outputs of 05b_conflict_classify.py and verifies the invariants
promised in .trellis/tasks/12-01-liftoff-native-conflict-classify/prd.md.

Usage:
  python3 pipeline/scripts/05b_validate.py
  python3 pipeline/scripts/05b_validate.py --founder zh11
"""
from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import load_config, resolve, setup_logging, target_keys  # noqa: E402

log = setup_logging()

VALID_CLASSES = set("ABCDEF")
EXPECTED_NAMES = {
    "A": "boundary_shift", "B": "isoform_switch", "C": "native_truncated",
    "D": "liftoff_extended", "E": "structural_divergence",
    "F": "assembly_related",
}


class Checker:
    def __init__(self) -> None:
        self.results: list[tuple[str, bool, str]] = []

    def check(self, name: str, ok: bool, detail: str = "") -> None:
        self.results.append((name, ok, detail))
        mark = "PASS" if ok else "FAIL"
        log.info("[%s] %s%s", mark, name, f" — {detail}" if detail else "")

    def report(self) -> int:
        n_fail = sum(1 for _, ok, _ in self.results if not ok)
        log.info("=" * 60)
        log.info("%d checks, %d passed, %d failed",
                 len(self.results), len(self.results) - n_fail, n_fail)
        return 1 if n_fail else 0


def read_pairs(path: Path) -> tuple[list[str], list[dict]]:
    with open(path) as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        rows = list(rdr)
        return list(rdr.fieldnames or []), rows


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC 05b validation")
    ap.add_argument("--config", default=None)
    ap.add_argument("--founder", action="append", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    cc = cfg["conflict_classify"]
    outdir = resolve(cfg, cc["outdir"])
    founders = args.founder or target_keys(cfg)
    ck = Checker()

    # ---- A1: outputs exist and are non-empty ------------------------------
    for f in founders:
        p = outdir / f"{f}.conflict_pairs.tsv"
        ck.check(f"A1 output exists: {f}",
                 p.exists() and p.stat().st_size > 0,
                 f"{p.name} {p.stat().st_size if p.exists() else 0} bytes")

    summary_tsv = outdir / "conflict_summary.tsv"
    summary_md = outdir / "conflict_summary.md"
    ck.check("A1 summary.tsv exists", summary_tsv.exists())
    ck.check("A1 summary.md exists", summary_md.exists())

    # ---- A2: header completeness -----------------------------------------
    required = [
        "founder", "liftoff_gene", "native_gene", "overlap_frac",
        "reciprocal_overlap", "boundary_delta_start", "boundary_delta_end",
        "liftoff_len", "native_len", "length_ratio",
        "liftoff_exons", "native_exons", "exon_count_delta",
        "cds_overlap_frac", "protein_identity", "identity_method",
        "protein_length_ratio", "miniprot_support", "syntenic",
        "ortholog_relation", "n_frac", "n_gap_dist", "conflict_class",
        "conflict_name", "reason",
    ]
    for f in founders:
        p = outdir / f"{f}.conflict_pairs.tsv"
        if not p.exists():
            continue
        header, rows = read_pairs(p)
        missing = [c for c in required if c not in header]
        ck.check(f"A2 header complete: {f}", not missing,
                 f"missing={missing}" if missing else f"{len(header)} columns")

        # ---- A3: class values valid --------------------------------------
        bad = {r["conflict_class"] for r in rows} - VALID_CLASSES
        ck.check(f"A3 class values in A-F: {f}", not bad, f"bad={bad}" if bad else "")

        # ---- A4: class name matches class letter -------------------------
        mism = [r for r in rows
                if EXPECTED_NAMES.get(r["conflict_class"]) != r["conflict_name"]]
        ck.check(f"A4 class/name consistent: {f}", not mism,
                 f"{len(mism)} mismatches" if mism else "")

        # ---- A5: every row has a non-empty reason ------------------------
        empty = [r for r in rows if not r["reason"].strip()]
        ck.check(f"A5 reason non-empty: {f}", not empty,
                 f"{len(empty)} empty" if empty else "")

        # ---- A6: no duplicate (liftoff_gene, native_gene) pairs ----------
        keys = [(r["liftoff_gene"], r["native_gene"]) for r in rows]
        dup = [k for k, n in Counter(keys).items() if n > 1]
        ck.check(f"A6 no duplicate pairs: {f}", not dup,
                 f"{len(dup)} dup" if dup else "")

        # ---- A7: liftoff genes are unique (one row per liftoff gene) -----
        lg = Counter(r["liftoff_gene"] for r in rows)
        multi = [k for k, n in lg.items() if n > 1]
        ck.check(f"A7 liftoff gene unique: {f}", not multi,
                 f"{len(multi)} repeated" if multi else "")

        # ---- A8: numeric sanity ------------------------------------------
        bad_num = []
        for r in rows:
            try:
                if not (0.0 <= float(r["overlap_frac"]) <= 1.0):
                    bad_num.append((r["liftoff_gene"], "overlap_frac"))
                if not (0.0 <= float(r["reciprocal_overlap"]) <= 1.0):
                    bad_num.append((r["liftoff_gene"], "reciprocal_overlap"))
                if not (0.0 <= float(r["protein_identity"]) <= 1.0):
                    bad_num.append((r["liftoff_gene"], "protein_identity"))
                if not (0.0 <= float(r["n_frac"]) <= 1.0):
                    bad_num.append((r["liftoff_gene"], "n_frac"))
                if int(r["n_gap_dist"]) < -1:
                    bad_num.append((r["liftoff_gene"], "n_gap_dist"))
                if int(r["miniprot_frameshifts"]) < 0:
                    bad_num.append((r["liftoff_gene"], "miniprot_frameshifts"))
                if int(r["miniprot_stops"]) < 0:
                    bad_num.append((r["liftoff_gene"], "miniprot_stops"))
                if int(r["liftoff_len"]) <= 0 or int(r["native_len"]) <= 0:
                    bad_num.append((r["liftoff_gene"], "length"))
            except (ValueError, KeyError):
                bad_num.append((r.get("liftoff_gene", "?"), "parse"))
        ck.check(f"A8 numeric ranges valid: {f}", not bad_num,
                 f"{len(bad_num)} bad" if bad_num else "")

        # ---- A9: strand agreement ----------------------------------------
        mism_strand = [r for r in rows
                       if r["liftoff_strand"] != r["native_strand"]]
        ck.check(f"A9 strand agreement: {f}", not mism_strand,
                 f"{len(mism_strand)} mismatched" if mism_strand else "")

        # ---- A10: summary counts match pair file -------------------------
        if summary_tsv.exists():
            with open(summary_tsv) as fh:
                srows = list(csv.DictReader(fh, delimiter="\t"))
            col = f
            if srows and col in srows[0]:
                per_class = Counter(r["conflict_class"] for r in rows)
                ok = True
                detail = []
                for sr in srows:
                    cat = sr["Category"]
                    if cat == "TOTAL":
                        want = len(rows)
                        got = int(sr[col])
                    else:
                        letter = cat.split()[0]
                        want = per_class.get(letter, 0)
                        got = int(sr[col])
                    if want != got:
                        ok = False
                        detail.append(f"{cat}: file={want} summary={got}")
                ck.check(f"A10 summary matches pairs: {f}", ok,
                         "; ".join(detail) if detail else "")

        # ---- A11: previously-dead columns now carry signal ---------------
        # Guards the regression where PAF tags were parsed with maxsplit=1
        # (key "AS" instead of "AS:i"), leaving frameshifts/stops at 0 forever.
        n_fs = sum(1 for r in rows if int(r["miniprot_frameshifts"]) > 0)
        n_st = sum(1 for r in rows if int(r["miniprot_stops"]) > 0)
        ck.check(f"A11 miniprot fs/st populated: {f}", n_fs > 0 or n_st > 0,
                 f"frameshifts>0: {n_fs}, stops>0: {n_st}")

        # ---- A12: F class is reachable -----------------------------------
        # n_frac is legitimately 0 on both assemblies, so F must be able to
        # fire through the gap-proximity fallback instead.
        n_f = sum(1 for r in rows if r["conflict_class"] == "F")
        n_gap = sum(1 for r in rows if 0 <= int(r["n_gap_dist"]) <= 2000)
        ck.check(f"A12 F class reachable: {f}", n_f > 0 or n_gap == 0,
                 f"F={n_f}, pairs within 2kb of a gap={n_gap}")


if __name__ == "__main__":
    sys.exit(main())
