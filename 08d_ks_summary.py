#!/usr/bin/env python3
"""
Step 08d (summary) — Summarise Ks per duplication class.

Reads the `*.kaks.collinearity` files produced by 08d_kaks.sh (MCScanX
add_ka_and_ks_to_collinearity.pl) and joins the Ks values to the duplication
classes in `work/08c_dup_mode/dup_mode.tsv`.

Output:
  work/08d_kaks/ks_summary.tsv   dup_class, n_pairs, ks_mean, ks_median, ...
  work/08d_kaks/ks_summary.txt   human-readable report

Usage:
  python3 pipeline/scripts/08d_ks_summary.py --config pipeline/config.yaml
"""
from __future__ import annotations

import argparse
import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import ensure_dir, load_config, resolve, setup_logging  # noqa: E402

log = setup_logging()


def load_dup_classes(path: Path) -> dict[str, str]:
    """Parse dup_mode.tsv -> {gene: dup_class}."""
    out: dict[str, str] = {}
    if not path.exists():
        log.warning("dup_mode.tsv missing: %s", path)
        return out
    with open(path) as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 4:
                out[p[1]] = p[3]
    return out


def load_kaks(path: Path) -> list[tuple[str, str, float]]:
    """Parse a *.kaks.collinearity -> [(gene_a, gene_b, ks)].

    Data rows: `  blk-i:\tgeneA\tgeneB\tevalue\tDn\tDs`. Ks = Ds (col 6).
    Rows with Ds <= 0 (failed / identical) are skipped.
    """
    out: list[tuple[str, str, float]] = []
    if not path.exists():
        log.warning("kaks file missing: %s", path)
        return out
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 6:
                continue
            try:
                ks = float(p[5])
            except ValueError:
                continue
            if ks > 0:
                out.append((p[1], p[2], ks))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC step 08d Ks summary")
    ap.add_argument("--config", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    st = cfg["steps"]["kaks"]
    outdir = ensure_dir(resolve(cfg, st["outdir"]))
    dup_dir = resolve(cfg, cfg["steps"]["dup_mode"]["outdir"])

    dup_classes = load_dup_classes(dup_dir / "dup_mode.tsv")
    log.info("dup classes: %d genes", len(dup_classes))

    # class -> list of Ks (one entry per pair, attributed by gene_a's class)
    by_class: dict[str, list[float]] = defaultdict(list)
    n_pairs_total = 0
    for kaks_file in sorted(outdir.glob("*.kaks.collinearity")):
        pairs = load_kaks(kaks_file)
        n_pairs_total += len(pairs)
        for a, b, ks in pairs:
            cls = dup_classes.get(a) or dup_classes.get(b) or "unknown"
            by_class[cls].append(ks)
        log.info("%s: %d pairs with Ks>0", kaks_file.name, len(pairs))

    # per-class sample Ks files (sample_{class}.kaks) — class is in the filename
    for kaks_file in sorted(outdir.glob("sample_*.kaks")):
        cls = kaks_file.stem[len("sample_"):].replace("_", "/")
        pairs = load_kaks(kaks_file)
        n_pairs_total += len(pairs)
        for _a, _b, ks in pairs:
            by_class[cls].append(ks)
        log.info("%s: %d pairs with Ks>0", kaks_file.name, len(pairs))

    # --- write ks_summary.tsv ---
    order = ["WGD/segmental", "tandem", "proximal", "dispersed",
             "singleton", "transposed", "unknown"]
    rows = []
    for cls in order:
        vals = by_class.get(cls, [])
        if not vals:
            continue
        vals_sorted = sorted(vals)
        n = len(vals_sorted)
        rows.append((
            cls, n,
            f"{statistics.mean(vals_sorted):.4f}",
            f"{statistics.median(vals_sorted):.4f}",
            f"{vals_sorted[int(0.25 * (n - 1))]:.4f}",
            f"{vals_sorted[int(0.75 * (n - 1))]:.4f}",
            f"{min(vals_sorted):.4f}",
            f"{max(vals_sorted):.4f}",
        ))

    out_tsv = outdir / "ks_summary.tsv"
    with open(out_tsv, "w") as fh:
        fh.write("dup_class\tn_pairs\tks_mean\tks_median\tks_p25\tks_p75\tks_min\tks_max\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    log.info("wrote %s (%d classes)", out_tsv.name, len(rows))

    # --- text report ---
    report = outdir / "ks_summary.txt"
    with open(report, "w") as fh:
        fh.write("panGC step 08d — Ks dating summary\n")
        fh.write("=" * 60 + "\n\n")
        fh.write("Ks = synonymous substitution rate (Ds column from MCScanX\n")
        fh.write("add_ka_and_ks_to_collinearity.pl). Computed on WITHIN-genome\n")
        fh.write("self-collinearity pairs (WGD/segmental candidates).\n\n")
        fh.write(f"total pairs with Ks>0: {n_pairs_total}\n\n")
        fh.write("-- Ks per duplication class --\n")
        fh.write(f"{'class':<16}{'n':>8}{'mean':>10}{'median':>10}{'p25':>10}{'p75':>10}\n")
        for r in rows:
            fh.write(f"{r[0]:<16}{r[1]:>8}{r[2]:>10}{r[3]:>10}{r[4]:>10}{r[5]:>10}\n")
        fh.write("\n-- interpretation --\n")
        fh.write("- WGD/segmental pairs should show a Ks peak (ancient duplication).\n")
        fh.write("- tandem pairs typically show lower Ks (more recent).\n")
        fh.write("- A WGD pair with very low Ks may be a recent transposition.\n")
    log.info("wrote %s", report.name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
