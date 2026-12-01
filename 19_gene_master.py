#!/usr/bin/env python3
"""
Step 19 — Merge the 08b/08c/08d gene-level outputs into one per-gene master table.

Consumes (read-only):
  work/08b_gene_level/gene_summary.tsv   one row per gene (16 cols, post-R0 fix)
  work/08c_dup_mode/dup_mode.tsv         one row per gene (dup_class)
  work/08d_kaks/ks_summary.tsv           per-dup_class Ks statistics

Emits (work/19_gene_master/):
  gene_master.tsv    one row per gene: all gene_summary columns + dup_class +
                     dup_class_source + dup_class_evidence + ks_median_class

⚠️ Reads `gene_summary.tsv` BY COLUMN NAME, never by index — the R0 fix added
   `unassigned_reason` as a 16th column (task 11-30-r0-unassigned-pav-fix).

⚠️ `pav=unassigned` is NOT `dispensable`. It means the gene is in no orthogroup,
   so presence/absence is undecidable. Downstream statistics must keep it as a
   separate bucket.

Usage:
  python3 pipeline/scripts/19_gene_master.py --config pipeline/config.yaml
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import ensure_dir, load_config, resolve, setup_logging  # noqa: E402

log = setup_logging()

# Column order of the emitted master table. gene_summary columns come first
# (in their original order), then the dup-mode columns, then the Ks broadcast.
GENE_SUMMARY_COLS = [
    "species", "gene", "native_id", "chr", "start", "end", "strand",
    "orthogroup", "og_count_self", "og_count_other1", "og_count_other2",
    "pav", "missing_species", "cnv_class", "is_paralog", "unassigned_reason",
]
DUP_COLS = ["dup_class", "dup_class_source", "dup_class_evidence"]
KS_COL = "ks_median_class"
MASTER_COLS = GENE_SUMMARY_COLS + DUP_COLS + [KS_COL]


def read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    """Read a TSV into (header, rows-as-dicts). Fails loudly if missing."""
    if not path.exists():
        raise SystemExit(f"ERROR: input not found: {path}")
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        header = list(reader.fieldnames or [])
        rows = [dict(r) for r in reader]
    return header, rows


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC step 19 gene master table")
    ap.add_argument("--config", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    st = cfg["steps"]["gene_master"]
    outdir = ensure_dir(resolve(cfg, st["outdir"]))
    gene_summary_path = resolve(cfg, st["gene_summary"])
    dup_mode_path = resolve(cfg, st["dup_mode"])
    ks_summary_path = resolve(cfg, st["ks_summary"])

    # --- load inputs ---
    gs_header, gs_rows = read_tsv(gene_summary_path)
    dup_header, dup_rows = read_tsv(dup_mode_path)
    ks_header, ks_rows = read_tsv(ks_summary_path)

    missing = [c for c in GENE_SUMMARY_COLS if c not in gs_header]
    if missing:
        raise SystemExit(
            f"ERROR: gene_summary.tsv is missing expected columns: {missing}\n"
            f"       found: {gs_header}"
        )
    for c in ("species", "gene", "dup_class", "source", "evidence"):
        if c not in dup_header:
            raise SystemExit(f"ERROR: dup_mode.tsv missing column {c!r}: {dup_header}")
    for c in ("dup_class", "ks_median"):
        if c not in ks_header:
            raise SystemExit(f"ERROR: ks_summary.tsv missing column {c!r}: {ks_header}")

    log.info(
        "loaded: gene_summary=%d rows, dup_mode=%d rows, ks_summary=%d classes",
        len(gs_rows), len(dup_rows), len(ks_rows),
    )

    # --- dup_class lookup keyed by (species, gene) ---
    dup_by_key: dict[tuple[str, str], dict[str, str]] = {}
    for r in dup_rows:
        key = (r["species"], r["gene"])
        if key in dup_by_key:
            raise SystemExit(f"ERROR: duplicate dup_mode key: {key}")
        dup_by_key[key] = r

    # --- Ks median broadcast per dup_class ---
    ks_median_by_class: dict[str, str] = {}
    for r in ks_rows:
        ks_median_by_class[r["dup_class"]] = r["ks_median"]

    # --- join ---
    out_rows: list[dict[str, str]] = []
    n_no_dup = 0
    for r in gs_rows:
        key = (r["species"], r["gene"])
        d = dup_by_key.get(key)
        if d is None:
            n_no_dup += 1
            dup_class = dup_class_source = dup_class_evidence = ""
            ks_med = ""
        else:
            dup_class = d["dup_class"]
            dup_class_source = d["source"]
            dup_class_evidence = d["evidence"]
            ks_med = ks_median_by_class.get(dup_class, "")

        row = {c: r.get(c, "") for c in GENE_SUMMARY_COLS}
        row["dup_class"] = dup_class
        row["dup_class_source"] = dup_class_source
        row["dup_class_evidence"] = dup_class_evidence
        row[KS_COL] = ks_med
        out_rows.append(row)

    # --- self-checks (fail loudly) ---
    if len(out_rows) != len(gs_rows):
        raise SystemExit(
            f"ERROR: row count changed during join: {len(gs_rows)} -> {len(out_rows)}"
        )
    if n_no_dup:
        raise SystemExit(
            f"ERROR: {n_no_dup} genes have no dup_mode row "
            f"(expected 0 — gene keys must be identical)"
        )
    n_null_dup = sum(1 for r in out_rows if not r["dup_class"])
    if n_null_dup:
        raise SystemExit(f"ERROR: {n_null_dup} rows have an empty dup_class")

    # --- stable sort: species, chr, start (numeric), gene ---
    def sort_key(r: dict[str, str]):
        try:
            start = int(r["start"])
        except (TypeError, ValueError):
            start = -1
        return (r["species"], r["chr"], start, r["gene"])

    out_rows.sort(key=sort_key)

    # --- write ---
    out_path = outdir / "gene_master.tsv"
    with open(out_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=MASTER_COLS, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for r in out_rows:
            writer.writerow(r)
    log.info("wrote %s (%d rows, %d cols)", out_path.name, len(out_rows),
             len(MASTER_COLS))

    # --- summary ---
    from collections import Counter
    pav_counts = Counter(r["pav"] for r in out_rows)
    dup_counts = Counter(r["dup_class"] for r in out_rows)
    summary = outdir / "gene_master_summary.txt"
    with open(summary, "w") as fh:
        fh.write("panGC step 19 — gene master table summary\n")
        fh.write("=" * 60 + "\n\n")
        fh.write(f"rows: {len(out_rows)}\n")
        fh.write(f"columns: {len(MASTER_COLS)}\n")
        fh.write(f"join misses (no dup_mode row): {n_no_dup}\n")
        fh.write(f"null dup_class: {n_null_dup}\n\n")

        fh.write("-- pav distribution --\n")
        for k in sorted(pav_counts):
            fh.write(f"  {k or '(empty)'}: {pav_counts[k]}\n")
        fh.write("\n-- dup_class distribution --\n")
        for k in sorted(dup_counts):
            fh.write(f"  {k or '(empty)'}: {dup_counts[k]}\n")
        fh.write("\n-- ks_median_class broadcast --\n")
        for k in sorted(ks_median_by_class):
            fh.write(f"  {k}: {ks_median_by_class[k]}\n")
        fh.write("\n-- caveats --\n")
        fh.write("- pav=unassigned means the gene is in no orthogroup; it is NOT\n")
        fh.write("  dispensable. Keep it as a separate bucket in all statistics.\n")
        fh.write("- ks_median_class is the per-class median from ks_summary.tsv,\n")
        fh.write("  broadcast to every gene of that class (a class-level value,\n")
        fh.write("  not a per-gene estimate).\n")
        fh.write("- dup_class comes from MCScanX duplicate_gene_classifier (4 native\n")
        fh.write("  classes) plus a derived `transposed` class.\n")
    log.info("wrote %s", summary.name)

    return 0


if __name__ == "__main__":
    sys.exit(main())
