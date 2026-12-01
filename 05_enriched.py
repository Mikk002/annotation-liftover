#!/usr/bin/env python3
"""
Step 05 — Enriched GFF + multi-model conflict resolution.

Merges two model sources onto the zh11 coordinate space:
  1. native  — zh11's own annotation (step 01 normalized)
  2. liftoff — nipT2T models transferred by step 02

Conflict rule (config `enriched.conflict_resolution`):
  native_first_then_coding_orthology_synteny
  → when a native zh11 model and a liftoff model overlap on the same strand,
    the native model is selected; liftoff is kept as an alternate.

⭐ keep_all_models = true: losing models are NOT deleted. Every model is
   emitted with `model_source`, `selected_model`, `selection_reason` so the
   decision is auditable and reversible (design.md §2.3).

Outputs (work/05_enriched/):
  zh11.enriched.gff3        all models, annotated
  zh11.model_selection.tsv  per-locus selection decision

Usage:
  python3 pipeline/scripts/05_enriched.py --config pipeline/config.yaml
"""
from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (  # noqa: E402
    ensure_dir, fmt_attrs, load_config, outputs_for, parse_gff_attrs, resolve,
    setup_logging, target_keys,
)

log = setup_logging()


def read_gff(path: Path):
    """Yield (parts, attrs) for non-comment lines."""
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            yield p, parse_gff_attrs(p[8])


def gene_records(path: Path):
    """Return dict gene_id -> (seqid, start, end, strand, attrs)."""
    out = {}
    for p, attrs in read_gff(path):
        if p[2] != "gene":
            continue
        gid = attrs.get("ID", "")
        if gid:
            out[gid] = (p[0], int(p[3]), int(p[4]), p[6], attrs)
    return out


def overlap(a, b, min_frac: float) -> bool:
    """True if intervals a,b overlap by >= min_frac of the shorter one."""
    s = max(a[0], b[0])
    e = min(a[1], b[1])
    if e < s:
        return False
    ov = e - s + 1
    shorter = min(a[1] - a[0] + 1, b[1] - b[0] + 1)
    return ov / shorter >= min_frac if shorter else False


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC step 05 enriched")
    ap.add_argument("--config", default=None)
    ap.add_argument("--target", default=None,
                    help="process a single target key (default: all targets)")
    args = ap.parse_args()

    cfg = load_config(args.config)
    st = cfg["steps"]
    outdir = ensure_dir(resolve(cfg, st["enriched"]["outdir"]))
    norm = resolve(cfg, st["normalize"]["outdir"])

    min_frac = cfg["thresholds"]["coordinate"]["min_overlap_fraction"]

    targets = [args.target] if args.target else target_keys(cfg)
    if not targets:
        log.error("no targets configured (steps.liftoff.targets)")
        return 1

    for tgt_key in targets:
        outs = outputs_for(cfg, tgt_key)
        liftoff_gff = outs["liftoff_gff"]
        native_gff = norm / f"{tgt_key}.gff3"

        log.info("=== target %s ===", tgt_key)
        log.info("liftoff models: %s", liftoff_gff)
        log.info("native  models: %s", native_gff)

        liftoff_genes = gene_records(liftoff_gff)
        native_genes = gene_records(native_gff)
        log.info("liftoff genes=%d native genes=%d",
                 len(liftoff_genes), len(native_genes))

        # index native genes by seqid for overlap search
        native_by_seq = defaultdict(list)
        for gid, (seqid, s, e, strand, attrs) in native_genes.items():
            native_by_seq[seqid].append((s, e, strand, gid))

        # decide selection per liftoff locus
        selection = {}   # liftoff_gid -> (selected_model, reason, native_gid)
        for gid, (seqid, s, e, strand, attrs) in liftoff_genes.items():
            best_native = None
            for (ns, ne, nstrand, ngid) in native_by_seq.get(seqid, []):
                if nstrand != strand:
                    continue
                if overlap((s, e), (ns, ne), min_frac):
                    best_native = ngid
                    break
            if best_native:
                selection[gid] = ("native", "native_overlaps_liftoff", best_native)
            else:
                selection[gid] = ("liftoff", "no_native_overlap", "")

        # write enriched GFF: liftoff models (annotated) + native models (annotated)
        out_gff = outdir / f"{tgt_key}.enriched.gff3"
        n_written = 0
        with open(out_gff, "w") as fout:
            fout.write("##gff-version 3\n")
            fout.write(f"# panGC step 05 enriched: {tgt_key}\n")
            fout.write("# model_source=liftoff|native; selected_model=1|0\n")

            # liftoff models
            for p, attrs in read_gff(liftoff_gff):
                gid = attrs.get("ID", "")
                if p[2] == "gene":
                    sel, reason, ngid = selection.get(
                        gid, ("liftoff", "no_native_overlap", ""))
                    attrs["model_source"] = "liftoff"
                    attrs["selected_model"] = "1" if sel == "liftoff" else "0"
                    attrs["selection_reason"] = reason
                    if ngid:
                        attrs["native_overlap"] = ngid
                fout.write("\t".join(p[:8]) + "\t" + fmt_attrs(attrs) + "\n")
                n_written += 1

            # native models (always selected for their own locus)
            for p, attrs in read_gff(native_gff):
                if p[2] == "gene":
                    attrs["model_source"] = "native"
                    attrs["selected_model"] = "1"
                    attrs["selection_reason"] = "native_annotation"
                fout.write("\t".join(p[:8]) + "\t" + fmt_attrs(attrs) + "\n")
                n_written += 1

        # model selection table
        out_tsv = outdir / f"{tgt_key}.model_selection.tsv"
        with open(out_tsv, "w") as fh:
            fh.write("liftoff_gene_id\tselected_model\treason\tnative_gene_id\n")
            for gid, (sel, reason, ngid) in sorted(selection.items()):
                fh.write(f"{gid}\t{sel}\t{reason}\t{ngid}\n")

        n_native_sel = sum(1 for v in selection.values() if v[0] == "native")
        log.info("enriched GFF: %s (%d features)", out_gff.name, n_written)
        log.info("selection: liftoff=%d native=%d",
                 len(selection) - n_native_sel, n_native_sel)
        log.info("model_selection: %s", out_tsv.name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
