#!/usr/bin/env python3
"""QC: intersect Liftoff-unmapped genes with Miniprot protein-level evidence.

This is the first biologically meaningful QC gate: genes that Liftoff could NOT
transfer structurally may still have protein-level support from Miniprot. Such
genes are NOT "absent" — they are candidates for annotation-transfer failure
(annotation missing in the target, but the coding sequence is present).

Reads:
  - Liftoff unmapped gene list (one gene_key per line)
  - Miniprot PAF (embedded as `##PAF` lines in the --gff output)

Writes:
  - work/04_classify/liftoff_unmapped_miniprot.tsv  (per-gene evidence)
  - stdout: QC summary

Usage:
  python3 qc_liftoff_miniprot.py --config pipeline/config.yaml
"""
from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import load_config, resolve, setup_logging  # noqa: E402


def parse_paf_tags(fields: list[str]) -> dict:
    """Parse miniprot PAF optional tags into a dict."""
    tags: dict[str, object] = {}
    for f in fields:
        if ":" not in f:
            continue
        key, typ, val = f.split(":", 2)
        if typ == "i":
            try:
                tags[key] = int(val)
            except ValueError:
                tags[key] = val
        elif typ == "f":
            try:
                tags[key] = float(val)
            except ValueError:
                tags[key] = val
        else:
            tags[key] = val
    return tags


def load_unmapped(path: Path) -> set[str]:
    genes: set[str] = set()
    with path.open() as fh:
        for line in fh:
            g = line.strip()
            if g:
                genes.add(g)
    return genes


def parse_miniprot_paf(path: Path) -> dict[str, list[dict]]:
    """Return {gene_key: [alignment dicts]} aggregated at gene level."""
    per_gene: dict[str, list[dict]] = defaultdict(list)
    with path.open() as fh:
        for line in fh:
            if not line.startswith("##PAF"):
                continue
            fields = line.rstrip("\n").split("\t")
            # miniprot PAF: 0=query,1=qlen,2=qstart,3=qend,4=strand,
            # 5=target,6=tlen,7=tstart,8=tend,9=nmatch,10=alnlen,11=mapq
            qname = fields[1]
            qlen = int(fields[2])
            qstart = int(fields[3])
            qend = int(fields[4])
            strand = fields[5]
            target = fields[6]
            tstart = int(fields[8])
            tend = int(fields[9])
            # miniprot emits a placeholder PAF line with target="*" and
            # qstart==qend==0 for proteins it could NOT align. These are NOT
            # evidence of presence — skip them.
            if target == "*" or qend <= qstart:
                continue
            tags = parse_paf_tags(fields[12:])
            gene_key = qname.split(".", 1)[0]
            cov = (qend - qstart) / qlen if qlen else 0.0
            per_gene[gene_key].append(
                {
                    "transcript": qname,
                    "target": target,
                    "tstart": tstart,
                    "tend": tend,
                    "strand": strand,
                    "coverage": cov,
                    "score": tags.get("AS", 0),
                    "np": tags.get("np", 0),
                    "frameshift": tags.get("fs", 0),
                    "stop": tags.get("st", 0),
                }
            )
    return per_gene


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="pipeline/config.yaml")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    setup_logging("INFO")
    cfg = load_config(args.config)

    unmapped_path = resolve(cfg, cfg["outputs"]["liftoff_unmapped"])
    miniprot_gff = resolve(cfg, cfg["outputs"]["cds_mapped"])
    out_path = (
        Path(args.out)
        if args.out
        else resolve(cfg, cfg["steps"]["classify"]["outdir"]) / "liftoff_unmapped_miniprot.tsv"
    )

    unmapped = load_unmapped(unmapped_path)
    per_gene = parse_miniprot_paf(miniprot_gff)

    # --- intersect -----------------------------------------------------------
    supported: list[tuple[str, dict]] = []
    for g in sorted(unmapped):
        hits = per_gene.get(g)
        if not hits:
            continue
        best = max(hits, key=lambda h: (h["coverage"], h["score"]))
        supported.append((g, best))

    n_unmapped = len(unmapped)
    n_supported = len(supported)
    n_no_hit = n_unmapped - n_supported

    # --- write per-gene table ------------------------------------------------
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as fh:
        fh.write(
            "gene_key\tn_hits\tbest_transcript\tbest_target\tbest_coverage\t"
            "best_score\tframeshift\tstop\tmulti_hit\n"
        )
        for g, best in supported:
            n_hits = len(per_gene[g])
            fh.write(
                f"{g}\t{n_hits}\t{best['transcript']}\t{best['target']}\t"
                f"{best['coverage']:.3f}\t{best['score']}\t{best['frameshift']}\t"
                f"{best['stop']}\t{'yes' if n_hits > 1 else 'no'}\n"
            )

    # --- QC summary ----------------------------------------------------------
    hi_cov = sum(1 for _, b in supported if b["coverage"] >= 0.8)
    mid_cov = sum(1 for _, b in supported if 0.5 <= b["coverage"] < 0.8)
    lo_cov = sum(1 for _, b in supported if b["coverage"] < 0.5)
    with_fs = sum(1 for _, b in supported if b["frameshift"] > 0)
    with_stop = sum(1 for _, b in supported if b["stop"] > 0)
    multi = sum(1 for g, _ in supported if len(per_gene[g]) > 1)

    print("=" * 68)
    print("QC: Liftoff-unmapped genes x Miniprot protein evidence")
    print("=" * 68)
    print(f"Liftoff-unmapped genes            : {n_unmapped}")
    print(f"  with >=1 Miniprot alignment     : {n_supported} "
          f"({100.0 * n_supported / n_unmapped:.1f}%)")
    print(f"  with NO Miniprot alignment      : {n_no_hit} "
          f"({100.0 * n_no_hit / n_unmapped:.1f}%)")
    print("-" * 68)
    print("Coverage of best hit (supported genes):")
    print(f"  high  (>=0.80)                  : {hi_cov}")
    print(f"  mid   (0.50-0.80)               : {mid_cov}")
    print(f"  low   (<0.50)                   : {lo_cov}")
    print(f"  with frameshift                 : {with_fs}")
    print(f"  with in-frame stop              : {with_stop}")
    print(f"  multi-hit (>=2 alignments)      : {multi}")
    print("-" * 68)
    print("INTERPRETATION:")
    print("  Liftoff-unmapped + Miniprot-supported genes are NOT absent.")
    print("  They are annotation-transfer failures: the coding sequence is")
    print("  present in ZH11 but the structural annotation was not transferred.")
    print("  Liftoff-unmapped + NO Miniprot hit = stronger absence candidate")
    print("  (still requires synteny/orthology/assembly-gap checks).")
    print("=" * 68)
    print(f"per-gene table -> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
