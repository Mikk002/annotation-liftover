#!/usr/bin/env python3
"""
Step 08c (merge) — Merge MCScanX duplicate_gene_classifier output with
OrthoFinder paralog pairs to derive the 5th class (transposed).

Inputs:
  work/08c_dup_mode/{sp}/{sp}.gene_type   MCScanX native classes (4 + singleton)
  v3 Gene_Duplication_Events/Duplications.tsv   paralog pairs
  work/06_mcscanx/*/combined.collinearity       collinear block membership
  work/01_norm/{sp}.gff3                        native IDs

Output:
  work/08c_dup_mode/dup_mode.tsv
    species  gene  native_id  dup_class  source  evidence

Classes: WGD/segmental, tandem, proximal, dispersed, singleton, transposed.

Transposed derivation: a paralog pair (from Duplications.tsv) where exactly one
gene is inside a collinear block and the other is not -> both are transposed
(only when the classifier left them as dispersed/singleton).

Usage:
  python3 pipeline/scripts/08c_merge_dup_mode.py --config pipeline/config.yaml
"""
from __future__ import annotations

import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (  # noqa: E402
    ensure_dir, load_config, parse_gff_attrs, resolve, setup_logging,
)

log = setup_logging()

_ISO_SUFFIX = re.compile(r"\.\d+$")

# MCScanX duplicate_gene_classifier code -> class name
CODE_TO_CLASS = {
    "0": "singleton",
    "1": "dispersed",
    "2": "proximal",
    "3": "tandem",
    "4": "WGD/segmental",
}
# classes that transposed derivation may overwrite
OVERWRITABLE = {"dispersed", "singleton"}


def _gene_of(tid: str) -> str:
    return _ISO_SUFFIX.sub("", tid.strip())


def load_gene_type(path: Path) -> dict[str, str]:
    """Parse {sp}.gene_type -> {gene: class_name}."""
    out: dict[str, str] = {}
    if not path.exists():
        log.warning("gene_type missing: %s", path)
        return out
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 2:
                continue
            out[p[0].strip()] = CODE_TO_CLASS.get(p[1].strip(), "unknown")
    return out


def load_paralog_pairs(path: Path, species: list[str]) -> list[tuple[str, str]]:
    """Parse Duplications.tsv -> list of (gene1, gene2) paralog pairs.

    ⚠️ IDs carry a doubled species prefix (`nipT2T_nipT2T_G...`) and an isoform
    suffix -> normalize both.
    """
    pairs: list[tuple[str, str]] = []
    if not path.exists():
        log.warning("duplications file missing: %s", path)
        return pairs
    prefixes = tuple(f"{sp}_" for sp in species)
    with open(path) as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 7:
                continue
            genes: list[str] = []
            for cell in (p[5], p[6]):
                for g in cell.split(","):
                    g = g.strip()
                    if not g:
                        continue
                    if g.startswith(prefixes):
                        g = g.split("_", 1)[1]
                    genes.append(_gene_of(g))
            genes = sorted(set(genes))
            for i in range(len(genes)):
                for j in range(i + 1, len(genes)):
                    pairs.append((genes[i], genes[j]))
    return pairs


def load_block_genes(outdir: Path) -> set[str]:
    """Return the set of genes that appear in any MCScanX collinear block."""
    genes: set[str] = set()
    for run in sorted(outdir.glob("*/combined.collinearity")):
        with open(run) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) >= 3:
                    genes.add(p[1])
                    genes.add(p[2])
    return genes


def load_native_ids(gff: Path) -> dict[str, str]:
    """Parse gene rows -> {gene: native_id} (from orig_ID= / Name=)."""
    out: dict[str, str] = {}
    if not gff.exists():
        return out
    with open(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "gene":
                continue
            attrs = parse_gff_attrs(p[8])
            gid = attrs.get("ID", "")
            if gid:
                out[gid] = attrs.get("orig_ID") or attrs.get("Name") or ""
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC step 08c merge dup mode")
    ap.add_argument("--config", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    st = cfg["steps"]["dup_mode"]
    outdir = ensure_dir(resolve(cfg, st["outdir"]))
    species: list[str] = list(st["species"])
    norm_dir = resolve(cfg, st["norm_dir"])
    of3 = resolve(cfg, st["orthofinder_v3_results"])
    mcscanx_dir = resolve(cfg, st["mcscanx_outdir"])

    block_genes = load_block_genes(mcscanx_dir)
    paralog_pairs = load_paralog_pairs(
        of3 / "Gene_Duplication_Events" / "Duplications.tsv", species
    )
    log.info("block genes: %d, paralog pairs: %d", len(block_genes), len(paralog_pairs))

    # --- transposed derivation ---
    # A paralog pair with exactly one gene in a block -> both transposed.
    transposed: dict[str, str] = {}  # gene -> evidence (partner)
    for g1, g2 in paralog_pairs:
        in1, in2 = g1 in block_genes, g2 in block_genes
        if in1 != in2:
            block_g, other_g = (g1, g2) if in1 else (g2, g1)
            transposed.setdefault(other_g, f"partner_in_block:{block_g}")
            transposed.setdefault(block_g, f"partner_outside_block:{other_g}")
    log.info("transposed candidates: %d", len(transposed))

    # --- merge per species ---
    rows: list[tuple] = []
    class_counts: dict[str, int] = defaultdict(int)
    for sp in species:
        gene_type = load_gene_type(outdir / sp / f"{sp}.gene_type")
        native_ids = load_native_ids(norm_dir / f"{sp}.gff3")
        for gene, cls in gene_type.items():
            source = "mcscanx_classifier"
            evidence = ""
            if cls in OVERWRITABLE and gene in transposed:
                cls = "transposed"
                source = "transposed_derived"
                evidence = transposed[gene]
            class_counts[cls] += 1
            rows.append((sp, gene, native_ids.get(gene, ""), cls, source, evidence))

    rows.sort(key=lambda r: (r[0], r[1]))

    out_tsv = outdir / "dup_mode.tsv"
    with open(out_tsv, "w") as fh:
        fh.write("species\tgene\tnative_id\tdup_class\tsource\tevidence\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    log.info("wrote %s (%d rows)", out_tsv.name, len(rows))

    # --- summary ---
    summary = outdir / "dup_mode_summary.txt"
    with open(summary, "w") as fh:
        fh.write("panGC step 08c — duplication-mode summary\n")
        fh.write("=" * 60 + "\n\n")
        fh.write(f"species: {', '.join(species)}\n")
        fh.write(f"block genes: {len(block_genes)}\n")
        fh.write(f"paralog pairs: {len(paralog_pairs)}\n")
        fh.write(f"transposed candidates: {len(transposed)}\n\n")
        fh.write("-- class counts (all species) --\n")
        for cls in ("WGD/segmental", "tandem", "proximal", "dispersed",
                    "singleton", "transposed", "unknown"):
            if class_counts.get(cls):
                fh.write(f"  {cls}: {class_counts[cls]}\n")
    log.info("wrote %s", summary.name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
