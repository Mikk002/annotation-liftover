#!/usr/bin/env python3
"""
Step 08d (samples) — Build per-duplication-class paralog pair samples for Ks.

The MCScanX self-collinearity pairs are all WGD/segmental genes, so Ks on them
only characterises the WGD class. To compare Ks ACROSS classes (WGD vs tandem
vs proximal vs dispersed), we sample paralog pairs (from OrthoFinder
Duplications.tsv) that fall in each class and write them in collinearity format
so `add_ka_and_ks_to_collinearity.pl` can compute their Ks.

Output: work/08d_kaks/samples/{class}.pairs  (collinearity-format, one pair/line)

Usage:
  python3 pipeline/scripts/08d_build_class_samples.py --config pipeline/config.yaml
"""
from __future__ import annotations

import argparse
import random
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import ensure_dir, load_config, resolve, setup_logging  # noqa: E402

log = setup_logging()

_ISO_SUFFIX = re.compile(r"\.\d+$")
SAMPLE_PER_CLASS = 2000
SEED = 42


def _gene_of(tid: str) -> str:
    return _ISO_SUFFIX.sub("", tid.strip())


def load_dup_classes(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    if not path.exists():
        return out
    with open(path) as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 4:
                out[p[1]] = p[3]
    return out


def load_paralog_pairs(path: Path, species: list[str]) -> list[tuple[str, str]]:
    pairs: list[tuple[str, str]] = []
    if not path.exists():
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


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC step 08d class samples")
    ap.add_argument("--config", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    st = cfg["steps"]["kaks"]
    outdir = ensure_dir(resolve(cfg, st["outdir"]))
    dup_dir = resolve(cfg, cfg["steps"]["dup_mode"]["outdir"])
    of3 = resolve(cfg, cfg["steps"]["dup_mode"]["orthofinder_v3_results"])
    species = list(cfg["steps"]["dup_mode"]["species"])

    dup_classes = load_dup_classes(dup_dir / "dup_mode.tsv")
    pairs = load_paralog_pairs(
        of3 / "Gene_Duplication_Events" / "Duplications.tsv", species
    )
    log.info("paralog pairs: %d", len(pairs))

    # group pairs by class (use gene_a's class; skip WGD — already covered)
    by_class: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for a, b in pairs:
        cls = dup_classes.get(a) or dup_classes.get(b) or "unknown"
        if cls in ("WGD/segmental", "unknown"):
            continue
        by_class[cls].append((a, b))

    samples_dir = ensure_dir(outdir / "samples")
    rng = random.Random(SEED)
    for cls, plist in sorted(by_class.items()):
        rng.shuffle(plist)
        sample = plist[:SAMPLE_PER_CLASS]
        safe = cls.replace("/", "_")
        out = samples_dir / f"{safe}.pairs"
        with open(out, "w") as fh:
            for a, b in sample:
                fh.write(f"  0-  0:\t{a}\t{b}\t0\n")
        log.info("  %s: %d pairs (of %d) -> %s", cls, len(sample), len(plist), out.name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
