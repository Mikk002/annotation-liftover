#!/usr/bin/env python3
"""
Step 08 — Integrate evidence into a gene correspondence matrix.

Two mapping regimes (design.md §2.3, config `steps.integrate`):

  NIP internal (nipMSU <-> nipT2T)
      source = official crosswalk (AGIS2LOC2RAP.csv) = GROUND TRUTH.
      MCScanX / OrthoFinder / liftoff are used ONLY to VALIDATE it
      (positive control); they never override it.

  ZH11 (zh11 <-> nipT2T / nipMSU)
      source = evidence state machine (no official crosswalk exists):
        HIGH       mcscanx AND orthofinder agree, OR orthofinder only w/o duplication
        MODERATE   orthofinder only with duplication, OR mcscanx only with duplication
        AMBIGUOUS  mcscanx vs orthofinder conflict
        UNRESOLVED neither supports

Outputs (work/08_orthologs/):
  ortholog_matrix.tsv   one row per (query_gene, subject_gene, evidence_source)
  crosswalk_validation.tsv  official crosswalk vs tool agreement (NIP)

Usage:
  python3 pipeline/scripts/08_integrate.py --config pipeline/config.yaml
"""
from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (  # noqa: E402
    ensure_dir, load_config, open_maybe_gz, resolve, setup_logging, target_keys,
)

log = setup_logging()


def load_crosswalk(cfg: dict) -> dict:
    """Return dict nipT2T_gene -> nipMSU_gene (official ground truth)."""
    cw = cfg["authoritative_id_map"]["nipT2T_to_nipMSU"]
    path = resolve(cfg, cw["file"])
    cols = cw["columns"]
    none_tok = cw.get("none_token", "None")
    out = {}
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            src = (row.get(cols["source"]) or "").strip()
            tgt = (row.get(cols["target"]) or "").strip()
            if not src:
                continue
            out[src] = "" if tgt == none_tok else tgt
    return out


def load_gene_map(cfg: dict, key: str) -> dict:
    """Return dict native_gene_id -> normalized_gene_id from step 01 id_maps."""
    norm = resolve(cfg, cfg["steps"]["normalize"]["outdir"])
    path = norm / "id_maps" / f"{key}_gene_map.tsv"
    out = {}
    if not path.exists():
        return out
    with open(path) as fh:
        next(fh, None)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2:
                out[p[0]] = p[1]
    return out


def load_mcscanx_pairs(cfg: dict) -> dict:
    """Return dict frozenset({a,b}) -> block_id from all MCScanX runs."""
    outdir = resolve(cfg, cfg["steps"]["mcscanx"]["outdir"])
    pairs = {}
    for run in outdir.glob("*/combined.collinearity"):
        block = 0
        with open(run) as fh:
            for line in fh:
                if line.startswith("## Alignment"):
                    block += 1
                    continue
                if line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) >= 3:
                    pairs[frozenset((p[1], p[2]))] = f"{run.parent.name}:{block}"
    return pairs


def load_orthogroups(cfg: dict) -> dict:
    """Return dict gene -> orthogroup_id from OrthoFinder Orthogroups.tsv."""
    outdir = resolve(cfg, cfg["steps"]["orthofinder"]["outdir"])
    results = sorted(outdir.glob("OrthoFinder/Results_*"))
    if not results:
        return {}
    og_tsv = results[-1] / "Orthogroups" / "Orthogroups.tsv"
    if not og_tsv.exists():
        return {}
    gene2og = {}
    with open(og_tsv) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if not p:
                continue
            og = p[0]
            for cell in p[1:]:
                for g in cell.split(","):
                    g = g.strip()
                    if g:
                        gene2og[g] = og
    return gene2og


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC step 08 integrate")
    ap.add_argument("--config", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    st = cfg["steps"]
    outdir = ensure_dir(resolve(cfg, st["integrate"]["outdir"]))

    # --- load evidence ---
    crosswalk = load_crosswalk(cfg)
    log.info("official crosswalk: %d rows", len(crosswalk))

    nipT2T_map = load_gene_map(cfg, "nipT2T")   # AGIS -> nipT2T_G...
    nipMSU_map = load_gene_map(cfg, "nipMSU")   # LOC_Os -> nipMSU_G...

    mcscanx = load_mcscanx_pairs(cfg)
    log.info("MCScanX collinear pairs: %d", len(mcscanx))
    gene2og = load_orthogroups(cfg)
    log.info("OrthoFinder gene->OG: %d", len(gene2og))

    # --- NIP internal: crosswalk = ground truth, tools validate ---
    rows = []
    val_rows = []
    n_agree = n_disagree = n_tool_only = 0
    for agis, loc in crosswalk.items():
        t2t_g = nipT2T_map.get(agis, "")
        msu_g = nipMSU_map.get(loc, "") if loc else ""
        if not t2t_g:
            continue
        if msu_g:
            rows.append((t2t_g, msu_g, "crosswalk", "ground_truth", "HIGH"))
            # validation: do tools agree?
            mc_ok = frozenset((t2t_g, msu_g)) in mcscanx
            og_ok = gene2og.get(t2t_g) and gene2og.get(t2t_g) == gene2og.get(msu_g)
            if mc_ok or og_ok:
                n_agree += 1
                val_rows.append((t2t_g, msu_g, "agree",
                                 "mcscanx" if mc_ok else "", "orthofinder" if og_ok else ""))
            else:
                n_disagree += 1
                val_rows.append((t2t_g, msu_g, "no_tool_support", "", ""))
        else:
            # T2T-only gene (LOC = None)
            rows.append((t2t_g, "", "crosswalk", "t2t_only", "HIGH"))

    log.info("crosswalk validation: agree=%d no_support=%d", n_agree, n_disagree)

    # --- Targets: evidence state machine (one pass per non-anchor founder) ---
    # Build candidate pairs from MCScanX + OrthoFinder between the target and
    # nipT2T/nipMSU. The anchor gene universe is shared across targets.
    nip_genes = set(nipT2T_map.values()) | set(nipMSU_map.values())

    # orthogroup-based membership (shared)
    og_members = defaultdict(set)
    for g, og in gene2og.items():
        og_members[og].add(g)

    sm = st["integrate"]["state_machine"]
    for tgt_key in target_keys(cfg):
        tgt_map = load_gene_map(cfg, tgt_key)
        tgt_genes = set(tgt_map.values())
        log.info("=== target %s: %d genes ===", tgt_key, len(tgt_genes))

        candidates = defaultdict(lambda: {"mcscanx": False, "orthofinder": False})
        for pair, block in mcscanx.items():
            a, b = tuple(pair)
            if (a in tgt_genes and b in nip_genes) or (b in tgt_genes and a in nip_genes):
                z = a if a in tgt_genes else b
                n = b if a in tgt_genes else a
                candidates[(z, n)]["mcscanx"] = True
        for og, members in og_members.items():
            zs = [g for g in members if g in tgt_genes]
            ns = [g for g in members if g in nip_genes]
            if zs and ns:
                dup = len(zs) > 1 or len(ns) > 1
                for z in zs:
                    for n in ns:
                        candidates[(z, n)]["orthofinder"] = True
                        candidates[(z, n)]["dup"] = dup

        n_tgt = 0
        for (z, n), ev in candidates.items():
            mc, og = ev["mcscanx"], ev["orthofinder"]
            dup = ev.get("dup", False)
            if mc and og:
                state = "HIGH"
            elif og and not dup:
                state = "HIGH"
            elif og and dup:
                state = "MODERATE"
            elif mc and dup:
                state = "MODERATE"
            elif mc and not og:
                state = "MODERATE"
            else:
                state = "UNRESOLVED"
            rows.append((z, n, "evidence_state_machine", state, state))
            n_tgt += 1
        log.info("  state-machine pairs: %d", n_tgt)

    # --- write ---
    out_tsv = outdir / "ortholog_matrix.tsv"
    with open(out_tsv, "w") as fh:
        fh.write("query_gene\tsubject_gene\tevidence_source\tstate\tconfidence\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")

    val_tsv = outdir / "crosswalk_validation.tsv"
    with open(val_tsv, "w") as fh:
        fh.write("nipT2T_gene\tnipMSU_gene\tvalidation\tmcscanx\torthofinder\n")
        for r in val_rows:
            fh.write("\t".join(r) + "\n")

    log.info("ortholog_matrix: %s (%d rows)", out_tsv.name, len(rows))
    log.info("crosswalk_validation: %s (%d rows)", val_tsv.name, len(val_rows))
    return 0


if __name__ == "__main__":
    sys.exit(main())
