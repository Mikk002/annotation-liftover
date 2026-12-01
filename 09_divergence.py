#!/usr/bin/env python3
"""
Step 09 — Sequence divergence + domain change (decision-tree terminal node).

For each orthologue pair (from step 08), compute protein identity and flag
whether the domain architecture changed. This is the last axis of the
decision tree: a gene can be present (INTACT) yet functionally divergent.

  pid >= pid_threshold (0.90)  -> conserved
  pid <  pid_threshold         -> divergent
  domain change (Note=/InterPro= differs) -> domain_changed

v1 uses the source GFF `Note=`/`InterPro=` attributes as the domain source
(config `divergence.domain_source = gff_note`); v2 can swap in hmmscan.

Outputs (work/09_divergence/):
  divergence.tsv   query_gene, subject_gene, pid, coverage, class, domain_changed

Usage:
  python3 pipeline/scripts/09_divergence.py --config pipeline/config.yaml
"""
from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (  # noqa: E402
    alignment_identity, ensure_dir, load_config, load_rep_flag, load_rep_tx,
    open_maybe_gz, parse_gff_attrs, resolve, setup_logging,
)

log = setup_logging()


def load_proteins(path: Path) -> dict:
    seqs = {}
    name = None
    buf = []
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def load_domains(gff: Path) -> dict:
    """Return dict gene_id -> domain signature string (from Note/InterPro)."""
    out = {}
    with open(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "gene":
                continue
            attrs = parse_gff_attrs(p[8])
            gid = attrs.get("ID", "")
            sig = "|".join(filter(None, [attrs.get("InterPro", ""),
                                         attrs.get("Note", "")]))
            if gid:
                out[gid] = sig
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC step 09 divergence")
    ap.add_argument("--config", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    st = cfg["steps"]
    outdir = ensure_dir(resolve(cfg, st["divergence"]["outdir"]))
    norm = resolve(cfg, st["normalize"]["outdir"])

    pid_thr = st["divergence"].get("pid_threshold", 0.90)
    matrix = resolve(cfg, st["integrate"]["outdir"]) / "ortholog_matrix.tsv"

    # load proteins + domains for all founders
    # ⚠️ Build a gene -> representative-transcript-sequence index ONCE.
    #    The naive `next((v for k,v in prots.items() if k.startswith(gene+".")))`
    #    is O(n) per pair; with ~118k pairs x ~80k proteins that is ~9.4e9
    #    iterations (verified: ran >6 min CPU without finishing). Indexing makes
    #    each lookup O(1).
    #
    # ⚠️ Representative selection MUST go through `pick_representative` — never
    #    `setdefault` (file order). See _common.py history note.
    rep_flag = load_rep_flag(resolve(cfg, "data/nipMSU/all.locus_brief_info.7.0"))
    prots = {}
    gene_seq = {}    # gene_id -> representative protein sequence
    gene_rep = {}    # gene_id -> representative transcript_key
    domains = {}
    for key in cfg["founders"]:
        p = load_proteins(norm / f"{key}.pep.fa")
        prots[key] = p
        # Rank isoforms by PROTEIN length (policy: non-MSU -> longest protein;
        # MSU -> curated is_representative=Y). `p` is already in memory, so
        # derive lengths without a second file read.
        pep_len = {tx: len(seq) for tx, seq in p.items()}
        rep_tx = load_rep_tx(norm / f"{key}.gff3", rep_flag, pep_len)
        for gene, tx in rep_tx.items():
            if tx in p:
                gene_seq[gene] = p[tx]
                gene_rep[gene] = tx
        domains[key] = load_domains(norm / f"{key}.gff3")
    # merge domain maps (gene IDs are prefixed, so no collision)
    all_domains = {}
    for d in domains.values():
        all_domains.update(d)

    rows = []
    with open(matrix) as fh:
        next(fh, None)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 2 or not p[1]:
                continue
            q, s = p[0], p[1]
            qseq = gene_seq.get(q, "")
            sseq = gene_seq.get(s, "")
            identity = alignment_identity(qseq, sseq)
            cls = "conserved" if identity >= pid_thr else "divergent"
            dq = all_domains.get(q, "")
            ds = all_domains.get(s, "")
            dom_changed = "yes" if (dq and ds and dq != ds) else "no"
            rows.append((q, s, f"{identity:.4f}", cls, dom_changed,
                         gene_rep.get(q, ""), gene_rep.get(s, ""),
                         str(len(qseq))))

    out_tsv = outdir / "divergence.tsv"
    with open(out_tsv, "w") as fh:
        fh.write("query_gene\tsubject_gene\tpid\tclass\tdomain_changed"
                 "\trep_tx\tsubj_rep_tx\trep_length\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")

    n_cons = sum(1 for r in rows if r[3] == "conserved")
    log.info("divergence: %s (%d pairs; conserved=%d divergent=%d)",
             out_tsv.name, len(rows), n_cons, len(rows) - n_cons)
    return 0


if __name__ == "__main__":
    sys.exit(main())
