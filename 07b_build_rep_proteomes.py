#!/usr/bin/env python3
"""
Step 07b (part 1) — Build representative-transcript proteomes for OrthoFinder v3.

For each requested founder, select ONE representative transcript per gene using
the pipeline's OWN rule (`_common.pick_representative`, via `load_rep_tx_typed`)
and emit a protein FASTA containing only those transcripts.

⚠️ This deliberately does NOT use OrthoFinder's `primary_transcript.py`:
   - `primary_transcript.py` breaks ties by FILE ORDER (first seen wins).
   - the pipeline breaks ties by SMALLEST isoform number, and honours the MSU
     curated `is_representative=Y` flag.
   The two agree on the primary criterion (longest protein) but differ on ties.

Outputs (under `--outdir`):
  primary_transcripts/{key}.fa   one sequence per gene, header = transcript_key
  rep_selection.tsv              key, gene, transcript_key, selection_rule
  rep_crosscheck.tsv             key, gene, transcript_key, db_transcript_key, match

Usage:
  python3 pipeline/scripts/07b_build_rep_proteomes.py \
      --config pipeline/config.yaml --keys nipT2T r9311 zh11 \
      --outdir pipeline/work/07_orthofinder/of3_input
"""
from __future__ import annotations

import argparse
import sqlite3
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (  # noqa: E402
    ensure_dir, load_config, load_rep_flag, load_rep_tx_typed,
    open_maybe_gz, parse_locus_brief, read_fasta_lengths, resolve, setup_logging,
)

log = setup_logging()


def read_fasta(path):
    """Yield (name, sequence) for a FASTA file (name = first header token)."""
    name = None
    chunks = []
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC step 07b rep proteomes")
    ap.add_argument("--config", default=None)
    ap.add_argument("--keys", nargs="+", required=True,
                    help="founder keys to build (e.g. nipT2T r9311 zh11)")
    ap.add_argument("--outdir", required=True,
                    help="output dir; primary_transcripts/ is created inside")
    args = ap.parse_args()

    cfg = load_config(args.config)
    norm = resolve(cfg, cfg["steps"]["normalize"]["outdir"])
    outdir = ensure_dir(Path(args.outdir))
    pt_dir = ensure_dir(outdir / "primary_transcripts")

    # MSU curated flag (only nipMSU has it; empty for the others).
    rep_flag, _ = parse_locus_brief(
        resolve(cfg, "data/nipMSU/all.locus_brief_info.7.0"))
    log.info("rep_flag entries: %d", len(rep_flag))

    # DB representative table for cross-check (read-only).
    db_path = resolve(cfg, cfg["steps"]["build_query"]["outdir"]) / "pangc.sqlite"
    db_rep = {}
    if db_path.exists():
        con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
        for gkey, tkey in con.execute(
                "SELECT g.gene_key, rp.transcript_key "
                "FROM representative rp JOIN gene g ON rp.gene_id=g.gene_id"):
            db_rep[gkey] = tkey
        con.close()
        log.info("DB representative rows: %d", len(db_rep))
    else:
        log.warning("DB not found at %s; cross-check skipped", db_path)

    sel_rows = []
    xchk_rows = []
    for key in args.keys:
        gff = norm / f"{key}.gff3"
        pep = norm / f"{key}.pep.fa"
        if not gff.exists() or not pep.exists():
            log.error("missing input for %s: %s / %s", key, gff, pep)
            return 1

        pep_len = read_fasta_lengths(pep)
        typed = load_rep_tx_typed(gff, rep_flag, pep_len or None)
        log.info("%s: %d genes, %d with a representative",
                 key, len(typed), len(typed))

        chosen = {tx for tx, _ in typed.values()}
        # stream the pep file, keep only chosen transcripts
        out_fa = pt_dir / f"{key}.fa"
        n_written = 0
        with open(out_fa, "w") as out:
            for name, seq in read_fasta(pep):
                if name in chosen:
                    out.write(f">{name}\n{seq}\n")
                    n_written += 1
        log.info("%s: wrote %d sequences -> %s", key, n_written, out_fa)

        for gene, (tx, rule) in typed.items():
            sel_rows.append((key, gene, tx, rule))
            db_tx = db_rep.get(gene, "")
            xchk_rows.append((key, gene, tx, db_tx,
                              "match" if db_tx == tx else "MISMATCH"))

    # write selection + cross-check tables
    with open(outdir / "rep_selection.tsv", "w") as fh:
        fh.write("key\tgene\ttranscript_key\tselection_rule\n")
        for r in sel_rows:
            fh.write("\t".join(r) + "\n")
    with open(outdir / "rep_crosscheck.tsv", "w") as fh:
        fh.write("key\tgene\ttranscript_key\tdb_transcript_key\tmatch\n")
        for r in xchk_rows:
            fh.write("\t".join(r) + "\n")

    n_mis = sum(1 for r in xchk_rows if r[4] == "MISMATCH")
    log.info("cross-check: %d rows, %d MISMATCH", len(xchk_rows), n_mis)
    if n_mis:
        log.error("representative cross-check FAILED (%d mismatches)", n_mis)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
