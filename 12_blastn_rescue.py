#!/usr/bin/env python3
"""
Step 12 — blastn rescue for `gffread -V`-filtered genes (R7, design §3.7).

Problem
-------
`gffread -V` drops every transcript whose CDS contains an in-frame stop codon.
For 376 zh11 genes ALL isoforms are dropped -> no protein -> the gene cannot
enter OrthoFinder -> it would be misread as species-specific.

Design
------
1. Read `internal_stop.tsv`; select genes where EVERY isoform is filtered.
2. Extract their CDS from the un-filtered `query_cds` (keeps all 83,713 tx).
3. `makeblastdb` the reference founder CDS; `blastn` each rescued CDS.
4. Write a DEDICATED `blastn_rescue` table (decision D2) — this does NOT flip
   the gene's coding status; it is supporting evidence only.

Outputs:
  work/12_blastn_rescue/rescue_genes.txt   the fully-filtered gene ids
  work/12_blastn_rescue/rescue_query.fa    their CDS
  work/12_blastn_rescue/blastn.tsv         raw blastn outfmt 6
  + rows in pangc.sqlite:blastn_rescue

Usage:
  python3 pipeline/scripts/12_blastn_rescue.py --config pipeline/config.yaml
"""
from __future__ import annotations

import argparse
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (  # noqa: E402
    ensure_dir, expand, load_config, open_maybe_gz, resolve, setup_logging,
)

log = setup_logging()


def load_internal_stop(path: Path) -> dict:
    """Return dict gene_id -> set(transcript_id) with in-frame stops."""
    out = defaultdict(set)
    with open(path) as fh:
        next(fh, None)  # header
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 2:
                continue
            out[p[0]].add(p[1])
    return out


def load_cds(path: Path) -> dict:
    """Return dict transcript_id -> sequence (all transcripts, no -V filter)."""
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


def find_fully_filtered(stop_map: dict, cds: dict) -> list:
    """Genes where EVERY isoform is in the internal-stop set (R7)."""
    tx_by_gene = defaultdict(list)
    for tx in cds:
        tx_by_gene[tx.rsplit(".", 1)[0]].append(tx)
    out = []
    for gene, txs in tx_by_gene.items():
        stops = stop_map.get(gene, set())
        if txs and all(t in stops for t in txs):
            out.append(gene)
    return sorted(out)


def write_fasta(path: Path, seqs: dict) -> None:
    with open(path, "w") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


def run(cmd: list, **kw) -> None:
    log.info("  $ %s", " ".join(str(c) for c in cmd))
    subprocess.run(cmd, check=True, **kw)


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC step 12 blastn rescue")
    ap.add_argument("--config", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    st = cfg["steps"]["blastn_rescue"]
    outdir = ensure_dir(resolve(cfg, st["outdir"]))
    db_path = resolve(cfg, cfg["steps"]["build_query"]["sqlite"])

    # ---- 1. fully-filtered genes ----
    stop_map = load_internal_stop(resolve(cfg, st["internal_stop_report"]))
    cds = load_cds(resolve(cfg, st["query_cds"]))
    rescue_genes = find_fully_filtered(stop_map, cds)
    log.info("fully-filtered genes (all isoforms dropped): %d", len(rescue_genes))

    with open(outdir / "rescue_genes.txt", "w") as fh:
        for g in rescue_genes:
            fh.write(g + "\n")

    # ---- 2. extract their CDS ----
    rescue_seqs = {}
    for tx, seq in cds.items():
        if tx.rsplit(".", 1)[0] in set(rescue_genes):
            rescue_seqs[tx] = seq
    query_fa = outdir / "rescue_query.fa"
    write_fasta(query_fa, rescue_seqs)
    log.info("rescue query CDS: %d transcripts -> %s",
             len(rescue_seqs), query_fa.name)

    # ---- 3. subject DB (reference founder CDS) ----
    subject_fa = outdir / "subject_cds.fa"
    with open(subject_fa, "w") as fout:
        for founder, rel in st["subject_cds"].items():
            with open_maybe_gz(resolve(cfg, rel)) as fin:
                for line in fin:
                    if line.startswith(">"):
                        # prefix the subject id with the founder for traceability
                        head = line[1:].rstrip("\n").split()[0]
                        fout.write(f">{founder}|{head}\n")
                    else:
                        fout.write(line)
    db_prefix = outdir / "subject_cds"
    run([expand(st["makeblastdb"]), "-in", str(subject_fa), "-dbtype", "nucl",
         "-out", str(db_prefix)])

    # ---- 4. blastn ----
    blast_tsv = outdir / "blastn.tsv"
    run([expand(st["blastn"]), "-query", str(query_fa), "-db", str(db_prefix),
         "-outfmt", "6 qseqid sseqid pident length evalue bitscore qlen",
         "-evalue", str(st["evalue"]), "-max_target_seqs",
         str(st["max_target_seqs"]), "-num_threads", str(st["threads"]),
         "-out", str(blast_tsv)])

    # ---- 5. load into blastn_rescue ----
    import sqlite3
    if not db_path.exists():
        log.error("DB not found: %s (run step 10 first)", db_path)
        return 2
    con = sqlite3.connect(db_path)
    cur = con.cursor()
    cur.execute("DELETE FROM blastn_rescue")
    run_id = cur.execute(
        "INSERT INTO analysis_run(tool, tool_version, pipeline_version, "
        "started_at, status) VALUES (?,?,?,datetime('now'),?)",
        ("blastn_rescue", "2.14.0+", "0.2.0", "success")).lastrowid
    gene_ids = {gk: gid for gid, gk in cur.execute(
        "SELECT gene_id, gene_key FROM gene")}
    # The rescue query FASTA carries NATIVE zh11 ids (e.g. ZH01G03440.1), not
    # the normalized gene_key (zh11_G000xxx). Map native -> gene_id via the
    # gene table's original_gene_id column.
    native2gid = {og: gid for gid, og in cur.execute(
        "SELECT gene_id, original_gene_id FROM gene "
        "WHERE original_gene_id IS NOT NULL AND original_gene_id != ''")}
    min_pident = st["min_pident"]
    min_cov = st["min_coverage"]
    n_rows = n_hit_genes = 0
    hit_genes = set()
    with open(blast_tsv) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 7:
                continue
            qseqid, sseqid, pident, length, evalue, bitscore, qlen = p
            native = qseqid.rsplit(".", 1)[0]
            gid = native2gid.get(native) or gene_ids.get(native)
            if gid is None:
                continue
            cov = int(length) / int(qlen) if int(qlen) else 0.0
            if float(pident) < min_pident or cov < min_cov:
                continue
            cur.execute(
                "INSERT INTO blastn_rescue(gene_id, subject_id, pident, length, "
                "evalue, bitscore, run_id) VALUES (?,?,?,?,?,?,?)",
                (gid, sseqid, float(pident), int(length), float(evalue),
                 float(bitscore), run_id))
            n_rows += 1
            hit_genes.add(gid)
    n_hit_genes = len(hit_genes)

    # ⭐ R7 (design §3.7): annotate the rescued genes' protein_basis with the
    #    blastn evidence — a NOTE, not a silent status flip. The gene keeps its
    #    honest coding status; the note records that a nucleic-acid homologue
    #    exists despite the protein being filtered by `gffread -V`.
    best = {}
    for gid, subj, pid in cur.execute(
            "SELECT gene_id, subject_id, pident FROM blastn_rescue"):
        if gid not in best or pid > best[gid][1]:
            best[gid] = (subj, pid)
    for gid, (subj, pid) in best.items():
        gk = cur.execute("SELECT gene_key FROM gene WHERE gene_id=?",
                         (gid,)).fetchone()
        if not gk:
            continue
        note = f"blastn_rescue:{subj};pident={pid:.3f}"
        cur.execute(
            "UPDATE evidence_summary SET protein_basis = "
            "COALESCE(protein_basis || ';', '') || ? WHERE gene_key=?",
            (note, gk[0]))

    con.commit()
    con.close()
    log.info("blastn_rescue: %d rows across %d genes (of %d rescued)",
             n_rows, n_hit_genes, len(rescue_genes))
    log.info("step 12 complete")
    return 0


if __name__ == "__main__":
    sys.exit(main())
