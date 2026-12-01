#!/usr/bin/env python3
"""
Step 13 — isoform-level divergence sidecar (R11, design D10).

Problem
-------
`--name OsSPL14` surfaces associated candidates (e.g. `r9311_G030466`,
`zh11_G029791`) whose *representative* isoform sits in a different orthogroup
(OG0042722) than the *secondary* isoform that carries the OsSPL14 association
(OG0007056). The gene-level `protein_identity=0.737` (representative vs
OsSPL14) hides the fact that the secondary isoform is ~418 aa — the same
length as Nip OsSPL14 (417/418 aa) — while the representative is ~19 aa
longer. That length/identity structure is the interesting signal; the
gene-level number alone is not.

Design
------
Read-only on `pangc.sqlite` (AC23 — no schema change, idempotent). For every
associated candidate gene it computes, from the normalized `.pep.fa` files:

  * per-isoform protein length + role (representative / secondary)
  * four pairwise protein sequence identities (parasail global NW, BLOSUM62):
      (a) representative  <-> associated secondary isoform
      (b) secondary       <-> query-symbol ortholog representative
      (c) representative  <-> query-symbol ortholog representative
      (d) representative  <-> representative-OG member representatives

It ALSO records an explicit `not_assessed` list (AC22): CDS length, exon
structure, splice junction, N/C terminus, domain architecture are NOT measured
here — the DB carries no CDS/exon/Pfam evidence. Silent omission is forbidden.

Outputs:
  work/13_isoform_divergence/isoform_divergence.json
    {"schema_version": 1, "generated_from": "...", "genes": {gene_key: {...}}}

Usage:
  python3 pipeline/scripts/13_isoform_divergence.py --config pipeline/config.yaml
"""
from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (  # noqa: E402
    alignment_identity, ensure_dir, load_config, resolve, setup_logging,
)

# Fields we deliberately do NOT measure (AC22 — no silent omission).
NOT_ASSESSED = [
    "cds_length",
    "exon_structure",
    "splice_junction",
    "n_c_terminus",
    "domain_architecture",
]


def _identity(a: str, b: str) -> float | None:
    """Global protein sequence identity (matches / alignment length).

    Delegates to `_common.alignment_identity` (parasail NW, BLOSUM62, gap
    open 11 / extend 1) so this sidecar matches the pipeline's protein
    comparison exactly.
    """
    if not a or not b:
        return None
    return round(alignment_identity(a, b), 4)


def load_pep(path: Path) -> dict[str, str]:
    """Load a normalized `.pep.fa` into {protein_key: sequence}.

    Header format: ``>r9311_G030466.2 Os9311G0815895800.01.t2`` — the first
    whitespace token is the canonical ``protein_key``.
    """
    seqs: dict[str, str] = {}
    key = None
    chunks: list[str] = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if key is not None:
                    seqs[key] = "".join(chunks)
                key = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if key is not None:
        seqs[key] = "".join(chunks)
    return seqs


def _gene_row(cur, gene_key: str):
    return cur.execute(
        "SELECT gene_id, gene_key, original_gene_id FROM gene WHERE gene_key=?",
        (gene_key,)).fetchone()


def _isoforms(cur, gene_id: int) -> list[dict]:
    """All protein isoforms of a gene, ordered by protein_key."""
    return [dict(r) for r in cur.execute(
        "SELECT protein_key, original_protein_id, length FROM protein "
        "WHERE gene_id=? ORDER BY protein_key", (gene_id,))]


def _representative(cur, gene_id: int) -> str | None:
    r = cur.execute(
        "SELECT transcript_key FROM representative WHERE gene_id=?",
        (gene_id,)).fetchone()
    return r[0] if r else None


def _rep_og_members(cur, gene_id: int, rep_tx: str | None) -> list[str]:
    """Representative transcripts of the gene's representative-OG members."""
    if not rep_tx:
        return []
    row = cur.execute(
        "SELECT orthogroup_id FROM orthogroup_member "
        "WHERE gene_id=? AND source_isoform=?", (gene_id, rep_tx)).fetchone()
    if not row:
        return []
    out = []
    for m in cur.execute(
            "SELECT g.gene_key, r.transcript_key FROM orthogroup_member om "
            "JOIN gene g ON g.gene_id=om.gene_id "
            "LEFT JOIN representative r ON r.gene_id=om.gene_id "
            "WHERE om.orthogroup_id=?", (row[0],)):
        if m[1]:
            out.append(m[1])
    return sorted(set(out))


def build_block(cur, pep: dict[str, dict[str, str]], gene_key: str,
                query_symbol: str) -> dict | None:
    """Compute the isoform-divergence block for one associated candidate."""
    g = _gene_row(cur, gene_key)
    if not g:
        return None
    gene_id = g["gene_id"]
    rep_tx = _representative(cur, gene_id)
    isos = _isoforms(cur, gene_id)

    # the associated (secondary) isoform = the one carrying the association
    assoc = cur.execute(
        "SELECT source_isoform FROM gene_annotation_association "
        "WHERE gene_id=? AND annotation=? ORDER BY source_isoform LIMIT 1",
        (gene_id, query_symbol)).fetchone()
    sec_tx = assoc[0] if assoc else None

    # query-symbol ortholog representatives (e.g. OsSPL14 -> nipMSU/nipT2T)
    ortho_reps = []
    for r in cur.execute(
            "SELECT g.gene_key, r.transcript_key FROM gene_symbol s "
            "JOIN gene g ON g.gene_id=s.gene_id "
            "LEFT JOIN representative r ON r.gene_id=g.gene_id "
            "WHERE s.symbol=?", (query_symbol,)):
        if r[1]:
            ortho_reps.append({"gene_key": r[0], "transcript": r[1]})

    def seq(tx):
        if not tx:
            return None
        prefix = tx.split("_", 1)[0]
        return pep.get(prefix, {}).get(tx)

    iso_rows = []
    for iso in isos:
        role = "representative" if iso["protein_key"] == rep_tx else (
            "associated_secondary" if iso["protein_key"] == sec_tx
            else "other")
        iso_rows.append({
            "transcript": iso["protein_key"],
            "original_protein_id": iso["original_protein_id"],
            "protein_length": iso["length"],
            "role": role,
        })

    pairs = []

    def add_pair(a_tx, b_tx, label):
        a, b = seq(a_tx), seq(b_tx)
        if a is None or b is None:
            return
        pairs.append({
            "label": label,
            "a": a_tx, "b": b_tx,
            "a_length": len(a), "b_length": len(b),
            "protein_sequence_identity": _identity(a, b),
        })

    # (a) representative <-> associated secondary isoform
    if rep_tx and sec_tx and rep_tx != sec_tx:
        add_pair(rep_tx, sec_tx, "representative_vs_associated_secondary")
    # (b) secondary <-> query-symbol ortholog representative
    for o in ortho_reps:
        add_pair(sec_tx, o["transcript"],
                 f"associated_secondary_vs_{query_symbol}_ortholog")
    # (c) representative <-> query-symbol ortholog representative
    for o in ortho_reps:
        add_pair(rep_tx, o["transcript"],
                 f"representative_vs_{query_symbol}_ortholog")
    # (d) representative <-> representative-OG member representatives
    for m in _rep_og_members(cur, gene_id, rep_tx):
        if m != rep_tx:
            add_pair(rep_tx, m, "representative_vs_rep_og_member")

    return {
        "gene_key": gene_key,
        "original_gene_id": g["original_gene_id"],
        "query_symbol": query_symbol,
        "representative_transcript": rep_tx,
        "associated_isoform": sec_tx,
        "isoforms": iso_rows,
        "pairwise_identity": pairs,
        "query_symbol_orthologs": ortho_reps,
        "not_assessed": NOT_ASSESSED,
        "note": ("protein sequence identity is sequence-level only; it is NOT "
                 "functional divergence. CDS length / exon structure / splice "
                 "junction / N-C terminus / domain architecture are NOT "
                 "assessed (no CDS/exon/Pfam evidence in the DB)."),
    }


def main() -> int:
    ap = argparse.ArgumentParser(
        description="panGC step 13 isoform-level divergence sidecar (R11)")
    ap.add_argument("--config", default=None)
    ap.add_argument("--db", default=None)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    log = setup_logging("13_isoform_divergence")
    cfg = load_config(args.config)
    db_path = Path(args.db) if args.db else resolve(
        cfg, cfg["steps"]["build_query"]["sqlite"])
    out_path = Path(args.out) if args.out else resolve(
        cfg, "work/13_isoform_divergence/isoform_divergence.json")
    ensure_dir(out_path.parent)

    # read-only connection (AC23 — never mutate the DB)
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    cur = con.cursor()

    # associated candidates = genes linked via gene_annotation_association
    cands = [dict(r) for r in cur.execute(
        "SELECT DISTINCT g.gene_key, a.annotation AS query_symbol "
        "FROM gene_annotation_association a "
        "JOIN gene g ON g.gene_id=a.gene_id "
        "WHERE a.association_type='secondary_isoform_og' "
        "ORDER BY g.gene_key, a.annotation")]
    log.info("associated candidates: %d", len(cands))

    # lazy-load pep per founder prefix
    pep: dict[str, dict[str, str]] = {}

    def pep_for(prefix: str) -> dict[str, str]:
        if prefix not in pep:
            p = resolve(cfg, f"work/01_norm/{prefix}.pep.fa")
            pep[prefix] = load_pep(p) if p.exists() else {}
            log.info("loaded %s (%d proteins)", p.name, len(pep[prefix]))
        return pep[prefix]

    # pre-load the prefixes we will need
    needed = sorted({c["gene_key"].split("_", 1)[0] for c in cands})
    for prefix in needed:
        pep_for(prefix)

    # ⚠️ Guard: refuse to write a sidecar with no sequences. A deployment
    #    snapshot has no work/01_norm/*.pep.fa, so running this there would
    #    silently overwrite a good sidecar with empty identities. Fail loudly.
    missing = [p for p in needed if not pep.get(p)]
    if missing:
        log.error("missing pep files for %s under work/01_norm/ — refusing to "
                  "write an empty sidecar (run this in the source repo, then "
                  "deploy the sidecar)", ", ".join(missing))
        con.close()
        return 2

    genes: dict[str, dict] = {}
    for c in cands:
        block = build_block(cur, pep, c["gene_key"], c["query_symbol"])
        if block:
            genes[c["gene_key"]] = block
    con.close()

    payload = {
        "schema_version": 1,
        "generated_from": str(db_path),
        "not_assessed": NOT_ASSESSED,
        "genes": genes,
    }
    with open(out_path, "w") as fh:
        json.dump(payload, fh, indent=2)
    log.info("wrote %s (%d genes)", out_path, len(genes))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
