#!/usr/bin/env python3
"""
Query surface (Layer B) — resolve an MSU7, ZH11 or 9311 gene ID and render the
3-layer evidence view.

⭐ Layer separation is enforced: the conclusion is ALWAYS shown with its
   evidence, never as a bare label (design.md §2.5).

Usage:
  python3 pipeline/scripts/query.py --msu7 LOC_Os01g01010
  python3 pipeline/scripts/query.py --zh11 ZH01G00010
  python3 pipeline/scripts/query.py --9311 Os9311G0100000100.01
  python3 pipeline/scripts/query.py --t2t AGIS_Os01g061220
  python3 pipeline/scripts/query.py --name OsSPL14
  python3 pipeline/scripts/query.py --msu7 LOC_Os01g01010 --json
  python3 pipeline/scripts/query.py --zh11 ZH01G00010 --isoforms

⭐ `--t2t` accepts a Nip T2T (AGIS_Os…) gene ID and queries the T2T gene
   ITSELF, so the returned evidence and protein sequence are the T2T gene's
   own — never the MSU7 counterpart's. The authoritative crosswalk declared in
   config.yaml (`authoritative_id_map.nipT2T_to_nipMSU`, ground truth, 57,359
   rows) is used only to record the MSU7 (LOC_Os…) cross-reference in the
   `query` block. T2T-only genes (Locus ID = "None", 1,571 of them) simply
   carry no MSU7 cross-reference.
"""
from __future__ import annotations

import argparse
import csv
import json
import sqlite3
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import load_config, namespace_of, resolve  # noqa: E402


def resolve_gene(cur, namespace: str, alias: str):
    """Resolve an input ID -> canonical gene row via gene_alias."""
    cur.execute(
        "SELECT g.gene_id, g.gene_key, g.genome_id, g.original_gene_id, "
        "g.chr, g.start, g.end, g.strand "
        "FROM gene_alias a JOIN gene g ON g.gene_id=a.gene_id "
        "WHERE a.namespace=? AND a.alias=?", (namespace, alias))
    row = cur.fetchone()
    if row:
        return row
    # fallback: try any namespace
    cur.execute(
        "SELECT g.gene_id, g.gene_key, g.genome_id, g.original_gene_id, "
        "g.chr, g.start, g.end, g.strand "
        "FROM gene_alias a JOIN gene g ON g.gene_id=a.gene_id "
        "WHERE a.alias=?", (alias,))
    return cur.fetchone()


def load_t2t_crosswalk(cfg: dict) -> dict[str, str]:
    """Load the authoritative AGIS(T2T) -> LOC_Os(MSU7) crosswalk.

    The crosswalk is declared in config.yaml under
    `authoritative_id_map.nipT2T_to_nipMSU` (ground truth, 57,359 rows).
    Rows whose Locus ID equals the `none_token` ("None") are T2T-only genes
    with no MSU7 counterpart; they are omitted here so the caller can fall
    back to the AGIS alias namespace instead.

    Returns an empty dict when the crosswalk is not configured or missing.
    """
    spec = (cfg.get("authoritative_id_map") or {}).get("nipT2T_to_nipMSU") or {}
    rel = spec.get("file")
    if not rel:
        return {}
    cols = spec.get("columns") or {}
    src_col = cols.get("source", "AGIS ID")
    tgt_col = cols.get("target", "Locus ID")
    none_token = spec.get("none_token", "None")
    path = resolve(cfg, rel)
    if not path.exists():
        return {}
    mapping: dict[str, str] = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            src = (row.get(src_col) or "").strip()
            tgt = (row.get(tgt_col) or "").strip()
            if not src or not tgt or tgt == none_token:
                continue
            mapping[src] = tgt
    return mapping


def fetch_sequence(fasta_path: str, seq_id: str) -> str | None:
    """Extract a sequence by ID from a FASTA file (first whitespace token).

    The DB stores only `sequence_path` (design §2.5: never store FASTA bodies),
    so sequence retrieval is a path lookup + on-demand read.
    """
    p = Path(fasta_path)
    if not p.exists():
        return None
    want = seq_id.split()[0]
    keep = False
    chunks = []
    with open(p) as fh:
        for line in fh:
            if line.startswith(">"):
                if keep:
                    break
                keep = line[1:].split()[0] == want
            elif keep:
                chunks.append(line.strip())
    return "".join(chunks) if chunks else None


def collect(cur, gene_id: int, chr_: str, start: int, end: int) -> dict:
    """Collect Layer 1 raw evidence for a gene in BOTH roles.

    Liftoff/miniprot are directional (source = nipT2T gene, target = a founder
    locus), so a target-founder gene (e.g. zh11, 9311) is the *target* of those
    runs. We therefore also pull evidence whose target span overlaps the gene's
    locus, keeping the drill-down consistent with the Layer 2 roll-up
    (design §2.4).
    """
    out = {}
    cur.execute("SELECT * FROM liftoff_evidence WHERE source_gene_id=?", (gene_id,))
    liftoff = cur.fetchall()
    if not liftoff:
        cur.execute(
            "SELECT * FROM liftoff_evidence WHERE target_chr=? "
            "AND target_start<=? AND target_end>=?", (chr_, end, start))
        liftoff = cur.fetchall()
    # dicts (not sqlite3.Row) so every row survives JSON serialization
    out["liftoff_evidence"] = [dict(r) for r in liftoff]

    cur.execute("SELECT * FROM miniprot_evidence WHERE source_gene_id=?", (gene_id,))
    miniprot = cur.fetchall()
    if not miniprot:
        cur.execute(
            "SELECT * FROM miniprot_evidence WHERE target_chr=? "
            "AND target_start<=? AND target_end>=?", (chr_, end, start))
        miniprot = cur.fetchall()
    out["miniprot_evidence"] = [dict(r) for r in miniprot]

    # ⭐ AC8: synteny evidence must show the ANCHOR PARTNER, not just block_id.
    #    Resolve the partner gene (the OTHER end of the pair) and LEFT JOIN its
    #    symbol as optional enrichment — evidence-first, annotation-optional.
    cur.execute(
        "SELECT se.*, "
        "pg.gene_key AS partner_gene_key, "
        "pg.original_gene_id AS partner_original_id, "
        "pg.chr AS partner_chr, pg.start AS partner_start, "
        "pg.end AS partner_end, pg.strand AS partner_strand, "
        "ps.symbol AS partner_symbol "
        "FROM synteny_evidence se "
        "JOIN gene pg ON pg.gene_id = CASE WHEN se.source_gene_id=? "
        "                                  THEN se.target_gene_id "
        "                                  ELSE se.source_gene_id END "
        "LEFT JOIN gene_symbol ps ON ps.gene_id = pg.gene_id "
        "WHERE se.source_gene_id=? OR se.target_gene_id=?",
        (gene_id, gene_id, gene_id))
    # dicts (not sqlite3.Row) so the AC8 partner fields survive JSON output
    out["synteny_evidence"] = [dict(r) for r in cur.fetchall()]
    cur.execute("SELECT * FROM orthology_evidence WHERE gene1_id=? OR gene2_id=?",
                (gene_id, gene_id))
    out["orthology_evidence"] = [dict(r) for r in cur.fetchall()]
    cur.execute("SELECT * FROM protein_evidence WHERE source_gene_id=? "
                "OR target_gene_id=?", (gene_id, gene_id))
    out["protein_evidence"] = [dict(r) for r in cur.fetchall()]
    return out


# ── R10: evidence provenance & locus transparency ───────────────────────────
# The user could not judge "which locus corresponds to which" from the old
# output: `r9311_vs_nipMSU:347` is an MCScanX BLOCK NUMBER (not a distance or
# overlap %), and `collinear=1` carries NO positional-overlap information.
# `synteny_evidence.block_size/score/orientation/source_chr/target_chr` are
# NULL for ALL 180,767 rows, so the only populated block-level metric is
# `anchor_count`. These helpers surface the interpretable context instead:
# partner identity, an explicit protein-comparison transcript pair, and a
# gene-order neighbourhood derived from `gene.chr/start/end`.

def _gene_by_key(cur, gene_key: str):
    """Fetch a gene row (as a dict) by its canonical gene_key."""
    cur.execute("SELECT gene_id, gene_key, original_gene_id, chr, start, end, "
                "strand FROM gene WHERE gene_key=?", (gene_key,))
    r = cur.fetchone()
    return dict(r) if r else None


def _protein_length(cur, protein_key: str | None):
    """Look up a protein's length by its canonical protein_key."""
    if not protein_key:
        return None
    cur.execute("SELECT length FROM protein WHERE protein_key=?", (protein_key,))
    r = cur.fetchone()
    return r[0] if r else None


def neighbourhood(cur, gene_key: str, n: int = 3) -> dict | None:
    """Return a gene and its N flanking genes by genomic distance (R10c).

    Derived from ``gene.chr/start/end`` — **not** from MCScanX ``block_id`` —
    so it is honest positional context the block number cannot provide. The
    flanking genes are the nearest by ``|start - center.start|`` on the same
    chromosome, then re-sorted into genomic order. This is the user's preferred
    answer form ("Nip: geneA - geneB - OsSPL14 - geneC") because it lets one
    judge locus correspondence without absolute coordinates.
    """
    g = _gene_by_key(cur, gene_key)
    if not g:
        return None
    cur.execute(
        "SELECT gene_key, original_gene_id, start, end, strand FROM gene "
        "WHERE chr=? ORDER BY ABS(start-?) LIMIT ?",
        (g["chr"], g["start"], 2 * n + 1))
    genes = [dict(r) for r in cur.fetchall()]
    genes.sort(key=lambda r: r["start"])
    for r in genes:
        r["is_center"] = (r["gene_key"] == gene_key)
    return {"chr": g["chr"], "center": gene_key, "genes": genes}


def synteny_partners(cur, gene_id: int) -> list[dict]:
    """Return the anchor partners of a gene's collinear blocks (R10a).

    ``block_id`` is retained for JSON traceability but is **not** the primary
    text field; ``anchor_count`` is the only populated block-level metric (a
    block-size proxy). ``block_size``/``score``/``orientation`` are NULL for
    every row in the DB, so they are never surfaced.
    """
    cur.execute(
        "SELECT se.block_id, se.collinear, se.anchor_count, "
        "pg.gene_key AS partner_gene_key, "
        "pg.original_gene_id AS partner_original_id, "
        "pg.chr AS partner_chr, pg.start AS partner_start, "
        "pg.end AS partner_end, pg.strand AS partner_strand, "
        "ps.symbol AS partner_symbol "
        "FROM synteny_evidence se "
        "JOIN gene pg ON pg.gene_id = CASE WHEN se.source_gene_id=? "
        "                                  THEN se.target_gene_id "
        "                                  ELSE se.source_gene_id END "
        "LEFT JOIN gene_symbol ps ON ps.gene_id = pg.gene_id "
        "WHERE se.source_gene_id=? OR se.target_gene_id=? "
        "ORDER BY se.anchor_count DESC, pg.gene_key",
        (gene_id, gene_id, gene_id))
    return [dict(r) for r in cur.fetchall()]


def protein_comparison(cur, gene_id: int) -> list[dict]:
    """Return explicit transcript-pair protein comparisons (R10b).

    Each row states WHICH two transcripts were compared (``target`` = this
    gene's representative, ``partner`` = the other gene's representative) and
    their lengths, so ``protein sequence identity`` has no ambiguous
    subject/object. ``domain_status`` is downgraded to ``NOT_ASSESSED`` because
    the DB carries no Pfam/InterPro evidence (R10d) — the stored
    ``conserved``/``changed`` string must never be presented as domain evidence.
    """
    cur.execute(
        "SELECT pe.protein_identity, pe.rep_tx, pe.subj_rep_tx, pe.rep_length, "
        "pe.source_gene_id, pe.target_gene_id, "
        "tg.gene_key AS partner_gene_key, "
        "tg.original_gene_id AS partner_original_id, "
        "ps.symbol AS partner_symbol "
        "FROM protein_evidence pe "
        "JOIN gene tg ON tg.gene_id = CASE WHEN pe.source_gene_id=? "
        "                                  THEN pe.target_gene_id "
        "                                  ELSE pe.source_gene_id END "
        "LEFT JOIN gene_symbol ps ON ps.gene_id = tg.gene_id "
        "WHERE pe.source_gene_id=? OR pe.target_gene_id=? "
        "ORDER BY pe.protein_identity DESC, tg.gene_key",
        (gene_id, gene_id, gene_id))
    out = []
    for r in cur.fetchall():
        d = dict(r)
        # normalise: target_* always refers to THIS gene's representative
        if d["source_gene_id"] == gene_id:
            target_rep, partner_rep = d["rep_tx"], d["subj_rep_tx"]
        else:
            target_rep, partner_rep = d["subj_rep_tx"], d["rep_tx"]
        out.append({
            "target_representative": target_rep,
            "target_length": _protein_length(cur, target_rep),
            "partner_gene_key": d["partner_gene_key"],
            "partner_original_id": d["partner_original_id"],
            "partner_symbol": d["partner_symbol"],
            "partner_representative": partner_rep,
            "partner_length": _protein_length(cur, partner_rep),
            "protein_sequence_identity": d["protein_identity"],
            "domain_status": "NOT_ASSESSED",
        })
    return out


def candidate_evidence(cur, gene_id: int, gene_key: str,
                       query_symbol: str) -> dict:
    """Attach the R10 evidence blocks to one associated candidate.

    Returns ``synteny_partners`` (R10a), ``protein_comparison`` (R10b) and a
    ``neighbourhood`` block (R10c) covering the query locus and its best
    syntenic partner (the one carrying the query symbol, else the largest
    block). All three are derived from real evidence — never from ``block_id``.
    """
    partners = synteny_partners(cur, gene_id)
    best = next((p for p in partners
                 if p.get("partner_symbol") == query_symbol), None)
    if best is None and partners:
        best = partners[0]
    nb: dict = {"query": neighbourhood(cur, gene_key)}
    if best:
        nb["partner_gene_key"] = best["partner_gene_key"]
        nb["partner"] = neighbourhood(cur, best["partner_gene_key"])
    return {
        "synteny_partners": partners,
        "protein_comparison": protein_comparison(cur, gene_id),
        "neighbourhood": nb,
    }


# ── R11: isoform-level divergence sidecar ───────────────────────────────────
# `13_isoform_divergence.py` writes a JSON sidecar keyed by gene_key. It is
# OPTIONAL: when absent, the block is omitted and a warning is recorded (never
# a hard failure) so a deployment without the sidecar still works.
ISO_DIV_REL = "work/13_isoform_divergence/isoform_divergence.json"


def load_isoform_divergence(cfg: dict) -> dict:
    """Load the R11 isoform-divergence sidecar (empty dict when absent)."""
    path = resolve(cfg, ISO_DIV_REL)
    if not path.exists():
        return {}
    try:
        with open(path) as fh:
            data = json.load(fh)
    except (OSError, ValueError):
        return {}
    return data.get("genes", data) if isinstance(data, dict) else {}


def search_symbol(cur, name: str) -> dict:
    """Resolve a gene symbol -> two groups of candidates (task 11-20).

    Relaxed recall, strict interpretation (spec `gene-symbols.md` Rule 8):

      - ``primary_matches``       — genes carrying a formal ``gene_symbol``.
      - ``associated_candidates`` — genes with NO formal symbol for the query,
        but >=1 isoform linked via ``gene_annotation_association`` (weaker,
        secondary-isoform-OG evidence).

    ⭐ Both queries run UNCONDITIONALLY. The old ``if not hits:`` short-circuit
    hid the associated candidates whenever a formal symbol matched — which is
    exactly the OsSPL14 case (2 primary hits ⇒ 9311/ZH11 candidates invisible).

    Exact match wins; only when there is no exact hit do we fall back to a
    substring search. This matters because 1,946 symbols are substrings of
    another symbol (e.g. ``OsSPL1`` ⊂ ``OsSPL10``), so a naive LIKE would
    return the wrong gene for a perfectly valid exact symbol.

    Genes already present as primary are removed from the associated group.

    ⭐ Semantic guard: ``representative_orthogroup`` is the OG the gene's
    computational representative isoform falls into — it is NOT a formal symbol
    and does NOT imply one exists. A candidate may legitimately carry
    ``representative_orthogroup`` with ``primary_symbol = None``; that is honest
    output, never a failure, and the query symbol is NEVER back-filled.

    Returns ``{"primary_matches": [...], "associated_candidates": [...],
    "warnings": [...]}``.
    """
    def _rows(sql, param):
        cur.execute(sql, (param,))
        return [dict(r) for r in cur.fetchall()]

    # ── primary: formal gene_symbol ─────────────────────────────────────
    base = ("SELECT g.gene_key, g.original_gene_id, g.chr, g.start, g.end, "
            "g.strand, s.symbol, s.source, "
            "r.transcript_key AS representative_transcript, "
            "ro.orthofinder_id AS representative_orthogroup "
            "FROM gene_symbol s "
            "JOIN gene g ON g.gene_id=s.gene_id "
            "LEFT JOIN representative r ON r.gene_id = g.gene_id "
            "LEFT JOIN orthogroup_member rom "
            "       ON rom.gene_id = g.gene_id "
            "      AND rom.source_isoform = r.transcript_key "
            "LEFT JOIN orthogroup ro ON ro.orthogroup_id = rom.orthogroup_id ")
    exact = _rows(base + "WHERE s.symbol=? ORDER BY g.gene_key", name)
    if exact:
        prows = exact
    else:
        prows = _rows(base + "WHERE s.symbol LIKE ? ORDER BY s.symbol, g.gene_key",
                      f"%{name}%")
    # de-duplicate by gene_key (the representative-OG join can fan out)
    primary: list[dict] = []
    seen_pk: set[str] = set()
    for h in prows:
        if h["gene_key"] in seen_pk:
            continue
        seen_pk.add(h["gene_key"])
        h["match_class"] = "primary"
        primary.append(h)
    primary_keys = set(seen_pk)

    # ── associated: gene_annotation_association (ALWAYS queried) ────────
    abase = (
        "SELECT g.gene_id, g.gene_key, g.original_gene_id, g.chr, g.start, "
        "g.end, g.strand, "
        "a.annotation AS query_symbol, a.association_type, a.source_isoform, "
        "ao.orthofinder_id AS associated_orthogroup, "
        "r.transcript_key AS representative_transcript, "
        "ro.orthofinder_id AS representative_orthogroup, "
        "sg.gene_key AS source_gene_key, "
        "ps.symbol AS primary_symbol, ps.source AS primary_symbol_evidence "
        "FROM gene_annotation_association a "
        "JOIN gene g ON g.gene_id = a.gene_id "
        "LEFT JOIN orthogroup ao ON ao.orthogroup_id = a.orthogroup_id "
        "LEFT JOIN representative r ON r.gene_id = g.gene_id "
        "LEFT JOIN orthogroup_member rom "
        "       ON rom.gene_id = g.gene_id "
        "      AND rom.source_isoform = r.transcript_key "
        "LEFT JOIN orthogroup ro ON ro.orthogroup_id = rom.orthogroup_id "
        "LEFT JOIN gene sg ON sg.gene_id = a.source_gene_id "
        "LEFT JOIN gene_symbol ps ON ps.gene_id = g.gene_id ")
    aexact = _rows(abase + "WHERE a.annotation=? ORDER BY g.gene_key", name)
    if aexact:
        arows = aexact
    else:
        arows = _rows(abase + "WHERE a.annotation LIKE ? "
                      "ORDER BY a.annotation, g.gene_key", f"%{name}%")

    # aggregate by (gene_key, association_type) — one row per candidate,
    # collecting the distinct provenance sources (design D2).
    agg: dict[tuple, dict] = {}
    for r in arows:
        key = (r["gene_key"], r["association_type"])
        c = agg.get(key)
        if c is None:
            c = {
                "gene_key": r["gene_key"],
                "genome": r["gene_key"].split("_", 1)[0],
                "original_gene_id": r["original_gene_id"],
                "chr": r["chr"], "start": r["start"], "end": r["end"],
                "strand": r["strand"],
                "query_symbol": r["query_symbol"],
                "match_class": "associated_candidate",
                "association_type": r["association_type"],
                "associated_isoform": r["source_isoform"],
                "associated_orthogroup": r["associated_orthogroup"],
                "representative_transcript": r["representative_transcript"],
                "representative_orthogroup": r["representative_orthogroup"],
                "primary_symbol": r["primary_symbol"],
                "primary_symbol_evidence": r["primary_symbol_evidence"],
                "association_sources": [],
                "_gene_id": r["gene_id"],
            }
            agg[key] = c
        src = r["source_gene_key"]
        if src and src not in c["association_sources"]:
            c["association_sources"].append(src)
        # the representative-OG join may be null on some rows; keep first non-null
        if not c["representative_orthogroup"] and r["representative_orthogroup"]:
            c["representative_orthogroup"] = r["representative_orthogroup"]
        if not c["representative_transcript"] and r["representative_transcript"]:
            c["representative_transcript"] = r["representative_transcript"]

    associated = [c for k, c in agg.items() if k[0] not in primary_keys]
    for c in associated:
        c["association_sources"].sort()

    # ordering (design D5): evidence strength, provenance count, genome, key.
    # ⭐ No invented confidence/probability score.
    _rank = {"secondary_isoform_og": 0}
    associated.sort(key=lambda c: (
        _rank.get(c["association_type"], 1),
        -len(c["association_sources"]),
        c["genome"],
        c["gene_key"],
    ))

    # ⭐ R10: attach interpretable evidence blocks (synteny partners, explicit
    #    protein-comparison transcript pair, gene-order neighbourhood) so the
    #    user can judge locus correspondence without opaque MCScanX block ids.
    for c in associated:
        gid = c.pop("_gene_id", None)
        if gid is not None:
            c.update(candidate_evidence(cur, gid, c["gene_key"],
                                        c["query_symbol"]))

    return {"primary_matches": primary,
            "associated_candidates": associated,
            "warnings": []}


def build_result(cur, namespace: str, alias: str, with_seq: bool = False,
                 query_meta: dict | None = None,
                 ns_by_prefix: dict[str, str] | None = None) -> dict | None:
    """Assemble the full 3-layer result dict for one gene.

    Returns None when the alias cannot be resolved. This is the single
    assembly path shared by the CLI and the local HTTP server (serve.py),
    so both surfaces stay byte-for-byte consistent.

    `query_meta` carries optional provenance about how the input ID was
    resolved (e.g. the original `--t2t` AGIS ID and the crosswalk used); it is
    merged into the `query` block so the conversion stays auditable.

    `ns_by_prefix` maps a founder prefix (e.g. ``r9311``) to its query-facing
    namespace (e.g. ``9311``). The `orthologs` block is keyed by NAMESPACE so
    callers can address founders by the same identifier they query with
    (``orthologs["9311"]``, ``orthologs["ZH11"]``, …). When omitted, the
    prefix is used as-is (backward-compatible fallback).
    """
    ns_by_prefix = ns_by_prefix or {}
    row = resolve_gene(cur, namespace, alias)
    if not row:
        return None

    gene_id, gene_key = row[0], row[1]
    query_block = {"namespace": namespace, "alias": alias}
    if query_meta:
        query_block.update(query_meta)
    result = {
        "query": query_block,
        "gene": {"gene_key": gene_key, "original_gene_id": row[3],
                 "chr": row[4], "start": row[5], "end": row[6], "strand": row[7]},
    }

    # aliases (all namespaces)
    cur.execute("SELECT namespace, alias, source FROM gene_alias WHERE gene_id=?",
                (gene_id,))
    result["aliases"] = [dict(r) for r in cur.fetchall()]

    # gene symbol(s) — curated (MSU7) or propagated (non-MSU). A gene carries
    # at most one symbol, but we keep the list shape for forward-compat.
    cur.execute("SELECT symbol, source FROM gene_symbol WHERE gene_id=? "
                "ORDER BY source", (gene_id,))
    result["symbols"] = [dict(r) for r in cur.fetchall()]

    # representative transcript (task 11-16): which isoform is the gene's
    # representative, and whether it was CURATED (MSU is_representative=Y) or
    # COMPUTATIONAL (longest complete CDS).
    cur.execute("SELECT transcript_key, representative_type, selection_rule "
                "FROM representative WHERE gene_id=?", (gene_id,))
    r = cur.fetchone()
    result["representative"] = dict(r) if r else {}

    # secondary-isoform OG evidence (task 11-16, AC7): OGs reached ONLY via a
    # non-representative isoform. ⭐ Evidence-first: read the EVIDENCE table
    # (`orthogroup_member WHERE role='secondary'`), grouped by OG, listing the
    # source isoform + the other gene members. `gene_symbol` is an OPTIONAL
    # LEFT JOIN enrichment — a symbol is never required for the evidence to be
    # query-visible (12,512 of 13,151 secondary-OG genes carry no symbol).
    cur.execute(
        "SELECT om.orthogroup_id, o.orthofinder_id, om.source_isoform, "
        "g.gene_key, g.original_gene_id, g.chr, g.start, g.end, g.strand, "
        "s.symbol "
        "FROM orthogroup_member om "
        "JOIN orthogroup o ON o.orthogroup_id = om.orthogroup_id "
        "JOIN gene g ON g.gene_id = om.gene_id "
        "LEFT JOIN gene_symbol s ON s.gene_id = om.gene_id "
        "WHERE om.role='secondary' AND om.orthogroup_id IN ("
        "  SELECT orthogroup_id FROM orthogroup_member "
        "  WHERE gene_id=? AND role='secondary') "
        "ORDER BY om.orthogroup_id, g.gene_key", (gene_id,))
    sec_ogs: dict[int, dict] = {}
    for r in cur.fetchall():
        d = dict(r)
        og = sec_ogs.setdefault(d["orthogroup_id"], {
            "orthogroup_id": d["orthogroup_id"],
            "orthofinder_id": d["orthofinder_id"],
            "source_isoform": d["source_isoform"],
            "members": [],
        })
        # the query gene's own row carries the source isoform for this OG
        if d["gene_key"] == gene_key and d["source_isoform"]:
            og["source_isoform"] = d["source_isoform"]
        og["members"].append({
            "gene_key": d["gene_key"], "original_gene_id": d["original_gene_id"],
            "chr": d["chr"], "start": d["start"], "end": d["end"],
            "strand": d["strand"], "symbol": d["symbol"],
        })
    result["secondary_isoform_evidence"] = list(sec_ogs.values())

    # symbol-gated associations (task 11-16): a WEAKER, provenance-tracked link
    # recorded when a secondary OG happened to carry a symbol-bearing member.
    # Kept as a separate, clearly-labelled enrichment list (never the sole
    # source of secondary evidence — see AC7).
    cur.execute(
        "SELECT a.annotation, a.association_type, a.source_isoform, "
        "a.orthogroup_id, a.evidence_role, a.confidence, "
        "g.gene_key AS source_gene_key, g.original_gene_id AS source_original_id "
        "FROM gene_annotation_association a "
        "LEFT JOIN gene g ON g.gene_id = a.source_gene_id "
        "WHERE a.gene_id=? ORDER BY a.annotation", (gene_id,))
    result["secondary_annotations"] = [dict(r) for r in cur.fetchall()]

    # public links (MSU7)
    cur.execute("SELECT * FROM msu7_link WHERE msu7_id=?", (row[3],))
    link = cur.fetchone()
    result["public_links"] = dict(link) if link else {}

    # Layer 3 conclusion
    cur.execute("SELECT * FROM gene_conclusion WHERE gene_key=?", (gene_key,))
    c = cur.fetchone()
    result["conclusion"] = dict(c) if c else {}

    # Layer 2 summary
    cur.execute("SELECT * FROM evidence_summary WHERE gene_key=?", (gene_key,))
    s = cur.fetchone()
    result["summary"] = dict(s) if s else {}

    # Layer 1 raw evidence
    result["raw_evidence"] = collect(cur, gene_id, row[4], row[5], row[6])

    # correspondence (orthologues across founders) — bidirectional: the
    # crosswalk is directional (source=nipT2T, target=nipMSU), so an MSU7 gene
    # is the *target* of its row. Return the OTHER gene in each row.
    cur.execute(
        "SELECT g.gene_key, g.original_gene_id, c.relationship, c.confidence, "
        "c.status, s.symbol FROM gene_correspondence c "
        "JOIN gene g ON g.gene_id = CASE WHEN c.source_gene_id=? "
        "                                THEN c.target_gene_id "
        "                                ELSE c.source_gene_id END "
        "LEFT JOIN gene_symbol s ON s.gene_id = g.gene_id "
        "WHERE c.source_gene_id=? OR c.target_gene_id=?", (gene_id, gene_id, gene_id))
    result["correspondence"] = [dict(r) for r in cur.fetchall()]

    # cross-founder orthologs (from orthology_evidence) — the crosswalk only
    # covers nipT2T<->nipMSU, so ZH11/9311 links live here. Group by founder
    # NAMESPACE (9311/MSU/AGIS/ZH11) so callers address founders with the same
    # identifier they query with (AC3/AC4: orthologs["9311"]).
    cur.execute(
        "SELECT g.gene_key, g.original_gene_id, g.chr, g.start, g.end, g.strand, "
        "o.orthogroup_id, s.symbol FROM orthology_evidence o "
        "JOIN gene g ON g.gene_id = CASE WHEN o.gene1_id=? THEN o.gene2_id "
        "                                ELSE o.gene1_id END "
        "LEFT JOIN gene_symbol s ON s.gene_id = g.gene_id "
        "WHERE (o.gene1_id=? OR o.gene2_id=?) AND g.gene_id!=?",
        (gene_id, gene_id, gene_id, gene_id))
    orthologs = {}
    for r in cur.fetchall():
        d = dict(r)
        pfx = d["gene_key"].split("_", 1)[0]
        ns_key = ns_by_prefix.get(pfx, pfx)
        # de-duplicate by gene_key (orthology_evidence has one row per pair)
        orthologs.setdefault(ns_key, {})[d["gene_key"]] = d
    result["orthologs"] = {k: list(v.values()) for k, v in orthologs.items()}

    # AC2: sequence retrieval (protein) — path lookup + on-demand read.
    if with_seq:
        cur.execute(
            "SELECT protein_key, original_protein_id, length, sequence_path "
            "FROM protein WHERE gene_id=? ORDER BY protein_key", (gene_id,))
        seqs = []
        for r in cur.fetchall():
            d = dict(r)
            # normalized FASTA headers use the canonical protein_key
            d["sequence"] = fetch_sequence(d["sequence_path"], d["protein_key"])
            seqs.append(d)
        result["sequences"] = seqs

    return result


def _split_isoform_rows(rows) -> tuple[list, int]:
    """Split miniprot rows into (representative rows, n_nonrep).

    The representative isoform is the one the Layer 2 roll-up uses; showing
    every isoform hit by default buries the signal (design §2.5). Non-rep
    rows are summarised as a count and expanded with --isoforms.
    """
    rep, nonrep = [], 0
    for r in rows:
        d = dict(r)
        if d.get("is_rep_hit"):
            rep.append(r)
        else:
            nonrep += 1
    return rep, nonrep


def _render_candidate_evidence(c: dict) -> None:
    """Render the R10/R11 evidence blocks for one associated candidate.

    Design intent (R10): make locus correspondence judgeable WITHOUT opaque
    MCScanX block ids. `collinear=1` / `block anchors` describe synteny
    support only — they carry NO physical-overlap or distance information.
    Protein identity is labelled `protein sequence identity` (sequence-level
    only). `domain_status` is shown as NOT_ASSESSED (no Pfam/InterPro exists).
    """
    partners = c.get("synteny_partners") or []
    if partners:
        print("      synteny partners (collinear=1 = synteny-supported pair; "
              "block anchors = shared anchor genes; NOT a distance/overlap):")
        for p in partners:
            sym = p.get("partner_symbol") or "—"
            print(f"        - {p.get('partner_gene_key')} "
                  f"({p.get('partner_original_id') or '—'}; {sym}) "
                  f"locus={p.get('partner_chr')}:{p.get('partner_start')}-"
                  f"{p.get('partner_end')} "
                  f"collinear={p.get('collinear')} "
                  f"block anchors={p.get('anchor_count')} "
                  f"[block_id={p.get('block_id')}]")
    pc = c.get("protein_comparison") or []
    if pc:
        print("      protein sequence identity (sequence-level only; "
              "NOT functional divergence):")
        for p in pc:
            print(f"        - target representative "
                  f"{p.get('target_representative') or '—'} "
                  f"(len {p.get('target_length') or '—'}) vs partner "
                  f"representative {p.get('partner_representative') or '—'} "
                  f"(len {p.get('partner_length') or '—'}) "
                  f"[{p.get('partner_gene_key')} "
                  f"{p.get('partner_symbol') or '—'}] "
                  f"protein sequence identity="
                  f"{p.get('protein_sequence_identity')} "
                  f"domain_status={p.get('domain_status')}")
    nb = c.get("neighbourhood") or {}
    q = nb.get("query")
    if q:
        print("      neighbourhood (gene order by genomic distance; "
              "NOT from block_id):")
        print(f"        query   {q.get('chr')}: "
              + " - ".join(_nb_label(g) for g in q.get("genes", [])))
        p = nb.get("partner")
        if p:
            print(f"        partner {p.get('chr')}: "
                  + " - ".join(_nb_label(g) for g in p.get("genes", [])))
    idv = c.get("isoform_divergence")
    if idv:
        print("      isoform divergence (R11):")
        for iso in idv.get("isoforms", []):
            print(f"        - {iso.get('transcript')} "
                  f"protein_length={iso.get('protein_length')} "
                  f"role={iso.get('role')}")
        for pair in idv.get("pairwise_identity", []):
            print(f"        - {pair.get('a')} vs {pair.get('b')}: "
                  f"protein sequence identity="
                  f"{pair.get('protein_sequence_identity')}")
        na = idv.get("not_assessed") or []
        if na:
            print(f"        not assessed: {', '.join(na)}")


def _nb_label(g: dict) -> str:
    """Compact neighbourhood gene label: native ID (gene model)."""
    native = g.get("original_gene_id") or g.get("gene_key")
    if g.get("is_center"):
        return f"[{native}]"
    return native


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC query surface")
    ap.add_argument("--config", default=None)
    ap.add_argument("--db", default=None)
    ap.add_argument("--msu7", default=None, help="MSU7 / LOC_Os gene ID")
    ap.add_argument("--zh11", default=None, help="ZH11 gene ID")
    ap.add_argument("--9311", dest="n9311", default=None,
                    help="9311 gene ID (Os9311G…)")
    ap.add_argument("--t2t", default=None,
                    help="Nip T2T / AGIS_Os gene ID; converted to MSU7 via the "
                         "authoritative AGIS2LOC2RAP crosswalk")
    ap.add_argument("--name", default=None,
                    help="gene symbol (e.g. OsSPL14); exact match first, "
                         "substring fallback")
    ap.add_argument("--json", action="store_true", help="emit JSON")
    ap.add_argument("--seq", action="store_true",
                    help="also fetch the protein sequence (AC2)")
    ap.add_argument("--isoforms", action="store_true",
                    help="expand all isoform hits in Layer 1 (default: "
                         "representative isoform only)")
    args = ap.parse_args()

    if not (args.msu7 or args.zh11 or args.t2t or args.n9311 or args.name):
        ap.error("provide --msu7, --zh11, --t2t, --9311 or --name")

    cfg = load_config(args.config)
    db_path = Path(args.db) if args.db else resolve(cfg, cfg["steps"]["build_query"]["sqlite"])
    con = sqlite3.connect(db_path)
    con.row_factory = sqlite3.Row
    cur = con.cursor()

    # founder prefix -> query-facing namespace (r9311 -> 9311, nipT2T -> AGIS, …)
    ns_by_prefix = {f["prefix"]: namespace_of(cfg, key)
                    for key, f in cfg["founders"].items()}

    # ── symbol search mode ──────────────────────────────────────────────
    if args.name:
        res = search_symbol(cur, args.name)
        con.close()
        primary = res["primary_matches"]
        associated = res["associated_candidates"]
        warnings = res["warnings"]
        if not primary and not associated:
            print(f"NOT FOUND: symbol {args.name}", file=sys.stderr)
            return 1
        # ⭐ R11: attach the isoform-divergence sidecar when present. Absent ⇒
        #    omit the block + record a warning (never a hard failure).
        iso_div = load_isoform_divergence(cfg)
        if iso_div:
            for c in associated:
                block = iso_div.get(c["gene_key"])
                if block:
                    c["isoform_divergence"] = block
        elif associated:
            warnings.append(
                "isoform_divergence sidecar not found "
                f"({ISO_DIV_REL}); run pipeline/scripts/13_isoform_divergence.py "
                "to enable isoform-level comparison")
        if args.json:
            print(json.dumps({
                "schema_version": 2,
                "query": {"type": "name", "value": args.name},
                "primary_matches": primary,
                "associated_candidates": associated,
                "warnings": warnings,
            }, indent=2, default=str))
            return 0
        exact = [h for h in primary if h["symbol"] == args.name]
        print(f"QUERY SYMBOL: {args.name}  "
              f"({len(primary)} primary, {len(associated)} associated"
              + (", exact match" if exact else ", substring match") + ")")
        if primary:
            print("\nPRIMARY MATCHES")
            print(f"  {'native ID':22s} {'gene model':16s} {'genome':7s} "
                  f"{'primary symbol':14s} {'representative':20s} "
                  f"{'primary OG':11s} evidence")
            for h in primary:
                print(f"  {(h.get('original_gene_id') or '—'):22s} "
                      f"{h['gene_key']:16s} {h['gene_key'].split('_', 1)[0]:7s} "
                      f"{h['symbol']:14s} "
                      f"{(h.get('representative_transcript') or '—'):20s} "
                      f"{(h.get('representative_orthogroup') or '—'):11s} "
                      f"{h['source']}")
        if associated:
            print("\nASSOCIATED CANDIDATES")
            print("  (no formal symbol for this query; linked via "
                  "gene_annotation_association — weaker, secondary-isoform-OG "
                  "evidence)")
            print(f"  {'native ID':22s} {'gene model':16s} {'genome':7s} "
                  f"{'assoc isoform':18s} {'query OG':11s} "
                  f"{'association':20s} {'representative':20s} "
                  f"{'rep OG':11s} primary symbol")
            for c in associated:
                print(f"  {(c.get('original_gene_id') or '—'):22s} "
                      f"{c['gene_key']:16s} {c['genome']:7s} "
                      f"{(c['associated_isoform'] or '—'):18s} "
                      f"{(c['associated_orthogroup'] or '—'):11s} "
                      f"{c['association_type']:20s} "
                      f"{(c['representative_transcript'] or '—'):20s} "
                      f"{(c['representative_orthogroup'] or '—'):11s} "
                      f"{c['primary_symbol'] or '—'}")
                _render_candidate_evidence(c)
        if warnings:
            print("\nWARNINGS")
            for w in warnings:
                print(f"  - {w}")
        return 0

    query_meta = None
    if args.t2t:
        # ⭐ --t2t: query the Nip T2T (AGIS) gene ITSELF, so the returned
        #    evidence and protein sequence are the T2T gene's own — never the
        #    MSU7 counterpart's. The authoritative crosswalk is used only to
        #    record the MSU7 (LOC_Os) cross-reference in the `query` block.
        #
        #    Rationale: the T2T gene is the SOURCE of the liftoff/miniprot runs
        #    (so it carries strictly richer evidence than its MSU7 target), and
        #    its protein is a distinct sequence (e.g. OsSPL2: T2T 412 aa vs
        #    MSU7 413 aa). Querying as MSU7 would silently return the wrong
        #    sequence.
        crosswalk = load_t2t_crosswalk(cfg)
        loc = crosswalk.get(args.t2t)
        ns, alias = "AGIS", args.t2t
        query_meta = {"t2t_id": args.t2t, "converted_from": "t2t",
                      "crosswalk": "AGIS2LOC2RAP"}
        if loc:
            query_meta["msu7_id"] = loc
        else:
            query_meta["note"] = ("no MSU7 counterpart (T2T-only); "
                                  "resolved via AGIS namespace")
    elif args.msu7:
        ns, alias = "MSU", args.msu7
    elif args.n9311:
        ns, alias = "9311", args.n9311
    else:
        ns, alias = "ZH11", args.zh11

    result = build_result(cur, ns, alias, with_seq=args.seq,
                          query_meta=query_meta, ns_by_prefix=ns_by_prefix)
    if result is None:
        print(f"NOT FOUND: {alias} (namespace={ns})", file=sys.stderr)
        return 1

    con.close()

    if args.json:
        print(json.dumps(result, indent=2, default=str))
        return 0

    # human-readable 3-layer rendering
    g = result["gene"]
    sym = result["symbols"][0]["symbol"] if result["symbols"] else None
    print(f"Gene: {sym + '  ' if sym else ''}{g['gene_key']}  "
          f"({g['original_gene_id']})")
    if query_meta:
        # ⭐ --t2t provenance: the T2T gene is queried directly (its own
        #    evidence + sequence); the MSU7 cross-reference is shown for
        #    orientation so the ID translation stays auditable.
        if query_meta.get("msu7_id"):
            print(f"  t2t: {query_meta['t2t_id']}  "
                  f"(MSU7 cross-ref: {query_meta['msu7_id']} via "
                  f"{query_meta['crosswalk']})")
        else:
            print(f"  t2t: {query_meta['t2t_id']}  "
                  f"({query_meta.get('note', 'no MSU7 cross-reference')})")
    print(f"  locus: {g['chr']}:{g['start']}-{g['end']} ({g['strand']})")
    if result["symbols"]:
        print("  symbol: " + ", ".join(
            f"{s['symbol']} ({s['source']})" for s in result["symbols"]))
    rep = result.get("representative") or {}
    if rep:
        print(f"  representative: {rep['transcript_key']} "
              f"({rep['representative_type']}; {rep['selection_rule']})")
    if result["aliases"]:
        print("  aliases: " + ", ".join(
            f"{a['namespace']}:{a['alias']}" for a in result["aliases"]))
    if result["public_links"]:
        print("  links:")
        for k, v in result["public_links"].items():
            if k != "msu7_id" and v:
                print(f"    {k}: {v}")

    print("\n── RAW EVIDENCE (Layer 1) ──")
    for t, rows in result["raw_evidence"].items():
        if t == "miniprot_evidence" and not args.isoforms:
            rep_rows, n_nonrep = _split_isoform_rows(rows)
            print(f"  {t}: {len(rep_rows)} representative row(s)"
                  + (f"  (+ {n_nonrep} more isoform hits — --isoforms to expand)"
                     if n_nonrep else ""))
            rows = rep_rows
        else:
            print(f"  {t}: {len(rows)} row(s)")
        for r in rows[:3]:
            d = dict(r)
            # ⭐ AC8: synteny rows render the ANCHOR PARTNER explicitly.
            if t == "synteny_evidence" and d.get("partner_gene_key"):
                sym = f"; {d['partner_symbol']}" if d.get("partner_symbol") else ""
                print(f"    {d.get('block_id')}  <-> {d['partner_gene_key']} "
                      f"({d['partner_original_id']}{sym}) "
                      f"collinear={d.get('collinear')}")
                continue
            keys = [k for k in ("coverage", "identity", "frameshift_count",
                                "stop_count", "block_id", "relationship",
                                "protein_identity", "domain_status",
                                "source_protein_id", "is_rep_hit",
                                "isoform_rank") if k in d]
            print("    " + " ".join(f"{k}={d[k]}" for k in keys))

    print("\n── EVIDENCE SUMMARY (Layer 2) ──")
    s = result["summary"]
    for axis in ("existence_status", "coding_status", "orthology_status",
                 "structure_status", "protein_status", "regulation_status",
                 "function_status"):
        if axis in s:
            print(f"  {axis:20s} {s[axis]}")
    # basis lines (why each axis got its call) — surfaces the bidirectional
    # representativeness sentinel flags (design §3.4).
    for axis in ("existence", "coding", "orthology", "protein"):
        b = s.get(f"{axis}_basis")
        if b:
            print(f"  {axis + '_basis':20s} {b}")

    print("\n── BIOLOGICAL CONCLUSION (Layer 3) ──")
    c = result["conclusion"]
    print(f"  conclusion: {c.get('conclusion', 'UNKNOWN')}")
    print(f"  confidence: {c.get('confidence', '')}")
    print(f"  rationale : {c.get('rationale', '')}")

    if result["correspondence"]:
        print("\n── CORRESPONDENCE ──")
        for r in result["correspondence"]:
            print(f"  {r['symbol'] + '  ' if r['symbol'] else ''}"
                  f"{r['gene_key']} ({r['original_gene_id']}) "
                  f"{r['relationship']} {r['confidence']} [{r['status']}]")

    if result.get("orthologs"):
        print("\n── CROSS-FOUNDER ORTHOLOGS ──")
        for ns_key in sorted(result["orthologs"]):
            for r in sorted(result["orthologs"][ns_key],
                            key=lambda x: x["gene_key"]):
                print(f"  [{ns_key}] "
                      f"{r['symbol'] + '  ' if r['symbol'] else ''}"
                      f"{r['gene_key']} ({r['original_gene_id']}) "
                      f"{r['chr']}:{r['start']}-{r['end']} ({r['strand']}) "
                      f"OG={r['orthogroup_id']}")

    if result.get("secondary_isoform_evidence"):
        print("\n── SECONDARY ISOFORM EVIDENCE ──")
        print("  (evidence-first: OGs reached only via a non-representative "
              "isoform; symbols are optional enrichment)")
        for og in result["secondary_isoform_evidence"]:
            print(f"  OG={og['orthogroup_id']} ({og['orthofinder_id']}) "
                  f"via {og['source_isoform'] or '?'}")
            for m in og["members"]:
                sym = f"; {m['symbol']}" if m.get("symbol") else ""
                print(f"    {m['gene_key']} ({m['original_gene_id']}{sym}) "
                      f"{m['chr']}:{m['start']}-{m['end']} ({m['strand']})")

    if result.get("secondary_annotations"):
        print("\n── SECONDARY ANNOTATION ASSOCIATIONS ──")
        print("  (weaker, symbol-gated links: a secondary OG happened to carry "
              "a symbol-bearing member)")
        for a in result["secondary_annotations"]:
            src = (f"{a['source_gene_key']} ({a['source_original_id']})"
                   if a.get("source_gene_key") else "?")
            print(f"  {a['annotation']:14s} via {a['source_isoform'] or '?'} "
                  f"OG={a['orthogroup_id']} from {src} "
                  f"[{a['association_type']}]")

    if result.get("sequences"):
        print("\n── SEQUENCES (AC2) ──")
        for s in result["sequences"]:
            seq = s["sequence"]
            head = (seq[:60] + "…") if seq and len(seq) > 60 else seq
            print(f"  {s['protein_key']} ({s['original_protein_id']}) "
                  f"len={s['length']} {'OK' if seq else 'MISSING'}")
            if seq:
                print(f"    {head}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
