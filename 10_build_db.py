#!/usr/bin/env python3
"""
Step 10 — Build the query artifact (SQLite, PostgreSQL-ready normalized schema).

Carrier: SQLite `work/10_query/pangc.sqlite` (MVP). The DDL is written in the
normalized PostgreSQL-ready form (design.md §2.4-§2.5) so a later migration is a
pure driver + DDL swap:
    INTEGER PRIMARY KEY  ->  BIGINT GENERATED ... AS IDENTITY
    JSON                 ->  JSONB

⭐ Binding rules enforced here (spec/backend/pangenome-schema.md):
  1. raw evidence ≠ conclusion (3 layers, separate tables)
  2. one evidence table per tool; JSON only for tool-specific rare fields
  3. same orthogroup ≠ orthologue (orthogroup_member vs orthology_evidence)
  4. gene_correspondence is not a fixed 2-column map
  5. ID resolution via gene_alias(namespace, alias, source)
  6. every evidence row carries run_id
  7. DB stores only path + checksum + run_id (never GFF/FASTA/PAF bodies)
  8. SQLite -> PG is a DDL swap

Usage:
  python3 pipeline/scripts/10_build_db.py --config pipeline/config.yaml
"""
from __future__ import annotations

import argparse
import csv
import json
import sqlite3
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (  # noqa: E402
    ensure_dir, load_config, load_rep_tx, load_rep_tx_typed, mcscanx_pairs,
    namespace_of, outputs_for, parse_gff_attrs, parse_locus_brief,
    read_fasta_lengths, resolve, setup_logging, sha256, target_keys,
)

log = setup_logging()

PIPELINE_VERSION = "0.2.0"

# ---------------------------------------------------------------------------
# DDL — normalized, PostgreSQL-ready
# ---------------------------------------------------------------------------
DDL = """
PRAGMA foreign_keys = ON;

-- ===== Provenance =========================================================
CREATE TABLE analysis_run (
    run_id            INTEGER PRIMARY KEY,
    tool              TEXT NOT NULL,
    tool_version      TEXT,
    command           TEXT,
    parameters        JSON,
    reference_genome  TEXT,
    target_genome     TEXT,
    input_checksum    TEXT,
    output_checksum   TEXT,
    started_at        TEXT,
    finished_at       TEXT,
    git_commit        TEXT,
    pipeline_version  TEXT,
    status            TEXT
);

CREATE TABLE analysis_file (
    file_id    INTEGER PRIMARY KEY,
    run_id     INTEGER REFERENCES analysis_run(run_id),
    path       TEXT NOT NULL,
    checksum   TEXT,
    file_type  TEXT
);

-- ===== Core (entity) ======================================================
CREATE TABLE genome (
    genome_id         INTEGER PRIMARY KEY,
    genome_key        TEXT UNIQUE NOT NULL,
    assembly_name     TEXT,
    assembly_version  TEXT,
    species           TEXT,
    source_url        TEXT,
    fasta_path        TEXT,
    checksum          TEXT
);

CREATE TABLE gene (
    gene_id             INTEGER PRIMARY KEY,
    gene_key            TEXT UNIQUE NOT NULL,
    genome_id           INTEGER REFERENCES genome(genome_id),
    original_gene_id    TEXT,
    chr                 TEXT,
    start               INTEGER,
    end                 INTEGER,
    strand              TEXT,
    biotype             TEXT,
    protein_id          TEXT,
    original_protein_id TEXT
);

CREATE TABLE transcript (
    transcript_id           INTEGER PRIMARY KEY,
    gene_id                 INTEGER REFERENCES gene(gene_id),
    transcript_key          TEXT,
    original_transcript_id  TEXT,
    is_primary              INTEGER
);

CREATE TABLE protein (
    protein_id           INTEGER PRIMARY KEY,
    gene_id              INTEGER REFERENCES gene(gene_id),
    protein_key          TEXT,
    original_protein_id  TEXT,
    length               INTEGER,
    sequence_path        TEXT
);

-- Representative transcript per gene (task 11-16). One row per gene that has a
-- selectable isoform. `representative_type` distinguishes a CURATED model
-- (MSU `is_representative=Y`) from a COMPUTATIONAL pick (longest complete CDS).
-- `selection_rule` records the exact rule that fired; NULL type = no isoform.
CREATE TABLE representative (
    gene_id             INTEGER PRIMARY KEY REFERENCES gene(gene_id),
    transcript_key      TEXT NOT NULL,
    representative_type TEXT,          -- 'curated' | 'computational'
    selection_rule      TEXT,          -- 'is_representative=Y' | 'longest_complete_cds'
    run_id              INTEGER REFERENCES analysis_run(run_id)
);

CREATE TABLE gene_alias (
    alias_id   INTEGER PRIMARY KEY,
    gene_id    INTEGER REFERENCES gene(gene_id),
    namespace  TEXT NOT NULL,
    alias      TEXT NOT NULL,
    source     TEXT
);

-- Curated gene symbols (MSU7 `all.locus_brief_info.7.0` annotation prefix).
-- Separate from gene_alias: a symbol is a human-readable name, not an ID.
CREATE TABLE gene_symbol (
    symbol_id  INTEGER PRIMARY KEY,
    gene_id    INTEGER REFERENCES gene(gene_id),
    symbol     TEXT NOT NULL,
    source     TEXT
);

-- Provenance-tracked annotation ASSOCIATIONS (task 11-16). Unlike gene_symbol
-- (a formal, curated/propagated name), an association records a WEAKER link:
-- e.g. a symbol seen only on a SECONDARY isoform's orthogroup. Kept separate so
-- recall can widen without polluting the formal symbol namespace.
CREATE TABLE gene_annotation_association (
    association_id    INTEGER PRIMARY KEY,
    gene_id           INTEGER REFERENCES gene(gene_id),
    annotation        TEXT NOT NULL,
    association_type  TEXT,          -- e.g. 'secondary_isoform_og'
    source_isoform    TEXT,          -- transcript_key that carried the evidence
    orthogroup_id     INTEGER REFERENCES orthogroup(orthogroup_id),
    source_gene_id    INTEGER REFERENCES gene(gene_id),
    source_genome_id  INTEGER REFERENCES genome(genome_id),
    evidence_role     TEXT,          -- 'secondary'
    confidence        TEXT,
    run_id            INTEGER REFERENCES analysis_run(run_id)
);

-- ===== Correspondence =====================================================
CREATE TABLE gene_correspondence (
    correspondence_id  INTEGER PRIMARY KEY,
    source_gene_id     INTEGER REFERENCES gene(gene_id),
    target_gene_id     INTEGER REFERENCES gene(gene_id),
    relationship       TEXT,
    confidence         TEXT,
    status             TEXT
);

CREATE TABLE orthogroup (
    orthogroup_id  INTEGER PRIMARY KEY,
    orthofinder_id TEXT,
    run_id         INTEGER REFERENCES analysis_run(run_id)
);

CREATE TABLE orthogroup_member (
    orthogroup_id  INTEGER REFERENCES orthogroup(orthogroup_id),
    gene_id        INTEGER REFERENCES gene(gene_id),
    -- 'primary'   = the gene's REPRESENTATIVE isoform is in this orthogroup
    -- 'secondary' = only a non-representative isoform is in this orthogroup
    role           TEXT NOT NULL DEFAULT 'primary',
    -- ⭐ AC7: the specific isoform that placed this gene in this OG. For a
    --    primary member this is the representative isoform; for a secondary
    --    member it is the (first) non-representative isoform. Persisted here so
    --    the evidence record carries its OWN provenance and is query-visible
    --    WITHOUT depending on the annotation layer (gene_symbol).
    source_isoform TEXT
);

-- ===== Evidence Layer 1 (per-tool, append-only) ===========================
CREATE TABLE liftoff_evidence (
    evidence_id       INTEGER PRIMARY KEY,
    source_gene_id    INTEGER REFERENCES gene(gene_id),
    target_genome_id  INTEGER REFERENCES genome(genome_id),
    target_chr        TEXT,
    target_start      INTEGER,
    target_end        INTEGER,
    strand            TEXT,
    coverage          REAL,
    identity          REAL,
    mapped            INTEGER,
    partial           INTEGER,
    copy_number       INTEGER,
    run_id            INTEGER REFERENCES analysis_run(run_id)
);

CREATE TABLE miniprot_evidence (
    evidence_id        INTEGER PRIMARY KEY,
    source_protein_id  TEXT,
    source_gene_id     INTEGER REFERENCES gene(gene_id),
    target_genome_id   INTEGER REFERENCES genome(genome_id),
    target_chr         TEXT,
    target_start       INTEGER,
    target_end         INTEGER,
    target_length      INTEGER,
    strand             TEXT,
    query_length       INTEGER,
    aligned_length     INTEGER,
    coverage           REAL,
    alignment_score    REAL,
    identity           REAL,
    frameshift_count   INTEGER,
    stop_count         INTEGER,
    mapq               INTEGER,
    rank               INTEGER,
    is_primary         INTEGER,
    is_rep_hit         INTEGER,
    isoform_rank       INTEGER,
    raw_attributes     JSON,
    run_id             INTEGER REFERENCES analysis_run(run_id)
);

CREATE TABLE synteny_evidence (
    evidence_id     INTEGER PRIMARY KEY,
    source_gene_id  INTEGER REFERENCES gene(gene_id),
    target_gene_id  INTEGER REFERENCES gene(gene_id),
    block_id        TEXT,
    source_chr      TEXT,
    target_chr      TEXT,
    block_size      INTEGER,
    anchor_count    INTEGER,
    collinear       INTEGER,
    orientation     TEXT,
    score           REAL,
    run_id          INTEGER REFERENCES analysis_run(run_id)
);

CREATE TABLE orthology_evidence (
    evidence_id         INTEGER PRIMARY KEY,
    gene1_id            INTEGER REFERENCES gene(gene_id),
    gene2_id            INTEGER REFERENCES gene(gene_id),
    orthogroup_id       INTEGER REFERENCES orthogroup(orthogroup_id),
    relationship        TEXT,
    gene_tree_support   TEXT,
    duplication_context TEXT,
    run_id              INTEGER REFERENCES analysis_run(run_id)
);

CREATE TABLE sv_evidence (
    sv_id             INTEGER PRIMARY KEY,
    source_genome_id  INTEGER REFERENCES genome(genome_id),
    target_genome_id  INTEGER REFERENCES genome(genome_id),
    source_chr        TEXT,
    source_start      INTEGER,
    source_end        INTEGER,
    target_chr        TEXT,
    target_start      INTEGER,
    target_end        INTEGER,
    sv_type           TEXT,
    sv_length         INTEGER,
    support           TEXT,
    quality           TEXT,
    run_id            INTEGER REFERENCES analysis_run(run_id)
);

CREATE TABLE gene_sv_overlap (
    gene_id       INTEGER REFERENCES gene(gene_id),
    sv_id         INTEGER REFERENCES sv_evidence(sv_id),
    overlap_type  TEXT,
    distance      INTEGER,
    run_id        INTEGER REFERENCES analysis_run(run_id)
);

CREATE TABLE protein_evidence (
    evidence_id       INTEGER PRIMARY KEY,
    source_gene_id    INTEGER REFERENCES gene(gene_id),
    target_gene_id    INTEGER REFERENCES gene(gene_id),
    protein_identity  REAL,
    query_coverage    REAL,
    target_coverage   REAL,
    domain_status     TEXT,
    domain_gain       TEXT,
    domain_loss       TEXT,
    rep_tx            TEXT,
    subj_rep_tx       TEXT,
    rep_length        INTEGER,
    run_id            INTEGER REFERENCES analysis_run(run_id)
);

-- ===== Derived Layer 2 ====================================================
CREATE TABLE evidence_summary (
    gene_key              TEXT PRIMARY KEY,
    existence_status      TEXT,
    coding_status         TEXT,
    orthology_status      TEXT,
    structure_status      TEXT,
    protein_status        TEXT,
    regulation_status     TEXT,
    function_status       TEXT,
    overall_confidence    TEXT,
    classification_version TEXT,
    updated_at            TEXT,
    existence_basis       TEXT,
    coding_basis          TEXT,
    orthology_basis       TEXT,
    protein_basis         TEXT,
    n_isoforms            INTEGER,
    max_nonrep_cov        REAL
);

-- ===== Derived Layer 3 ====================================================
CREATE TABLE gene_conclusion (
    gene_key    TEXT PRIMARY KEY,
    conclusion  TEXT,
    confidence  TEXT,
    rationale   TEXT,
    decided_by  TEXT,
    created_at  TEXT
);

-- ===== Public-knowledge link ==============================================
CREATE TABLE msu7_link (
    msu7_id      TEXT PRIMARY KEY,
    rapdb_url    TEXT,
    gramene_url  TEXT,
    msu_url      TEXT
);

-- ⭐ R7 (design §3.7): blastn rescue for genes whose EVERY isoform was dropped
--    by `gffread -V` (in-frame stop) -> no protein -> cannot enter OrthoFinder.
--    Without this they would be misread as species-specific. This is a
--    DEDICATED evidence table (decision D2); it does NOT flip coding status.
CREATE TABLE blastn_rescue (
    rescue_id   INTEGER PRIMARY KEY,
    gene_id     INTEGER REFERENCES gene(gene_id),
    subject_id  TEXT,
    pident      REAL,
    length      INTEGER,
    evalue      REAL,
    bitscore    REAL,
    run_id      INTEGER REFERENCES analysis_run(run_id)
);

CREATE INDEX idx_gene_key        ON gene(gene_key);
CREATE INDEX idx_gene_genome     ON gene(genome_id);
CREATE INDEX idx_alias_alias     ON gene_alias(alias);
CREATE INDEX idx_alias_ns        ON gene_alias(namespace, alias);
CREATE INDEX idx_symbol_symbol   ON gene_symbol(symbol);
CREATE INDEX idx_corr_source     ON gene_correspondence(source_gene_id);
CREATE INDEX idx_corr_target     ON gene_correspondence(target_gene_id);
CREATE INDEX idx_liftoff_src     ON liftoff_evidence(source_gene_id);
CREATE INDEX idx_miniprot_src    ON miniprot_evidence(source_gene_id);
CREATE INDEX idx_synteny_src     ON synteny_evidence(source_gene_id);
CREATE INDEX idx_orthology_g1    ON orthology_evidence(gene1_id);
CREATE INDEX idx_protein_src     ON protein_evidence(source_gene_id);
CREATE INDEX idx_blastn_rescue   ON blastn_rescue(gene_id);
"""


def now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


# ⭐ R4 (design §3.4): structural invariants that MUST hold in a valid build.
#    Each entry is (label, SQL returning a single non-zero count on violation).
DB_INVARIANTS = [
    ("orthogroup_member dup (og,gene)",
     "SELECT COUNT(*) FROM (SELECT 1 FROM orthogroup_member "
     "GROUP BY orthogroup_id, gene_id HAVING COUNT(*)>1)"),
    ("orthology_evidence self-pairs",
     "SELECT COUNT(*) FROM orthology_evidence WHERE gene1_id=gene2_id"),
    ("orthology_evidence dup (g1,g2,og)",
     "SELECT COUNT(*) FROM (SELECT 1 FROM orthology_evidence "
     "GROUP BY gene1_id, gene2_id, orthogroup_id HAVING COUNT(*)>1)"),
    # ⭐ AC7: every membership must carry its own provenance so the evidence is
    #    query-visible without the annotation layer (evidence ≠ annotation).
    ("orthogroup_member missing source_isoform",
     "SELECT COUNT(*) FROM orthogroup_member "
     "WHERE source_isoform IS NULL OR source_isoform=''"),
]


def assert_db_invariants(cur, raise_on_fail: bool = True) -> list:
    """Check DB_INVARIANTS; return list of (label, count) violations.

    With raise_on_fail=True (default) a non-zero count aborts the build so no
    partial/invalid DB is committed (fail-closed).
    """
    violations = []
    for label, sql in DB_INVARIANTS:
        n = cur.execute(sql).fetchone()[0]
        if n:
            violations.append((label, n))
    if violations and raise_on_fail:
        detail = "; ".join(f"{lbl}={n}" for lbl, n in violations)
        raise RuntimeError(f"DB invariant violation(s): {detail}")
    return violations


def read_gff_genes(path: Path):
    """Yield (gene_key, seqid, start, end, strand, attrs)."""
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "gene":
                continue
            attrs = parse_gff_attrs(p[8])
            attrs["_seqid"] = p[0]
            yield attrs.get("ID", ""), p[0], int(p[3]), int(p[4]), p[6], attrs


def read_gff_mrna(path: Path):
    """Yield (mrna_key, gene_key, attrs)."""
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "mRNA":
                continue
            attrs = parse_gff_attrs(p[8])
            yield attrs.get("ID", ""), attrs.get("Parent", ""), attrs


def collapse_to_gene(transcript_ids, gene_ids):
    """Map OrthoFinder transcript ids -> distinct gene ids (design §3.2).

    OrthoFinder emits TRANSCRIPT ids (`gene.isoform`); `gene_ids` is keyed by
    GENE id. This helper strips the isoform suffix, drops transcripts whose gene
    is unknown, and returns an ORDER-PRESERVING list of distinct gene ids.

    Returns (gene_id_list, n_unknown) where n_unknown counts transcripts whose
    gene is not present in `gene_ids`.
    """
    seen, out, unknown = set(), [], 0
    for t in transcript_ids:
        g = t.rsplit(".", 1)[0]
        if g not in gene_ids:
            unknown += 1
            continue
        if g not in seen:
            seen.add(g)
            out.append(g)
    return out, unknown


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC step 10 build DB")
    ap.add_argument("--config", default=None)
    ap.add_argument("--check-invariants", action="store_true",
                    help="Check DB invariants on the existing DB and exit "
                         "(non-zero on violation); do not rebuild.")
    args = ap.parse_args()

    cfg = load_config(args.config)
    st = cfg["steps"]
    outdir = ensure_dir(resolve(cfg, st["build_query"]["outdir"]))
    norm = resolve(cfg, st["normalize"]["outdir"])
    db_path = resolve(cfg, st["build_query"]["sqlite"])

    # ⭐ R4: standalone invariant check on an existing DB.
    if args.check_invariants:
        if not db_path.exists():
            log.error("DB not found: %s", db_path)
            return 2
        con = sqlite3.connect(db_path)
        try:
            violations = assert_db_invariants(con.cursor(),
                                              raise_on_fail=False)
        finally:
            con.close()
        if violations:
            for lbl, n in violations:
                log.error("INVARIANT VIOLATION: %s = %d", lbl, n)
            return 1
        log.info("DB invariants: OK (%s)", db_path)
        return 0

    if db_path.exists():
        db_path.unlink()
    con = sqlite3.connect(db_path)
    con.executescript(DDL)
    cur = con.cursor()

    # ---- provenance: one analysis_run per step ----
    runs = {}
    for tool, ver in [("normalize", PIPELINE_VERSION), ("liftoff", "1.6.3"),
                      ("miniprot", "0.13-r248"), ("classify", PIPELINE_VERSION),
                      ("mcscanx", "1.0"), ("orthofinder", "3.x"),
                      ("integrate", PIPELINE_VERSION),
                      ("divergence", PIPELINE_VERSION)]:
        cur.execute(
            "INSERT INTO analysis_run(tool, tool_version, pipeline_version, "
            "started_at, status) VALUES (?,?,?,?,?)",
            (tool, ver, PIPELINE_VERSION, now_iso(), "success"))
        runs[tool] = cur.lastrowid

    # ---- provenance: record key output artifacts per run ----
    work = resolve(cfg, st["normalize"]["outdir"]).parent
    # ⭐ Config-driven target list (non-anchor founders).
    _targets = target_keys(cfg)
    # OrthoFinder results dir is date-stamped; discover it.
    _of_root = work / "07_orthofinder" / "OrthoFinder"
    _of_res = sorted(_of_root.glob("Results_*"))
    _of_og = (_of_res[-1] / "Orthogroups" / "Orthogroups.tsv") if _of_res else \
        (_of_root / "Results_Nov12" / "Orthogroups" / "Orthogroups.tsv")
    file_map = {
        "normalize": [work / "01_norm" / f"{k}.gff3"
                      for k in cfg["founders"]],
        "liftoff": [work / "02_liftoff" / f"{t}.liftoff.raw.gff3"
                    for t in _targets],
        "miniprot": [work / "03_miniprot" / f"{t}.cds_mapped.gff3"
                     for t in _targets],
        "classify": [work / "04_classify" / f"{t}.gene_status.tsv"
                     for t in _targets],
        "mcscanx": [work / "06_mcscanx" / p / "combined.collinearity"
                    for p, _a, _b in mcscanx_pairs(cfg)],
        "orthofinder": [_of_og],
        "integrate": [work / "08_orthologs" / "ortholog_matrix.tsv",
                      work / "08_orthologs" / "crosswalk_validation.tsv"],
        "divergence": [work / "09_divergence" / "divergence.tsv"],
    }
    for tool, paths in file_map.items():
        for p in paths:
            cur.execute(
                "INSERT INTO analysis_file(run_id, path, checksum, file_type) "
                "VALUES (?,?,?,?)",
                (runs[tool], str(p), sha256(p) if p.exists() else None,
                 p.suffix.lstrip(".")))

    # ---- genome + gene + transcript + protein + gene_alias ----
    # ⭐ Parse MSU7 `all.locus_brief_info.7.0` ONCE for BOTH the curated
    #    is_representative flag and the gene symbols (design §3.6).
    rep_flag, symbols = parse_locus_brief(
        resolve(cfg, "data/nipMSU/all.locus_brief_info.7.0"))
    log.info("  locus_brief: rep_flag=%d symbols=%d", len(rep_flag), len(symbols))
    genome_ids = {}
    gene_ids = {}
    # ⭐ Bug #9: capture curated MSU7 symbols by gene_id so the propagation
    #    block (after orthogroup_member) can map symbol -> orthogroup members.
    curated_symbols_by_gid: dict[int, list[str]] = {}
    for key, f in cfg["founders"].items():
        prefix = f["prefix"]
        fasta = norm / f"{key}.fasta"
        gff = norm / f"{key}.gff3"
        pep = norm / f"{key}.pep.fa"
        cur.execute(
            "INSERT INTO genome(genome_key, assembly_name, assembly_version, "
            "species, fasta_path, checksum) VALUES (?,?,?,?,?,?)",
            (prefix, f.get("version", key), f.get("version", ""), "Oryza sativa",
             str(fasta), sha256(fasta) if fasta.exists() else None))
        gid = cur.lastrowid
        genome_ids[key] = gid

        pep_len = read_fasta_lengths(pep) if pep.exists() else {}
        n_genes = 0
        for gene_key, seqid, start, end, strand, attrs in read_gff_genes(gff):
            orig = attrs.get("orig_ID", "")
            cur.execute(
                "INSERT INTO gene(gene_key, genome_id, original_gene_id, chr, "
                "start, end, strand, biotype) VALUES (?,?,?,?,?,?,?,?)",
                (gene_key, gid, orig, seqid, start, end,
                 strand, attrs.get("biotype", "protein_coding")))
            gene_ids[gene_key] = cur.lastrowid
            n_genes += 1
            # alias: native ID -> canonical
            if orig:
                ns = namespace_of(cfg, key)
                cur.execute(
                    "INSERT INTO gene_alias(gene_id, namespace, alias, source) "
                    "VALUES (?,?,?,?)",
                    (gene_ids[gene_key], ns, orig, "step01_normalize"))
                # curated symbol (MSU only; keyed by native locus ID)
                sym = symbols.get(orig)
                if sym:
                    cur.execute(
                        "INSERT INTO gene_symbol(gene_id, symbol, source) "
                        "VALUES (?,?,?)",
                        (gene_ids[gene_key], sym, "all.locus_brief_info.7.0"))
                    curated_symbols_by_gid.setdefault(
                        gene_ids[gene_key], []).append(sym)
        log.info("  %s: %d genes", prefix, n_genes)

    # transcripts + proteins
    for key, f in cfg["founders"].items():
        gff = norm / f"{key}.gff3"
        pep = norm / f"{key}.pep.fa"
        pep_len = read_fasta_lengths(pep) if pep.exists() else {}
        n_tx = 0
        for mrna_key, gene_key, attrs in read_gff_mrna(gff):
            gid = gene_ids.get(gene_key)
            if gid is None:
                continue
            orig = attrs.get("orig_ID", "")
            cur.execute(
                "INSERT INTO transcript(gene_id, transcript_key, "
                "original_transcript_id, is_primary) VALUES (?,?,?,?)",
                (gid, mrna_key, orig, 1 if mrna_key.endswith(".1") else 0))
            n_tx += 1
            if mrna_key in pep_len:
                cur.execute(
                    "INSERT INTO protein(gene_id, protein_key, "
                    "original_protein_id, length, sequence_path) VALUES (?,?,?,?,?)",
                    (gid, mrna_key, orig, pep_len[mrna_key], str(pep)))
        log.info("  %s: %d transcripts", f["prefix"], n_tx)

    # ---- representative transcript per gene (task 11-16) ------------------
    # ⭐ Compute the representative EARLY (before orthogroup population) so the
    #    OG membership can be typed primary/secondary. `rep_by_gene` maps
    #    gene_key -> (transcript_key, selection_rule); `rep_tx_by_gid` maps
    #    gene_id -> transcript_key for the role-aware OG pass.
    rep_by_gene: dict[str, tuple[str, str]] = {}
    rep_tx_by_gid: dict[int, str] = {}
    n_rep_cur = n_rep_comp = 0
    for key, f in cfg["founders"].items():
        gff = norm / f"{key}.gff3"
        pep = norm / f"{key}.pep.fa"
        pep_len = read_fasta_lengths(pep) if pep.exists() else {}
        typed = load_rep_tx_typed(gff, rep_flag, pep_len or None)
        for gene_key, (tx_key, rule) in typed.items():
            gid = gene_ids.get(gene_key)
            if gid is None:
                continue
            rtype = "curated" if rule == "is_representative=Y" else "computational"
            cur.execute(
                "INSERT INTO representative(gene_id, transcript_key, "
                "representative_type, selection_rule, run_id) VALUES (?,?,?,?,?)",
                (gid, tx_key, rtype, rule, runs["orthofinder"]))
            rep_by_gene[gene_key] = (tx_key, rule)
            rep_tx_by_gid[gid] = tx_key
            if rtype == "curated":
                n_rep_cur += 1
            else:
                n_rep_comp += 1
    n_rep_none = len(gene_ids) - len(rep_by_gene)
    log.info("  representative: %d rows (curated=%d computational=%d none=%d)",
             len(rep_by_gene), n_rep_cur, n_rep_comp, n_rep_none)

    # ---- msu7_link (public knowledge) ----
    for gene_key, gid in gene_ids.items():
        if not gene_key.startswith("nipMSU_"):
            continue
        cur.execute("SELECT original_gene_id FROM gene WHERE gene_id=?", (gid,))
        row = cur.fetchone()
        if not row or not row[0]:
            continue
        msu = row[0]
        cur.execute(
            "INSERT OR IGNORE INTO msu7_link(msu7_id, rapdb_url, gramene_url, "
            "msu_url) VALUES (?,?,?,?)",
            (msu,
             f"https://rapdb.dna.affrc.go.jp/locus/?name={msu}",
             f"https://ensembl.gramene.org/Oryza_sativa/Gene/Summary?g={msu}",
             f"http://rice.uga.edu/cgi-bin/ORF_infopage.cgi?orf={msu}"))

    # ---- gene_correspondence: official crosswalk (ground truth) ----
    cw = cfg["authoritative_id_map"]["nipT2T_to_nipMSU"]
    cw_path = resolve(cfg, cw["file"])
    cols = cw["columns"]
    none_tok = cw.get("none_token", "None")
    # native -> canonical maps
    native2canon = {}
    for key in cfg["founders"]:
        p = norm / "id_maps" / f"{key}_gene_map.tsv"
        if not p.exists():
            continue
        with open(p) as fh:
            next(fh, None)
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 2:
                    native2canon[parts[0]] = parts[1]
    n_corr = 0
    with open(cw_path, newline="") as fh:
        for row in csv.DictReader(fh):
            agis = (row.get(cols["source"]) or "").strip()
            loc = (row.get(cols["target"]) or "").strip()
            t2t_g = native2canon.get(agis)
            msu_g = native2canon.get(loc) if loc and loc != none_tok else None
            if not t2t_g:
                continue
            cur.execute(
                "INSERT INTO gene_correspondence(source_gene_id, target_gene_id, "
                "relationship, confidence, status) VALUES (?,?,?,?,?)",
                (gene_ids.get(t2t_g), gene_ids.get(msu_g) if msu_g else None,
                 "ortholog", "HIGH", "ground_truth"))
            n_corr += 1
    log.info("  gene_correspondence (crosswalk): %d rows", n_corr)

    # ---- Layer 1: liftoff_evidence (one pass per target) ----
    # ⭐ Config-driven: every non-anchor founder is a liftoff target. Each row
    #    carries target_genome_id so the target-role attribution below can
    #    distinguish which founder's locus a span belongs to.
    n_lif = 0
    for tgt_key in target_keys(cfg):
        liftoff_gff = outputs_for(cfg, tgt_key)["liftoff_gff"]
        tgt_genome = genome_ids[tgt_key]
        if not liftoff_gff.exists():
            log.warning("  liftoff_evidence: missing %s", liftoff_gff)
            continue
        for gene_key, seqid, start, end, strand, attrs in read_gff_genes(liftoff_gff):
            src = gene_ids.get(gene_key)
            cov = attrs.get("coverage", "")
            ident = attrs.get("sequence_ID", "")
            cur.execute(
                "INSERT INTO liftoff_evidence(source_gene_id, target_genome_id, "
                "target_chr, target_start, target_end, strand, coverage, identity, "
                "mapped, partial, copy_number, run_id) VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
                (src, tgt_genome, seqid, start, end, strand,
                 float(cov) if cov else None,
                 float(ident) if ident else None,
                 1, 0, int(attrs.get("extra_copy_number", 0) or 0),
                 runs["liftoff"]))
            n_lif += 1
    log.info("  liftoff_evidence: %d rows", n_lif)

    # ---- Layer 1: miniprot_evidence (one pass per target) ----
    # ⭐ Representative-isoform map for the miniprot QUERY genome (nipT2T).
    #    miniprot queries are the reference proteins, so `is_rep_hit` marks the
    #    hit of the representative isoform; `isoform_rank` orders isoforms by
    #    the shared selection rule (1 = representative).
    ref_key = st["miniprot"]["reference_pep"]
    # Rank isoforms by PROTEIN length (policy: non-MSU -> longest protein;
    # MSU -> curated is_representative=Y).
    ref_pep_len = read_fasta_lengths(norm / f"{ref_key}.pep.fa")
    ref_rep_tx = load_rep_tx(norm / f"{ref_key}.gff3", rep_flag, ref_pep_len)
    ref_rep_set = set(ref_rep_tx.values())
    # isoform_rank: rank each transcript within its gene by (is_rep, -length)
    ref_iso_rank = {}
    _gene_iso = defaultdict(list)
    for mrna_key, gene_key, attrs in read_gff_mrna(norm / f"{ref_key}.gff3"):
        _gene_iso[gene_key].append(mrna_key)
    for gene_key, txs in _gene_iso.items():
        rep = ref_rep_tx.get(gene_key)
        ordered = ([rep] if rep else []) + sorted(t for t in txs if t != rep)
        for i, t in enumerate(ordered, 1):
            ref_iso_rank[t] = i
    n_mp = 0
    for tgt_key in target_keys(cfg):
        miniprot_gff = outputs_for(cfg, tgt_key)["cds_mapped"]
        tgt_genome = genome_ids[tgt_key]
        if not miniprot_gff.exists():
            log.warning("  miniprot_evidence: missing %s", miniprot_gff)
            continue
        with open(miniprot_gff) as fh:
            for line in fh:
                if not line.startswith("##PAF"):
                    continue
                p = line.rstrip("\n").split()
                if len(p) < 12:
                    continue
                # ⚠️ miniprot emits a `*`-target placeholder PAF (qstart==qend==0,
                #    tname=="*") for proteins it could not align. Skip these —
                #    they are NOT evidence (guide §9: target_chr must be a target).
                if p[6] == "*" or int(p[4]) <= int(p[3]):
                    continue
                # ⚠️ PAF layout (p[0] == "##PAF" shifts everything by one):
                #    p[1] qname  p[2] qlen  p[3] qstart  p[4] qend  p[5] strand
                #    p[6] tname  p[7] tlen  p[8] tstart  p[9] tend
                #    p[10] nmatch  p[11] alnlen  p[12] mapq  p[13:] tags
                qname, qlen, qstart, qend = p[1], int(p[2]), int(p[3]), int(p[4])
                strand = p[5]
                rname, rlen = p[6], int(p[7])
                rstart, rend = int(p[8]), int(p[9])
                nmatch, alnlen = int(p[10]), int(p[11])
                mapq = int(p[12]) if len(p) > 12 else None
                # ⭐ miniprot PAF tags: AS:i:<score> fs:i:<frameshift> st:i:<stop>
                #    (design §2.4). Parse by tag NAME — order is not guaranteed.
                tags = {}
                for item in p[13:]:
                    parts = item.split(":", 2)
                    if len(parts) == 3:
                        tags[parts[0]] = parts[2]
                aln_score = int(tags["AS"]) if "AS" in tags else None
                fs = int(tags["fs"]) if "fs" in tags else None
                st_count = int(tags["st"]) if "st" in tags else None
                gene_key = qname.rsplit(".", 1)[0]
                src = gene_ids.get(gene_key)
                cov = (qend - qstart) / qlen if qlen else None
                ident = nmatch / alnlen if alnlen else None
                is_rep_hit = 1 if qname in ref_rep_set else 0
                cur.execute(
                    "INSERT INTO miniprot_evidence(source_protein_id, "
                    "source_gene_id, target_genome_id, target_chr, target_start, "
                    "target_end, target_length, strand, query_length, "
                    "aligned_length, coverage, alignment_score, identity, "
                    "frameshift_count, stop_count, mapq, rank, is_primary, "
                    "is_rep_hit, isoform_rank, raw_attributes, run_id) "
                    "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                    (qname, src, tgt_genome, rname, rstart, rend, rlen, strand,
                     qlen, qend - qstart, cov, aln_score, ident, fs, st_count,
                     mapq, 1, 1, is_rep_hit, ref_iso_rank.get(qname),
                     json.dumps({"nmatch": nmatch, "alnlen": alnlen,
                                 "tags": tags}),
                     runs["miniprot"]))
                n_mp += 1
    log.info("  miniprot_evidence: %d rows", n_mp)

    # ---- Layer 1: synteny_evidence (MCScanX) ----
    mc_dir = resolve(cfg, st["mcscanx"]["outdir"])
    n_syn = 0
    for run in mc_dir.glob("*/combined.collinearity"):
        block = 0
        anchors = []
        with open(run) as fh:
            for line in fh:
                if line.startswith("#"):
                    if anchors:
                        for (a, b) in anchors:
                            cur.execute(
                                "INSERT INTO synteny_evidence(source_gene_id, "
                                "target_gene_id, block_id, collinear, anchor_count, "
                                "run_id) VALUES (?,?,?,?,?,?)",
                                (gene_ids.get(a), gene_ids.get(b),
                                 f"{run.parent.name}:{block}", 1, len(anchors),
                                 runs["mcscanx"]))
                            n_syn += 1
                    block += 1
                    anchors = []
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) >= 3:
                    anchors.append((p[1], p[2]))
            if anchors:
                for (a, b) in anchors:
                    cur.execute(
                        "INSERT INTO synteny_evidence(source_gene_id, "
                        "target_gene_id, block_id, collinear, anchor_count, "
                        "run_id) VALUES (?,?,?,?,?,?)",
                        (gene_ids.get(a), gene_ids.get(b),
                         f"{run.parent.name}:{block}", 1, len(anchors),
                         runs["mcscanx"]))
                    n_syn += 1
    log.info("  synteny_evidence: %d rows", n_syn)

    # ---- Layer 1: orthology_evidence + orthogroup + orthogroup_member ----
    of_dir = resolve(cfg, st["orthofinder"]["outdir"])
    results = sorted(of_dir.glob("OrthoFinder/Results_*"))
    n_og = n_ogm = n_ogm_pri = n_ogm_sec = n_orth = n_og_unknown = 0
    # ⭐ task 11-16: gene_id -> genome_id, for the AC7 same-genome guard.
    gid2genome = {gid: g for gid, g in cur.execute(
        "SELECT gene_id, genome_id FROM gene")}
    # ⭐ task 11-16: secondary members collected for the association pass (§3.5):
    #    (og_id, gene_id, {non-representative isoforms of that gene in this OG}).
    secondary_members: list[tuple[int, int, set[str]]] = []
    if results:
        og_tsv = results[-1] / "Orthogroups" / "Orthogroups.tsv"
        if og_tsv.exists():
            with open(og_tsv) as fh:
                next(fh, None)
                for line in fh:
                    p = line.rstrip("\n").split("\t")
                    if not p:
                        continue
                    og_name = p[0]
                    raw = []
                    for cell in p[1:]:
                        for g in cell.split(","):
                            g = g.strip()
                            if g:
                                raw.append(g)
                    # ⭐ R1/R3 + task 11-16: collapse transcripts -> per-gene
                    #    isoform SETS (order-preserving gene order). A gene with
                    #    k isoforms is inserted ONCE, with role typed by whether
                    #    its REPRESENTATIVE isoform is among them.
                    per_gene_tx: dict[str, set[str]] = {}
                    gene_order: list[str] = []
                    for t in raw:
                        gk = t.rsplit(".", 1)[0]
                        if gk not in gene_ids:
                            n_og_unknown += 1
                            continue
                        if gk not in per_gene_tx:
                            per_gene_tx[gk] = set()
                            gene_order.append(gk)
                        per_gene_tx[gk].add(t)
                    if not gene_order:
                        continue
                    cur.execute(
                        "INSERT INTO orthogroup(orthofinder_id, run_id) "
                        "VALUES (?,?)", (og_name, runs["orthofinder"]))
                    og_id = cur.lastrowid
                    n_og += 1
                    primary_gids = []
                    for gk in gene_order:
                        gid = gene_ids[gk]
                        rep_tx = rep_tx_by_gid.get(gid)
                        if rep_tx is not None and rep_tx in per_gene_tx[gk]:
                            role = "primary"
                            src_iso = rep_tx
                            primary_gids.append(gid)
                            n_ogm_pri += 1
                        else:
                            role = "secondary"
                            non_rep = {t for t in per_gene_tx[gk] if t != rep_tx}
                            # ⭐ AC7: persist the isoform that carried the
                            #    evidence (deterministic: smallest isoform key).
                            src_iso = sorted(non_rep)[0] if non_rep else None
                            secondary_members.append((og_id, gid, non_rep))
                            n_ogm_sec += 1
                        cur.execute(
                            "INSERT INTO orthogroup_member(orthogroup_id, "
                            "gene_id, role, source_isoform) VALUES (?,?,?,?)",
                            (og_id, gid, role, src_iso))
                        n_ogm += 1
                    # orthology_evidence: pairwise among PRIMARY members only
                    # (AC4/R5), and NEVER same-genome (AC7: same-genome pairs
                    # are paralogy, not cross-founder orthology).
                    for i in range(len(primary_gids)):
                        for j in range(i + 1, len(primary_gids)):
                            g1, g2 = primary_gids[i], primary_gids[j]
                            if gid2genome.get(g1) == gid2genome.get(g2):
                                continue
                            cur.execute(
                                "INSERT INTO orthology_evidence(gene1_id, gene2_id, "
                                "orthogroup_id, relationship, run_id) "
                                "VALUES (?,?,?,?,?)",
                                (g1, g2, og_id, "ortholog", runs["orthofinder"]))
                            n_orth += 1
    log.info("  orthogroup=%d orthogroup_member=%d (primary=%d secondary=%d) "
             "orthology_evidence=%d (unknown_tx=%d)",
             n_og, n_ogm, n_ogm_pri, n_ogm_sec, n_orth, n_og_unknown)

    # ---- Symbol propagation (Bug #9) --------------------------------------
    # ⭐ MSU7 is the only genome with curated symbols (all.locus_brief_info.7.0).
    #    Propagate each MSU7 symbol to the NON-MSU genes that share its
    #    orthogroup — but ONLY when the orthogroup contains exactly ONE distinct
    #    MSU7 symbol (unambiguous). Ambiguous OGs (>1 symbol, e.g. tandem
    #    duplications) are skipped: never guess. Propagated rows carry a
    #    distinct source so curated vs propagated stays distinguishable.
    # ⭐ task 11-16 (R5b/AC8): propagation uses PRIMARY membership only, so a
    #    propagated symbol can never be supported solely by a secondary OG.
    id2key = {gid: gk for gk, gid in gene_ids.items()}
    og_members = list(cur.execute(
        "SELECT orthogroup_id, gene_id FROM orthogroup_member "
        "WHERE role='primary'"))
    og_msu_syms: dict[int, set[str]] = defaultdict(set)
    for og_id, gid in og_members:
        if id2key.get(gid, "").startswith("nipMSU_"):
            for sym in curated_symbols_by_gid.get(gid, ()):
                og_msu_syms[og_id].add(sym)
    n_prop = 0
    for og_id, gid in og_members:
        syms = og_msu_syms.get(og_id)
        if not syms or len(syms) != 1:
            continue
        gk = id2key.get(gid, "")
        if gk.startswith("nipMSU_") or gid in curated_symbols_by_gid:
            continue
        cur.execute(
            "INSERT INTO gene_symbol(gene_id, symbol, source) VALUES (?,?,?)",
            (gid, next(iter(syms)), "propagated_from_MSU7"))
        n_prop += 1
    log.info("  symbol propagation: %d propagated rows (%d unambiguous OGs)",
             n_prop, sum(1 for s in og_msu_syms.values() if len(s) == 1))

    # ---- gene_annotation_association (task 11-16, §3.5) -------------------
    # ⭐ Secondary-isoform evidence: a gene whose REPRESENTATIVE isoform is NOT
    #    in an OG, but a non-rep isoform is. If that OG carries a symbol-bearing
    #    gene, record a provenance-tracked ASSOCIATION (never a formal symbol).
    #    Widens recall without polluting the formal symbol namespace.
    sym_by_gid: dict[int, set[str]] = defaultdict(set)
    for gid, sym in cur.execute("SELECT gene_id, symbol FROM gene_symbol"):
        sym_by_gid[gid].add(sym)
    og_sym_sources: dict[int, list[tuple[int, str]]] = defaultdict(list)
    for og_id, gid, sym in cur.execute(
            "SELECT om.orthogroup_id, om.gene_id, s.symbol "
            "FROM orthogroup_member om JOIN gene_symbol s "
            "ON s.gene_id = om.gene_id"):
        og_sym_sources[og_id].append((gid, sym))
    n_assoc = 0
    assoc_genes: set[int] = set()
    assoc_annots: set[str] = set()
    for og_id, gid, non_rep in secondary_members:
        srcs = og_sym_sources.get(og_id)
        if not srcs:
            continue
        src_iso = sorted(non_rep)[0] if non_rep else None
        for src_gid, sym in srcs:
            if src_gid == gid or sym in sym_by_gid.get(gid, ()):
                continue
            cur.execute(
                "INSERT INTO gene_annotation_association(gene_id, annotation, "
                "association_type, source_isoform, orthogroup_id, source_gene_id, "
                "source_genome_id, evidence_role, confidence, run_id) "
                "VALUES (?,?,?,?,?,?,?,?,?,?)",
                (gid, sym, "secondary_isoform_og", src_iso, og_id, src_gid,
                 gid2genome.get(src_gid), "secondary", None,
                 runs["orthofinder"]))
            n_assoc += 1
            assoc_genes.add(gid)
            assoc_annots.add(sym)
    log.info("  gene_annotation_association: %d rows (%d genes, %d distinct "
             "annotations)", n_assoc, len(assoc_genes), len(assoc_annots))

    # ---- Layer 1: protein_evidence (from divergence.tsv) ----
    div_tsv = resolve(cfg, cfg["outputs"]["divergence"])
    n_prot = 0
    if div_tsv.exists():
        with open(div_tsv) as fh:
            next(fh, None)
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) < 5:
                    continue
                rep_tx = p[5] if len(p) > 5 else None
                subj_rep_tx = p[6] if len(p) > 6 else None
                rep_len = p[7] if len(p) > 7 and p[7] else None
                cur.execute(
                    "INSERT INTO protein_evidence(source_gene_id, target_gene_id, "
                    "protein_identity, domain_status, rep_tx, subj_rep_tx, "
                    "rep_length, run_id) VALUES (?,?,?,?,?,?,?,?)",
                    (gene_ids.get(p[0]), gene_ids.get(p[1]),
                     float(p[2]) if p[2] else None,
                     "changed" if p[4] == "yes" else "conserved",
                     rep_tx, subj_rep_tx,
                     int(rep_len) if rep_len else None,
                     runs["divergence"]))
                n_prot += 1
    log.info("  protein_evidence: %d rows", n_prot)

    # ---- Layer 2: evidence_summary (deterministic roll-up from Layer 1) ----
    # ⭐ design.md §2.4: Layer 2 MUST be derived from the Layer 1 raw-evidence
    #    tables (liftoff/miniprot/synteny/orthology/sv/protein), NOT from the
    #    intermediate TSVs (gene_status.tsv / ortholog_matrix.tsv). This keeps
    #    the roll-up fully rebuildable: changing a threshold (e.g. miniprot
    #    coverage 0.90 -> 0.95) only requires rebuilding Layer 2 + Layer 3;
    #    the Layer 1 evidence is never touched.
    ts = now_iso()

    # thresholds (config.thresholds.*)
    th = cfg.get("thresholds", {})
    min_prot_cov = th.get("existence", {}).get("min_protein_coverage", 0.50)
    max_fs = th.get("existence", {}).get("max_frameshift", 0)
    max_stop = th.get("existence", {}).get("max_premature_stop", 0)
    pid_conserved = th.get("divergence", {}).get("pid_conserved", 0.90)

    id2key = {v: k for k, v in gene_ids.items()}

    def prefix_of(gk: str) -> str:
        return gk.split("_", 1)[0]

    # ⭐ Founders that carry their OWN native gene annotation (i.e. every
    #    founder except the liftoff/miniprot reference, whose genes are the
    #    directional SOURCE and therefore get evidence via the source role).
    #    A gene with no liftoff/miniprot evidence at all is still PRESENT if
    #    its founder is natively annotated. Config-driven so adding a founder
    #    (e.g. r9311) needs no code change.
    liftoff_ref = st["liftoff"]["reference"]
    native_founders = {prefix_of(k) for k in cfg["founders"] if k != liftoff_ref}

    # --- Layer 1 -> in-memory indexes (bulk queries, one pass each) ---
    # liftoff: source_gene_id -> (mapped, coverage, identity, copy_number)
    liftoff_by_gene = {}
    for gid, mapped, cov, ident, copy in cur.execute(
            "SELECT source_gene_id, mapped, coverage, identity, copy_number "
            "FROM liftoff_evidence"):
        liftoff_by_gene[gid] = (mapped, cov, ident, copy)

    # miniprot: source_gene_id -> representative hit (coverage, identity, fs, stop)
    # ⚠️ Roll up by the REPRESENTATIVE isoform's hit (`is_rep_hit=1`), NOT by max
    #    coverage. Coverage is normalized to the query's own length, so a short
    #    isoform that aligns end-to-end scores cov=1.0 while proving nothing
    #    about the exons it lacks (design §2.3). Fall back to max coverage only
    #    when no representative hit exists.
    miniprot_by_gene = {}
    miniprot_fallback = {}
    for gid, cov, ident, fs, stop, is_rep in cur.execute(
            "SELECT source_gene_id, coverage, identity, frameshift_count, "
            "stop_count, is_rep_hit FROM miniprot_evidence"):
        if is_rep:
            miniprot_by_gene[gid] = (cov, ident, fs, stop)
        prev = miniprot_fallback.get(gid)
        if prev is None or (cov or 0) > (prev[0] or 0):
            miniprot_fallback[gid] = (cov, ident, fs, stop)
    for gid, v in miniprot_fallback.items():
        miniprot_by_gene.setdefault(gid, v)

    # ⭐ Bidirectional sentinel: per source gene, the number of DISTINCT
    #    isoforms with a miniprot hit, the best coverage among
    #    NON-representative hits, and whether ANY non-rep isoform is
    #    coding-intact.
    #    ⚠️ The flag decision uses the coding-INTACTNESS criterion
    #    (coverage >= min_prot_cov AND frameshift <= max_fs AND stop <= max_stop),
    #    NOT raw coverage. Coverage is normalized to the query's own length, so
    #    a short isoform aligning end-to-end scores cov=1.0 while proving
    #    nothing about the exons it lacks (the same trap as the main bug).
    #    Empirically max_nonrep_cov is 1.0 for the median gene, so a
    #    coverage-only direction 2 can never fire (0 genes).
    #    - rep not intact + some non-rep intact -> representativeness_questionable
    #    - rep intact + some non-rep not intact -> nonrep_isoform_divergent
    #      (real alternative-splicing signal; must not be masked by the rep row)
    iso_seen = defaultdict(set)
    max_nonrep_cov = {}
    nonrep_intact = {}   # gid -> True if ANY non-rep isoform is coding-intact
    for gid, pid_, cov, fs, stop, is_rep in cur.execute(
            "SELECT source_gene_id, source_protein_id, coverage, "
            "frameshift_count, stop_count, is_rep_hit FROM miniprot_evidence"):
        iso_seen[gid].add(pid_)
        if not is_rep:
            prev = max_nonrep_cov.get(gid)
            if prev is None or (cov or 0) > prev:
                max_nonrep_cov[gid] = cov or 0.0
            if ((cov or 0) >= min_prot_cov and (fs or 0) <= max_fs
                    and (stop or 0) <= max_stop):
                nonrep_intact[gid] = True
    n_iso_by_gene = {gid: len(s) for gid, s in iso_seen.items()}

    # ⭐ Target-role attribution. Liftoff/miniprot are DIRECTIONAL
    #    (source = nipT2T gene, target = a founder locus). To give each target
    #    founder its own existence/coding evidence, map each target span onto
    #    the target gene(s) it overlaps (design §2.4: handle both source and
    #    target roles). Config-driven: build one interval index per non-anchor
    #    founder, keyed by that founder's prefix.
    target_intervals = {}   # prefix -> {chr -> [(start, end, gene_id)]}
    for tgt_key in target_keys(cfg):
        pfx = prefix_of(tgt_key)
        idx = defaultdict(list)
        # ⚠️ `_` is a LIKE wildcard, so the prefix separator must be escaped.
        #    SQLite only honours `\` as an escape when `ESCAPE '\'` is declared;
        #    without it the pattern `zh11\_%` matches ZERO rows (silent bug that
        #    emptied target_intervals and starved every target-role founder of
        #    its miniprot/liftoff evidence).
        for gid, gk, chr_, start, end in cur.execute(
                "SELECT gene_id, gene_key, chr, start, end FROM gene "
                "WHERE gene_key LIKE ? ESCAPE '\\'", (f"{pfx}\\_%",)):
            idx[chr_].append((start, end, gid))
        for chr_ in idx:
            idx[chr_].sort()
        target_intervals[pfx] = idx

    def overlap_target(pfx, chr_, start, end):
        """Return target gene_ids overlapping [start, end] (1-based closed)."""
        out = []
        for (gs, ge, gid) in target_intervals.get(pfx, {}).get(chr_, []):
            if gs > end:
                break
            if ge >= start:
                out.append(gid)
        return out

    # target gene_id -> representative hit (coverage, identity, frameshift, stop)
    # from miniprot. Same rep-first rule as the source role.
    miniprot_target = {}
    miniprot_target_fb = {}
    for chr_, start, end, cov, ident, fs, stop, is_rep in cur.execute(
            "SELECT target_chr, target_start, target_end, coverage, identity, "
            "frameshift_count, stop_count, is_rep_hit FROM miniprot_evidence"):
        pfx = prefix_of(chr_)
        for gid in overlap_target(pfx, chr_, start, end):
            if is_rep:
                miniprot_target[gid] = (cov, ident, fs, stop)
            prev = miniprot_target_fb.get(gid)
            if prev is None or (cov or 0) > (prev[0] or 0):
                miniprot_target_fb[gid] = (cov, ident, fs, stop)
    for gid, v in miniprot_target_fb.items():
        miniprot_target.setdefault(gid, v)

    # target gene_id -> (mapped, coverage, identity, copy_number) from liftoff
    liftoff_target = {}
    for chr_, start, end, cov, ident, copy in cur.execute(
            "SELECT target_chr, target_start, target_end, coverage, identity, "
            "copy_number FROM liftoff_evidence"):
        pfx = prefix_of(chr_)
        for gid in overlap_target(pfx, chr_, start, end):
            liftoff_target[gid] = (1, cov, ident, copy)

    # synteny: gene_id -> set(block_id) (both source and target roles)
    synteny_by_gene = defaultdict(set)
    for g1, g2, blk in cur.execute(
            "SELECT source_gene_id, target_gene_id, block_id FROM synteny_evidence"):
        if g1 is not None:
            synteny_by_gene[g1].add(blk)
        if g2 is not None:
            synteny_by_gene[g2].add(blk)

    # orthology: gene_id -> set(orthogroup_id) (both gene1 and gene2 roles)
    ortho_by_gene = defaultdict(set)
    for g1, g2, og in cur.execute(
            "SELECT gene1_id, gene2_id, orthogroup_id FROM orthology_evidence"):
        if g1 is not None:
            ortho_by_gene[g1].add(og)
        if g2 is not None:
            ortho_by_gene[g2].add(og)

    # orthogroup membership per founder (duplication detection)
    # ⭐ R2 (design §3.3): count DISTINCT genes, not raw rows. `orthogroup_member`
    #    is already gene-level after R1, but we still use a set to be explicit.
    og_founder_genes = defaultdict(lambda: defaultdict(set))
    for og, gid in cur.execute(
            "SELECT orthogroup_id, gene_id FROM orthogroup_member"):
        gk = id2key.get(gid)
        if gk:
            og_founder_genes[og][prefix_of(gk)].add(gid)

    # ⭐ R2: anchor the duplication rule on the REPRESENTATIVE isoform's OG.
    #    task 11-16 (§3.3): read the PRIMARY membership directly from
    #    orthogroup_member — the same source of truth as the query surface —
    #    instead of re-deriving it from protein_evidence.rep_tx -> tx2og.
    #    rep_og[gene_id] = orthogroup_id containing the gene's rep isoform.
    #    Genes whose rep isoform is in no OG fall back to the distinct-gene rule
    #    over all their OGs.
    rep_og = {}
    for oid, gid in cur.execute(
            "SELECT orthogroup_id, gene_id FROM orthogroup_member "
            "WHERE role='primary'"):
        rep_og[gid] = oid

    # protein: gene_id -> list of (identity, domain_status) (both roles)
    protein_by_gene = defaultdict(list)
    for g1, g2, ident, dom in cur.execute(
            "SELECT source_gene_id, target_gene_id, protein_identity, "
            "domain_status FROM protein_evidence"):
        if g1 is not None:
            protein_by_gene[g1].append((ident, dom))
        if g2 is not None:
            protein_by_gene[g2].append((ident, dom))

    # SV overlap (v1: empty — full SV axis is v2)
    sv_by_gene = Counter()
    for gid, in cur.execute("SELECT gene_id FROM gene_sv_overlap"):
        sv_by_gene[gid] += 1

    n_sum = 0
    summary_rows = {}
    for gk, gid in gene_ids.items():
        pfx = prefix_of(gk)

        # ---- existence: liftoff + miniprot + sv ----
        # source role (the liftoff/miniprot reference) uses the directional
        # evidence directly; target role (any non-anchor founder) uses the
        # coordinate-overlap attribution built above.
        lif = liftoff_by_gene.get(gid) or liftoff_target.get(gid)
        mp = miniprot_by_gene.get(gid) or miniprot_target.get(gid)
        if lif and lif[0]:
            existence = "PRESENT"
            ex_basis = f"liftoff:mapped=1,coverage={lif[1]}"
        elif mp and (mp[0] or 0) >= min_prot_cov:
            existence = "PRESENT"
            ex_basis = f"miniprot:coverage={mp[0]:.3f}"
        elif mp:
            existence = "FOOTPRINT"
            ex_basis = f"miniprot:coverage={mp[0]:.3f}(<{min_prot_cov})"
        elif pfx in native_founders:
            existence = "PRESENT"
            ex_basis = f"native:{pfx}_annotation"
        else:
            existence = "CANDIDATE_ABSENT"
            ex_basis = "no liftoff/miniprot evidence"

        # ---- coding: miniprot coverage + frameshift + stop ----
        n_iso = n_iso_by_gene.get(gid, 0)
        mnr = max_nonrep_cov.get(gid)
        if mp:
            cov, ident, fs, stop = mp
            rep_intact = ((cov or 0) >= min_prot_cov and (fs or 0) <= max_fs
                          and (stop or 0) <= max_stop)
            if rep_intact:
                coding = "INTACT"
            else:
                coding = "DISRUPTED"
            coding_basis = (f"miniprot:coverage={cov:.3f};frameshift={fs};stop={stop}")
            # ⭐ bidirectional sentinel (design §3.4) — intactness-based, NOT
            #    raw coverage (coverage is length-normalized; see block above).
            if not rep_intact and nonrep_intact.get(gid):
                coding_basis += ";representativeness_questionable"
            if rep_intact and gid in max_nonrep_cov and not nonrep_intact.get(gid):
                coding_basis += ";nonrep_isoform_divergent"
        else:
            coding = "UNKNOWN"
            coding_basis = "no miniprot evidence"

        # ---- orthology: orthology_evidence + synteny + multi-copy ----
        ogs = ortho_by_gene.get(gid, set())
        has_syn = bool(synteny_by_gene.get(gid))
        # ⭐ R2 (design §3.3, decision D1): duplication is judged SOLELY on the
        #    REPRESENTATIVE isoform's OG, counting DISTINCT genes of the same
        #    founder. This is the user's explicit rule ("只统计 rep 异构体所在的
        #    OG，且按基因计数而非蛋白"). Genes whose rep isoform is in no OG
        #    (1,165 source genes) are NOT duplicated by this definition — they
        #    still receive a status (MODERATE/HIGH/UNRESOLVED), so they are not
        #    dropped. Target: AMBIGUOUS == 10,169.
        anchor_og = rep_og.get(gid)
        dup = (anchor_og is not None
               and len(og_founder_genes.get(anchor_og, {}).get(pfx, ())) > 1)
        if ogs and has_syn and not dup:
            orthology = "HIGH"
            orth_basis = f"orthogroup+MCScanX anchor; no duplication (OG={len(ogs)})"
        elif ogs and not dup:
            orthology = "MODERATE"
            orth_basis = f"orthogroup only; no duplication (OG={len(ogs)})"
        elif ogs and dup:
            orthology = "AMBIGUOUS"
            orth_basis = f"orthogroup with duplication (OG={len(ogs)})"
        elif has_syn:
            orthology = "MODERATE"
            orth_basis = "MCScanX anchor only"
        else:
            orthology = "UNRESOLVED"
            orth_basis = "no orthology/synteny evidence"

        # ---- structure: sv_evidence + gene_sv_overlap (v1: empty) ----
        if sv_by_gene.get(gid):
            structure = "CHANGED"
            struct_basis = f"gene_sv_overlap={sv_by_gene[gid]}"
        else:
            structure = "UNKNOWN"
            struct_basis = "no SV evidence (v1)"

        # ---- protein: protein_evidence identity + domain_status ----
        prows = protein_by_gene.get(gid, [])
        if prows:
            best_id = max((r[0] or 0) for r in prows)
            dom_changed = any(r[1] == "changed" for r in prows)
            if best_id >= pid_conserved and not dom_changed:
                protein = "CONSERVED"
            else:
                protein = "DIVERGED"
            prot_basis = (f"protein_evidence:identity={best_id:.3f};"
                          f"domain_changed={dom_changed}")
        else:
            protein = "UNKNOWN"
            prot_basis = "no protein evidence"

        # ---- regulation (v1 placeholder) ----
        regulation = "UNKNOWN"

        # ---- function: protein_status + domain ----
        if protein == "CONSERVED":
            function = "LIKELY_CONSERVED"
        elif protein == "DIVERGED":
            function = "CANDIDATE_DIVERGENCE"
        else:
            function = "UNKNOWN"

        # ---- overall confidence ----
        if (existence == "PRESENT" and coding == "INTACT"
                and orthology == "HIGH" and protein == "CONSERVED"):
            conf = "HIGH"
        elif existence in ("PRESENT", "FOOTPRINT") and (
                coding in ("INTACT", "DISRUPTED")
                or orthology in ("HIGH", "MODERATE")):
            conf = "MEDIUM"
        else:
            conf = "LOW"

        summary_rows[gk] = (existence, coding, orthology, structure, protein,
                            regulation, function, conf)
        cur.execute(
            "INSERT INTO evidence_summary(gene_key, existence_status, "
            "coding_status, orthology_status, structure_status, protein_status, "
            "regulation_status, function_status, overall_confidence, "
            "classification_version, updated_at, existence_basis, coding_basis, "
            "orthology_basis, protein_basis, n_isoforms, max_nonrep_cov) "
            "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
            (gk, existence, coding, orthology, structure, protein, regulation,
             function, conf, PIPELINE_VERSION, ts, ex_basis, coding_basis,
             orth_basis, prot_basis, n_iso, mnr))
        n_sum += 1
    log.info("  evidence_summary: %d rows", n_sum)

    # ---- Layer 3: gene_conclusion (derived from Layer 2) ----
    n_con = 0
    for gk, s in summary_rows.items():
        existence, coding, orthology, structure, protein = s[:5]
        if existence == "CANDIDATE_ABSENT":
            concl, cconf = "CANDIDATE_ABSENT", "MEDIUM"
            rationale = "no liftoff/miniprot evidence at the locus"
        elif coding == "DISRUPTED":
            concl, cconf = "CANDIDATE_DIVERGENCE", "MEDIUM"
            rationale = "coding disrupted (frameshift/premature stop)"
        elif protein == "DIVERGED":
            concl, cconf = "CANDIDATE_DIVERGENCE", "MEDIUM"
            rationale = "protein diverged (identity/domain change)"
        elif coding == "INTACT" and orthology == "HIGH" and protein == "CONSERVED":
            concl, cconf = "LIKELY_CONSERVED", "HIGH"
            rationale = "coding intact + ortholog HIGH + protein conserved"
        elif coding == "INTACT" and protein == "CONSERVED":
            concl, cconf = "LIKELY_CONSERVED", "MEDIUM"
            rationale = "coding intact + protein conserved"
        else:
            concl, cconf = "UNKNOWN", "LOW"
            rationale = "insufficient evidence"
        cur.execute(
            "INSERT INTO gene_conclusion(gene_key, conclusion, confidence, "
            "rationale, decided_by, created_at) VALUES (?,?,?,?,?,?)",
            (gk, concl, cconf, rationale, "step10_build_db", ts))
        n_con += 1
    log.info("  gene_conclusion: %d rows", n_con)

    # ⭐ R4: fail-closed invariant check before committing the build.
    assert_db_invariants(cur)
    log.info("  DB invariants: OK")

    con.commit()
    con.close()
    log.info("DB written: %s", db_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
