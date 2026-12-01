#!/usr/bin/env python3
"""
05b_conflict_classify.py — liftoff↔native overlapping-gene conflict classification.

Answers "WHY do the two annotations disagree?" rather than just reporting a
mapping rate. For every liftoff gene that overlaps a native gene (same strand,
overlap >= min_overlap_fraction), compute structural/sequence evidence and
assign one of six classes:

  A  boundary_shift        same gene, slightly different boundaries
  B  isoform_switch        same gene, different splice isoform chosen
  C  native_truncated      native model is defective: it swallowed several
                          reference genes (merge/nesting) or has no protein.
                          Structural evidence only — Pfam domain evidence is
                          NOT used (pfam_available=False in this run).
  D  liftoff_extended      liftoff model wrongly extended (miniprot contradicts)
  E  structural_divergence not the same gene (no miniprot, no synteny, low identity)
  F  assembly_related      N-rich / low-quality region, undecidable

⚠️ F-class caveat: n_frac (N content of the gene body) is 0 for EVERY pair on
both founders — zh11 has no N at all, and r9311's 20,600 N bases all sit in
intergenic gaps (0 of 41,156 genes touch one). F therefore also fires on
proximity to an assembly gap (n_gap_dist <= n_gap_flank), which is the quality
signal that actually exists in these assemblies.

Design: .trellis/tasks/12-01-liftoff-native-conflict-classify/design.md
PRD:    .trellis/tasks/12-01-liftoff-native-conflict-classify/prd.md

Outputs (work/05b_conflict/):
  {founder}.conflict_pairs.tsv   one row per overlapping pair
  conflict_summary.tsv           Category x Founder
  conflict_summary.md            human-readable report

Usage:
  python3 pipeline/scripts/05b_conflict_classify.py --founder zh11
  python3 pipeline/scripts/05b_conflict_classify.py --founder zh11 --founder r9311
"""
from __future__ import annotations

import argparse
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (  # noqa: E402
    alignment_identity, ensure_dir, load_config, parse_gff_attrs, resolve,
    setup_logging, target_keys,
)

log = setup_logging()

CLASS_NAMES = {
    "A": "boundary_shift",
    "B": "isoform_switch",
    "C": "native_truncated",
    "D": "liftoff_extended",
    "E": "structural_divergence",
    "F": "assembly_related",
}

PAIR_HEADER = [
    "founder", "liftoff_gene", "native_gene",
    "liftoff_seq", "liftoff_start", "liftoff_end", "liftoff_strand",
    "native_seq", "native_start", "native_end", "native_strand",
    "overlap_frac", "reciprocal_overlap",
    "boundary_delta_start", "boundary_delta_end",
    "liftoff_len", "native_len", "length_ratio",
    "liftoff_exons", "native_exons", "exon_count_delta",
    "cds_overlap_frac",
    "protein_identity", "identity_method", "miniprot_identity",
    "liftoff_prot_len", "native_prot_len", "protein_length_ratio",
    "liftoff_cds_span", "miniprot_span_overlap", "miniprot_span_len",
    "liftoff_cds_vs_miniprot_ratio",
    "miniprot_support", "miniprot_elsewhere", "miniprot_frameshifts",
    "miniprot_stops", "miniprot_n_hits", "syntenic", "ortholog_relation",
    "liftoff_pfam_n", "native_pfam_n", "pfam_domain_delta",
    "n_frac", "n_gap_dist",
    "conflict_class", "conflict_name", "reason",
]


# ---------------------------------------------------------------------------
# GFF parsing with structure (gene + exon + CDS aggregated)
# ---------------------------------------------------------------------------
def read_gff_structure(path: Path) -> dict:
    """gene_id -> dict(seq,start,end,strand,attrs,exons,cds,n_exons).

    ⚠️ exon/CDS are taken from the REPRESENTATIVE transcript only. Aggregating
    every isoform's exons into the gene inflates n_exons (a 3-isoform gene looks
    like it has 3x the exons) and would make almost every pair look like an
    isoform switch. Representative = longest protein; tie -> smallest isoform
    number; falls back to the first transcript when no protein is available.
    """
    genes: dict[str, dict] = {}
    tx_parent: dict[str, str] = {}          # transcript -> gene
    tx_order: dict[str, int] = {}           # transcript -> file order
    tx_exons: dict[str, list] = defaultdict(list)
    tx_cds: dict[str, list] = defaultdict(list)

    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            ftype = p[2]
            a = parse_gff_attrs(p[8])
            if ftype == "gene":
                gid = a.get("ID", "")
                if gid:
                    genes[gid] = dict(
                        seq=p[0], start=int(p[3]), end=int(p[4]),
                        strand=p[6], attrs=a, exons=[], cds=[], n_exons=0,
                        tx_list=[])
            elif ftype == "mRNA":
                tx = a.get("ID", "")
                if tx:
                    tx_parent[tx] = a.get("Parent", "")
                    tx_order[tx] = len(tx_order)
                    g = genes.get(a.get("Parent", ""))
                    if g is not None:
                        g["tx_list"].append(tx)
            elif ftype == "exon":
                tx = a.get("Parent", "")
                if tx:
                    tx_exons[tx].append((int(p[3]), int(p[4])))
            elif ftype == "CDS":
                tx = a.get("Parent", "")
                if tx:
                    tx_cds[tx].append((int(p[3]), int(p[4])))

    def iso_num(tx: str) -> int:
        tail = tx.rsplit(".", 1)[-1]
        try:
            return int(tail)
        except ValueError:
            return 0

    for gid, g in genes.items():
        txs = g.pop("tx_list", [])
        if not txs:
            continue
        # representative transcript: longest CDS span, tie -> smallest isoform no.
        def cds_span(tx: str) -> int:
            return span_len(tx_cds.get(tx, []))
        rep = min(txs, key=lambda t: (-cds_span(t), iso_num(t), tx_order.get(t, 0)))
        g["rep_tx"] = rep
        g["exons"] = sorted(tx_exons.get(rep, []))
        g["cds"] = sorted(tx_cds.get(rep, []))
        g["n_exons"] = len(g["exons"])
        g["n_tx"] = len(txs)
    return genes


def read_gene_coords(path: Path) -> dict:
    """gene_id -> (seq,start,end,strand) — gene rows only (fast path)."""
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "gene":
                continue
            a = parse_gff_attrs(p[8])
            gid = a.get("ID", "")
            if gid:
                out[gid] = (p[0], int(p[3]), int(p[4]), p[6])
    return out


# ---------------------------------------------------------------------------
# Interval helpers
# ---------------------------------------------------------------------------
def interval_overlap(a, b) -> int:
    s = max(a[0], b[0]); e = min(a[1], b[1])
    return e - s + 1 if e >= s else 0


def span_len(intervals) -> int:
    """Sum of interval lengths (exonic bases only — NOT genomic span)."""
    return sum(e - s + 1 for s, e in intervals)


def genomic_span(intervals) -> int:
    """Genomic span from first start to last end (INCLUDES introns).

    ⚠️ Do not use span_len() for comparing against miniprot's PAF tstart/tend:
    PAF coordinates are genomic (introns included), so an exonic sum would be
    roughly half the PAF span and make every gene look "shorter than miniprot".
    """
    if not intervals:
        return 0
    return max(e for _, e in intervals) - min(s for s, _ in intervals) + 1


def overlap_frac(a, b) -> float:
    """Overlap / shorter interval (matches 05_enriched semantics)."""
    ov = interval_overlap(a, b)
    if ov <= 0:
        return 0.0
    shorter = min(a[1] - a[0] + 1, b[1] - b[0] + 1)
    return ov / shorter if shorter else 0.0


def reciprocal_overlap(a, b) -> float:
    """min(overlap/len(a), overlap/len(b)) — the honest "same locus" measure.

    ⚠️ overlap_frac() divides by the SHORTER interval, so a small gene nested
    inside a large one scores 1.0. That makes one big native gene collect every
    small liftoff gene inside it (observed: 13 liftoff genes -> 1 native gene).
    Those are GENE_MODEL_MERGE events, not boundary shifts, and must not be
    classified as A.
    """
    ov = interval_overlap(a, b)
    if ov <= 0:
        return 0.0
    la = a[1] - a[0] + 1
    lb = b[1] - b[0] + 1
    if not la or not lb:
        return 0.0
    return min(ov / la, ov / lb)


def cds_overlap_frac(a_cds, b_cds) -> float:
    """Total CDS intersection / shorter CDS total."""
    if not a_cds or not b_cds:
        return 0.0
    inter = sum(interval_overlap(x, y) for x in a_cds for y in b_cds)
    shorter = min(span_len(a_cds), span_len(b_cds))
    return inter / shorter if shorter else 0.0


# ---------------------------------------------------------------------------
# Sequence loading
# ---------------------------------------------------------------------------
def read_fasta(path: Path) -> dict:
    """id -> sequence (first token of header)."""
    seqs = {}
    name = None
    buf = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def representative_proteins(struct: dict, pep: dict) -> dict:
    """gene_id -> (representative_transcript_id, protein_sequence).

    Reuses the representative transcript already chosen by read_gff_structure,
    so exon counts and protein lengths always describe the SAME isoform.

    NOTE: the liftoff GFF keeps the REFERENCE namespace (nipT2T_G*), so its
    proteins must come from nipT2T.pep.fa, not {founder}.pep.fa.
    """
    out = {}
    for gid, g in struct.items():
        tx = g.get("rep_tx", "")
        if tx and tx in pep:
            out[gid] = (tx, pep[tx])
    return out


# ---------------------------------------------------------------------------
# Evidence loaders
# ---------------------------------------------------------------------------
def load_miniprot(path: Path) -> dict:
    """query_protein -> best independent placement on the target genome.

    Parses the `##PAF` records that miniprot emits alongside its GFF body.
    ⚠️ Do NOT use the GFF `Identity=` attribute as "support": the miniprot query
    IS the reference protein, so it trivially matches itself. What carries
    information is WHERE miniprot independently places that protein — that span
    can be compared against the liftoff gene span.

    Returns: qname -> dict(tname, tstart, tend, qlen, qstart, qend,
                           nmatch, alnlen, identity, score, frameshifts, stops,
                           n_hits)
    """
    best: dict[str, dict] = {}
    n_hits: Counter = Counter()
    if not path.exists():
        return best
    with open(path) as fh:
        for line in fh:
            if not line.startswith("##PAF"):
                continue
            # miniprot prefixes the PAF body with a literal "##PAF" field,
            # so the real PAF columns start at index 1.
            p = line.rstrip("\n").split("\t")[1:]
            if len(p) < 12:
                continue
            try:
                rec = dict(
                    qname=p[0], qlen=int(p[1]), qstart=int(p[2]), qend=int(p[3]),
                    strand=p[4], tname=p[5], tlen=int(p[6]),
                    tstart=int(p[7]), tend=int(p[8]),
                    nmatch=int(p[9]), alnlen=int(p[10]), mapq=int(p[11]),
                )
            except ValueError:
                continue
            # ⚠️ PAF tags are "TAG:TYPE:VALUE" (e.g. "AS:i:3398"). Splitting
            # with maxsplit=1 yields key "AS", so a lookup of "AS:i" silently
            # returns the default — that is why score/frameshifts/stops were all
            # 0 in every row. Split into exactly 3 parts and key on the tag name.
            tags = {}
            for t in p[12:]:
                parts = t.split(":", 2)
                if len(parts) == 3:
                    tags[parts[0]] = parts[2]
            rec["score"] = int(tags.get("AS", 0))
            rec["frameshifts"] = int(tags.get("fs", 0))
            rec["stops"] = int(tags.get("st", 0))
            rec["identity"] = (rec["nmatch"] / rec["alnlen"]
                               if rec["alnlen"] else 0.0)
            # ⚠️ Keep the BEST-scoring placement, not the first one in the file.
            # miniprot emits one PAF record per placement and file order is NOT
            # score order (389 of 3,589 multi-hit queries differ), so "first
            # wins" silently picked an arbitrary secondary hit.
            n_hits[rec["qname"]] += 1
            prev = best.get(rec["qname"])
            if prev is None or rec["score"] > prev["score"]:
                best[rec["qname"]] = rec
    for q, r in best.items():
        r["n_hits"] = n_hits[q]
    return best


def load_synteny(path: Path) -> set:
    """Set of frozenset({gene_a, gene_b}) from a MCScanX collinearity file."""
    pairs = set()
    if not path.exists():
        return pairs
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            # columns: "  0-  0:"  geneA  geneB  evalue
            a, b = p[1].strip(), p[2].strip()
            if a and b:
                pairs.add(frozenset((a, b)))
    return pairs


def load_orthologs(ortho_dir: Path, founder: str, ref: str) -> dict:
    """native_gene -> relation type (1:1 / 1:many / many:1 / many:many) vs ref.

    Keyed on the NATIVE gene (zh11_G*), because the liftoff gene already IS a
    copy of a reference gene (nipT2T_G*) — its ortholog relation is trivially
    1:1 and carries no information. What matters is whether the native gene has
    a clean 1:1 ortholog in the reference.
    """
    rel = {}
    if not ortho_dir.exists():
        return rel
    # OrthoFinder layout: <run>/Results_*/Orthologs/Orthologs_{founder}/*.tsv
    cand = list(ortho_dir.glob(
        f"Results_*/Orthologs/Orthologs_{founder}/{founder}__v__{ref}*.tsv"))
    if not cand:
        cand = list(ortho_dir.glob(
            f"Results_*/Orthologs/Orthologs_{founder}/*.tsv"))
    if not cand:
        cand = list(ortho_dir.glob(f"Orthologs_{founder}/*.tsv"))
    if not cand:
        return rel
    path = cand[0]
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if len(header) < 3:
            return rel
        # columns: Orthogroup, <founder>, <ref>
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            mine = [x.strip() for x in p[1].split(",") if x.strip()]
            other = [x.strip() for x in p[2].split(",") if x.strip()]
            if not mine or not other:
                continue
            if len(mine) == 1 and len(other) == 1:
                t = "1:1"
            elif len(mine) == 1:
                t = "1:many"
            elif len(other) == 1:
                t = "many:1"
            else:
                t = "many:many"
            for g in mine:
                gene = g.rsplit(".", 1)[0]
                rel[gene] = t
    return rel


def load_pfam(path: Path) -> dict:
    """protein_id -> number of distinct Pfam domains."""
    counts = defaultdict(set)
    if not path.exists():
        return {}
    with open(path) as fh:
        header = fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            counts[p[0]].add(p[1])
    return {k: len(v) for k, v in counts.items()}


def load_genome(path: Path) -> dict:
    """seqid -> sequence (uppercase)."""
    return {k: v.upper() for k, v in read_fasta(path).items()}


def build_gap_index(genome: dict) -> dict:
    """seqid -> sorted [(start, end)] of N runs, 1-based closed.

    ⚠️ n_frac ALONE CANNOT DRIVE THE F CLASS on these assemblies. Measured:
      zh11  : 0 N bases in the whole genome
      r9311 : 20,600 N bases, all in intergenic gaps -> 0 of 41,156 genes
              overlap an N run
    So a pure "N content of the gene body" test is structurally guaranteed to
    return 0 for every pair. Proximity to an assembly gap is the quality signal
    that actually exists, so it is computed alongside n_frac.
    """
    idx = {}
    for seq, s in genome.items():
        runs = []
        i, n = 0, len(s)
        while i < n:
            if s[i] == "N":
                j = i
                while j < n and s[j] == "N":
                    j += 1
                runs.append((i + 1, j))     # 0-based slice -> 1-based closed
                i = j
            else:
                i += 1
        if runs:
            idx[seq] = runs
    return idx


def n_fraction(genome: dict, seq: str, start: int, end: int) -> float:
    s = genome.get(seq)
    if not s:
        return 0.0
    sub = s[start - 1:end]
    if not sub:
        return 0.0
    return sub.count("N") / len(sub)


def gap_distance(gap_index: dict, seq: str, start: int, end: int) -> int:
    """bp from [start,end] to the nearest N run; 0 when the gene overlaps one.

    Returns -1 when the sequence carries no N runs at all — that is "no
    evidence", which must NOT be confused with "far from a gap" (a large
    positive distance).
    """
    runs = gap_index.get(seq)
    if not runs:
        return -1
    best = None
    for rs, re_ in runs:
        if end >= rs and start <= re_:
            return 0
        d = rs - end if rs > end else start - re_
        if best is None or d < best:
            best = d
    return best if best is not None else -1


# ---------------------------------------------------------------------------
# Classification
# ---------------------------------------------------------------------------
def classify(m: dict, T: dict, pfam_available: bool) -> tuple[str, str]:
    """Return (class, reason). Priority F -> E -> C -> D -> B -> A.

    Evidence semantics:
      protein_identity   liftoff protein vs native protein (the actual
                         "is this the same gene?" test)
      miniprot_support   miniprot independently places this protein at the SAME
                         locus as the liftoff gene (span overlap >= 0.50)
      miniprot_elsewhere miniprot has a hit for this protein, but somewhere else
      liftoff_cds_vs_miniprot_ratio
                         liftoff CDS genomic span / miniprot's own span
                         (CDS vs CDS — gene span would include UTRs and inflate it)
    """
    if m["n_frac"] > T["n_frac_max"]:
        return "F", f"n_frac={m['n_frac']:.3f}>{T['n_frac_max']}"
    # Assembly-quality fallback: the gene sits on / next to an N gap. Needed
    # because n_frac is 0 for every pair on both founders (see build_gap_index).
    if 0 <= m["n_gap_dist"] <= T["n_gap_flank"]:
        return "F", f"gap_dist={m['n_gap_dist']}bp<={T['n_gap_flank']}"

    # --- merge / nesting: the two models barely cover each other -------------
    # Which side is the defective one decides the class:
    #   liftoff nested inside a much larger native gene
    #       -> the native model swallowed several reference genes (annotation
    #          defect, e.g. ZH01G00010: 38 kb, 16 exons, only 2 CDS, 70 aa)
    #       -> C (native truncated / defective)
    #   liftoff much larger than the native gene
    #       -> liftoff over-extended its model -> D
    if m["reciprocal_overlap"] < T["min_overlap_fraction"]:
        if m["liftoff_len"] <= m["native_len"]:
            return "C", (f"native_merged: liftoff {m['liftoff_len']}bp nested in "
                         f"native {m['native_len']}bp, "
                         f"recip={m['reciprocal_overlap']:.3f}")
        return "D", (f"liftoff_extended: liftoff {m['liftoff_len']}bp vs native "
                     f"{m['native_len']}bp, "
                     f"recip={m['reciprocal_overlap']:.3f}")

    # E: nothing corroborates this locus as the same gene.
    # ⚠️ miniprot_support is NOT usable here: miniprot's query IS the reference
    # protein, so it always lands back on the liftoff locus (~98% true). The
    # discriminating evidence is liftoff-protein vs native-protein identity.
    # ⚠️ Require BOTH proteins: identity 0 from a missing protein is "unknown",
    # not "different gene".
    have_both_prot = m["liftoff_prot_len"] > 0 and m["native_prot_len"] > 0
    if have_both_prot and m["protein_identity"] < T["identity_min"] \
            and not m["syntenic"]:
        return "E", (f"identity={m['protein_identity']:.3f}"
                     f"<{T['identity_min']},no_synteny")

    # C: native model has no protein at all, or is shorter AND loses a Pfam domain
    if m["liftoff_prot_len"] > 0 and m["native_prot_len"] == 0:
        return "C", "native_has_no_protein"
    if pfam_available and have_both_prot and m["pfam_domain_delta"] > 0 \
            and m["protein_length_ratio"] < T["native_short_ratio"]:
        return "C", (f"domain_delta={m['pfam_domain_delta']},"
                     f"len_ratio={m['protein_length_ratio']:.3f}"
                     f"<{T['native_short_ratio']}")

    # D: miniprot agrees on the locus but liftoff's CDS genomic span is longer
    if m["miniprot_support"] \
            and m["liftoff_cds_vs_miniprot_ratio"] > T["liftoff_long_ratio"]:
        return "D", (f"miniprot_ok,"
                     f"cds/miniprot={m['liftoff_cds_vs_miniprot_ratio']:.3f}"
                     f">{T['liftoff_long_ratio']}")

    # B: same gene, different exon composition
    if (m["exon_count_delta"] != 0
            and m["protein_identity"] >= T["identity_high"]
            and m["cds_overlap_frac"] >= T["cds_overlap_min"]):
        return "B", (f"exon_delta={m['exon_count_delta']},"
                     f"identity={m['protein_identity']:.3f}"
                     f">={T['identity_high']},"
                     f"cds_overlap={m['cds_overlap_frac']:.3f}")

    return "A", (f"boundary_delta={m['boundary_delta_start']}/"
                 f"{m['boundary_delta_end']}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def process_founder(cfg: dict, founder: str, ref: str) -> dict:
    cc = cfg["conflict_classify"]
    T = cc["thresholds"]
    work = resolve(cfg, cfg["steps"]["normalize"]["outdir"]).parent
    outdir = ensure_dir(resolve(cfg, cc["outdir"]))
    pfam_dir = resolve(cfg, cc["pfam_dir"])

    liftoff_gff = work / "02_liftoff" / f"{founder}.liftoff.raw.gff3"
    native_gff = work / "01_norm" / f"{founder}.gff3"
    pep_path = work / "01_norm" / f"{founder}.pep.fa"
    ref_pep_path = work / "01_norm" / f"{ref}.pep.fa"
    fasta_path = work / "01_norm" / f"{founder}.fasta"
    miniprot_path = work / "03_miniprot" / f"{founder}.cds_mapped.gff3"
    synteny_path = work / "06_mcscanx" / f"{founder}_vs_{ref}" / "combined.collinearity"
    ortho_dir = work / "07_orthofinder" / "of3_run"
    pfam_path = pfam_dir / f"{founder}.pfam.tsv"

    for p in (liftoff_gff, native_gff, pep_path, ref_pep_path):
        if not p.exists():
            log.error("missing required input: %s", p)
            return {}

    log.info("=== founder %s ===", founder)
    log.info("liftoff: %s", liftoff_gff)
    log.info("native : %s", native_gff)

    lift = read_gff_structure(liftoff_gff)
    nat = read_gff_structure(native_gff)
    log.info("liftoff genes=%d native genes=%d", len(lift), len(nat))

    # liftoff GFF keeps the REFERENCE namespace (nipT2T_G*)
    ref_pep = read_fasta(ref_pep_path)
    pep = read_fasta(pep_path)
    lift_prot = representative_proteins(lift, ref_pep)
    nat_prot = representative_proteins(nat, pep)
    log.info("representative proteins: liftoff=%d native=%d",
             len(lift_prot), len(nat_prot))

    miniprot = load_miniprot(miniprot_path)
    synteny = load_synteny(synteny_path)
    ortho = load_orthologs(ortho_dir, founder, ref)
    pfam = load_pfam(pfam_path)
    pfam_available = bool(pfam)
    log.info("miniprot=%d synteny_pairs=%d orthologs=%d pfam_proteins=%d (%s)",
             len(miniprot), len(synteny), len(ortho), len(pfam),
             "available" if pfam_available else "UNAVAILABLE")

    genome = load_genome(fasta_path) if fasta_path.exists() else {}
    gap_index = build_gap_index(genome) if genome else {}
    if not genome:
        log.warning("genome FASTA missing -> n_frac/n_gap_dist will be 0 "
                    "(F class disabled)")
    else:
        log.info("genome: %d seqs, %d seqs with N gaps",
                 len(genome), len(gap_index))

    # ---- build native index ----
    nat_by_seq = defaultdict(list)
    for gid, g in nat.items():
        nat_by_seq[g["seq"]].append((g["start"], g["end"], g["strand"], gid))

    # ---- pair each liftoff gene with its best native overlap ----
    rows = []
    class_counter = Counter()
    for lgid, L in lift.items():
        hits = []
        for (ns, ne, nst, ngid) in nat_by_seq.get(L["seq"], []):
            if nst != L["strand"]:
                continue
            f = overlap_frac((L["start"], L["end"]), (ns, ne))
            if f >= T["min_overlap_fraction"]:
                hits.append((f, ngid))
        if not hits:
            continue
        # best overlap; deterministic tie-break by gene id (fixes 05's break bug)
        hits.sort(key=lambda x: (-x[0], x[1]))
        ovf, ngid = hits[0]
        N = nat[ngid]

        l_len = L["end"] - L["start"] + 1
        n_len = N["end"] - N["start"] + 1
        l_tx, l_seq = lift_prot.get(lgid, ("", ""))
        n_tx, n_seq = nat_prot.get(ngid, ("", ""))
        l_plen = len(l_seq)
        n_plen = len(n_seq)
        pl_ratio = (l_plen / n_plen) if n_plen else 0.0

        # --- protein identity: liftoff vs native (the same-gene test) --------
        # ⚠️ miniprot's own Identity= is a self-match (query IS the reference
        # protein) and is ~1.0 for everything — it cannot discriminate. Keep it
        # as a separate column, but never use it as protein_identity.
        mp = miniprot.get(l_tx) or miniprot.get(n_tx)
        mp_ident = mp["identity"] if mp is not None else 0.0
        if l_plen and n_plen:
            ident, ident_method = alignment_identity(l_seq, n_seq), "parasail_nw"
        else:
            ident, ident_method = 0.0, "none"

        # --- miniprot as INDEPENDENT evidence -------------------------------
        # Does miniprot place this protein at the same locus as the liftoff gene?
        mp_span_ov = 0.0
        mp_span_len = 0
        cds_vs_mp = 0.0
        mp_support = 0
        mp_elsewhere = 0
        mp_fs = mp_st = 0
        l_cds_span = genomic_span(L["cds"])
        if mp is not None:
            mp_fs, mp_st = mp["frameshifts"], mp["stops"]
            if mp["tname"] == L["seq"]:
                mp_span_len = mp["tend"] - mp["tstart"] + 1
                mp_span_ov = overlap_frac((L["start"], L["end"]),
                                          (mp["tstart"], mp["tend"]))
                # CDS vs CDS: gene span includes UTRs and would inflate the ratio
                if mp_span_len and l_cds_span:
                    cds_vs_mp = l_cds_span / mp_span_len
                mp_support = int(mp_span_ov >= T["min_overlap_fraction"])
                mp_elsewhere = int(not mp_support)
            else:
                mp_elsewhere = 1

        l_pfam = pfam.get(l_tx, 0)
        n_pfam = pfam.get(n_tx, 0)

        n_frac_v = (round(n_fraction(genome, L["seq"], L["start"], L["end"]), 4)
                    if genome else 0.0)
        gap_d = (gap_distance(gap_index, L["seq"], L["start"], L["end"])
                 if gap_index else -1)

        m = dict(
            founder=founder,
            liftoff_gene=lgid, native_gene=ngid,
            liftoff_seq=L["seq"], liftoff_start=L["start"],
            liftoff_end=L["end"], liftoff_strand=L["strand"],
            native_seq=N["seq"], native_start=N["start"],
            native_end=N["end"], native_strand=N["strand"],
            overlap_frac=round(ovf, 4),
            reciprocal_overlap=round(reciprocal_overlap(
                (L["start"], L["end"]), (N["start"], N["end"])), 4),
            boundary_delta_start=abs(L["start"] - N["start"]),
            boundary_delta_end=abs(L["end"] - N["end"]),
            liftoff_len=l_len, native_len=n_len,
            length_ratio=round(l_len / n_len, 4) if n_len else 0.0,
            liftoff_exons=L["n_exons"], native_exons=N["n_exons"],
            exon_count_delta=L["n_exons"] - N["n_exons"],
            cds_overlap_frac=round(cds_overlap_frac(L["cds"], N["cds"]), 4),
            protein_identity=round(ident, 4), identity_method=ident_method,
            miniprot_identity=round(mp_ident, 4),
            liftoff_prot_len=l_plen, native_prot_len=n_plen,
            protein_length_ratio=round(pl_ratio, 4),
            liftoff_cds_span=l_cds_span,
            miniprot_span_overlap=round(mp_span_ov, 4),
            miniprot_span_len=mp_span_len,
            liftoff_cds_vs_miniprot_ratio=round(cds_vs_mp, 4),
            miniprot_support=mp_support,
            miniprot_elsewhere=mp_elsewhere,
            miniprot_frameshifts=mp_fs,
            miniprot_stops=mp_st,
            miniprot_n_hits=mp["n_hits"] if mp is not None else 0,
            syntenic=int(frozenset((lgid, ngid)) in synteny),
            ortholog_relation=ortho.get(ngid, ""),
            liftoff_pfam_n=l_pfam, native_pfam_n=n_pfam,
            pfam_domain_delta=l_pfam - n_pfam,
            n_frac=n_frac_v,
            n_gap_dist=gap_d,
        )
        cls, reason = classify(m, T, pfam_available)
        if not pfam_available and cls != "C":
            reason += ";pfam_unavailable"
        m["conflict_class"] = cls
        m["conflict_name"] = CLASS_NAMES[cls]
        m["reason"] = reason
        rows.append(m)
        class_counter[cls] += 1

    rows.sort(key=lambda r: (r["liftoff_gene"], r["native_gene"]))

    out_tsv = outdir / f"{founder}.conflict_pairs.tsv"
    with open(out_tsv, "w") as fh:
        fh.write("\t".join(PAIR_HEADER) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(h, "")) for h in PAIR_HEADER) + "\n")
    log.info("wrote %s (%d pairs)", out_tsv, len(rows))
    log.info("classes: %s", dict(sorted(class_counter.items())))

    return dict(founder=founder, n_pairs=len(rows),
                classes=class_counter, pfam_available=pfam_available,
                n_liftoff=len(lift), n_native=len(nat))


def write_summary(outdir: Path, results: list[dict]) -> None:
    founders = [r["founder"] for r in results]
    tsv = outdir / "conflict_summary.tsv"
    with open(tsv, "w") as fh:
        fh.write("Category\t" + "\t".join(founders) + "\n")
        for cls in "ABCDEF":
            name = CLASS_NAMES[cls]
            vals = [str(r["classes"].get(cls, 0)) for r in results]
            fh.write(f"{cls} {name}\t" + "\t".join(vals) + "\n")
        fh.write("TOTAL\t" + "\t".join(str(r["n_pairs"]) for r in results) + "\n")

    md = outdir / "conflict_summary.md"
    with open(md, "w") as fh:
        fh.write("# liftoff↔native 冲突分类汇总\n\n")
        fh.write("## 六类定义\n\n")
        defs = {
            "A": "边界微调 — 同一基因，边界定义不同",
            "B": "isoform 差异 — 同一基因但选了不同剪接体",
            "C": "native 缺失外显子 — native 模型缺陷（吞并多个基因 / 无蛋白）；结构证据，未用 Pfam",
            "D": "liftoff 过度延伸 — liftoff 模型被错误拉长（miniprot 反驳）",
            "E": "真实结构变异 — 不再是同一基因",
            "F": "assembly 问题 — N 富集/低质量区，无法判断",
        }
        for k in "ABCDEF":
            fh.write(f"- **{k}** {defs[k]}\n")
        fh.write("\n> **F 类说明**：`n_frac`（基因区间 N 占比）在两个 founder 上恒为 0"
                 "（zh11 全基因组无 N；r9311 的 20,600 个 N 全在基因间区，"
                 "41,156 个基因无一重叠）。因此 F 类同时接受「距最近 N gap ≤ "
                 "`n_gap_flank`」作为 assembly 质量信号。\n")
        fh.write("\n## 数量\n\n")
        fh.write("| Category | " + " | ".join(founders) + " |\n")
        fh.write("|---|" + "---|" * len(founders) + "\n")
        for cls in "ABCDEF":
            vals = [str(r["classes"].get(cls, 0)) for r in results]
            fh.write(f"| {cls} {CLASS_NAMES[cls]} | " + " | ".join(vals) + " |\n")
        fh.write("| **TOTAL** | " + " | ".join(str(r["n_pairs"]) for r in results) + " |\n")
        fh.write("\n## 输入规模\n\n")
        fh.write("| founder | liftoff genes | native genes | overlapping pairs | Pfam |\n")
        fh.write("|---|---|---|---|---|\n")
        for r in results:
            fh.write(f"| {r['founder']} | {r['n_liftoff']:,} | {r['n_native']:,} | "
                     f"{r['n_pairs']:,} | "
                     f"{'available' if r['pfam_available'] else 'UNAVAILABLE'} |\n")
    log.info("wrote %s and %s", tsv, md)


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC 05b conflict classify")
    ap.add_argument("--config", default=None)
    ap.add_argument("--founder", action="append", default=None,
                    help="founder key (repeatable); default: all targets")
    args = ap.parse_args()

    cfg = load_config(args.config)
    cc = cfg["conflict_classify"]
    if not cc.get("enabled", True):
        log.info("conflict_classify disabled in config")
        return 0

    ref = cfg["steps"]["liftoff"]["reference"]
    founders = args.founder or target_keys(cfg)
    outdir = ensure_dir(resolve(cfg, cc["outdir"]))

    results = []
    for f in founders:
        r = process_founder(cfg, f, ref)
        if r:
            results.append(r)

    if results:
        write_summary(outdir, results)
    return 0


if __name__ == "__main__":
    sys.exit(main())
