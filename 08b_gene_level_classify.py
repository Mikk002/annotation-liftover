#!/usr/bin/env python3
"""
Step 08b — Gene-level 1:1 / PAV / CNV + synteny + ortholog/paralog classification.

Consumes the OrthoFinder **v3** run (pairwise orthologs + duplication events +
orthogroups) together with MCScanX collinearity and the normalized GFFs, and
emits a gene-level classification table for the three founders
(nipT2T / r9311 / zh11).

This is a NEW, standalone step. It does NOT modify `08_integrate.py` (which
reads the 2.5.5 orthogroups-only run and conflates orthologs with paralogs).

Evidence combined per gene pair:
  * relationship type  1:1 / 1:many / many:1 / many:many   (pairwise orthologs)
  * PAV                core / dispensable / unassigned + missing species
                       (orthogroup counts; `unassigned` = gene is in no
                       orthogroup, so presence/absence is undecidable)
  * CNV                copy number + single / multi / unassigned
  * synteny            collinear block id                   (MCScanX)
  * ortholog/paralog   from v3 duplication events           (Duplications.tsv)
  * native IDs + coords from the normalized GFF (`orig_ID=`)

⚠️ `unassigned` ≠ `dispensable`. `dispensable` means the gene family exists but
at least one species has zero copies (a real presence/absence event).
`unassigned` means the gene was never clustered into any orthogroup, so PAV/CNV
cannot be judged. The `unassigned_reason` column separates the two causes:
`no_orthogroup` (protein exists, OrthoFinder did not cluster it) vs
`no_protein_sequence` (no protein at all — gffread dropped it for internal stop
codons). See `pipeline/reports/08b_unassigned_provenance.md`.

Outputs (work/08b_gene_level/):
  ortholog_pairs.tsv    one row per ortholog pair per species pair
  gene_summary.tsv      one row per gene (all species); 16 columns
  classify_summary.txt  counts + QC

Usage:
  python3 pipeline/scripts/08b_gene_level_classify.py --config pipeline/config.yaml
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

# Expected OG-level totals from Orthogroups.GeneCount.tsv (v3 run, for QC).
EXPECTED_OG_1TO1 = 20259
EXPECTED_OG_PAV = 14244
EXPECTED_OG_CNV = 8351

_ISO_SUFFIX = re.compile(r"\.\d+$")


def _gene_of(transcript_id: str) -> str:
    """Strip the isoform suffix: `nipT2T_G000122.1` -> `nipT2T_G000122`.

    ⚠️ OrthoFinder outputs use TRANSCRIPT IDs (`{gene}.{iso}`), while the
    normalized GFF gene rows and MCScanX collinearity use GENE IDs. Normalize
    everything to gene IDs so joins work.
    """
    return _ISO_SUFFIX.sub("", transcript_id.strip())


# ---------------------------------------------------------------------------
# Loaders
# ---------------------------------------------------------------------------
def load_pairwise_orthologs(path: Path) -> list[tuple[str, str, str]]:
    """Parse an OrthoFinder v3 pairwise ortholog file.

    Format: header `Orthogroup\\t{a}\\t{b}`; each data row has a comma-separated
    list of genes of `a` in col 2 and of `b` in col 3. **Both** columns may hold
    multiple genes (many-to-many). IDs are transcript IDs -> normalized to gene
    IDs.

    Returns a list of (orthogroup, gene_a, gene_b).
    """
    out: list[tuple[str, str, str]] = []
    if not path.exists():
        log.warning("pairwise ortholog file missing: %s", path)
        return out
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if len(header) < 3:
            return out
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            og = p[0].strip()
            genes_a = [_gene_of(g) for g in p[1].split(",") if g.strip()]
            genes_b = [_gene_of(g) for g in p[2].split(",") if g.strip()]
            for a in genes_a:
                for b in genes_b:
                    out.append((og, a, b))
    return out


def load_og_counts(path: Path) -> dict[str, dict[str, int]]:
    """Parse Orthogroups.GeneCount.tsv -> {og: {species: count}}."""
    out: dict[str, dict[str, int]] = {}
    if not path.exists():
        log.warning("gene-count file missing: %s", path)
        return out
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        species = header[1:-1]  # drop 'Orthogroup' and trailing 'Total'
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 2:
                continue
            og = p[0].strip()
            counts = {}
            for i, sp in enumerate(species):
                try:
                    counts[sp] = int(p[i + 1])
                except (IndexError, ValueError):
                    counts[sp] = 0
            out[og] = counts
    return out


def load_gene_to_og(path: Path) -> dict[str, str]:
    """Parse Orthogroups.tsv -> {gene: orthogroup} (transcript IDs -> gene IDs)."""
    out: dict[str, str] = {}
    if not path.exists():
        log.warning("orthogroups file missing: %s", path)
        return out
    with open(path) as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if not p:
                continue
            og = p[0].strip()
            for cell in p[1:]:
                for g in cell.split(","):
                    g = g.strip()
                    if g:
                        out[_gene_of(g)] = og
    return out


def load_duplications(path: Path, species: list[str]) -> set[str]:
    """Parse Duplications.tsv -> set of paralog gene IDs (normalized).

    ⚠️ Gene IDs in this file carry a DOUBLED species prefix
    (`nipT2T_nipT2T_G041029.1`). Strip one leading `{sp}_` AND the isoform
    suffix so they match the normalized gene IDs used everywhere else.
    """
    out: set[str] = set()
    if not path.exists():
        log.warning("duplications file missing: %s", path)
        return out
    prefixes = tuple(f"{sp}_" for sp in species)
    with open(path) as fh:
        fh.readline()  # header
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 7:
                continue
            for cell in (p[5], p[6]):
                for g in cell.split(","):
                    g = g.strip()
                    if not g:
                        continue
                    if g.startswith(prefixes):
                        g = g.split("_", 1)[1]
                    out.add(_gene_of(g))
    return out


def load_collinearity(outdir: Path) -> dict[frozenset, str]:
    """Parse all `*/combined.collinearity` -> {frozenset({a,b}): block_id}.

    Mirrors `08_integrate.py::load_mcscanx_pairs` (TAB-separated data rows).
    """
    out: dict[frozenset, str] = {}
    for run in sorted(outdir.glob("*/combined.collinearity")):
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
                    out[frozenset((p[1], p[2]))] = f"{run.parent.name}:{block}"
    return out


def load_gene_coords(gff: Path) -> dict[str, tuple[str, str, str, str, str]]:
    """Parse gene rows of a normalized GFF -> {gene: (chr,start,end,strand,native)}.

    Native ID comes from the `orig_ID=` attribute (fallback `Name=`).
    """
    out: dict[str, tuple[str, str, str, str, str]] = {}
    if not gff.exists():
        log.warning("GFF missing: %s", gff)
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
            if not gid:
                continue
            native = attrs.get("orig_ID") or attrs.get("Name") or ""
            out[gid] = (p[0], p[3], p[4], p[6], native)
    return out


def load_id_map(path: Path) -> dict[str, str]:
    """Parse id_maps/{sp}_gene_map.tsv -> {normalized_gene: native_gene}.

    Kept as a fallback helper; native IDs are normally read from the GFF
    `orig_ID=` attribute (see `load_gene_coords`).
    """
    out: dict[str, str] = {}
    if not path.exists():
        return out
    with open(path) as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2:
                out[p[1]] = p[0]
    return out


# ---------------------------------------------------------------------------
# Classification
# ---------------------------------------------------------------------------
def classify_relationship(pairs: list[tuple[str, str, str]]) -> dict[tuple[str, str], str]:
    """Return {(gene_a, gene_b): relationship} for one species pair."""
    deg_a: dict[str, set[str]] = defaultdict(set)
    deg_b: dict[str, set[str]] = defaultdict(set)
    for _og, a, b in pairs:
        deg_a[a].add(b)
        deg_b[b].add(a)
    rel: dict[tuple[str, str], str] = {}
    for _og, a, b in pairs:
        na, nb = len(deg_a[a]), len(deg_b[b])
        if na == 1 and nb == 1:
            r = "1:1"
        elif na == 1 and nb > 1:
            r = "1:many"
        elif na > 1 and nb == 1:
            r = "many:1"
        else:
            r = "many:many"
        rel[(a, b)] = r
    return rel


def og_annotation(
    og: str,
    counts: dict[str, dict[str, int]],
    species: list[str],
) -> tuple[str, str, dict[str, int]]:
    """Return (pav, missing_species, counts) for an orthogroup."""
    c = counts.get(og, {sp: 0 for sp in species})
    present = [sp for sp in species if c.get(sp, 0) > 0]
    pav = "core" if len(present) == len(species) else "dispensable"
    missing = ",".join(sp for sp in species if c.get(sp, 0) == 0)
    return pav, missing, c


def load_proteome_genes(path: Path) -> set[str]:
    """Return the set of gene IDs present in a representative proteome FASTA.

    Used to distinguish the two sub-populations of orthogroup-less genes:
      * `no_orthogroup`        — protein exists, OrthoFinder did not cluster it
      * `no_protein_sequence`  — no protein at all (gffread internal-stop drop)

    ⚠️ Must be pointed at `of3_input/primary_transcripts/{sp}.fa` (one sequence
    per gene), NOT `input_proteomes/{sp}.fa` (all isoforms). Using the latter
    would make every gene look like it has a protein.
    """
    out: set[str] = set()
    if not path.exists():
        log.warning("proteome file missing: %s", path)
        return out
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                out.add(_gene_of(line[1:].split()[0]))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC step 08b gene-level classify")
    ap.add_argument("--config", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    st = cfg["steps"]["gene_level_classify"]
    outdir = ensure_dir(resolve(cfg, st["outdir"]))
    species: list[str] = list(st["species"])
    norm_dir = resolve(cfg, st["norm_dir"])
    of3 = resolve(cfg, st["orthofinder_v3_results"])
    mcscanx_dir = resolve(cfg, st["mcscanx_outdir"])

    # --- load shared evidence ---
    og_counts = load_og_counts(of3 / "Orthogroups" / "Orthogroups.GeneCount.tsv")
    gene2og = load_gene_to_og(of3 / "Orthogroups" / "Orthogroups.tsv")
    dup_genes = load_duplications(
        of3 / "Gene_Duplication_Events" / "Duplications.tsv", species
    )
    collinearity = load_collinearity(mcscanx_dir)
    log.info(
        "loaded: %d OGs, %d gene->OG, %d paralog genes, %d collinear pairs",
        len(og_counts), len(gene2og), len(dup_genes), len(collinearity),
    )

    coords: dict[str, tuple[str, str, str, str, str]] = {}
    for sp in species:
        coords.update(load_gene_coords(norm_dir / f"{sp}.gff3"))
    log.info("loaded coords for %d genes", len(coords))

    # --- representative proteomes (to split orthogroup-less genes) ---
    # ⚠️ of3_input/primary_transcripts = one sequence per gene (what OrthoFinder
    #    actually consumed). input_proteomes/ holds ALL isoforms and must not be
    #    used here.
    proteome_dir = resolve(cfg, cfg["steps"]["orthofinder_v3"]["input_dir"])
    proteome_genes: dict[str, set[str]] = {
        sp: load_proteome_genes(proteome_dir / f"{sp}.fa") for sp in species
    }
    log.info(
        "loaded representative proteomes: %s",
        ", ".join(f"{sp}={len(proteome_genes[sp])}" for sp in species),
    )

    # --- species pairs (unordered) ---
    pairs_of_species = [
        (species[i], species[j])
        for i in range(len(species))
        for j in range(i + 1, len(species))
    ]

    # --- QC counters ---
    qc = {
        "pairs_total": 0,
        "rel_counts": defaultdict(int),
        "native_miss": 0,
        "coord_miss": 0,
        "og_miss": 0,
        "syntenic_pairs": 0,
        "paralog_pairs": 0,
    }

    pair_rows: list[tuple] = []
    for a_sp, b_sp in pairs_of_species:
        pair_name = f"{a_sp}__v__{b_sp}"
        ortho_path = of3 / "Orthologs" / f"Orthologs_{a_sp}" / f"{a_sp}__v__{b_sp}.tsv"
        pairs = load_pairwise_orthologs(ortho_path)
        rel = classify_relationship(pairs)
        log.info("=== %s: %d ortholog pairs ===", pair_name, len(pairs))

        for og, a, b in pairs:
            r = rel[(a, b)]
            qc["rel_counts"][r] += 1
            qc["pairs_total"] += 1

            ca = coords.get(a, ("", "", "", "", ""))
            cb = coords.get(b, ("", "", "", "", ""))
            if not ca[4]:
                qc["native_miss"] += 1
            if not ca[0]:
                qc["coord_miss"] += 1
            if not cb[4]:
                qc["native_miss"] += 1
            if not cb[0]:
                qc["coord_miss"] += 1

            og_a = gene2og.get(a, "")
            og_b = gene2og.get(b, "")
            og_use = og_a or og_b
            if not og_use:
                qc["og_miss"] += 1
            # Regression guard: every pairwise ortholog must belong to an OG.
            # Verified 0 exceptions on the v3 run (101,979 pairs).
            assert og_use, f"ortholog pair without orthogroup: {a} / {b}"
            pav, missing, counts = og_annotation(og_use, og_counts, species)
            cnv_a = counts.get(a_sp, 0)
            cnv_b = counts.get(b_sp, 0)
            cnv_class = "single" if (cnv_a == 1 and cnv_b == 1) else "multi"

            key = frozenset((a, b))
            syntenic = "yes" if key in collinearity else "no"
            block = collinearity.get(key, "")
            if syntenic == "yes":
                qc["syntenic_pairs"] += 1

            op = "paralog" if (a in dup_genes or b in dup_genes) else "ortholog"
            if op == "paralog":
                qc["paralog_pairs"] += 1

            pair_rows.append((
                pair_name, og, r,
                a, ca[4], ca[0], ca[1], ca[2], ca[3],
                b, cb[4], cb[0], cb[1], cb[2], cb[3],
                pav, missing, cnv_a, cnv_b, cnv_class,
                syntenic, block, op,
            ))

    pair_rows.sort(key=lambda r: (r[0], r[1], r[3], r[9]))

    # --- write ortholog_pairs.tsv ---
    pairs_tsv = outdir / "ortholog_pairs.tsv"
    with open(pairs_tsv, "w") as fh:
        fh.write(
            "species_pair\torthogroup\trelationship\t"
            "gene_a\tgene_a_native\tgene_a_chr\tgene_a_start\tgene_a_end\tgene_a_strand\t"
            "gene_b\tgene_b_native\tgene_b_chr\tgene_b_start\tgene_b_end\tgene_b_strand\t"
            "pav\tmissing_species\tcnv_a\tcnv_b\tcnv_class\t"
            "syntenic\tsynteny_block\tortholog_paralog\n"
        )
        for r in pair_rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    log.info("wrote %s (%d rows)", pairs_tsv.name, len(pair_rows))

    # --- gene_summary.tsv (one row per gene) ---
    gene_rows: list[tuple] = []
    unassigned_counts: dict[str, int] = defaultdict(int)
    for sp in species:
        for gid, (chrom, start, end, strand, native) in coords.items():
            if not gid.startswith(f"{sp}_"):
                continue
            og = gene2og.get(gid, "")
            if not og:
                # Gene is in no orthogroup → PAV/CNV are UNDECIDABLE.
                # `unassigned` is NOT `dispensable`: the gene exists in its own
                # genome, it simply was never clustered into a gene family.
                pav, missing, cnv_class = "unassigned", "", "unassigned"
                reason = (
                    "no_protein_sequence"
                    if gid not in proteome_genes[sp]
                    else "no_orthogroup"
                )
                unassigned_counts[reason] += 1
                counts = {s: 0 for s in species}
            else:
                pav, missing, counts = og_annotation(og, og_counts, species)
                cnv_self = counts.get(sp, 0)
                cnv_class = "single" if cnv_self == 1 else "multi"
                reason = ""
            cnv_self = counts.get(sp, 0)
            others = [s for s in species if s != sp]
            gene_rows.append((
                sp, gid, native, chrom, start, end, strand,
                og,
                cnv_self,
                counts.get(others[0], 0) if len(others) > 0 else 0,
                counts.get(others[1], 0) if len(others) > 1 else 0,
                pav, missing, cnv_class,
                "yes" if gid in dup_genes else "no",
                reason,
            ))
    gene_rows.sort(key=lambda r: (r[0], r[1]))

    gene_tsv = outdir / "gene_summary.tsv"
    with open(gene_tsv, "w") as fh:
        fh.write(
            "species\tgene\tnative_id\tchr\tstart\tend\tstrand\t"
            "orthogroup\tog_count_self\tog_count_other1\tog_count_other2\t"
            "pav\tmissing_species\tcnv_class\tis_paralog\tunassigned_reason\n"
        )
        for r in gene_rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    log.info("wrote %s (%d rows)", gene_tsv.name, len(gene_rows))
    log.info(
        "unassigned genes: %d (no_orthogroup=%d, no_protein_sequence=%d)",
        sum(unassigned_counts.values()),
        unassigned_counts.get("no_orthogroup", 0),
        unassigned_counts.get("no_protein_sequence", 0),
    )

    # --- OG-level reconciliation ---
    og_1to1 = og_pav = og_cnv = 0
    for og, counts in og_counts.items():
        vals = [counts.get(sp, 0) for sp in species]
        if all(v == 1 for v in vals):
            og_1to1 += 1
        if any(v == 0 for v in vals):
            og_pav += 1
        if any(v > 1 for v in vals):
            og_cnv += 1

    # --- classify_summary.txt ---
    summary = outdir / "classify_summary.txt"
    with open(summary, "w") as fh:
        fh.write("panGC step 08b — gene-level classification summary\n")
        fh.write("=" * 60 + "\n\n")
        fh.write(f"species: {', '.join(species)}\n")
        fh.write(f"species pairs: {', '.join(f'{a}__v__{b}' for a, b in pairs_of_species)}\n\n")

        fh.write("-- ortholog pairs --\n")
        fh.write(f"total pairs: {qc['pairs_total']}\n")
        for r in ("1:1", "1:many", "many:1", "many:many"):
            fh.write(f"  {r}: {qc['rel_counts'].get(r, 0)}\n")
        fh.write(f"syntenic pairs: {qc['syntenic_pairs']}\n")
        fh.write(f"paralog pairs: {qc['paralog_pairs']}\n\n")

        fh.write("-- join QC --\n")
        fh.write(f"native-ID misses: {qc['native_miss']}\n")
        fh.write(f"coord misses: {qc['coord_miss']}\n")
        fh.write(f"OG misses: {qc['og_miss']}\n\n")

        fh.write("-- OG-level reconciliation (vs Orthogroups.GeneCount.tsv) --\n")
        fh.write(f"1:1 OGs:  {og_1to1}  (expected {EXPECTED_OG_1TO1})\n")
        fh.write(f"PAV OGs:  {og_pav}  (expected {EXPECTED_OG_PAV})\n")
        fh.write(f"CNV OGs:  {og_cnv}  (expected {EXPECTED_OG_CNV})\n\n")

        fh.write("-- unassigned genes (no orthogroup; PAV/CNV undecidable) --\n")
        n_un = sum(unassigned_counts.values())
        fh.write(f"total unassigned: {n_un}\n")
        fh.write(f"  no_orthogroup:       {unassigned_counts.get('no_orthogroup', 0)}\n")
        fh.write(f"  no_protein_sequence: {unassigned_counts.get('no_protein_sequence', 0)}\n")
        fh.write("  (unassigned is NOT dispensable: the gene exists in its own\n")
        fh.write("   genome but was never clustered into a gene family)\n\n")

        fh.write("-- caveats --\n")
        fh.write("- PAV/CNV are ORTHOGROUP-level attributes attached to each gene.\n")
        fh.write("- relationship is computed per species pair from pairwise orthologs.\n")
        fh.write("- ortholog/paralog uses v3 duplication events (doubled prefix normalized).\n")
        fh.write("- synteny uses MCScanX collinearity (all runs; nipMSU genes never\n")
        fh.write("  appear in founder ortholog pairs, so only cross-founder pairs match).\n")
        fh.write("- gene_summary.tsv has 16 columns; `unassigned_reason` is the last\n")
        fh.write("  column (added 2026-12-01, task 11-30-r0-unassigned-pav-fix).\n")
        fh.write("  Downstream consumers must read by column NAME, not index.\n")
    log.info("wrote %s", summary.name)

    return 0


if __name__ == "__main__":
    sys.exit(main())
