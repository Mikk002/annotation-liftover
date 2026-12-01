#!/usr/bin/env python3
"""Step 00c — BUSCO karyotype / chromoplot / synteny plots.

Companion to 00b_busco_plot.py (which draws the completeness barplots). This
script renders the three *positional* BUSCO views that BUSCO-Plot-Py provides:

  1. karyoplot   — where each Complete/Duplicated/Fragmented BUSCO sits on each
                   chromosome (one figure per species).
  2. chromoplot  — gene-density along each chromosome from the GFF3 (one figure
                   per species, gene layer only).
  3. synteny     — BUSCO single-copy orthologs used as anchor points to link two
                   genomes (one figure per requested pair).

⚠️ These three functions only exist on the upstream GitHub main branch of
   BUSCO-Plot-Py, NOT in the PyPI 0.0.2 release. Install with:
     pip install "git+https://github.com/lorenzo-arcioni/BUSCO-Plot-Py.git"
   (the upstream pyproject.toml lacks [build-system]/[tool.setuptools], so a
   plain git+https install fails — see reports/busco_qc.md §6 for the patched
   recipe). chromoplot additionally needs scipy.

Inputs (all produced by earlier steps):
  work/00b_busco/genome/<sp>/<sp>/run_<lineage>/full_table.tsv   BUSCO positions
  work/01_norm/<sp>.fasta.fai                                    chromosome lengths
  work/01_norm/<sp>.gff3                                         gene models

Outputs (under steps.busco_qc.outdir/plots):
  karyotype_<sp>.png
  chromoplot_<sp>.png
  synteny_<a>_vs_<b>.png

Usage:
  conda run -n busco python pipeline/scripts/00c_busco_extra_plots.py
  conda run -n busco python pipeline/scripts/00c_busco_extra_plots.py --only karyotype
  conda run -n busco python pipeline/scripts/00c_busco_extra_plots.py --species zh11 --only chromoplot
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import pandas as pd
import yaml

# Chromosome seqids look like "<prefix>_Chr1" .. "<prefix>_Chr12". Anything else
# (r9311_Contig7END, nipMSU_ChrUn, nipMSU_ChrSy) is a scaffold and is excluded
# from the karyotype/chromoplot/synteny views.
CHR_RE = re.compile(r"_Chr(\d+)$")

# One colour per chromosome pair, used to tint the synteny links.
PAIR_COLORS = ["#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3",
               "#937860", "#DA8BC3", "#8C8C8C", "#CCB974", "#64B5CD",
               "#B07AA1", "#59A14F"]

# Legend colours for the two genomes in a synteny plot (anchor vs target).
ANCHOR_COLOR = "#4C72B0"
TARGET_COLOR = "#DD8452"


# --------------------------------------------------------------------------- #
# config / path helpers
# --------------------------------------------------------------------------- #
def load_config(path: str | None) -> dict:
    if path is None:
        path = str(Path(__file__).resolve().parent.parent / "config.yaml")
    with open(path) as fh:
        return yaml.safe_load(fh)


def resolve(cfg: dict, p: str) -> Path:
    """Resolve a config path relative to the pipeline root."""
    root = Path(__file__).resolve().parent.parent
    path = Path(p)
    return path if path.is_absolute() else root / path


def find_full_table(outdir: Path, sp: str, lineage_name: str) -> Path | None:
    """BUSCO writes to <out_path>/<name>/, so the run dir is outdir/genome/sp/sp."""
    cand = (outdir / "genome" / sp / sp / f"run_{lineage_name}" / "full_table.tsv")
    return cand if cand.is_file() and cand.stat().st_size > 0 else None


# --------------------------------------------------------------------------- #
# input loaders
# --------------------------------------------------------------------------- #
def load_full_table(path: Path, sp: str) -> pd.DataFrame:
    """Load a BUSCO 5.8.3 full_table.tsv into the schema buscoplotpy expects.

    buscoplotpy's own load_busco_fulltable() assumes BUSCO 4.x column names and
    a 2-line header; BUSCO 5.8.3 writes a 3-line header and identical column
    names, so we parse it directly and rename to the library's schema.
    """
    ft = pd.read_csv(path, sep="\t", skiprows=3,
                     names=["busco_id", "status", "sequence", "gene_start",
                            "gene_end", "strand", "score", "length",
                            "ortho_db_url", "description"])
    ft["sequence"] = ft["sequence"].astype(str).str.split(":").str[0]
    ft["gene_start"] = pd.to_numeric(ft["gene_start"], errors="coerce")
    ft["gene_end"] = pd.to_numeric(ft["gene_end"], errors="coerce")
    ft = ft.dropna(subset=["gene_start", "gene_end"])
    ft["gene_start"] = ft["gene_start"].astype("int64")
    ft["gene_end"] = ft["gene_end"].astype("int64")
    ft["organism"] = sp
    ft["group"] = "genome"
    ft["genome_version"] = ""
    return ft


def load_karyotype(fai: Path, sp: str, color: str = "#4C72B0") -> pd.DataFrame:
    """Build a karyotype frame from a samtools .fai, chromosomes only.

    Required by buscoplotpy: chr, start, end, organism, color.
    """
    rows = []
    with open(fai) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 2:
                continue
            name, length = f[0], int(f[1])
            m = CHR_RE.search(name)
            if not m:
                continue
            rows.append({"chr": name, "start": 1, "end": length,
                         "organism": sp, "color": color,
                         "_chr_num": int(m.group(1))})
    kt = pd.DataFrame(rows).sort_values("_chr_num").drop(columns="_chr_num")
    return kt.reset_index(drop=True)


def load_gff_genes(gff: Path, keep_chrs: set[str]) -> pd.DataFrame:
    """Extract gene features from a GFF3 into the chromoplot schema.

    chromoplot needs: type, sequence, start, end. We only keep the 'gene' layer
    (the user asked for gene density only — mRNA/CDS/exon would quadruple the
    runtime for no extra insight at this scale).
    """
    rows = []
    with open(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 5 or f[2] != "gene":
                continue
            if f[0] not in keep_chrs:
                continue
            rows.append({"sequence": f[0], "type": "gene",
                         "start": int(f[3]), "end": int(f[4])})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- #
# plot wrappers
# --------------------------------------------------------------------------- #
def plot_karyotype(ft: pd.DataFrame, kt: pd.DataFrame, sp: str,
                   out_png: Path, dpi: int) -> None:
    from buscoplotpy.graphics.karyoplot import karyoplot

    karyoplot(kt, output_file=str(out_png),
              title="BUSCO positions (embryophyta_odb10)",
              fulltable=ft, dpi=dpi, chrs_limit=30,
              plt_show=False, palette="green")


def plot_chromoplot(genes: pd.DataFrame, kt: pd.DataFrame, sp: str,
                    out_png: Path, dpi: int, bins: int) -> None:
    from buscoplotpy.graphics.chromoplot import chromoplot

    chromoplot(kt, genes,
               title=f"{sp} gene density (embryophyta_odb10 QC context)",
               bin_number=bins, dpi=dpi, plt_show=False,
               output_path=str(out_png), targets=["gene"])


def plot_synteny(ft_a: pd.DataFrame, ft_b: pd.DataFrame,
                 kt_a: pd.DataFrame, kt_b: pd.DataFrame,
                 a: str, b: str, out_png: Path, dpi: int,
                 title: str = "BUSCO single-copy ortholog synteny",
                 figsize: tuple[int, int] = (30, 10)) -> None:
    """Horizontal synteny plot (anchor chromosomes on top, target on bottom).

    This is the layout of the BUSCO-Plot-Py reference figure: two horizontal
    chromosome bars with curved links between them, one legend entry per genome.
    """
    from buscoplotpy.graphics.synteny import horizontal_synteny_plot

    # ⚠️ buscoplotpy indexes karyotype['color'][0] / ['organism'][0] positionally,
    #    so a filtered frame with a non-zero index raises KeyError: 0.
    kt_a = kt_a.reset_index(drop=True)
    kt_b = kt_b.reset_index(drop=True)

    # The library takes the legend colour from karyotype['color'][0], so give the
    # two genomes distinct colours (otherwise both legend swatches look alike).
    kt_a["color"] = ANCHOR_COLOR
    kt_b["color"] = TARGET_COLOR

    # Colour each link by the anchor chromosome it starts from, so a
    # translocation shows up immediately as a link whose colour does not match
    # its neighbours.
    link_colors = {}
    for i, chrom in enumerate(kt_a["chr"]):
        link_colors[chrom] = PAIR_COLORS[i % len(PAIR_COLORS)]

    horizontal_synteny_plot(ft_a, ft_b, kt_a, kt_b,
                            title=title,
                            dim=2, figsize=figsize, dpi=dpi,
                            round_edges=False, link_colors=link_colors,
                            straight_line=False,
                            output_path=str(out_png), plt_show=False)


def plot_synteny_per_chromosome(ft_a: pd.DataFrame, ft_b: pd.DataFrame,
                                kt_a: pd.DataFrame, kt_b: pd.DataFrame,
                                a: str, b: str, plots_dir: Path, dpi: int,
                                min_anchors: int = 1) -> list[Path]:
    """One horizontal synteny figure per anchor chromosome.

    For each chromosome of the anchor genome we keep only the BUSCO anchors that
    sit on it, and restrict the target karyotype to the chromosomes those
    anchors actually land on. That keeps each figure readable instead of
    squeezing all 12x12 combinations into one panel.

    Returns the list of PNGs written.
    """
    written: list[Path] = []
    for chrom in kt_a["chr"]:
        anchors = ft_a[ft_a["sequence"] == chrom]
        if len(anchors) < min_anchors:
            print(f"[00c]   {a}:{chrom} — only {len(anchors)} BUSCO anchors, "
                  f"skipped", file=sys.stderr)
            continue

        # Target chromosomes that receive at least one anchor from this chrom.
        targets = set(ft_b.loc[ft_b["busco_id"].isin(anchors["busco_id"]),
                               "sequence"])
        kt_b_sub = kt_b[kt_b["chr"].isin(targets)].copy()
        if kt_b_sub.empty:
            print(f"[00c]   {a}:{chrom} — no target hits, skipped",
                  file=sys.stderr)
            continue

        out_png = plots_dir / f"synteny_{a}_{chrom}_vs_{b}.png"
        # The library prefixes the title with "<organism_1> - <organism_2>", so
        # only pass the chromosome part here to avoid repeating the species names.
        plot_synteny(anchors, ft_b, kt_a[kt_a["chr"] == chrom].copy(),
                     kt_b_sub, a, b, out_png, dpi,
                     title=f"{chrom} — BUSCO single-copy ortholog synteny",
                     figsize=(30, 8))
        written.append(out_png)
        print(f"[00c] wrote {out_png} ({out_png.stat().st_size // 1024} KB, "
              f"{len(anchors)} anchors -> {len(kt_b_sub)} target chr)")
    return written


# --------------------------------------------------------------------------- #
# main
# --------------------------------------------------------------------------- #
def main() -> int:
    ap = argparse.ArgumentParser(description="panGC step 00c BUSCO extra plots")
    ap.add_argument("--config", default=None)
    ap.add_argument("--only", default="karyotype,chromoplot,synteny",
                    help="comma-separated subset of karyotype,chromoplot,synteny")
    ap.add_argument("--species", default=None,
                    help="comma-separated species subset (default: config list)")
    ap.add_argument("--pairs", default=None,
                    help="comma-separated A:B pairs (default: config synteny_pairs)")
    ap.add_argument("--dpi", type=int, default=200)
    ap.add_argument("--bins", type=int, default=100,
                    help="chromoplot bin number per chromosome")
    ap.add_argument("--per-chromosome", action="store_true",
                    help="synteny: one figure per anchor chromosome "
                         "(12 figures per pair) instead of one combined figure")
    ap.add_argument("--min-anchors", type=int, default=1,
                    help="per-chromosome synteny: skip anchor chromosomes with "
                         "fewer BUSCO anchors than this")
    args = ap.parse_args()

    cfg = load_config(args.config)
    b = cfg["steps"]["busco_qc"]
    outdir = resolve(cfg, b["outdir"])
    norm_dir = resolve(cfg, b["norm_dir"])
    lineage_name = b["lineage_name"]

    species = b["species"]
    if args.species:
        species = [s.strip() for s in args.species.split(",") if s.strip()]

    pairs = b.get("synteny_pairs") or []
    if args.pairs:
        pairs = [tuple(p.split(":")) for p in args.pairs.split(",") if ":" in p]

    wanted = {s.strip() for s in args.only.split(",") if s.strip()}
    plots_dir = outdir / "plots"
    plots_dir.mkdir(parents=True, exist_ok=True)

    # --- load everything once ------------------------------------------------
    full_tables: dict[str, pd.DataFrame] = {}
    karyotypes: dict[str, pd.DataFrame] = {}
    for sp in species:
        ft_path = find_full_table(outdir, sp, lineage_name)
        if ft_path is None:
            print(f"[00c] WARNING: no full_table.tsv for {sp} "
                  f"(expected {outdir}/genome/{sp}/{sp}/run_{lineage_name}/)",
                  file=sys.stderr)
            continue
        fai = norm_dir / f"{sp}.fasta.fai"
        if not fai.is_file():
            print(f"[00c] WARNING: no .fai for {sp}: {fai}", file=sys.stderr)
            continue
        full_tables[sp] = load_full_table(ft_path, sp)
        karyotypes[sp] = load_karyotype(fai, sp)
        print(f"[00c] {sp}: {len(full_tables[sp])} BUSCO rows, "
              f"{len(karyotypes[sp])} chromosomes")

    if not full_tables:
        print("[00c] ERROR: nothing to plot", file=sys.stderr)
        return 1

    failed: list[str] = []

    # --- 1. karyoplot --------------------------------------------------------
    if "karyotype" in wanted:
        for sp, ft in full_tables.items():
            out_png = plots_dir / f"karyotype_{sp}.png"
            try:
                plot_karyotype(ft, karyotypes[sp].copy(), sp, out_png, args.dpi)
                print(f"[00c] wrote {out_png} "
                      f"({out_png.stat().st_size // 1024} KB)")
            except Exception as exc:                      # noqa: BLE001
                print(f"[00c] FAILED karyotype/{sp}: {exc}", file=sys.stderr)
                failed.append(f"karyotype/{sp}")

    # --- 2. chromoplot -------------------------------------------------------
    if "chromoplot" in wanted:
        for sp, kt in karyotypes.items():
            gff = norm_dir / f"{sp}.gff3"
            if not gff.is_file():
                print(f"[00c] WARNING: no GFF3 for {sp}: {gff}", file=sys.stderr)
                failed.append(f"chromoplot/{sp}")
                continue
            out_png = plots_dir / f"chromoplot_{sp}.png"
            try:
                genes = load_gff_genes(gff, set(kt["chr"]))
                print(f"[00c] {sp}: {len(genes)} gene features for chromoplot")
                plot_chromoplot(genes, kt.copy(), sp, out_png, args.dpi,
                                args.bins)
                print(f"[00c] wrote {out_png} "
                      f"({out_png.stat().st_size // 1024} KB)")
            except Exception as exc:                      # noqa: BLE001
                print(f"[00c] FAILED chromoplot/{sp}: {exc}", file=sys.stderr)
                failed.append(f"chromoplot/{sp}")

    # --- 3. synteny ----------------------------------------------------------
    if "synteny" in wanted:
        for a, bsp in pairs:
            if a not in full_tables or bsp not in full_tables:
                print(f"[00c] WARNING: skipping pair {a}:{bsp} "
                      f"(missing full_table)", file=sys.stderr)
                failed.append(f"synteny/{a}_vs_{bsp}")
                continue
            try:
                if args.per_chromosome:
                    pngs = plot_synteny_per_chromosome(
                        full_tables[a], full_tables[bsp],
                        karyotypes[a].copy(), karyotypes[bsp].copy(),
                        a, bsp, plots_dir, args.dpi, args.min_anchors)
                    if not pngs:
                        failed.append(f"synteny/{a}_vs_{bsp}")
                else:
                    out_png = plots_dir / f"synteny_{a}_vs_{bsp}.png"
                    plot_synteny(full_tables[a], full_tables[bsp],
                                 karyotypes[a].copy(), karyotypes[bsp].copy(),
                                 a, bsp, out_png, args.dpi)
                    print(f"[00c] wrote {out_png} "
                          f"({out_png.stat().st_size // 1024} KB)")
            except Exception as exc:                      # noqa: BLE001
                print(f"[00c] FAILED synteny/{a}_vs_{bsp}: {exc}",
                      file=sys.stderr)
                failed.append(f"synteny/{a}_vs_{bsp}")

    if failed:
        print(f"\n[00c] {len(failed)} plot(s) failed: {', '.join(failed)}",
              file=sys.stderr)
        return 1
    print("\n[00c] all requested plots written")
    return 0


if __name__ == "__main__":
    sys.exit(main())
