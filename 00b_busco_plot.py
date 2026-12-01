#!/usr/bin/env python3
"""Step 00b (part 2) — BUSCO completeness plots + summary table.

Reads the BUSCO 5.8.3 JSON summaries produced by 00b_busco_qc.sh and renders
stacked completeness barplots with BUSCO-Plot-Py (`buscoplotpy`), plus a tidy
qc_summary.tsv.

⚠️ GenomeQC's own plotting scripts (fastaplot_busco.py / gffplot_busco.py) are
   deliberately NOT used: they hardcode /opt/shiny-server paths, hardcode
   /home/nancy reference genomes, and send results by gmail with a plaintext
   password. buscoplotpy is a clean matplotlib/seaborn library with no such
   side effects.

Outputs (under steps.busco_qc.outdir):
  plots/{genome,protein}_completeness.png
  qc_summary.tsv

Usage:
  conda run -n busco python pipeline/scripts/00b_busco_plot.py
  conda run -n busco python pipeline/scripts/00b_busco_plot.py --config pipeline/config.yaml
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd
import yaml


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


def find_json(outdir: Path, mode: str, sp: str, lineage_name: str) -> Path | None:
    """BUSCO writes to <out_path>/<name>/, so the run dir is outdir/mode/sp/sp."""
    cand = outdir / mode / sp / sp / f"short_summary.specific.{lineage_name}.{sp}.json"
    return cand if cand.is_file() and cand.stat().st_size > 0 else None


def json_to_row(path: Path, sp: str, mode: str) -> dict:
    """Flatten the BUSCO 5.8.3 JSON into one summary row.

    ⚠️ BUSCO 5.8.3 uses keys like 'Complete percentage' / 'Complete BUSCOs',
       NOT the BUSCO 4.x keys ('Complete' / 'Single copy') that buscoplotpy's
       load_json_summary() expects. We read the real keys here and build the
       buscoplotpy-compatible frame ourselves (see build_plot_frame).
    """
    d = json.load(open(path))
    r = d["results"]
    return {
        "species": sp,
        "mode": mode,
        "complete": r["Complete percentage"],
        "single_copy": r["Single copy percentage"],
        "multi_copy": r["Multi copy percentage"],
        "fragmented": r["Fragmented percentage"],
        "missing": r["Missing percentage"],
        "complete_n": r["Complete BUSCOs"],
        "single_copy_n": r["Single copy BUSCOs"],
        "multi_copy_n": r["Multi copy BUSCOs"],
        "fragmented_n": r["Fragmented BUSCOs"],
        "missing_n": r["Missing BUSCOs"],
        "n_markers": r["n_markers"],
        "one_line_summary": r["one_line_summary"],
        "busco_version": d["versions"]["busco"],
        "lineage": d["lineage_dataset"]["name"],
    }


def build_plot_frame(rows: list[dict], mode: str) -> pd.DataFrame:
    """Build the exact DataFrame schema organism_busco_barplot() consumes.

    buscoplotpy 0.0.2's load_json_summary() targets BUSCO 4.x JSON keys and
    raises KeyError on BUSCO 5.8.3 output, so we construct the frame directly.
    Required columns (verified against organism_busco_barplot source):
      organism, version, group, dataset_name,
      'single copy', 'multi copy', 'fragmented', 'missing', one_line_summary
    """
    recs = []
    for r in rows:
        if r["mode"] != mode:
            continue
        recs.append({
            "organism": r["species"],
            "version": "",              # label becomes '<species>_'; see note below
            "group": mode,
            "dataset_name": r["lineage"],
            "single copy": r["single_copy"],
            "multi copy": r["multi_copy"],
            "fragmented": r["fragmented"],
            "missing": r["missing"],
            "one_line_summary": r["one_line_summary"],
        })
    return pd.DataFrame(recs)


# Mutable holder so the single installed patch can follow the current mode.
# (A closure over `mode` would freeze the first mode, because the patch is
# installed only once per process.)
_PATCH_STATE: dict[str, str] = {"mode": "genome"}


def _install_savefig_patch(mode: str) -> None:
    """Cosmetic fix for buscoplotpy 0.0.2 artifacts.

    Two hardcoded behaviours in organism_busco_barplot() need correcting:
      1. labels are built as `organism + '_' + version`; with an empty version
         every y-tick ends in a stray underscore ('nipT2T_').
      2. the title always says 'completeness of assembly', which is wrong for
         protein (annotation) mode.
    We patch plt.savefig so the labels/title are corrected immediately before
    the PNG is written, keeping the library's colours, layout and legend intact.
    """
    import matplotlib.pyplot as plt

    _PATCH_STATE["mode"] = mode
    if getattr(plt.savefig, "_pangc_patched", False):
        return
    orig = plt.savefig

    def patched(*args, **kwargs):
        ax = plt.gca()
        labels = [t.get_text().rstrip("_") for t in ax.get_yticklabels()]
        if labels:
            ax.set_yticklabels(labels)
        what = "annotation" if _PATCH_STATE["mode"] == "protein" else "assembly"
        ax.set_title(ax.get_title().replace("completeness of assembly",
                                            f"completeness of {what}"))
        return orig(*args, **kwargs)

    patched._pangc_patched = True
    plt.savefig = patched


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC step 00b BUSCO plots")
    ap.add_argument("--config", default=None)
    ap.add_argument("--dpi", type=int, default=200)
    args = ap.parse_args()

    cfg = load_config(args.config)
    b = cfg["steps"]["busco_qc"]
    outdir = resolve(cfg, b["outdir"])
    lineage_name = b["lineage_name"]
    species = b["species"]
    modes = b["modes"]
    neg = b.get("negative_control") or []
    max_delta = float(b.get("neg_control_max_delta_pct", 5.0))

    plots_dir = outdir / "plots"
    plots_dir.mkdir(parents=True, exist_ok=True)

    # --- collect rows --------------------------------------------------------
    rows: list[dict] = []
    missing: list[str] = []
    for mode in modes:
        for sp in species:
            j = find_json(outdir, mode, sp, lineage_name)
            if j is None:
                missing.append(f"{mode}/{sp}")
                continue
            rows.append(json_to_row(j, sp, mode))

    if not rows:
        print("[00b_plot] ERROR: no BUSCO JSON summaries found", file=sys.stderr)
        return 1

    df = pd.DataFrame(rows)
    # stable ordering: mode, then config species order
    df["_sp_order"] = df["species"].map({s: i for i, s in enumerate(species)})
    df = df.sort_values(["mode", "_sp_order"]).drop(columns="_sp_order")

    summary_path = outdir / "qc_summary.tsv"
    df.to_csv(summary_path, sep="\t", index=False)
    print(f"[00b_plot] wrote {summary_path} ({len(df)} rows)")
    if missing:
        print(f"[00b_plot] WARNING: missing runs: {', '.join(missing)}", file=sys.stderr)

    # --- plots via buscoplotpy ----------------------------------------------
    try:
        from buscoplotpy.graphics.organism_busco_barplot import organism_busco_barplot
    except ImportError as exc:
        print(f"[00b_plot] ERROR: buscoplotpy not importable: {exc}", file=sys.stderr)
        print("[00b_plot]   install with: conda run -n busco pip install buscoplotpy",
              file=sys.stderr)
        return 1

    for mode in modes:
        plot_df = build_plot_frame(rows, mode)
        if plot_df.empty:
            continue

        _install_savefig_patch(mode)

        # organism_busco_barplot concatenates out_path + filename + '_completeness.png',
        # so out_path MUST end with a separator.
        organism_busco_barplot(
            plot_df,
            group_name=mode,
            out_path=str(plots_dir) + "/",
            filename=f"{mode}",
            dpi=args.dpi,
            plt_show=False,
        )
        png = plots_dir / f"{mode}_completeness.png"
        print(f"[00b_plot] wrote {png} ({png.stat().st_size // 1024} KB)"
              if png.exists() else f"[00b_plot] WARNING: {png} not created")

    # --- negative control check (AC8) ---------------------------------------
    if len(neg) == 2:
        a, bsp = neg
        print("\n[00b_plot] negative control (same cultivar, different assembly):")
        for mode in modes:
            sub = df[(df["mode"] == mode) & (df["species"].isin([a, bsp]))]
            if len(sub) != 2:
                continue
            vals = dict(zip(sub["species"], sub["complete"]))
            delta = abs(vals[a] - vals[bsp])
            verdict = "PASS" if delta <= max_delta else "FAIL (investigate)"
            print(f"  {mode:8s} {a}={vals[a]:.1f}%  {bsp}={vals[bsp]:.1f}%  "
                  f"|delta|={delta:.1f}pp  threshold={max_delta}pp  -> {verdict}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
