#!/usr/bin/env python3
"""17_liftoff_qc_visualization.py — Liftoff alignment QC visualization (task 11-24-viz).

Read-only. Turns the Liftoff alignment QC tables into plot-ready TSVs + Plotly
figure specs (JSON) + a report fragment (HTML). No DB access, no Liftoff rerun,
no reclassification.

Design: `.trellis/tasks/11-24-liftoff-alignment-qc-visualization/design.md`.
PRD:    `.trellis/tasks/11-24-liftoff-alignment-qc-visualization/prd.md` R1-R6.

Outputs (default `work/02_liftoff/viz/`):
  mapping_class_rates.tsv
  mapping_class_delta.tsv
  chromosome_class_rates.tsv   (when best_chr is populated)
  figures.json                 (Plotly figure specs)
  liftoff_qc_section.html      (report fragment)
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

_HERE = Path(__file__).resolve().parent


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load module {name} from {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


common = _load_module("pangc_common", _HERE / "_common.py")
bench = _load_module("pangc_bench_common", _HERE.parent / "sensitivity" / "_bench_common.py")

PIPELINE_ROOT = common.PIPELINE_ROOT

FOUNDER_ORDER = ["zh11", "r9311"]
CLASSES = ["NO_HIT", "PARTIAL", "SPLIT", "MULTI_COPY", "CROSS_CHR",
           "LOW_IDENTITY", "CLEAN"]
DEFAULT_DISPLAY_ORDER = ["CLEAN", "LOW_IDENTITY", "SPLIT", "MULTI_COPY",
                         "CROSS_CHR", "PARTIAL", "NO_HIT"]
DEFAULT_PALETTE = {
    "CLEAN": "#9aa0a6", "LOW_IDENTITY": "#f6c85f", "SPLIT": "#6f9bd1",
    "MULTI_COPY": "#e08a3c", "CROSS_CHR": "#c0504d", "PARTIAL": "#8e6fb0",
    "NO_HIT": "#5a5a5a",
}

RATES_HEADER = ["founder", "class", "count", "denominator", "rate"]
DELTA_HEADER = ["class", "zh11_rate", "r9311_rate", "delta_percentage_points"]
CHR_HEADER = ["founder", "chromosome", "class", "count", "denominator", "rate"]

REQUIRED_COLS = {
    "founder", "gene_id", "n_secondary", "n_supplementary", "best_chr",
    "coverage", "identity", "mapped", "liftoff_mapping_class",
}


def _f(v, default=None):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def _i(v, default=0):
    try:
        return int(float(v))
    except (TypeError, ValueError):
        return default


def _norm_chr(seqid: str) -> str:
    import re
    m = re.search(r"Chr0*(\d+)", seqid or "")
    return f"Chr{int(m.group(1))}" if m else (seqid or "")


def build_rates(rows: list[dict], display_order: list[str]) -> list[dict]:
    by_f: dict[str, Counter] = defaultdict(Counter)
    for r in rows:
        by_f[r["founder"]][r["liftoff_mapping_class"]] += 1
    out = []
    for f in FOUNDER_ORDER:
        denom = sum(by_f[f].values())
        for cls in display_order:
            n = by_f[f].get(cls, 0)
            out.append({"founder": f, "class": cls, "count": n,
                        "denominator": denom,
                        "rate": round(n / denom, 6) if denom else 0.0})
    return out


def build_delta(rates: list[dict], display_order: list[str]) -> list[dict]:
    by_fc = {(r["founder"], r["class"]): r["rate"] for r in rates}
    out = []
    for cls in display_order:
        z = by_fc.get(("zh11", cls), 0.0)
        r = by_fc.get(("r9311", cls), 0.0)
        out.append({"class": cls, "zh11_rate": z, "r9311_rate": r,
                    "delta_percentage_points": round(100 * (r - z), 4)})
    return out


def build_chr_rates(rows: list[dict], display_order: list[str]) -> list[dict]:
    by_fc: dict[tuple[str, str], Counter] = defaultdict(Counter)
    for r in rows:
        chr_ = _norm_chr(r.get("best_chr", ""))
        if not chr_:
            continue
        by_fc[(r["founder"], chr_)][r["liftoff_mapping_class"]] += 1
    out = []
    for f in FOUNDER_ORDER:
        chrs = sorted({c for (ff, c) in by_fc if ff == f},
                      key=lambda c: (len(c), c))
        for c in chrs:
            denom = sum(by_fc[(f, c)].values())
            for cls in display_order:
                n = by_fc[(f, c)].get(cls, 0)
                out.append({"founder": f, "chromosome": c, "class": cls,
                            "count": n, "denominator": denom,
                            "rate": round(n / denom, 6) if denom else 0.0})
    return out


# --------------------------------------------------------------------------- #
# Bilingual content (EN / ZH) — single source of truth for the report text
# --------------------------------------------------------------------------- #
CLASS_GLOSS = {
    "CLEAN":        {"en": "clean mapping",         "zh": "干净映射"},
    "LOW_IDENTITY": {"en": "low sequence identity", "zh": "低序列一致性"},
    "SPLIT":        {"en": "split alignment",       "zh": "拆分比对"},
    "MULTI_COPY":   {"en": "multi-copy / ambiguous", "zh": "多拷贝 / 模糊"},
    "CROSS_CHR":    {"en": "cross-chromosome",      "zh": "跨染色体"},
    "PARTIAL":      {"en": "partial mapping",       "zh": "部分映射"},
    "NO_HIT":       {"en": "no accepted mapping",   "zh": "无有效映射"},
}

# Where each class comes from: the Liftoff output field + the condition that
# triggers it. `field` is the literal source; `desc` explains it in plain words.
CLASS_SOURCE = {
    "NO_HIT": {
        "field": "liftoff_evidence.mapped = 0",
        "desc": {
            "en": "Liftoff recorded no accepted mapping for the gene, even if "
                  "minimap2 produced raw alignments.",
            "zh": "Liftoff 未记录该基因的有效映射，即使 minimap2 产生了原始比对。"},
    },
    "PARTIAL": {
        "field": "raw GFF3 gene attribute partial_mapping=True",
        "desc": {
            "en": "The gene mapped, but Liftoff flagged the mapping as partial "
                  "(only part of the gene aligned).",
            "zh": "基因已映射，但 Liftoff 标记为部分映射（仅基因的一部分比对成功）。"},
    },
    "SPLIT": {
        "field": "SAM: n_supplementary > 0 or an SA:Z: tag is present",
        "desc": {
            "en": "The alignment is split into supplementary (chimeric) blocks "
                  "instead of one contiguous block.",
            "zh": "比对被拆分为补充（嵌合）区块，而非单一连续区块。"},
    },
    "MULTI_COPY": {
        "field": "SAM: n_secondary >= MULTI_COPY_MIN (3)",
        "desc": {
            "en": "The gene has >= 3 secondary alignments, i.e. >= 3 alternative "
                  "candidate loci.",
            "zh": "该基因有 >= 3 个次级比对，即 >= 3 个候选位点。"},
    },
    "CROSS_CHR": {
        "field": "SAM: n_chromosomes > 1",
        "desc": {
            "en": "Alignments land on more than one reference sequence.",
            "zh": "比对落在多于一条参考序列上。"},
    },
    "LOW_IDENTITY": {
        "field": "liftoff_evidence.identity (or GFF3 sequence_ID) < LOW_IDENTITY_MIN (0.9)",
        "desc": {
            "en": "The mapped sequence identity is below the QC threshold.",
            "zh": "映射序列一致性低于质控阈值。"},
    },
    "CLEAN": {
        "field": "none of the above conditions",
        "desc": {
            "en": "Mapped, single locus, single chromosome, identity >= 0.9.",
            "zh": "已映射、单位点、单染色体、一致性 >= 0.9。"},
    },
}

# Representative-example sort key per class (deterministic; gene_id tiebreak).
_EX_SORT = {
    "SPLIT":        lambda r: (-_i(r["n_supplementary"]), r["gene_id"]),
    "MULTI_COPY":   lambda r: (_i(r["n_secondary"]), r["gene_id"]),
    "CROSS_CHR":    lambda r: (_i(r["n_chromosomes"]), r["gene_id"]),
    "LOW_IDENTITY": lambda r: (_f(r.get("identity"), 1.0), r["gene_id"]),
    "PARTIAL":      lambda r: (_f(r.get("coverage"), 1.0), r["gene_id"]),
    "NO_HIT":       lambda r: r["gene_id"],
    "CLEAN":        lambda r: r["gene_id"],
}


def _class_label(cls: str, lang: str) -> str:
    """English ID, plus a Chinese gloss in zh mode (e.g. CLEAN（干净映射）)."""
    if lang == "zh":
        g = CLASS_GLOSS.get(cls, {}).get("zh", "")
        return f"{cls}（{g}）" if g else cls
    return cls


def _bi(en: str, zh: str) -> str:
    """Bilingual inline span pair; CSS toggles by <html lang>."""
    return (f'<span class="i18n-en">{en}</span>'
            f'<span class="i18n-zh">{zh}</span>')


def _class_examples(rows: list[dict], display_order: list[str]) -> dict:
    """One representative zh11 gene per class + a short field summary."""
    out: dict[str, dict | None] = {}
    for cls in display_order:
        cand = [r for r in rows
                if r["founder"] == "zh11" and r["liftoff_mapping_class"] == cls]
        if not cand:
            out[cls] = None
            continue
        cand.sort(key=_EX_SORT.get(cls, lambda r: r["gene_id"]))
        r = cand[0]
        out[cls] = {
            "gene_id": r["gene_id"],
            "n_alignments": r["n_alignments"],
            "n_secondary": r["n_secondary"],
            "n_supplementary": r["n_supplementary"],
            "n_chromosomes": r["n_chromosomes"],
            "coverage": r.get("coverage", ""),
            "identity": r.get("identity", ""),
            "mapped": r["mapped"],
            "partial": r.get("partial", ""),
        }
    return out


def _example_text(ex: dict | None, cls: str) -> str:
    """Compact, language-neutral field summary for one example gene."""
    if not ex:
        return "—"
    bits = [f"{ex['gene_id']}"]
    if cls == "NO_HIT":
        bits.append(f"mapped={ex['mapped']}, n_alignments={ex['n_alignments']}")
    elif cls == "PARTIAL":
        bits.append(f"partial={ex['partial']}, coverage={ex['coverage']}, "
                    f"identity={ex['identity']}")
    elif cls == "SPLIT":
        bits.append(f"n_supplementary={ex['n_supplementary']}, "
                    f"coverage={ex['coverage']}")
    elif cls == "MULTI_COPY":
        bits.append(f"n_secondary={ex['n_secondary']}, coverage={ex['coverage']}, "
                    f"identity={ex['identity']}")
    elif cls == "CROSS_CHR":
        bits.append(f"n_chromosomes={ex['n_chromosomes']}, "
                    f"coverage={ex['coverage']}, identity={ex['identity']}")
    elif cls == "LOW_IDENTITY":
        bits.append(f"identity={ex['identity']}, coverage={ex['coverage']}")
    else:  # CLEAN
        bits.append(f"n_alignments={ex['n_alignments']}, coverage={ex['coverage']}, "
                    f"identity={ex['identity']}")
    return " — ".join(bits)


# --------------------------------------------------------------------------- #
# Plotly figure specs (JSON-serializable; rendered by the vendored plotly.min.js)
# --------------------------------------------------------------------------- #
def fig_v1(rates, display_order, palette, lang="en"):
    T = {
        "en": {"title": "Mapping-class composition", "x": "founder",
               "y": "% of Nip genes"},
        "zh": {"title": "映射类别构成", "x": "奠基者",
               "y": "Nip 基因百分比"},
    }[lang]
    traces = []
    for cls in display_order:
        label = _class_label(cls, lang)
        xs, ys, texts = [], [], []
        for f in FOUNDER_ORDER:
            r = next((x for x in rates if x["founder"] == f and x["class"] == cls), None)
            xs.append(f)
            ys.append(100 * (r["rate"] if r else 0.0))
            texts.append(f"{r['count']:,} ({100*r['rate']:.1f}%)" if r else "0")
        traces.append({"type": "bar", "name": label, "x": xs, "y": ys,
                       "marker": {"color": palette.get(cls, "#888")},
                       "text": texts, "textposition": "inside",
                       "hovertemplate": f"{label}: %{{y:.2f}}%<br>%{{text}}<extra></extra>"})
    return {"data": traces, "layout": {
        "barmode": "stack", "title": T["title"],
        "yaxis": {"title": T["y"], "range": [0, 100]},
        "xaxis": {"title": T["x"]}, "legend": {"orientation": "h"}}}


def fig_v2(delta, display_order, palette, lang="en"):
    T = {
        "en": {"title": "R9311 − ZH11 (percentage points)", "x": "delta (pp)",
               "y": "class", "hover": "%{y}: %{x:+.2f} pp<extra></extra>"},
        "zh": {"title": "R9311 − ZH11（百分点）", "x": "差值（百分点）",
               "y": "类别", "hover": "%{y}: %{x:+.2f} 百分点<extra></extra>"},
    }[lang]
    classes = [d["class"] for d in delta]
    labels = [_class_label(c, lang) for c in classes]
    vals = [d["delta_percentage_points"] for d in delta]
    colors = [palette.get(c, "#888") for c in classes]
    return {"data": [{"type": "bar", "orientation": "h", "x": vals, "y": labels,
                      "marker": {"color": colors},
                      "text": [f"{v:+.2f}" for v in vals],
                      "textposition": "outside",
                      "hovertemplate": T["hover"]}],
            "layout": {"title": T["title"],
                       "xaxis": {"title": T["x"], "zeroline": True,
                                 "zerolinecolor": "#000"},
                       "yaxis": {"title": T["y"]}}}


def fig_v3(rows, palette, lang="en"):
    T = {
        "en": {"title": "Coverage × identity (by class)", "x": "coverage",
               "y": "identity"},
        "zh": {"title": "覆盖度 × 一致性（按类别）", "x": "覆盖度",
               "y": "一致性"},
    }[lang]
    traces = []
    for f in FOUNDER_ORDER:
        for cls in DEFAULT_DISPLAY_ORDER:
            xs, ys = [], []
            for r in rows:
                if r["founder"] != f or r["liftoff_mapping_class"] != cls:
                    continue
                cov = _f(r.get("coverage"))
                ident = _f(r.get("identity"))
                if cov is None or ident is None:
                    continue
                xs.append(cov)
                ys.append(ident)
            if not xs:
                continue
            label = _class_label(cls, lang)
            traces.append({"type": "scattergl", "mode": "markers", "name": label,
                           "x": xs, "y": ys, "xaxis": f"x{'' if f=='zh11' else '2'}",
                           "yaxis": f"y{'' if f=='zh11' else '2'}",
                           # legend once only (first facet); second facet hidden
                           "showlegend": f == FOUNDER_ORDER[0],
                           "marker": {"color": palette.get(cls, "#888"), "size": 4,
                                      "opacity": 0.5},
                           "hovertemplate": f"{f} {label}<br>cov=%{{x:.3f}} id=%{{y:.3f}}<extra></extra>"})
    line = {"dash": "dot", "color": "#94a3b8", "width": 1}
    return {"data": traces, "layout": {
        "title": T["title"],
        "grid": {"rows": 1, "columns": 2, "pattern": "independent"},
        "xaxis": {"title": T["x"], "domain": [0, 0.46]},
        "yaxis": {"title": T["y"]},
        "xaxis2": {"title": T["x"], "domain": [0.54, 1.0]},
        "yaxis2": {"title": T["y"], "anchor": "x2"},
        "annotations": [
            {"text": FOUNDER_ORDER[0], "x": 0.23, "y": 1.06, "xref": "paper",
             "yref": "paper", "showarrow": False, "font": {"size": 13}},
            {"text": FOUNDER_ORDER[1], "x": 0.77, "y": 1.06, "xref": "paper",
             "yref": "paper", "showarrow": False, "font": {"size": 13}},
        ],
        "shapes": [
            {"type": "line", "x0": 0.9, "x1": 0.9, "y0": 0, "y1": 1,
             "xref": "x", "yref": "y", "line": line},
            {"type": "line", "x0": 0, "x1": 1, "y0": 0.9, "y1": 0.9,
             "xref": "x", "yref": "y", "line": line},
            {"type": "line", "x0": 0.9, "x1": 0.9, "y0": 0, "y1": 1,
             "xref": "x2", "yref": "y2", "line": line},
            {"type": "line", "x0": 0, "x1": 1, "y0": 0.9, "y1": 0.9,
             "xref": "x2", "yref": "y2", "line": line},
        ]}}


def fig_v4(rows, multi_copy_min, lang="en"):
    T = {
        "en": {"title": "Alignment structure (split vs multi-copy)",
               "x1": "n_supplementary (split evidence)",
               "x2": f"n_secondary (candidate loci; MULTI_COPY_MIN={multi_copy_min})",
               "y": "genes", "sup": "supplementary", "sec": "secondary"},
        "zh": {"title": "比对结构（拆分 vs 多拷贝）",
               "x1": "n_supplementary（拆分证据）",
               "x2": f"n_secondary（候选位点；MULTI_COPY_MIN={multi_copy_min}）",
               "y": "基因数", "sup": "补充比对", "sec": "次级比对"},
    }[lang]

    def hist(col):
        out = {}
        for f in FOUNDER_ORDER:
            c = Counter(_i(r.get(col)) for r in rows if r["founder"] == f)
            out[f] = c
        return out
    sup = hist("n_supplementary")
    sec = hist("n_secondary")
    traces = []
    for f in FOUNDER_ORDER:
        for name, h in ((T["sup"], sup), (T["sec"], sec)):
            xs = sorted(h[f])
            ys = [h[f][x] for x in xs]
            is_sup = name == T["sup"]
            traces.append({"type": "bar", "name": f"{f} {name}", "x": xs, "y": ys,
                           "xaxis": "x" if is_sup else "x2",
                           "yaxis": "y" if is_sup else "y2",
                           "hovertemplate": f"{f} {name}: %{{x}} → %{{y}} genes<extra></extra>"})
    return {"data": traces, "layout": {
        "title": T["title"],
        "grid": {"rows": 1, "columns": 2, "pattern": "independent"},
        "xaxis": {"title": T["x1"]},
        "yaxis": {"title": T["y"]},
        "xaxis2": {"title": T["x2"]},
        "yaxis2": {"title": T["y"], "anchor": "x2"},
        "shapes": [{"type": "line", "x0": multi_copy_min, "x1": multi_copy_min,
                    "y0": 0, "y1": 1, "xref": "x2", "yref": "y2 paper",
                    "line": {"dash": "dash", "color": "#c0504d"}}]}}


def fig_v5(chr_rates, palette, lang="en"):
    T = {
        "en": {"title": "Chromosome QC heatmap", "x": "chromosome / unplaced contig",
               "y": "founder"},
        "zh": {"title": "染色体质控热图", "x": "染色体 / 未定位 contig",
               "y": "奠基者"},
    }[lang]
    chrs = sorted({r["chromosome"] for r in chr_rates}, key=lambda c: (len(c), c))
    views = ["SPLIT", "MULTI_COPY", "PARTIAL", "NO_HIT"]
    traces = []
    for cls in views:
        label = _class_label(cls, lang)
        z = []
        for f in FOUNDER_ORDER:
            row = []
            for c in chrs:
                r = next((x for x in chr_rates
                          if x["founder"] == f and x["chromosome"] == c
                          and x["class"] == cls), None)
                row.append(100 * (r["rate"] if r else 0.0))
            z.append(row)
        traces.append({"type": "heatmap", "name": label, "z": z, "x": chrs,
                       "y": FOUNDER_ORDER, "visible": cls == views[0],
                       "colorscale": "Reds",
                       "hovertemplate": f"{label}<br>%{{y}} %{{x}}: %{{z:.2f}}%<extra></extra>"})
    buttons = [{"label": _class_label(c, lang), "method": "update",
                "args": [{"visible": [c == v for v in views]},
                         {"title": f"{T['title']} — {_class_label(c, lang)}"}]}
               for c in views]
    return {"data": traces, "layout": {
        "title": f"{T['title']} — {_class_label(views[0], lang)}",
        "updatemenus": [{"buttons": buttons, "direction": "right",
                         "x": 0, "y": 1.15}],
        "xaxis": {"title": T["x"],
                  "tickangle": -90, "tickfont": {"size": 9},
                  "automargin": True},
        "yaxis": {"title": T["y"]}}}


def fig_v6(rows, lang="en"):
    """Gene-order dot plot — DEFERRED if no reference ordinal input."""
    T = {
        "en": {"title": "Gene-order dot plot (deferred)",
               "reason": "reference/founder ordinal-position input is not "
                         "available in the QC table"},
        "zh": {"title": "基因顺序点图（暂缓）",
               "reason": "质控表中缺少参考/奠基者的顺序位置输入"},
    }[lang]
    return {"deferred": True, "reason": T["reason"],
            "data": [], "layout": {"title": T["title"]}}


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Liftoff alignment QC visualization (task 11-24-viz).")
    ap.add_argument("--config", default=str(PIPELINE_ROOT / "config.yaml"))
    ap.add_argument("--qc-table", default=None)
    ap.add_argument("--summary", default=None)
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--report-fragment", default=None)
    args = ap.parse_args()

    log = common.setup_logging()
    cfg = common.load_config(args.config)
    qc_cfg = cfg.get("liftoff_qc", {})
    viz_cfg = cfg.get("liftoff_qc_viz", {})
    display_order = viz_cfg.get("display_order", DEFAULT_DISPLAY_ORDER)
    palette = viz_cfg.get("palette", DEFAULT_PALETTE)
    multi_copy_min = int(qc_cfg.get("multi_copy_min", 3))

    qc_dir = common.resolve(cfg, qc_cfg.get("outdir", "work/02_liftoff"))
    qc_table = Path(args.qc_table) if args.qc_table else qc_dir / "liftoff_alignment_qc.tsv"
    summary = Path(args.summary) if args.summary else qc_dir / "liftoff_mapping_class_summary.tsv"
    outdir = Path(args.outdir) if args.outdir else common.resolve(
        cfg, viz_cfg.get("outdir", "work/02_liftoff/viz"))
    common.ensure_dir(outdir)
    frag = Path(args.report_fragment) if args.report_fragment else outdir / "liftoff_qc_section.html"

    for p in (qc_table, summary):
        if not p.exists():
            log.error("required input missing: %s", p)
            return 2

    rows = bench.read_tsv(qc_table)
    if not rows:
        log.error("QC table is empty: %s", qc_table)
        return 2
    missing = REQUIRED_COLS - set(rows[0])
    if missing:
        log.error("QC table missing required columns: %s", sorted(missing))
        return 2

    # class closure
    bad = {r["liftoff_mapping_class"] for r in rows} - set(CLASSES)
    if bad:
        log.error("unsupported class labels: %s", sorted(bad))
        return 2

    rates = build_rates(rows, display_order)
    delta = build_delta(rates, display_order)
    chr_rates = build_chr_rates(rows, display_order)
    examples = _class_examples(rows, display_order)

    bench.write_tsv(outdir / "mapping_class_rates.tsv", RATES_HEADER,
                    [[r[h] for h in RATES_HEADER] for r in rates])
    bench.write_tsv(outdir / "mapping_class_delta.tsv", DELTA_HEADER,
                    [[r[h] for h in DELTA_HEADER] for r in delta])
    if chr_rates:
        bench.write_tsv(outdir / "chromosome_class_rates.tsv", CHR_HEADER,
                        [[r[h] for h in CHR_HEADER] for r in chr_rates])

    # Bilingual figure specs: figures.json = {lang: {V1..V6}}.
    figures = {}
    for lang in ("en", "zh"):
        figures[lang] = {
            "V1": fig_v1(rates, display_order, palette, lang),
            "V2": fig_v2(delta, display_order, palette, lang),
            "V3": fig_v3(rows, palette, lang),
            "V4": fig_v4(rows, multi_copy_min, lang),
            "V5": fig_v5(chr_rates, palette, lang) if chr_rates else {
                "deferred": True,
                "reason": "no chromosome data" if lang == "en" else "无染色体数据",
                "data": [], "layout": {}},
            "V6": fig_v6(rows, lang),
        }
    (outdir / "figures.json").write_text(json.dumps(figures, indent=1, sort_keys=True))

    _write_fragment(frag, rates, delta, figures, display_order, palette,
                    multi_copy_min, examples)

    log.info("wrote %s", outdir / "mapping_class_rates.tsv")
    log.info("wrote %s", outdir / "figures.json")
    log.info("wrote %s", frag)
    return 0


def _key_reading(rates, delta, lang="en"):
    def clean(f):
        r = next((x for x in rates if x["founder"] == f and x["class"] == "CLEAN"), None)
        return 100 * r["rate"] if r else 0.0
    top = max(delta, key=lambda d: abs(d["delta_percentage_points"]))
    if lang == "zh":
        return (f"ZH11：{clean('zh11'):.1f}% CLEAN；R9311：{clean('r9311'):.1f}% CLEAN。"
                f"非 CLEAN 类别中奠基者差异最大的是 {top['class']}"
                f"（{top['delta_percentage_points']:+.2f} 百分点）。"
                "这些数值描述的是 Liftoff 比对行为，本身并不能确立直系同源或生物学上的获得/丢失。")
    return (f"ZH11: {clean('zh11'):.1f}% CLEAN; R9311: {clean('r9311'):.1f}% CLEAN. "
            f"The largest non-CLEAN founder difference is {top['class']} "
            f"({top['delta_percentage_points']:+.2f} percentage points). "
            "These values describe Liftoff alignment behavior and do not by "
            "themselves establish orthology or biological gain/loss.")


# Per-figure explanation blocks: (title, what, how, when, note) per language.
_CARDS = {
    "V1": {
        "en": ("Mapping-class composition",
               "Share of Nip genes assigned to each Liftoff QC class.",
               "Each bar is all Nipponbare genes evaluated against one founder. CLEAN is "
               "a straightforward mapping; other colors say why a gene deserves a closer "
               "look. A non-CLEAN class is a QC flag, not automatically a wrong annotation.",
               "Large founder-specific increases deserve follow-up. They are signals, not proof.",
               "n = {n:,} Nip genes per founder."),
        "zh": ("映射类别构成",
               "每个 Liftoff 质控类别所占的 Nip 基因比例。",
               "每根柱子是全部 Nipponbare 基因针对一个奠基者的评估结果。CLEAN 表示直接映射；"
               "其他颜色说明该基因为何需要进一步查看。非 CLEAN 类别是质控标记，并不自动等于注释错误。",
               "某奠基者特有的显著升高值得跟进。它们是信号，而非证据。",
               "每个奠基者 n = {n:,} 个 Nip 基因。"),
    },
    "V2": {
        "en": ("Founder delta",
               "Which QC classes account for the ZH11–R9311 difference.",
               "This subtracts the ZH11 class rate from the R9311 class rate, in percentage "
               "points. A +2 pp MULTI_COPY bar means 2 more points of Nip genes fall into "
               "MULTI_COPY in R9311.",
               "A large positive bar marks a class that is more common in R9311; it does not "
               "by itself prove extra biological duplications.",
               "Delta = 100 × (rate_R9311 − rate_ZH11)."),
        "zh": ("奠基者差值",
               "哪些质控类别造成了 ZH11–R9311 的差异。",
               "用 R9311 的类别比例减去 ZH11 的类别比例，单位为百分点。MULTI_COPY 为 +2 百分点"
               "表示 R9311 中多出 2 个百分点的 Nip 基因落入 MULTI_COPY。",
               "正值较大的柱子表示该类别在 R9311 中更常见；这本身并不能证明存在额外的生物学重复。",
               "差值 = 100 ×（R9311 比例 − ZH11 比例）。"),
    },
    "V3": {
        "en": ("Coverage × identity",
               "Are flagged genes also less complete or less sequence-similar?",
               "Each point is one Nip gene; x = coverage, y = identity, color = class. "
               "Upper-right points are both well covered and highly similar. The dotted "
               "lines mark the 0.90 QC thresholds.",
               "Points outside the upper-right region deserve attention, but high coverage "
               "and identity alone cannot distinguish an ortholog from a close paralog.",
               "Identity line = liftoff_qc.low_identity_min (0.90)."),
        "zh": ("覆盖度 × 一致性",
               "被标记的基因是否也更不完整或序列相似度更低？",
               "每个点是一个 Nip 基因；x = 覆盖度，y = 一致性，颜色 = 类别。右上方的点既覆盖良好"
               "又高度相似。虚线标出 0.90 的质控阈值。",
               "落在右上区域之外的点值得关注，但仅凭高覆盖度和高一致性无法区分直系同源与近缘旁系同源。",
               "一致性阈值线 = liftoff_qc.low_identity_min（0.90）。"),
    },
    "V4": {
        "en": ("Alignment structure",
               "Is the mapping fragmented, or does the gene have many candidate loci?",
               "Left: supplementary/split evidence (fragmentation). Right: secondary-hit "
               "count (alternative candidate loci). The dashed line marks MULTI_COPY_MIN.",
               "Split evidence and secondary-hit count represent different problems and "
               "should not be merged into one count.",
               "MULTI_COPY_MIN = {m}. SAM record count ≠ alignment block count."),
        "zh": ("比对结构",
               "映射是碎片化的，还是该基因有许多候选位点？",
               "左图：补充/拆分证据（碎片化）。右图：次级命中数（备选候选位点）。虚线标出 MULTI_COPY_MIN。",
               "拆分证据与次级命中数代表不同的问题，不应合并为一个计数。",
               "MULTI_COPY_MIN = {m}。SAM 记录数 ≠ 比对区块数。"),
    },
    "V5": {
        "en": ("Chromosome QC heatmap",
               "Are QC flags spread across the genome or concentrated in hotspots?",
               "Rows = founder, columns = chromosomes and unplaced contigs; darker = a larger "
               "fraction of genes on that sequence received the selected flag. Use the buttons "
               "to switch class.",
               "A local hotspot suggests where to inspect next; a genome-wide shift is more "
               "consistent with a systematic founder-wide difference. Neither identifies the cause.",
               "Rate denominator = genes assigned to that chromosome/contig. Columns after "
               "Chr12 are r9311 unplaced contigs (no zh11 counterpart)."),
        "zh": ("染色体质控热图",
               "质控标记是散布于全基因组，还是集中在热点区域？",
               "行 = 奠基者，列 = 染色体与未定位 contig；颜色越深表示该序列上被标记的基因比例越高。"
               "用按钮切换类别。",
               "局部热点提示下一步检查的位置；全基因组范围的偏移更符合奠基者层面的系统性差异。两者都不能确定原因。",
               "比例分母 = 分配到该染色体/contig 的基因。Chr12 之后的列是 r9311 未定位 contig（zh11 无对应）。"),
    },
    "V6": {
        "en": ("Gene-order dot plot",
               "Is large-scale gene order preserved?",
               "Each point would link the ordinal position of a Nip gene to its Liftoff "
               "mapping in the founder; long diagonal runs indicate preserved order.",
               "Local deviations are candidates for follow-up, not automatic evidence of "
               "inversion or translocation.",
               "DEFERRED_MISSING_INPUT — reference/founder ordinal-position input is not "
               "available in the QC table."),
        "zh": ("基因顺序点图",
               "大尺度的基因顺序是否得以保持？",
               "每个点本应将 Nip 基因的顺序位置与其在奠基者中的 Liftoff 映射相连；长对角线段表示顺序保持。",
               "局部偏离是跟进的候选，而非倒位或易位的自动证据。",
               "DEFERRED_MISSING_INPUT — 质控表中缺少参考/奠基者的顺序位置输入。"),
    },
}

_LIMITS = {
    "en": ("Interpretation limits",
           ["Liftoff mapping ≠ orthology proof.",
            "MULTI_COPY = mapping ambiguity, not confirmed duplication.",
            "SPLIT = fragmented alignment evidence, not confirmed rearrangement.",
            "CLEAN = no flagged condition in this taxonomy, not proof of correct orthology.",
            "Follow up with MCScanX / OrthoFinder / miniprot evidence."]),
    "zh": ("解读限制",
           ["Liftoff 映射 ≠ 直系同源证明。",
            "MULTI_COPY = 映射模糊，并非已确认的重复。",
            "SPLIT = 碎片化比对证据，并非已确认的重排。",
            "CLEAN = 本分类体系下无被标记的条件，并非正确直系同源的证明。",
            "请结合 MCScanX / OrthoFinder / miniprot 证据进一步跟进。"]),
}

_SOURCE_HEAD = {
    "en": ("Class", "Liftoff output field", "Condition", "Example (zh11)"),
    "zh": ("类别", "Liftoff 输出字段", "触发条件", "示例（zh11）"),
}


def _source_table(display_order, examples, lang):
    """Where each class comes from: field + condition + a real example gene."""
    h = _SOURCE_HEAD[lang]
    rows = [f'<table class="src-table"><thead><tr>'
            f'<th>{h[0]}</th><th>{h[1]}</th><th>{h[2]}</th><th>{h[3]}</th>'
            f'</tr></thead><tbody>']
    for cls in display_order:
        src = CLASS_SOURCE.get(cls, {})
        field = src.get("field", "—")
        desc = src.get("desc", {}).get(lang, "")
        ex = _example_text(examples.get(cls), cls)
        rows.append(
            f'<tr><td class="c">{_class_label(cls, lang)}</td>'
            f'<td class="f"><code>{field}</code></td>'
            f'<td class="d">{desc}</td>'
            f'<td class="e"><code>{ex}</code></td></tr>')
    rows.append('</tbody></table>')
    return "\n".join(rows)


def _write_fragment(path, rates, delta, figures, display_order, palette,
                    multi_copy_min, examples):
    # Per-founder denominator (NOT the total row count = 2 × founders).
    n_per_founder = sum(r["count"] for r in rates if r["founder"] == FOUNDER_ORDER[0])
    L = []
    L.append('<section id="liftoff-qc" class="liftoff-qc">')
    L.append(f'<h2>{_bi("Liftoff alignment QC", "Liftoff 比对质控")}</h2>')
    L.append('<p class="key-reading"><strong>'
             + _bi("Key reading:", "要点：") + '</strong> '
             + _bi(_key_reading(rates, delta, "en"),
                   _key_reading(rates, delta, "zh")) + '</p>')
    L.append('<div class="legend">' + "".join(
        f'<span class="lg"><i style="background:{palette.get(c, "#888")}"></i>'
        f'{_bi(c, _class_label(c, "zh"))}</span>'
        for c in display_order) + '</div>')

    # Data-source table (where each class comes from).
    L.append('<div class="src-card">')
    L.append(f'<h3>{_bi("Where each class comes from", "各类别的数据来源")}</h3>')
    L.append('<div class="i18n-en">' + _source_table(display_order, examples, "en") + '</div>')
    L.append('<div class="i18n-zh">' + _source_table(display_order, examples, "zh") + '</div>')
    L.append('</div>')

    for vid in ("V1", "V2", "V3", "V4", "V5", "V6"):
        fig = figures["en"].get(vid, {})
        L.append('<div class="fig-card">')
        L.append('<h3>' + _bi(f'{vid} — {_CARDS[vid]["en"][0]}',
                              f'{vid} — {_CARDS[vid]["zh"][0]}') + '</h3>')
        if fig.get("deferred"):
            L.append('<p class="deferred">'
                     + _bi(f'Not generated: {fig.get("reason", "")}',
                           f'未生成：{figures["zh"][vid].get("reason", "")}') + '</p>')
        else:
            L.append(f'<div class="plot" id="plot-{vid}"></div>')
        en = _CARDS[vid]["en"]
        zh = _CARDS[vid]["zh"]
        L.append('<p><strong>' + _bi("What am I looking at?", "这是什么？")
                 + '</strong> ' + _bi(en[1], zh[1]) + '</p>')
        L.append('<p><strong>' + _bi("How to read it?", "如何解读？")
                 + '</strong> ' + _bi(en[2], zh[2]) + '</p>')
        L.append('<p><strong>' + _bi("When should I investigate?", "何时需要进一步排查？")
                 + '</strong> ' + _bi(en[3], zh[3]) + '</p>')
        note_en = en[4].format(n=n_per_founder, m=multi_copy_min)
        note_zh = zh[4].format(n=n_per_founder, m=multi_copy_min)
        L.append('<p class="data-note"><strong>' + _bi("Data note:", "数据说明：")
                 + '</strong> ' + _bi(note_en, note_zh) + '</p>')
        L.append('</div>')

    lim_en = _LIMITS["en"]
    lim_zh = _LIMITS["zh"]
    L.append('<div class="limits"><h3>'
             + _bi(lim_en[0], lim_zh[0]) + '</h3>')
    L.append('<div class="i18n-en"><ul>'
             + "".join(f'<li>{x}</li>' for x in lim_en[1]) + '</ul></div>')
    L.append('<div class="i18n-zh"><ul>'
             + "".join(f'<li>{x}</li>' for x in lim_zh[1]) + '</ul></div>')
    L.append('</div>')
    L.append('</section>')
    path.write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    sys.exit(main())
