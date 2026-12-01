#!/usr/bin/env python3
"""16_liftoff_alignment_qc.py — per-gene Liftoff alignment QC (task 11-24).

Standalone sidecar: reads the already-saved minimap2 SAM + the raw Liftoff GFF3
+ `liftoff_evidence` (read-only) and emits a per-gene alignment QC table plus a
`liftoff_mapping_class` taxonomy. **No DB schema change, no DB rebuild, no
Liftoff rerun.**

Design: `.trellis/tasks/11-24-liftoff-alignment-qc/design.md`.
PRD:    `.trellis/tasks/11-24-liftoff-alignment-qc/prd.md` R1-R5.

Outputs:
  work/02_liftoff/liftoff_alignment_qc.tsv
  work/02_liftoff/liftoff_mapping_class_summary.tsv
"""
from __future__ import annotations

import argparse
import importlib.util
import re
import sqlite3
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

ANCHOR_GENOME_ID = 2
FOUNDER_GENOME_ID = {"zh11": 3, "r9311": 4}
FOUNDER_ORDER = ["zh11", "r9311"]

CLASSES = [
    "NO_HIT", "PARTIAL", "SPLIT", "MULTI_COPY", "CROSS_CHR", "LOW_IDENTITY",
    "CLEAN",
]

QC_HEADER = [
    "founder", "gene_id", "n_alignments", "n_primary", "n_secondary",
    "n_supplementary", "n_unmapped", "n_chromosomes", "n_strands",
    "best_chr", "best_start", "best_end", "best_mapq", "split", "cross_chr",
    "strand_conflict", "coverage", "identity", "mapped", "partial",
    "low_identity", "valid_orf", "matches_ref_protein", "liftoff_mapping_class",
]
SUMMARY_HEADER = ["founder", "liftoff_mapping_class", "n_genes", "rate"]

# FLAG bits
F_UNMAPPED = 0x4
F_SECONDARY = 0x100
F_SUPPLEMENTARY = 0x800
F_REVERSE = 0x10

_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def _ref_span(cigar: str) -> int:
    """Reference-consuming length from a CIGAR string."""
    if not cigar or cigar == "*":
        return 0
    return sum(int(n) for n, op in _CIGAR_RE.findall(cigar)
               if op in "MDN=X")


def resolve_sam(cfg: dict, founder: str) -> Path | None:
    """Resolve the SAM path (subdir first, then parent — path asymmetry)."""
    base = common.resolve(cfg, cfg["steps"]["liftoff"]["outdir"]) / "intermediate_files"
    for cand in (base / founder / "reference_all_to_target_all.sam",
                 base / "reference_all_to_target_all.sam"):
        if cand.exists():
            return cand
    return None


def parse_sam(path: Path) -> dict[str, dict]:
    """Single streaming pass; per-qname alignment stats (SAM is GO:query)."""
    stats: dict[str, dict] = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("@"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 11:
                continue
            qname = p[0]
            flag = int(p[1])
            rname = p[2]
            pos = int(p[3])
            mapq = int(p[4])
            cigar = p[5]
            st = stats.get(qname)
            if st is None:
                st = stats[qname] = {
                    "n_alignments": 0, "n_primary": 0, "n_secondary": 0,
                    "n_supplementary": 0, "n_unmapped": 0,
                    "chrs": set(), "strands": set(), "sa": False,
                    "best": None,  # (mapq, rname, pos, end)
                }
            st["n_alignments"] += 1
            if flag & F_UNMAPPED:
                st["n_unmapped"] += 1
                continue
            if flag & F_SECONDARY:
                st["n_secondary"] += 1
            elif flag & F_SUPPLEMENTARY:
                st["n_supplementary"] += 1
            else:
                st["n_primary"] += 1
            st["chrs"].add(rname)
            st["strands"].add("-" if flag & F_REVERSE else "+")
            for tag in p[11:]:
                if tag.startswith("SA:Z:"):
                    st["sa"] = True
                    break
            end = pos + max(_ref_span(cigar), len(p[9])) - 1
            is_primary = not (flag & (F_SECONDARY | F_SUPPLEMENTARY))
            cand = (1 if is_primary else 0, mapq, rname, pos, end)
            if st["best"] is None or cand > st["best"]:
                st["best"] = cand
    return stats


def parse_gff_attrs(path: Path) -> dict[str, dict]:
    """Per-gene attrs from the raw Liftoff GFF3 (gene + mRNA lines)."""
    out: dict[str, dict] = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            ftype = p[2]
            if ftype not in ("gene", "mRNA"):
                continue
            a = common.parse_gff_attrs(p[8])
            gid = a.get("ID", "")
            if ftype == "gene":
                rec = out.setdefault(gid, {
                    "coverage": None, "identity": None, "partial": False,
                    "low_identity": False, "valid_orf": False,
                    "matches_ref_protein": False,
                })
                if "coverage" in a:
                    rec["coverage"] = float(a["coverage"])
                if "sequence_ID" in a:
                    rec["identity"] = float(a["sequence_ID"])
                if a.get("partial_mapping") == "True":
                    rec["partial"] = True
                if a.get("low_identity") == "True":
                    rec["low_identity"] = True
            else:  # mRNA — Parent is the gene ID
                gid = a.get("Parent", "")
                rec = out.get(gid)
                if rec is None:
                    continue
                if a.get("valid_ORF") == "True":
                    rec["valid_orf"] = True
                if a.get("matches_ref_protein") == "True":
                    rec["matches_ref_protein"] = True
    return out


def load_liftoff_evidence(cur) -> dict[tuple[int, int], dict]:
    out: dict[tuple[int, int], dict] = {}
    for src, tgt, cov, ident, mapped in cur.execute(
        "SELECT source_gene_id, target_genome_id, coverage, identity, mapped "
        "FROM liftoff_evidence"
    ):
        out[(src, tgt)] = {"coverage": cov, "identity": ident, "mapped": mapped}
    return out


def classify(mapped: int, partial: bool, split: bool, n_secondary: int,
             cross_chr: bool, identity: float | None,
             multi_copy_min: int, low_identity_min: float) -> str:
    """Frozen precedence (Q1): first match wins."""
    if not mapped:
        return "NO_HIT"
    if partial:
        return "PARTIAL"
    if split:
        return "SPLIT"
    if n_secondary >= multi_copy_min:
        return "MULTI_COPY"
    if cross_chr:
        return "CROSS_CHR"
    if identity is not None and identity < low_identity_min:
        return "LOW_IDENTITY"
    return "CLEAN"


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Per-gene Liftoff alignment QC (task 11-24)."
    )
    ap.add_argument("--config", default=str(PIPELINE_ROOT / "config.yaml"))
    ap.add_argument("--outdir", default=None,
                    help="output dir (default: config liftoff_qc.outdir)")
    ap.add_argument("--founders", nargs="*", default=FOUNDER_ORDER)
    args = ap.parse_args()

    log = common.setup_logging()
    cfg = common.load_config(args.config)
    qc = cfg.get("liftoff_qc", {})
    multi_copy_min = int(qc.get("multi_copy_min", 3))
    low_identity_min = float(qc.get("low_identity_min", 0.9))
    outdir = Path(args.outdir) if args.outdir else common.resolve(
        cfg, qc.get("outdir", "work/02_liftoff"))
    common.ensure_dir(outdir)

    db_path = common.resolve(cfg, cfg["outputs"]["sqlite"])
    if not db_path.exists():
        log.error("required input missing: %s", db_path)
        return 2

    # anchor universe + gene_key map
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    cur = con.cursor()
    gid2key = {gid: key for gid, key in cur.execute(
        "SELECT gene_id, gene_key FROM gene WHERE genome_id=?", (ANCHOR_GENOME_ID,))}
    anchors = sorted(gid2key)
    n_anchor = len(anchors)
    liftoff_ev = load_liftoff_evidence(cur)
    con.close()
    log.info("anchor universe: %d", n_anchor)

    qc_rows: list[dict] = []
    summary_rows: list[dict] = []
    for f in args.founders:
        sam = resolve_sam(cfg, f)
        gff = common.resolve(cfg, cfg["steps"]["liftoff"]["outdir"]) / f"{f}.liftoff.raw.gff3"
        if sam is None or not gff.exists():
            log.error("missing SAM or GFF3 for %s (sam=%s gff=%s)", f, sam, gff)
            return 2
        log.info("%s: SAM=%s", f, sam)
        sam_stats = parse_sam(sam)
        gff_attrs = parse_gff_attrs(gff)
        fgid = FOUNDER_GENOME_ID[f]

        cls_counts = Counter()
        for gid in anchors:
            key = gid2key[gid]
            st = sam_stats.get(key)
            ga = gff_attrs.get(key, {})
            ev = liftoff_ev.get((gid, fgid), {})
            mapped = int(ev.get("mapped") or 0)
            coverage = ev.get("coverage")
            identity = ev.get("identity")
            if coverage is None:
                coverage = ga.get("coverage")
            if identity is None:
                identity = ga.get("identity")
            partial = bool(ga.get("partial"))
            low_identity = bool(ga.get("low_identity"))
            valid_orf = bool(ga.get("valid_orf"))
            matches_ref = bool(ga.get("matches_ref_protein"))

            if st is None:
                n_align = n_pri = n_sec = n_sup = n_unm = 0
                n_chr = n_str = 0
                best_chr = best_start = best_end = ""
                best_mapq = ""
                split = cross_chr = strand_conflict = False
            else:
                n_align = st["n_alignments"]
                n_pri = st["n_primary"]
                n_sec = st["n_secondary"]
                n_sup = st["n_supplementary"]
                n_unm = st["n_unmapped"]
                n_chr = len(st["chrs"])
                n_str = len(st["strands"])
                split = n_sup > 0 or st["sa"]
                cross_chr = n_chr > 1
                strand_conflict = n_str > 1
                b = st["best"]
                if b is not None:
                    _, best_mapq, best_chr, best_start, best_end = b
                else:
                    best_chr = best_start = best_end = best_mapq = ""

            cls = classify(mapped, partial, split, n_sec, cross_chr, identity,
                           multi_copy_min, low_identity_min)
            cls_counts[cls] += 1
            qc_rows.append({
                "founder": f, "gene_id": key,
                "n_alignments": n_align, "n_primary": n_pri,
                "n_secondary": n_sec, "n_supplementary": n_sup,
                "n_unmapped": n_unm, "n_chromosomes": n_chr, "n_strands": n_str,
                "best_chr": best_chr, "best_start": best_start,
                "best_end": best_end, "best_mapq": best_mapq,
                "split": int(split), "cross_chr": int(cross_chr),
                "strand_conflict": int(strand_conflict),
                "coverage": "" if coverage is None else coverage,
                "identity": "" if identity is None else identity,
                "mapped": mapped, "partial": int(partial),
                "low_identity": int(low_identity), "valid_orf": int(valid_orf),
                "matches_ref_protein": int(matches_ref),
                "liftoff_mapping_class": cls,
            })
        for cls in CLASSES:
            n = cls_counts.get(cls, 0)
            summary_rows.append({
                "founder": f, "liftoff_mapping_class": cls, "n_genes": n,
                "rate": round(n / n_anchor, 6) if n_anchor else 0.0,
            })
        log.info("%s class dist: %s", f, dict(cls_counts))

    bench.write_tsv(outdir / "liftoff_alignment_qc.tsv", QC_HEADER,
                    [[r.get(h, "") for h in QC_HEADER] for r in qc_rows])
    bench.write_tsv(outdir / "liftoff_mapping_class_summary.tsv", SUMMARY_HEADER,
                    [[r.get(h, "") for h in SUMMARY_HEADER] for r in summary_rows])
    log.info("wrote %s", outdir / "liftoff_alignment_qc.tsv")
    log.info("wrote %s", outdir / "liftoff_mapping_class_summary.tsv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
