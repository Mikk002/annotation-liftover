#!/usr/bin/env python3
"""
Step 04 — Preliminary coding assessment (existence + coding integrity).

Cross-references Liftoff (structural transfer) and miniprot (protein->DNA)
to assign each source gene (nipT2T) a PRELIMINARY coding status in the target
(zh11). This is NOT the final biological conclusion — it is one input to the
later evidence layers.

  INTACT           liftoff success + CDS complete (full-length, no frameshift)
  DISRUPTED        liftoff success + CDS truncated (premature stop / frameshift)
  FOOTPRINT        liftoff failed + CDS partial/complete (sequence exists, structure differs)
  CANDIDATE_ABSENT liftoff failed + no CDS hit + NOT in an assembly gap
  UNRESOLVED       liftoff failed + no CDS hit + falls in an N-gap (assembly_gap_guard)

⚠️ 语义分层（重要）：
  本步只产出 `coding_status`（初步编码评估），**不是**最终生物学结论。
  后续证据尚未进入判断：MCScanX 共线性、OrthoFinder 同源、SV、assembly gap、
  protein/domain 分化。真正的最终结论在 Step 10 的 `gene_conclusion`。

  证据链分层：
    Step 04  → coding_status        （本步，初步）
    Step 08+ → existence / orthology / structure / protein
    Step 10  → evidence_summary     （跨工具汇总）
    最后     → gene_conclusion      （最终生物学结论）

  因此输出列名为 `coding_status`（而非 `final_status`），避免与 Step 10 的
  `gene_conclusion` 产生语义冲突。

⚠️ 不叫 Functional（结论太强）；INTACT 只是链条起点（design.md §2.3）。

Because step 01 normalized all IDs, liftoff output and miniprot output both
carry `{prefix}_G{NNNNNN}` IDs — no cross-namespace mapping needed.

Usage:
  python3 pipeline/scripts/04_classify.py --config pipeline/config.yaml
"""
from __future__ import annotations

import argparse
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (  # noqa: E402
    ensure_dir, load_config, load_rep_flag, load_rep_tx, open_maybe_gz,
    outputs_for, parse_gff_attrs, read_fasta_lengths, resolve, setup_logging,
    target_keys,
)

log = setup_logging()

# thresholds (overridable from config.thresholds.gene_model)
MIN_CDS_LENGTH = 90
MIN_PROTEIN_LENGTH = 30
IDENTICAL_IDENTITY = 0.99


def parse_liftoff(gff_path: Path):
    """Return (mapped_gene_ids, gene_span dict)."""
    mapped = set()
    span = {}
    with open(gff_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "gene":
                continue
            attrs = parse_gff_attrs(p[8])
            gid = attrs.get("ID", "")
            if gid:
                mapped.add(gid)
                span[gid] = (p[0], int(p[3]), int(p[4]))
    return mapped, span


def parse_unmapped(path: Path) -> set:
    out = set()
    if not path.exists():
        return out
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line:
                out.add(line.split()[0])
    return out


def parse_pep_lengths(path: Path) -> dict:
    lengths = {}
    name = None
    n = 0
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    lengths[name] = n
                name = line[1:].split()[0]
                n = 0
            else:
                n += len(line.strip())
    if name:
        lengths[name] = n
    return lengths


def parse_miniprot_hits(path: Path) -> dict:
    """Return dict: query_name -> list of (qstart, qend, qlen, nmatch, tlen)."""
    hits = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if not line.startswith("##PAF"):
                continue
            parts = line.rstrip("\n").split()
            # ##PAF qname qlen qstart qend strand rname rlen rstart rend nmatch tlen [tags]
            if len(parts) >= 12:
                qname = parts[1]
                qlen = int(parts[2])
                qstart = int(parts[3])
                qend = int(parts[4])
                nmatch = int(parts[10])
                tlen = int(parts[11])
                hits[qname].append((qstart, qend, qlen, nmatch, tlen))
    return hits


def classify_cds_hit(hits, cds_len: int) -> str:
    """complete / truncated / partial / none.

    `hits` MUST be the hits of the REPRESENTATIVE isoform only (see main()).
    Passing the union of all isoform hits makes a short isoform's end-to-end
    alignment (cov=1.0 against its own short qlen) masquerade as a complete
    CDS — the same max-coverage trap as 10_build_db.py.
    """
    if not hits:
        return "none"
    best_cov = 0.0
    best_from_zero = False
    for (qstart, qend, qlen, nmatch, tlen) in hits:
        ql = qlen or cds_len
        cov = (qend - qstart) / ql if ql else 0.0
        if cov > best_cov:
            best_cov = cov
            best_from_zero = (qstart == 0)
    if best_cov >= 0.9 and best_from_zero:
        return "complete"
    if best_from_zero and best_cov >= 0.3:
        return "truncated"
    return "partial"


def load_gap_regions(fasta_fai: Path, min_gap: int = 100) -> dict:
    """Return dict seqid -> list of (start,end) N-gap intervals (1-based).

    Fast path: a gap-free T2T assembly has no N runs, so we short-circuit as
    soon as a sequence line contains no 'N'. Only lines that actually contain
    'N' are scanned with a regex (avoids the O(genome) char-by-char loop).
    """
    gaps = defaultdict(list)
    fa = Path(str(fasta_fai).replace(".fai", ""))
    if not fa.exists():
        return gaps
    name = None
    pos = 0
    run_start = None
    n_re = re.compile(r"N+")
    with open(fa) as fh:
        for line in fh:
            if line.startswith(">"):
                if name and run_start is not None:
                    gaps[name].append((run_start, pos))
                name = line[1:].split()[0]
                pos = 0
                run_start = None
                continue
            s = line.strip().upper()
            if "N" not in s:
                # no N on this line; close any open run at the line boundary
                if run_start is not None:
                    if pos - run_start + 1 >= min_gap:
                        gaps[name].append((run_start, pos))
                    run_start = None
                pos += len(s)
                continue
            for m in n_re.finditer(s):
                gs = pos + m.start() + 1
                ge = pos + m.end()
                if ge - gs + 1 >= min_gap:
                    gaps[name].append((gs, ge))
            pos += len(s)
        if name and run_start is not None:
            gaps[name].append((run_start, pos))
    return gaps


def in_gap(seqid: str, start: int, end: int, gaps: dict) -> bool:
    for (gs, ge) in gaps.get(seqid, []):
        if start <= ge and end >= gs:
            return True
    return False


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC step 04 classify")
    ap.add_argument("--config", default=None)
    ap.add_argument("--target", default=None,
                    help="classify a single target key (default: all targets)")
    args = ap.parse_args()

    cfg = load_config(args.config)
    st = cfg["steps"]
    outdir = ensure_dir(resolve(cfg, st["classify"]["outdir"]))
    norm = resolve(cfg, st["normalize"]["outdir"])

    ref_key = st["liftoff"]["reference"]

    thr = cfg.get("thresholds", {}).get("gene_model", {})
    min_cds = thr.get("min_cds_length", MIN_CDS_LENGTH)

    # ⭐ Representative-isoform selection (shared rule, see _common.py).
    #    miniprot queries are the reference (nipT2T) proteins, so the rep map
    #    is built ONCE for the reference genome and reused for every target.
    rep_flag = load_rep_flag(resolve(cfg, "data/nipMSU/all.locus_brief_info.7.0"))
    # Rank isoforms by PROTEIN length (policy: non-MSU -> longest protein;
    # MSU -> curated is_representative=Y).
    ref_pep_len = read_fasta_lengths(norm / f"{ref_key}.pep.fa")
    rep_tx = load_rep_tx(norm / f"{ref_key}.gff3", rep_flag, ref_pep_len)

    targets = [args.target] if args.target else target_keys(cfg)
    if not targets:
        log.error("no targets configured (steps.liftoff.targets)")
        return 1

    for tgt_key in targets:
        outs = outputs_for(cfg, tgt_key)
        liftoff_gff = outs["liftoff_gff"]
        unmapped = outs["liftoff_unmapped"]
        miniprot_gff = outs["cds_mapped"]
        tgt_fai = norm / f"{tgt_key}.fasta.fai"

        log.info("=== target %s ===", tgt_key)
        log.info("liftoff  : %s", liftoff_gff)
        log.info("unmapped : %s", unmapped)
        log.info("miniprot : %s", miniprot_gff)

        mapped, span = parse_liftoff(liftoff_gff)
        unmapped_ids = parse_unmapped(unmapped)
        hits = parse_miniprot_hits(miniprot_gff)
        log.info("mapped=%d unmapped=%d miniprot_queries=%d",
                 len(mapped), len(unmapped_ids), len(hits))

        gap_guard = st["classify"].get("assembly_gap_guard", True)
        gaps = load_gap_regions(tgt_fai) if gap_guard else {}
        if gap_guard:
            log.info("gap regions: %d seqids", len(gaps))

        all_genes = mapped | unmapped_ids
        rows = []
        counts = Counter()
        for gid in sorted(all_genes):
            liftoff_ok = gid in mapped
            rtx = rep_tx.get(gid)
            gene_hits = hits.get(rtx, []) if rtx else []
            cds_status = classify_cds_hit(gene_hits, 0)

            if liftoff_ok and cds_status == "complete":
                coding_status, reason = "INTACT", "liftoff_ok_cds_complete"
            elif liftoff_ok and cds_status == "truncated":
                coding_status, reason = "DISRUPTED", "premature_stop_or_frameshift"
            elif liftoff_ok and cds_status in ("partial", "none"):
                coding_status, reason = "INTACT", f"liftoff_ok_cds_{cds_status}"
            elif not liftoff_ok and cds_status in ("complete", "partial"):
                coding_status, reason = "FOOTPRINT", f"cds_{cds_status}_liftoff_failed"
            elif not liftoff_ok and cds_status == "truncated":
                coding_status, reason = "DISRUPTED", "cds_truncated_liftoff_failed"
            else:
                # no liftoff, no cds hit -> absent or unresolved (gap guard)
                if gap_guard and gid in span and in_gap(*span[gid], gaps):
                    coding_status, reason = "UNRESOLVED", "in_assembly_gap"
                else:
                    coding_status, reason = "CANDIDATE_ABSENT", "no_hit"

            counts[coding_status] += 1
            rows.append((gid, "success" if liftoff_ok else "failed",
                         cds_status, coding_status, reason))

        out_tsv = outdir / f"{tgt_key}.gene_status.tsv"
        with open(out_tsv, "w") as fh:
            # ⚠️ 列名 `coding_status`（非 final_status）：这是初步编码评估，
            #    最终生物学结论在 Step 10 的 gene_conclusion。
            fh.write("gene_id\tliftoff_status\tcds_hit_status\tcoding_status\treason\n")
            for r in rows:
                fh.write("\t".join(r) + "\n")

        log.info("=== summary %s (%d genes) ===", tgt_key, len(rows))
        for cls in st["classify"]["classes"]:
            log.info("  %-16s %d", cls, counts.get(cls, 0))
        log.info("output: %s", out_tsv)
    return 0


if __name__ == "__main__":
    sys.exit(main())
