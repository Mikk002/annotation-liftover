#!/usr/bin/env python3
"""
Shared helpers for the panGC pipeline.

All scripts read `pipeline/config.yaml` (single source of truth) and resolve
paths relative to the pipeline root. Nothing here writes to the DB or mutates
inputs; it is pure plumbing (config load, path resolve, logging, checksums).
"""
from __future__ import annotations

import hashlib
import logging
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

try:
    import yaml
except ImportError:  # pragma: no cover
    sys.stderr.write(
        "ERROR: PyYAML not available in this interpreter.\n"
        "Use /usr/bin/python3 (has yaml) or `pip install pyyaml`.\n"
    )
    raise

# pipeline/ root = parent of scripts/
PIPELINE_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_CONFIG = PIPELINE_ROOT / "config.yaml"


def load_config(path: str | os.PathLike | None = None) -> dict:
    """Load config.yaml and return the parsed dict.

    A relative `path` is resolved against the current working directory; when
    omitted, the default `pipeline/config.yaml` is used.
    """
    cfg_path = Path(path) if path else DEFAULT_CONFIG
    if not cfg_path.is_absolute():
        cfg_path = Path.cwd() / cfg_path
    cfg_path = cfg_path.resolve()
    with open(cfg_path) as fh:
        cfg = yaml.safe_load(fh)
    cfg["_config_path"] = str(cfg_path)
    cfg["_root"] = str(PIPELINE_ROOT)
    return cfg


def resolve(cfg: dict, rel: str | os.PathLike) -> Path:
    """Resolve a config-relative path against the pipeline root."""
    p = Path(rel)
    if p.is_absolute():
        return p
    return (Path(cfg["_root"]) / p).resolve()


def expand(path: str | os.PathLike) -> str:
    """Expand ~ and env vars in a tool path string."""
    return os.path.expanduser(os.path.expandvars(str(path)))


def target_keys(cfg: dict) -> list[str]:
    """Founders that are annotation-transfer *targets* (non-anchor).

    The anchor is ``steps.liftoff.reference`` (nipT2T). Every other founder is
    a target whose evidence is inferred by the state machine. Backward
    compatible with the legacy scalar ``steps.liftoff.target``.
    """
    st = cfg["steps"]
    ref = st["liftoff"]["reference"]
    tgt = st["liftoff"].get("targets", st["liftoff"].get("target"))
    if isinstance(tgt, str):
        tgt = [tgt]
    return [t for t in (tgt or []) if t != ref]


def outputs_for(cfg: dict, tgt: str) -> dict[str, Path]:
    """Per-target output paths (liftoff / miniprot / classify / enriched).

    Derived from the target key so adding a founder needs no new ``outputs.*``
    entries. Mirrors the historical zh11 layout exactly.
    """
    work = resolve(cfg, cfg["steps"]["normalize"]["outdir"]).parent
    return {
        "liftoff_gff":      work / "02_liftoff"  / f"{tgt}.liftoff.raw.gff3",
        "liftoff_unmapped": work / "02_liftoff"  / f"{tgt}.liftoff.unmapped.txt",
        "cds_mapped":       work / "03_miniprot" / f"{tgt}.cds_mapped.gff3",
        "gene_status":      work / "04_classify" / f"{tgt}.gene_status.tsv",
        "enriched_gff":     work / "05_enriched" / f"{tgt}.enriched.gff3",
    }


def mcscanx_pairs(cfg: dict) -> list[tuple[str, str, str]]:
    """(pair_name, a_key, b_key) for every MCScanX run.

    Always includes the NIP-internal pair; then each target vs both NIP
    founders. Order matches the historical hardcoded list.
    """
    ref = cfg["steps"]["liftoff"]["reference"]
    pairs = [("nipMSU_vs_nipT2T", "nipMSU", "nipT2T")]
    for t in target_keys(cfg):
        pairs.append((f"{t}_vs_nipT2T", t, "nipT2T"))
        pairs.append((f"{t}_vs_nipMSU", t, "nipMSU"))
    return pairs


def namespace_of(cfg: dict, key: str) -> str:
    """gene_alias namespace for a founder (config ``namespace`` or the key)."""
    f = cfg.get("founders", {}).get(key, {})
    return f.get("namespace", key)


def setup_logging(level: str = "INFO") -> logging.Logger:
    logging.basicConfig(
        level=getattr(logging, level.upper(), logging.INFO),
        format="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
        stream=sys.stderr,
    )
    return logging.getLogger("pangc")


def sha256(path: str | os.PathLike, chunk: int = 1 << 20) -> str:
    """Streaming sha256 of a file (for analysis_file provenance)."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            block = fh.read(chunk)
            if not block:
                break
            h.update(block)
    return h.hexdigest()


def ensure_dir(path: str | os.PathLike) -> Path:
    p = Path(path)
    p.mkdir(parents=True, exist_ok=True)
    return p


def open_maybe_gz(path: str | os.PathLike):
    """Open a file for text reading, transparently handling .gz."""
    p = str(path)
    if p.endswith(".gz"):
        import gzip
        return gzip.open(p, "rt")
    return open(p)


def parse_gff_attrs(attr_str: str) -> dict:
    """Parse a GFF3 column-9 attribute string into a dict."""
    attrs: dict[str, str] = {}
    for kv in attr_str.strip().split(";"):
        kv = kv.strip()
        if not kv or "=" not in kv:
            continue
        k, v = kv.split("=", 1)
        attrs[k] = v
    return attrs


def fmt_attrs(attrs: dict) -> str:
    """Serialize an attribute dict back to a GFF3 column-9 string."""
    return ";".join(f"{k}={v}" for k, v in attrs.items() if v != "")


# ---------------------------------------------------------------------------
# Representative-transcript selection (ONE rule, ONE implementation)
# ---------------------------------------------------------------------------
# ⚠️ History: step 09 used `gene_seq.setdefault(gene, seq)` — "keep the first
#    transcript seen in the file". That is an UNDECLARED file-order assumption:
#    zh11.pep.fa lists `zh11_G000007.5` (63 aa) before `.1` (356 aa), so the
#    representative became the 63 aa isoform and the ortholog pair scored a
#    false pid=0.6667. The failure is silent and input-specific. Never select a
#    representative by file order again — always go through this function.

def _isoform_number(transcript_key: str) -> int:
    """Return the integer isoform suffix of `{gene}.{n}` (0 if unparseable)."""
    tail = transcript_key.rsplit(".", 1)[-1]
    try:
        return int(tail)
    except ValueError:
        return 0


def pick_representative(isoforms, rep_flag=None):
    """Choose the representative transcript for a gene. Deterministic.

    Parameters
    ----------
    isoforms : iterable of (transcript_key, length)
        All isoforms of one gene. `length` may be None (treated as 0).
    rep_flag : dict | set | None
        Transcript keys flagged `is_representative=Y` (MSU only). When given and
        at least one isoform is flagged, the flagged transcript wins.

    Rule
    ----
      - `rep_flag` given and non-empty  -> the flagged transcript (MSU curated
        model; README: "is the model the representative model"). Measured: 1 Y
        per gene; in 1,755 genes Y is SHORTER than the longest model, so it is a
        curation signal, not a length proxy.
      - otherwise                       -> longest; tie -> smallest isoform
        number.

    Returns the chosen transcript_key, or None for empty input.
    """
    items = [(tx, (ln or 0)) for tx, ln in isoforms]
    if not items:
        return None
    if rep_flag:
        flagged = [tx for tx, _ in items if tx in rep_flag]
        if flagged:
            # deterministic even if (unexpectedly) >1 flagged
            return min(flagged, key=_isoform_number)
    # longest; tie -> smallest isoform number
    return min(items, key=lambda it: (-it[1], _isoform_number(it[0])))[0]


# ---------------------------------------------------------------------------
# Alignment-based protein identity
# ---------------------------------------------------------------------------
# ⚠️ History: step 09 used a naive positional identity
#    `sum(a[i]==b[i]) / min(len(a),len(b))`. A single indel shifts the frame of
#    comparison for the rest of the sequence: for ZH01G00070 (one 3-aa indel)
#    the naive value is 0.3483 while the true alignment identity is 0.9916.
#    Never compare unaligned positions again.

_NW_FALLBACK_WARNED = False


def _nw_identity(a: str, b: str, match: int = 2, mismatch: int = -1,
                 gap: int = -2) -> float:
    """Pure-python Needleman-Wunsch identity (fallback when parasail is absent).

    Returns matches / alignment_length. O(len(a)*len(b)) time, O(min) space.
    """
    if not a or not b:
        return 0.0
    # keep the shorter sequence on the column axis to bound memory
    if len(a) < len(b):
        a, b = b, a
    n = len(b)
    neg = float("-inf")
    prev = [j * gap for j in range(n + 1)]      # scores, row 0
    prev_m = [0] * (n + 1)                       # matches along the path
    prev_l = list(range(n + 1))                  # alignment length along path
    for i in range(1, len(a) + 1):
        cur = [i * gap] + [neg] * n
        cur_m = [0] + [0] * n
        cur_l = [i] + [0] * n
        ai = a[i - 1]
        for j in range(1, n + 1):
            eq = (ai == b[j - 1])
            diag = prev[j - 1] + (match if eq else mismatch)
            up = prev[j] + gap
            left = cur[j - 1] + gap
            best = diag
            if up > best:
                best = up
            if left > best:
                best = left
            cur[j] = best
            if best == diag:
                cur_m[j] = prev_m[j - 1] + (1 if eq else 0)
                cur_l[j] = prev_l[j - 1] + 1
            elif best == up:
                cur_m[j] = prev_m[j]
                cur_l[j] = prev_l[j] + 1
            else:
                cur_m[j] = cur_m[j - 1]
                cur_l[j] = cur_l[j - 1] + 1
        prev, prev_m, prev_l = cur, cur_m, cur_l
    aln_len = prev_l[n]
    return (prev_m[n] / aln_len) if aln_len else 0.0


def alignment_identity(a: str, b: str) -> float:
    """Global-alignment identity = matches / alignment_length.

    Primary: parasail SIMD Needleman-Wunsch (BLOSUM62, gap open 11, extend 1).
    Fallback: pure-python NW (`_nw_identity`) when parasail is unavailable.

    ⚠️ Use `parasail.nw_stats` (NOT `parasail.nw`): only the `_stats` variant
    computes `.matches` / `.length`. Plain `nw` raises
    `AttributeError: 'Result' object has no stats`.
    """
    global _NW_FALLBACK_WARNED
    if not a or not b:
        return 0.0
    try:
        import parasail
    except ImportError:
        if not _NW_FALLBACK_WARNED:
            sys.stderr.write(
                "WARNING: parasail not available; using pure-python NW "
                "fallback for protein identity (slower).\n")
            _NW_FALLBACK_WARNED = True
        return _nw_identity(a, b)
    r = parasail.nw_stats(a, b, 11, 1, parasail.blosum62)
    return (r.matches / r.length) if r.length else 0.0


# ---------------------------------------------------------------------------
# Representative-transcript resolution (shared by steps 04 / 09 / 10)
# ---------------------------------------------------------------------------
def load_rep_flag(path) -> dict:
    """Return dict native_transcript_id -> True for is_representative=Y rows.

    Source: `all.locus_brief_info.7.0` (MSU7). Columns:
      chr locus model start stop ori is_TE is_expressed is_representative annotation
    The `model` column is the NATIVE transcript ID (e.g. LOC_Os01g01070.1),
    which the normalized GFF preserves as `orig_ID` on the mRNA feature.
    """
    out = {}
    p = Path(path)
    if not p.exists():
        return out
    with open(p) as fh:
        next(fh, None)  # header
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            if f[8].strip().upper() == "Y":
                out[f[2].strip()] = True
    return out


def read_fasta_lengths(path) -> dict:
    """Return dict sequence_name -> length (residues) for a FASTA file.

    Handles .gz transparently. The name is the first whitespace-delimited token
    of the header (e.g. `zh11_G000001.1`). Used to rank isoforms by PROTEIN
    length for representative selection (policy: non-MSU -> longest protein).
    """
    out = {}
    name = None
    n = 0
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    out[name] = n
                name = line[1:].split()[0]
                n = 0
            else:
                n += len(line.strip())
    if name:
        out[name] = n
    return out


def load_rep_tx(gff, rep_flag: dict, pep=None) -> dict:
    """Return dict gene_id -> representative transcript_key.

    Uses the shared `pick_representative` rule:
      - MSU (`rep_flag` matches) -> the curated `is_representative=Y` model,
        REGARDLESS of protein length (policy item 1).
      - otherwise                -> longest; tie -> smallest isoform number.

    Parameters
    ----------
    gff : path
        Normalized GFF3 (mRNA features carry `ID` and `orig_ID`).
    rep_flag : dict
        native_transcript_id -> True for `is_representative=Y` (MSU only).
    pep : dict | None
        transcript_key -> protein length (e.g. from `read_fasta_lengths`).
        When given, isoforms are ranked by PROTEIN length and isoforms with no
        protein (absent from `pep`) are EXCLUDED from selection — a non-coding
        isoform must never be chosen as representative. When None, the legacy
        mRNA-span ranking is used (backward compatible).
    """
    gene_iso = defaultdict(list)   # gene_id -> [(tx_key, length)]
    tx_orig = {}                   # tx_key -> native transcript id
    with open(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "mRNA":
                continue
            attrs = parse_gff_attrs(f[8])
            tx = attrs.get("ID", "")
            if not tx:
                continue
            gene = attrs.get("Parent", "") or tx.rsplit(".", 1)[0]
            if pep is not None:
                if tx not in pep:
                    continue          # no protein -> not a coding candidate
                length = pep[tx]
            else:
                length = int(f[4]) - int(f[3]) + 1   # legacy: mRNA span
            gene_iso[gene].append((tx, length))
            tx_orig[tx] = attrs.get("orig_ID", "")
    out = {}
    for gene, iso in gene_iso.items():
        flagged = {tx for tx, _ in iso if rep_flag.get(tx_orig.get(tx, ""))}
        out[gene] = pick_representative(iso, rep_flag=flagged or None)
    return out


def load_rep_tx_typed(gff, rep_flag: dict, pep=None) -> dict:
    """Return dict gene_id -> (representative transcript_key, selection_rule).

    Same selection logic as `load_rep_tx` (delegates to `pick_representative`),
    but ALSO reports WHY the representative was chosen, so the DB can record a
    `representative_type` (curated vs computational) and a `selection_rule`.

    selection_rule values
    ---------------------
      - "is_representative=Y"  -> the MSU curated model won (rep_flag matched).
      - "longest_complete_cds" -> no curated flag; the longest coding isoform
        won (tie -> smallest isoform number). "complete" = has a protein when
        `pep` is supplied (non-coding isoforms are excluded from selection).

    Returns {} for a gene with no selectable isoform (e.g. all isoforms lack a
    protein when `pep` is given). Callers must treat a missing gene as
    representative_type = NULL.
    """
    gene_iso = defaultdict(list)   # gene_id -> [(tx_key, length)]
    tx_orig = {}                   # tx_key -> native transcript id
    with open(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "mRNA":
                continue
            attrs = parse_gff_attrs(f[8])
            tx = attrs.get("ID", "")
            if not tx:
                continue
            gene = attrs.get("Parent", "") or tx.rsplit(".", 1)[0]
            if pep is not None:
                if tx not in pep:
                    continue          # no protein -> not a coding candidate
                length = pep[tx]
            else:
                length = int(f[4]) - int(f[3]) + 1   # legacy: mRNA span
            gene_iso[gene].append((tx, length))
            tx_orig[tx] = attrs.get("orig_ID", "")
    out = {}
    for gene, iso in gene_iso.items():
        flagged = {tx for tx, _ in iso if rep_flag.get(tx_orig.get(tx, ""))}
        rep = pick_representative(iso, rep_flag=flagged or None)
        if rep is None:
            continue
        rule = "is_representative=Y" if flagged else "longest_complete_cds"
        out[gene] = (rep, rule)
    return out


# Symbol must be a short, ID-like token (no spaces / underscores / dots).
_SYMBOL_RE = re.compile(r"^[A-Za-z][A-Za-z0-9-]{1,14}$")


def parse_locus_brief(path):
    """Parse MSU7 `all.locus_brief_info.7.0` ONCE.

    Returns (rep_flag, symbols):
      rep_flag : dict native_transcript_id -> True   (is_representative == Y)
      symbols  : dict native_locus_id      -> symbol (annotation prefix)

    Columns: chr locus model start stop ori is_TE is_expressed
             is_representative annotation
    The `model` column is the NATIVE transcript ID (e.g. LOC_Os01g01070.1);
    the `locus` column is the native gene ID (e.g. LOC_Os01g01070).
    """
    rep_flag = {}
    symbols = {}
    p = Path(path)
    if not p.exists():
        return rep_flag, symbols
    with open(p) as fh:
        next(fh, None)  # header
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 10:
                continue
            locus, model, is_rep, annot = f[1].strip(), f[2].strip(), \
                f[8].strip().upper(), f[9].strip()
            if is_rep == "Y":
                rep_flag[model] = True
            # symbol = prefix before " - " in the annotation
            if " - " in annot:
                sym = annot.split(" - ", 1)[0].strip()
                if _SYMBOL_RE.match(sym):
                    symbols[locus] = sym
    return rep_flag, symbols
