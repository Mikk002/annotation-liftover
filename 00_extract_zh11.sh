#!/usr/bin/env bash
# =============================================================================
# Step 00 — gffread 固化 (ZH11 CDS/pep extraction)
# -----------------------------------------------------------------------------
# 把已手工执行的 gffread 调用固化为可复现脚本。
#   gffread <gff> -g <genome> -x <cds.fa> -y <pep.fa>
# 幂等：输出存在且非空则跳过（除非 FORCE=1）。
#
# 用法:
#   bash pipeline/scripts/00_extract_zh11.sh [config.yaml]
#   FORCE=1 bash pipeline/scripts/00_extract_zh11.sh
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
CONFIG="${1:-$PIPELINE_ROOT/config.yaml}"

# --- read paths from config.yaml (single source of truth) --------------------
read_cfg() {
  /usr/bin/python3 - "$CONFIG" "$1" <<'PY'
import sys, yaml
cfg = yaml.safe_load(open(sys.argv[1]))
node = cfg
for key in sys.argv[2].split("."):
    node = node[key]
print(node)
PY
}

GFFREAD="$(read_cfg tools.gffread)"
GFF="$(read_cfg steps.extract_zh11.gff)"
GENOME="$(read_cfg steps.extract_zh11.genome)"
CDS_OUT="$(read_cfg steps.extract_zh11.cds_out)"
PEP_OUT="$(read_cfg steps.extract_zh11.pep_out)"
# ⭐ -V: discard mRNAs whose CDS contain in-frame stop codons (requires -g).
#    gffread otherwise emits '.' for those internal stops, and DIAMOND 2.2.8
#    hangs FOREVER loading a query containing '.' (verified: 18h hang).
#    -V drops exactly the broken transcripts (524/83713) — the targeted fix.
#    (Do NOT use -J: it also drops 5404 transcripts lacking a start codon,
#     which are legitimate partial models we want to keep.)
DISCARD_INFRAME_STOP="$(read_cfg steps.extract_zh11.discard_inframe_stop 2>/dev/null || echo false)"
INTERNAL_STOP_REPORT="$(read_cfg steps.extract_zh11.internal_stop_report 2>/dev/null || echo "")"
GFFREAD_FLAGS=""
# ⚠️ PyYAML prints Python bools as "True"/"False" (capitalized) — compare
#    case-insensitively, not against lowercase "true".
case "${DISCARD_INFRAME_STOP,,}" in
  true|1|yes) GFFREAD_FLAGS="-V" ;;
esac
[[ -n "$INTERNAL_STOP_REPORT" && "$INTERNAL_STOP_REPORT" != /* ]] && \
  INTERNAL_STOP_REPORT="$PIPELINE_ROOT/$INTERNAL_STOP_REPORT"

# resolve relative to pipeline root
[[ "$GFF"     != /* ]] && GFF="$PIPELINE_ROOT/$GFF"
[[ "$GENOME"  != /* ]] && GENOME="$PIPELINE_ROOT/$GENOME"
[[ "$CDS_OUT" != /* ]] && CDS_OUT="$PIPELINE_ROOT/$CDS_OUT"
[[ "$PEP_OUT" != /* ]] && PEP_OUT="$PIPELINE_ROOT/$PEP_OUT"

echo "[00_extract_zh11] gffread = $GFFREAD"
echo "[00_extract_zh11] gff     = $GFF"
echo "[00_extract_zh11] genome  = $GENOME"

for f in "$GFFREAD" "$GFF" "$GENOME"; do
  if [[ ! -e "$f" ]]; then
    echo "[00_extract_zh11] ERROR: missing input: $f" >&2
    exit 1
  fi
done

mkdir -p "$(dirname "$CDS_OUT")" "$(dirname "$PEP_OUT")"

# -----------------------------------------------------------------------------
# Plan C — three layers, three artifacts:
#   * Annotation layer : CDS_OUT = gffread WITHOUT -V → ALL transcripts kept
#                        (broken models are real genes; keep them as evidence).
#   * Homology layer   : PEP_OUT = gffread WITH -V → broken transcripts dropped
#                        so MCScanX / OrthoFinder never see a '.'.
#   * QC record        : internal_stop.tsv from the baseline CDS (below).
# Two gffread runs (fast, ~10s each) so the CDS stays complete while the pep
# stays clean. Both derive from the same GFF+genome → consistent by construction.
# -----------------------------------------------------------------------------
if [[ "${FORCE:-0}" != "1" && -s "$CDS_OUT" && -s "$PEP_OUT" ]]; then
  echo "[00_extract_zh11] outputs exist, skipping (set FORCE=1 to redo)"
else
  echo "[00_extract_zh11] running gffread (baseline CDS, all transcripts) ..."
  "$GFFREAD" "$GFF" -g "$GENOME" -x "$CDS_OUT"
  echo "[00_extract_zh11] running gffread (pep, flags: ${GFFREAD_FLAGS:-none}) ..."
  # shellcheck disable=SC2086
  "$GFFREAD" "$GFF" -g "$GENOME" $GFFREAD_FLAGS -y "$PEP_OUT"
  echo "[00_extract_zh11] done"
fi

# --- QC record: internal stop codon report (Plan C) --------------------------
# Translate the baseline CDS ourselves (do NOT trust gffread's '.' output) and
# record every transcript with an in-frame stop codon. This is the traceable
# record of exactly which transcripts were dropped from the homology layer.
if [[ -n "$INTERNAL_STOP_REPORT" ]]; then
  echo "[00_extract_zh11] writing internal stop report ..."
  /usr/local/python3.12/bin/python3 "$SCRIPT_DIR/00_internal_stop_report.py" \
    "$CDS_OUT" "$INTERNAL_STOP_REPORT"
fi

# --- validation --------------------------------------------------------------
echo "[00_extract_zh11] validating ..."
/usr/bin/python3 - "$CDS_OUT" "$PEP_OUT" <<'PY'
import sys

def read_fasta(path):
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

cds = read_fasta(sys.argv[1])
pep = read_fasta(sys.argv[2])
print(f"  CDS transcripts : {len(cds)}")
print(f"  PEP transcripts : {len(pep)}")

if not cds:
    sys.exit("  ERROR: no CDS sequences extracted")

mod3 = sum(1 for s in cds.values() if len(s) % 3 == 0)
print(f"  CDS len %3==0   : {mod3}/{len(cds)} ({100*mod3/len(cds):.1f}%)")

start_m = sum(1 for s in pep.values() if s.startswith("M"))
print(f"  PEP start with M: {start_m}/{len(pep)} ({100*start_m/len(pep):.1f}%)")

internal_stop = sum(1 for s in pep.values() if "*" in s[:-1])
print(f"  PEP internal *  : {internal_stop}")

# ⚠️ gffread emits '.' (NOT '*') for internal stop codons. A validation that
#    only checks '*' silently passes while hundreds of transcripts are broken.
#    These dots make DIAMOND 2.2.8 hang forever. Detect them explicitly.
dot = sum(1 for s in pep.values() if "." in s)
print(f"  PEP with '.'    : {dot}")

if mod3 / len(cds) < 0.90:
    sys.exit("  ERROR: <90% of CDS are multiples of 3 — check GFF/phase")
if dot:
    sys.exit(f"  ERROR: {dot} PEP sequences contain '.' (internal stop codons) "
             "— broken gene models; set steps.extract_zh11.discard_inframe_stop: true (-V)")
print("  OK")
PY

echo "[00_extract_zh11] complete"
