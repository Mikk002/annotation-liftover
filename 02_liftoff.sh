#!/usr/bin/env bash
# =============================================================================
# Step 02 — Liftoff 注释转移 (nipT2T -> zh11)
# -----------------------------------------------------------------------------
# FRAMEWORK §2.2 Step 1. 把 nipT2T 的完整基因模型（gene+mRNA+CDS+exon+UTR）
# 转移到 zh11 基因组坐标。
#
# ⚠️ liftoff v1.6.3 位置参数：target 在前，reference 在后
#    liftoff -g <ref.gff> -o <out> -u <unmapped> -dir <inter> -p N <target.fa> <ref.fa>
# ⚠️ -g GFF 必须完整（gene-only GFF 会产出 gene-only 输出）
#
# 用法:
#   bash pipeline/scripts/02_liftoff.sh [config.yaml]
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
CONFIG="${1:-$PIPELINE_ROOT/config.yaml}"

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

LIFTOFF="$(read_cfg tools.liftoff)"
REF_KEY="$(read_cfg steps.liftoff.reference)"
THREADS="$(read_cfg steps.liftoff.threads)"
OUTDIR="$(read_cfg steps.liftoff.outdir)"
NORM_DIR="$(read_cfg steps.normalize.outdir)"
CDS_ANNOTATE="$(read_cfg steps.liftoff.cds_annotate 2>/dev/null || echo true)"

# ⭐ Config-driven target list (steps.liftoff.targets; backward-compat scalar).
TARGET_KEYS="$(/usr/bin/python3 - "$CONFIG" <<'PY'
import sys, yaml
cfg = yaml.safe_load(open(sys.argv[1]))
t = cfg["steps"]["liftoff"].get("targets")
if t is None:
    t = [cfg["steps"]["liftoff"]["target"]]
print(" ".join(t))
PY
)"

[[ "$OUTDIR"   != /* ]] && OUTDIR="$PIPELINE_ROOT/$OUTDIR"
[[ "$NORM_DIR" != /* ]] && NORM_DIR="$PIPELINE_ROOT/$NORM_DIR"

# ⚠️ liftoff shells out to `minimap2` BY NAME. Compute nodes have no conda
# activation, so put the liftoff binary's own bin/ dir on PATH (minimap2 lives
# beside it in the pangeno env). Without this: FileNotFoundError: 'minimap2'.
export PATH="$(dirname "$LIFTOFF"):$PATH"

REF_GFF="$NORM_DIR/$REF_KEY.gff3"
REF_FA="$NORM_DIR/$REF_KEY.fasta"

echo "[02_liftoff] liftoff   = $LIFTOFF"
echo "[02_liftoff] reference = $REF_KEY ($REF_GFF)"
echo "[02_liftoff] targets   = $TARGET_KEYS"

for f in "$LIFTOFF" "$REF_GFF" "$REF_FA"; do
  [[ -e "$f" ]] || { echo "[02_liftoff] ERROR: missing $f" >&2; exit 1; }
done

mkdir -p "$OUTDIR"

run_target() {
  local TGT_KEY="$1"
  local TGT_FA="$NORM_DIR/$TGT_KEY.fasta"
  local OUT_GFF="$OUTDIR/$TGT_KEY.liftoff.raw.gff3"
  local UNMAPPED="$OUTDIR/$TGT_KEY.liftoff.unmapped.txt"
  local INTER="$OUTDIR/intermediate_files/$TGT_KEY"

  echo "[02_liftoff] --- target = $TGT_KEY ($TGT_FA) ---"
  [[ -e "$TGT_FA" ]] || { echo "[02_liftoff] ERROR: missing $TGT_FA" >&2; exit 1; }
  mkdir -p "$INTER"

  if [[ "${FORCE:-0}" != "1" && -s "$OUT_GFF" ]]; then
    echo "[02_liftoff] output exists, skipping (FORCE=1 to redo)"
  else
    echo "[02_liftoff] running liftoff (threads=$THREADS, cds_annotate=$CDS_ANNOTATE) ..."
    # -cds: 给每个 CDS 标注状态（partial / missing start / missing stop /
    #       inframe stop codon）→ 多提供 evidence，由 Evidence Layer 决定可信度。
    # 不降低 -a/-s，不用 -exclude_partial（保留 partial 映射）。
    local CDS_FLAG=()
    [[ "$CDS_ANNOTATE" == "true" || "$CDS_ANNOTATE" == "True" ]] && CDS_FLAG=(-cds)
    # positional: target first, reference second
    "$LIFTOFF" -g "$REF_GFF" \
      -o "$OUT_GFF" \
      -u "$UNMAPPED" \
      -dir "$INTER" \
      -p "$THREADS" \
      "${CDS_FLAG[@]}" \
      "$TGT_FA" "$REF_FA"
    echo "[02_liftoff] done"
  fi

  # --- validation ------------------------------------------------------------
  echo "[02_liftoff] validating $TGT_KEY ..."
  /usr/bin/python3 - "$OUT_GFF" "$UNMAPPED" <<'PY'
import sys
from collections import Counter

types = Counter()
genes = set()
with open(sys.argv[1]) as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9:
            continue
        types[p[2]] += 1
        if p[2] == "gene":
            for a in p[8].split(";"):
                if a.startswith("ID="):
                    genes.add(a[3:])
                    break

unmapped = 0
try:
    with open(sys.argv[2]) as fh:
        unmapped = sum(1 for l in fh if l.strip())
except FileNotFoundError:
    pass

print(f"  feature types : {dict(types)}")
print(f"  mapped genes  : {len(genes)}")
print(f"  unmapped genes: {unmapped}")

if types.get("mRNA", 0) == 0:
    sys.exit("  ERROR: no mRNA in output — GFF was gene-only?")
if types.get("CDS", 0) == 0:
    sys.exit("  ERROR: no CDS in output — incomplete GFF")
print("  OK")
PY
}

for TGT_KEY in $TARGET_KEYS; do
  run_target "$TGT_KEY"
done

echo "[02_liftoff] complete"
