#!/usr/bin/env bash
# =============================================================================
# Step 03 — miniprot protein 回比对 (nipT2T official protein -> zh11 DNA)
# -----------------------------------------------------------------------------
# FRAMEWORK §2.2 Step 2. 用 nipT2T 官方 protein 比对到 zh11 基因组，
# 得到 CDS 层面的 coverage / frameshift / premature-stop 证据。
#
# ⚠️ 使用官方 clean protein（勿自译，§2.3.4）
# ⚠️ -Iut16 = 官方 protein → DNA（intron-aware, translated）
#
# 用法:
#   bash pipeline/scripts/03_miniprot.sh [config.yaml]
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

MINIPROT="$(read_cfg tools.miniprot)"
REF_KEY="$(read_cfg steps.miniprot.reference_pep)"
THREADS="$(read_cfg steps.miniprot.threads)"
FLAGS="$(read_cfg steps.miniprot.flags)"
OUTDIR="$(read_cfg steps.miniprot.outdir)"
NORM_DIR="$(read_cfg steps.normalize.outdir)"
BUILD_INDEX="$(read_cfg steps.miniprot.build_index 2>/dev/null || echo true)"

# ⭐ Config-driven target list (steps.miniprot.targets; backward-compat scalar).
TARGET_KEYS="$(/usr/bin/python3 - "$CONFIG" <<'PY'
import sys, yaml
cfg = yaml.safe_load(open(sys.argv[1]))
t = cfg["steps"]["miniprot"].get("targets")
if t is None:
    t = [cfg["steps"]["miniprot"]["target"]]
print(" ".join(t))
PY
)"

[[ "$OUTDIR"   != /* ]] && OUTDIR="$PIPELINE_ROOT/$OUTDIR"
[[ "$NORM_DIR" != /* ]] && NORM_DIR="$PIPELINE_ROOT/$NORM_DIR"

REF_PEP="$NORM_DIR/$REF_KEY.pep.fa"

# -Iu = intron-aware + print unmapped queries in PAF; -t threads.
# When an index is used, the reference FASTA arg is replaced by the .mpi file.
# (The configured FLAGS "-Iut16" is the combined short form of -I -u -t16;
#  for the index path we pass -Iu explicitly and -t separately.)
MAP_FLAGS="-Iu"

echo "[03_miniprot] miniprot  = $MINIPROT"
echo "[03_miniprot] ref pep   = $REF_PEP"
echo "[03_miniprot] targets   = $TARGET_KEYS"
echo "[03_miniprot] flags     = $FLAGS"

for f in "$MINIPROT" "$REF_PEP"; do
  [[ -e "$f" ]] || { echo "[03_miniprot] ERROR: missing $f" >&2; exit 1; }
done

mkdir -p "$OUTDIR"

run_target() {
  local TGT_KEY="$1"
  local TGT_FA="$NORM_DIR/$TGT_KEY.fasta"
  local OUT_GFF="$OUTDIR/$TGT_KEY.cds_mapped.gff3"
  local ERRLOG="$OUTDIR/$TGT_KEY.miniprot.stderr"
  local MPI="$OUTDIR/$TGT_KEY.mpi"

  echo "[03_miniprot] --- target = $TGT_KEY ($TGT_FA) ---"
  [[ -e "$TGT_FA" ]] || { echo "[03_miniprot] ERROR: missing $TGT_FA" >&2; exit 1; }

  if [[ "${FORCE:-0}" != "1" && -s "$OUT_GFF" ]]; then
    echo "[03_miniprot] output exists, skipping (FORCE=1 to redo)"
  else
    # --- build reusable index (optional) ------------------------------------
    local USE_INDEX=0
    if [[ "$BUILD_INDEX" == "true" || "$BUILD_INDEX" == "True" ]]; then
      if [[ "${FORCE:-0}" != "1" && -s "$MPI" ]]; then
        echo "[03_miniprot] index exists, reusing: $MPI"
      else
        echo "[03_miniprot] building index (threads=$THREADS) ..."
        "$MINIPROT" -t "$THREADS" -d "$MPI" "$TGT_FA" 2> "$ERRLOG"
      fi
      USE_INDEX=1
    fi

    echo "[03_miniprot] running miniprot (threads=$THREADS, index=$USE_INDEX) ..."
    if [[ "$USE_INDEX" == "1" ]]; then
      "$MINIPROT" $MAP_FLAGS -t "$THREADS" --gff "$MPI" "$REF_PEP" \
        > "$OUT_GFF" 2>> "$ERRLOG"
    else
      # shellcheck disable=SC2086
      "$MINIPROT" $FLAGS -t "$THREADS" --gff "$TGT_FA" "$REF_PEP" \
        > "$OUT_GFF" 2>> "$ERRLOG"
    fi
    echo "[03_miniprot] done"
  fi

  # --- validation ----------------------------------------------------------
  echo "[03_miniprot] validating $TGT_KEY ..."
  /usr/bin/python3 - "$OUT_GFF" <<'PY'
import sys
from collections import Counter

paf = 0
types = Counter()
with open(sys.argv[1]) as fh:
    for line in fh:
        if line.startswith("##PAF"):
            paf += 1
        elif line.startswith("#"):
            continue
        else:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 9:
                types[p[2]] += 1

print(f"  ##PAF records : {paf}")
print(f"  feature types : {dict(types)}")
if paf == 0:
    sys.exit("  ERROR: no ##PAF records — miniprot produced nothing")
print("  OK")
PY
}

for TGT_KEY in $TARGET_KEYS; do
  run_target "$TGT_KEY"
done

echo "[03_miniprot] complete"
