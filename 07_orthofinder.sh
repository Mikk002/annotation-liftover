#!/usr/bin/env bash
# =============================================================================
# Step 07 — OrthoFinder orthogroups (validate NIP + infer ZH11)
# -----------------------------------------------------------------------------
# FRAMEWORK §2.2. 对 3 个 founder 的蛋白做正交组分析。
# ⭐ 保留 gene tree / pairwise orthologue（不只 Orthogroups.tsv）
# ⭐ 不用于重建 NIP 映射（官方 crosswalk 是 ground truth）
#
# 用法:
#   bash pipeline/scripts/07_orthofinder.sh [config.yaml]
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

ORTHOFINDER="$(read_cfg tools.orthofinder)"
OF_PYTHON="$(read_cfg tools.orthofinder_python)"
OUTDIR="$(read_cfg steps.orthofinder.outdir)"
NORM_DIR="$(read_cfg steps.normalize.outdir)"
THREADS="$(read_cfg steps.orthofinder.threads)"
INFLATION="$(read_cfg steps.orthofinder.mcl_inflation)"
SEARCH="$(read_cfg steps.orthofinder.search_method)"

[[ "$OUTDIR"   != /* ]] && OUTDIR="$PIPELINE_ROOT/$OUTDIR"
[[ "$NORM_DIR" != /* ]] && NORM_DIR="$PIPELINE_ROOT/$NORM_DIR"
ORTHOFINDER="$(eval echo "$ORTHOFINDER")"
OF_PYTHON="$(eval echo "$OF_PYTHON")"

# ⚠️ OrthoFinder shells out to `diamond`/`mcl`/`fastme` by bare name, so the
#    env's bin dir must be on PATH (compute nodes have no conda activation).
OF_BIN="$(dirname "$OF_PYTHON")"
export PATH="$OF_BIN:$PATH"

mkdir -p "$OUTDIR"

# OrthoFinder wants one FASTA per species in a single input dir
INPUT_DIR="$OUTDIR/input_proteomes"
mkdir -p "$INPUT_DIR"
# ⭐ Config-driven founder list (all founders, incl. every liftoff target).
FOUNDER_KEYS="$(/usr/bin/python3 - "$CONFIG" <<'PY'
import sys, yaml
cfg = yaml.safe_load(open(sys.argv[1]))
print(" ".join(cfg["founders"].keys()))
PY
)"
for key in $FOUNDER_KEYS; do
  src="$NORM_DIR/$key.pep.fa"
  [[ -e "$src" ]] || { echo "[07_orthofinder] ERROR: missing $src" >&2; exit 1; }
  ln -sf "$src" "$INPUT_DIR/$key.fa"
done

echo "[07_orthofinder] orthofinder = $ORTHOFINDER"
echo "[07_orthofinder] input dir  = $INPUT_DIR"
echo "[07_orthofinder] threads    = $THREADS, inflation = $INFLATION, search = $SEARCH"

if [[ "${FORCE:-0}" != "1" && -d "$OUTDIR/OrthoFinder" ]]; then
  echo "[07_orthofinder] OrthoFinder/ exists, skipping (FORCE=1 to redo)"
else
  # ⚠️ OrthoFinder refuses a non-default `-o` dir that already exists, so point
  #    it at a fresh subdir and invoke via the env's own python (the shebang
  #    `#!/usr/bin/env python3` resolves to the wrong python3 on compute nodes).
  OF_OUT="$OUTDIR/of_run"
  rm -rf "$OF_OUT"
  "$OF_PYTHON" "$ORTHOFINDER" -f "$INPUT_DIR" \
    -t "$THREADS" -a "$THREADS" \
    -S "$SEARCH" -I "$INFLATION" \
    -o "$OF_OUT" \
    -og -M dendroblast 2>&1 | tee "$OUTDIR/orthofinder.log"
  # normalize: move Results_* up to $OUTDIR/OrthoFinder for downstream globs.
  # ⚠️ OrthoFinder 2.5.5 with -o writes DIRECTLY to $OF_OUT/Results_<date>/
  #    (there is NO intermediate OrthoFinder/ dir), so handle both layouts.
  RES_SRC="$(find "$OF_OUT" -maxdepth 2 -type d -name 'Results_*' 2>/dev/null | sort | tail -1 || true)"
  if [[ -n "$RES_SRC" ]]; then
    rm -rf "$OUTDIR/OrthoFinder"
    mkdir -p "$OUTDIR/OrthoFinder"
    mv "$RES_SRC" "$OUTDIR/OrthoFinder/"
  fi
fi

# --- locate results ----------------------------------------------------------
RESULTS="$(find "$OUTDIR/OrthoFinder" -maxdepth 2 -type d -name "Results_*" 2>/dev/null | sort | tail -1 || true)"
if [[ -z "$RESULTS" ]]; then
  echo "[07_orthofinder] WARNING: no Results_* dir found"
  exit 0
fi
echo "[07_orthofinder] results = $RESULTS"

# --- validation --------------------------------------------------------------
/usr/bin/python3 - "$RESULTS" <<'PY'
import sys, os
res = sys.argv[1]
og = os.path.join(res, "Orthogroups", "Orthogroups.tsv")
if os.path.exists(og):
    n = sum(1 for _ in open(og)) - 1
    print(f"  Orthogroups.tsv : {n} orthogroups")
else:
    print("  WARNING: Orthogroups.tsv missing")
for sub in ("Orthologues", "Gene_Trees", "Species_Tree"):
    p = os.path.join(res, sub)
    print(f"  {sub:14s}: {'present' if os.path.isdir(p) else 'MISSING'}")
PY

echo "[07_orthofinder] complete"
