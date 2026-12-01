#!/usr/bin/env bash
# =============================================================================
# Step 00b — BUSCO 5.8.3 完整性 QC（genome 组装 + protein 注释）
# -----------------------------------------------------------------------------
# 对 4 个水稻基因组跑 BUSCO：
#   nipT2T / r9311 / zh11  = 3 个核心 founder
#   nipMSU                 = 阴性对照（与 nipT2T 同品种 Nipponbare，不同组装/注释）
#
# ⭐ 只用本地 lineage，--offline，绝不触发下载：
#   /syngenta/project/ricegab/scratch/s1305871/graph_pan/busco_downloads/
#     lineages/embryophyta_odb10   (1,614 BUSCOs)
#
# ⚠️ 不使用 GenomeQC 的任何脚本（assembly_stats / NG / gff3_stats / *plot_busco）。
# ⚠️ genome 模式必须走 Slurm（登录节点只做提交）：加 --slurm。
#
# 用法:
#   bash pipeline/scripts/00b_busco_qc.sh protein              # 4 物种 protein
#   bash pipeline/scripts/00b_busco_qc.sh genome --slurm       # 4 物种 genome（Slurm）
#   bash pipeline/scripts/00b_busco_qc.sh protein zh11         # 单物种
#   FORCE=1 bash pipeline/scripts/00b_busco_qc.sh protein      # 强制重跑
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
CONFIG="${CONFIG:-$PIPELINE_ROOT/config.yaml}"

# --- read paths from config.yaml (single source of truth) --------------------
read_cfg() {
  /usr/bin/python3 - "$CONFIG" "$1" <<'PY'
import sys, yaml
cfg = yaml.safe_load(open(sys.argv[1]))
node = cfg
for key in sys.argv[2].split("."):
    node = node[key]
if isinstance(node, list):
    print(" ".join(str(x) for x in node))
else:
    print(node)
PY
}

OUTDIR="$(read_cfg steps.busco_qc.outdir)"
NORM_DIR="$(read_cfg steps.busco_qc.norm_dir)"
REP_DIR="$(read_cfg steps.busco_qc.rep_dir)"
LINEAGE="$(read_cfg steps.busco_qc.lineage)"
LINEAGE_NAME="$(read_cfg steps.busco_qc.lineage_name)"
SPECIES_ALL="$(read_cfg steps.busco_qc.species)"
THREADS="$(read_cfg steps.busco_qc.threads)"
ENV_NAME="$(read_cfg steps.busco_qc.env_name)"
SLURM_PART="$(read_cfg steps.busco_qc.slurm.partition)"
SLURM_CPUS="$(read_cfg steps.busco_qc.slurm.cpus_per_task)"
SLURM_MEM="$(read_cfg steps.busco_qc.slurm.mem)"
SLURM_TIME="$(read_cfg steps.busco_qc.slurm.time)"
SLURM_NAME="$(read_cfg steps.busco_qc.slurm.job_name)"

# resolve relative to pipeline root
[[ "$OUTDIR"   != /* ]] && OUTDIR="$PIPELINE_ROOT/$OUTDIR"
[[ "$NORM_DIR" != /* ]] && NORM_DIR="$PIPELINE_ROOT/$NORM_DIR"
[[ "$REP_DIR"  != /* ]] && REP_DIR="$PIPELINE_ROOT/$REP_DIR"

# --- argument parsing --------------------------------------------------------
MODE=""
SPECIES_ARG=""
USE_SLURM=0
for arg in "$@"; do
  case "$arg" in
    --slurm) USE_SLURM=1 ;;
    genome|protein) MODE="$arg" ;;
    -*) echo "[00b] ERROR: unknown flag: $arg" >&2; exit 2 ;;
    *) SPECIES_ARG="$arg" ;;
  esac
done

if [[ -z "$MODE" ]]; then
  echo "usage: $0 {genome|protein} [species] [--slurm]" >&2
  echo "  species: one of $SPECIES_ALL (default: all)" >&2
  exit 2
fi

SPECIES="$SPECIES_ALL"
[[ -n "$SPECIES_ARG" ]] && SPECIES="$SPECIES_ARG"

# --- Slurm re-submit (genome mode is heavy) ----------------------------------
if [[ "$USE_SLURM" == "1" ]]; then
  mkdir -p "$PIPELINE_ROOT/work/slurm"
  echo "[00b] submitting to Slurm: partition=$SLURM_PART cpus=$SLURM_CPUS mem=$SLURM_MEM time=$SLURM_TIME"
  sbatch \
    --job-name="${SLURM_NAME}_${MODE}" \
    --partition="$SLURM_PART" \
    --cpus-per-task="$SLURM_CPUS" \
    --mem="$SLURM_MEM" \
    --time="$SLURM_TIME" \
    --output="$PIPELINE_ROOT/work/slurm/%x_%j.out" \
    --error="$PIPELINE_ROOT/work/slurm/%x_%j.err" \
    --wrap="cd '$PIPELINE_ROOT/..' && bash '$SCRIPT_DIR/00b_busco_qc.sh' $MODE $SPECIES_ARG"
  exit 0
fi

# --- preflight checks --------------------------------------------------------
echo "[00b_busco_qc] mode      = $MODE"
echo "[00b_busco_qc] species   = $SPECIES"
echo "[00b_busco_qc] lineage   = $LINEAGE"
echo "[00b_busco_qc] outdir    = $OUTDIR"
echo "[00b_busco_qc] env       = $ENV_NAME"

if [[ ! -r "$LINEAGE/dataset.cfg" ]]; then
  echo "[00b] ERROR: lineage dataset not readable: $LINEAGE/dataset.cfg" >&2
  exit 1
fi
# lineage name must match dataset.cfg (BUSCO checks this)
CFG_NAME="$(grep -m1 '^name=' "$LINEAGE/dataset.cfg" | cut -d= -f2 | tr -d '[:space:]')"
if [[ "$CFG_NAME" != "$LINEAGE_NAME" ]]; then
  echo "[00b] ERROR: lineage_name='$LINEAGE_NAME' != dataset.cfg name='$CFG_NAME'" >&2
  exit 1
fi
N_HMM="$(ls "$LINEAGE/hmms" 2>/dev/null | wc -l)"
echo "[00b_busco_qc] lineage hmms = $N_HMM"

# protein mode needs one-protein-per-gene representative proteomes
if [[ "$MODE" == "protein" ]]; then
  echo "[00b_busco_qc] rep_dir   = $REP_DIR"
  if [[ ! -d "$REP_DIR" ]]; then
    echo "[00b] ERROR: rep_dir not found: $REP_DIR" >&2
    echo "[00b]   build it with: python3 pipeline/scripts/07b_build_rep_proteomes.py \\" >&2
    echo "[00b]     --config pipeline/config.yaml --keys <sp> --outdir pipeline/work/00b_busco/rep_input" >&2
    exit 1
  fi
fi

CONDA_BIN="/syngenta/home/s1380988/miniforge3/bin/conda"
if ! "$CONDA_BIN" run -n "$ENV_NAME" busco --version >/dev/null 2>&1; then
  echo "[00b] ERROR: 'busco' not runnable in conda env '$ENV_NAME'" >&2
  exit 1
fi

mkdir -p "$OUTDIR"
STATUS="$OUTDIR/run_status_${MODE}.tsv"
if [[ "${FORCE:-0}" == "1" ]]; then
  echo -e "species\tmode\tstatus\telapsed_s\tn_markers" > "$STATUS"
elif [[ ! -s "$STATUS" ]]; then
  echo -e "species\tmode\tstatus\telapsed_s\tn_markers" > "$STATUS"
fi

# --- per-species runner ------------------------------------------------------
# ⚠️ BUSCO writes to <out_path>/<name>/, so the real run dir is $OUTDIR/$MODE/$sp/$sp
run_one() {
  local sp="$1"
  local out="$OUTDIR/$MODE/$sp"
  local run_dir="$out/$sp"
  local json="$run_dir/short_summary.specific.${LINEAGE_NAME}.${sp}.json"

  # Drop any stale row for this species so re-runs don't accumulate duplicates.
  if [[ -s "$STATUS" ]]; then
    local tmp="$STATUS.tmp.$$"
    awk -F'\t' -v s="$sp" 'NR==1 || $1 != s' "$STATUS" > "$tmp" && mv "$tmp" "$STATUS"
  fi

  if [[ "${FORCE:-0}" != "1" && -s "$json" ]]; then
    echo "[00b] $sp/$MODE — exists, skip"
    echo -e "$sp\t$MODE\tSKIPPED\t0\t-" >> "$STATUS"
    return 0
  fi

  local input
  case "$MODE" in
    genome)  input="$NORM_DIR/$sp.fasta" ;;
    # ⭐ protein 模式用代表蛋白组（每基因一条），避免多异构体虚高 Duplicated
    protein) input="$REP_DIR/$sp.fa" ;;
  esac
  if [[ ! -s "$input" ]]; then
    echo "[00b] ERROR: missing input for $sp: $input" >&2
    echo -e "$sp\t$MODE\tMISSING_INPUT\t0\t-" >> "$STATUS"
    return 1
  fi

  mkdir -p "$out"
  echo "[00b] $sp/$MODE — running BUSCO (input: $input)"
  local t0=$SECONDS
  # ⚠️ -l absolute path + --offline: BUSCO reads the local dataset directly and
  #    fails loudly instead of downloading if anything is missing.
  if "$CONDA_BIN" run -n "$ENV_NAME" busco \
        -m "$MODE" \
        -i "$input" \
        -l "$LINEAGE" \
        --offline \
        -c "$THREADS" \
        -o "$sp" \
        --out_path "$out" \
        --force > "$out/busco.log" 2>&1; then
    local elapsed=$((SECONDS - t0))
    local nm="?"
    [[ -s "$json" ]] && nm="$(/usr/bin/python3 -c "
import json,sys
print(json.load(open(sys.argv[1]))['results']['n_markers'])
" "$json" 2>/dev/null || echo '?')"
    echo "[00b] $sp/$MODE — OK (${elapsed}s, n_markers=$nm)"
    echo -e "$sp\t$MODE\tOK\t$elapsed\t$nm" >> "$STATUS"
  else
    local elapsed=$((SECONDS - t0))
    echo "[00b] $sp/$MODE — FAILED (${elapsed}s) — see $out/busco.log" >&2
    echo -e "$sp\t$MODE\tFAILED\t$elapsed\t-" >> "$STATUS"
    return 1
  fi
}

# --- main loop (failure isolation: one species must not kill the rest) -------
FAILED=0
for sp in $SPECIES; do
  if ! run_one "$sp"; then
    FAILED=$((FAILED + 1))
  fi
done

echo
echo "[00b_busco_qc] status table: $STATUS"
cat "$STATUS"
echo
if [[ "$FAILED" -gt 0 ]]; then
  echo "[00b_busco_qc] WARNING: $FAILED species failed — see logs above" >&2
  exit 1
fi
echo "[00b_busco_qc] complete"
