#!/usr/bin/env bash
# =============================================================================
# submit.sh — submit a heavy pipeline step to the Slurm `debug` partition.
# -----------------------------------------------------------------------------
# The login node (cnbdliclmgt01) is submit-only; liftoff / miniprot / diamond /
# mcscanx / orthofinder must run on a compute node.
#
# Usage:
#   bash pipeline/scripts/submit.sh 02_liftoff.sh
#   bash pipeline/scripts/submit.sh 03_miniprot.sh
#   bash pipeline/scripts/submit.sh 06_mcscanx.sh
#   bash pipeline/scripts/submit.sh 07_orthofinder.sh
#   bash pipeline/scripts/submit.sh --all-heavy      # submit all four
#
# Reads the `compute.slurm` block from config.yaml for resources.
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
CONFIG="${CONFIG:-$PIPELINE_ROOT/config.yaml}"

read_cfg() {
  /usr/local/python3.12/bin/python3 - "$CONFIG" "$1" <<'PY'
import sys, yaml
cfg = yaml.safe_load(open(sys.argv[1]))
node = cfg
for key in sys.argv[2].split("."):
    node = node[key]
print(node)
PY
}

PARTITION="$(read_cfg compute.partition)"
CPUS="$(read_cfg compute.slurm.cpus_per_task)"
MEM="$(read_cfg compute.slurm.mem)"
TIME="$(read_cfg compute.slurm.time)"
EXCLUDE="$(read_cfg compute.slurm.exclude)"
JOBNAME="$(read_cfg compute.slurm.job_name)"
OUTPAT="$(read_cfg compute.slurm.output)"
ERRPAT="$(read_cfg compute.slurm.error)"

mkdir -p "$PIPELINE_ROOT/work/slurm"

submit_one() {
  local step="$1"
  local name="${JOBNAME}_${step%.sh}"
  local out="$PIPELINE_ROOT/$OUTPAT"
  local err="$PIPELINE_ROOT/$ERRPAT"
  echo "[submit] $step -> partition=$PARTITION cpus=$CPUS mem=$MEM time=$TIME"
  sbatch \
    --job-name="$name" \
    --partition="$PARTITION" \
    --cpus-per-task="$CPUS" \
    --mem="$MEM" \
    --time="$TIME" \
    --exclude="$EXCLUDE" \
    --output="$out" \
    --error="$err" \
    --wrap="cd '$PIPELINE_ROOT/..' && bash '$SCRIPT_DIR/$step' '$CONFIG'"
}

if [[ "${1:-}" == "--all-heavy" ]]; then
  for s in 02_liftoff.sh 03_miniprot.sh 06_mcscanx.sh 07_orthofinder.sh; do
    submit_one "$s"
  done
else
  [[ $# -ge 1 ]] || { echo "usage: $0 <step.sh> | --all-heavy" >&2; exit 2; }
  submit_one "$1"
fi
