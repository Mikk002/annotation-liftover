#!/usr/bin/env bash
# =============================================================================
# Step 08d — Ks dating (MCScanX add_ka_and_ks_to_collinearity.pl + BioPerl)
# -----------------------------------------------------------------------------
# [NEW 11-27] 为每个基因组生成 CDS，跑 MCScanX SELF 共线性（= WGD/segmental
# 候选对），再用 MCScanX 的 add_ka_and_ks_to_collinearity.pl 计算每对的
# Dn/Ds，得到 WGD 的 Ks 分布（用于验证加倍事件时间）。
#
# ⚠️ Ks 脚本依赖 BioPerl + clustalw → 必须在 conda env `bioperl` 内运行。
# ⚠️ 脚本在 CWD 写临时文件 → 在 scratch 目录内运行。
# ⚠️ 脚本按「基因 ID」匹配 collinearity → CDS header 必须剥掉 isoform 后缀。
#
# 用法:
#   bash pipeline/scripts/08d_kaks.sh [config.yaml]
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

MCSCANX_BIN="$(read_cfg tools.mcscanx)"
GFFREAD="$(read_cfg steps.kaks.gffread)"
KAKS_SCRIPT="$(read_cfg steps.kaks.kaks_script)"
OUTDIR="$(read_cfg steps.kaks.outdir)"
NORM_DIR="$(read_cfg steps.kaks.norm_dir)"
DUP_DIR="$(read_cfg steps.dup_mode.outdir)"
BIOPERL_ENV="$(read_cfg steps.kaks.bioperl_env)"

[[ "$OUTDIR"   != /* ]] && OUTDIR="$PIPELINE_ROOT/$OUTDIR"
[[ "$NORM_DIR" != /* ]] && NORM_DIR="$PIPELINE_ROOT/$NORM_DIR"
[[ "$DUP_DIR"  != /* ]] && DUP_DIR="$PIPELINE_ROOT/$DUP_DIR"
GFFREAD="$(eval echo "$GFFREAD")"
KAKS_SCRIPT="$(eval echo "$KAKS_SCRIPT")"
BIOPERL_ENV="$(eval echo "$BIOPERL_ENV")"

SCRATCH="$OUTDIR/scratch"
mkdir -p "$SCRATCH"

# --- activate BioPerl env (perl + Bio::SeqIO + clustalw) ---
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate "$BIOPERL_ENV"
echo "[08d_kaks] perl: $(which perl); clustalw: $(which clustalw)"

# --- helper: strip isoform suffix + dedupe (keep first per gene) ---
strip_isoform() {
  awk '/^>/{h=$0; sub(/^>/,"",h); sub(/\.[0-9]+$/,"",h);
            if(!(h in seen)){seen[h]=1; print ">"h; keep=1} else keep=0; next}
       keep{print}' "$1" > "$2"
}

run_one() {
  local key="$1"
  echo "[08d_kaks] === $key ==="

  # 1) CDS (gffread) -> strip isoform -> gene-ID headers
  local cds_raw="$SCRATCH/$key.cds.fa"
  local cds="$SCRATCH/$key.cds.gene.fa"
  if [[ ! -s "$cds" ]]; then
    "$GFFREAD" "$NORM_DIR/$key.gff3" -g "$NORM_DIR/$key.fasta" -x "$cds_raw" 2>/dev/null || true
    strip_isoform "$cds_raw" "$cds"
  fi
  echo "[08d_kaks]   CDS genes: $(grep -c '^>' "$cds")"

  # 2) MCScanX SELF collinearity (reuse 08c self-blast + pos.gff)
  local selfdir="$SCRATCH/$key"
  mkdir -p "$selfdir"
  cp "$DUP_DIR/$key/$key.blast" "$selfdir/$key.blast"
  cp "$DUP_DIR/$key/$key.gff"   "$selfdir/$key.gff"
  if [[ ! -s "$selfdir/$key.collinearity" ]]; then
    ( cd "$selfdir" && "$MCSCANX_BIN" "$key" ) > "$selfdir/mcscanx.log" 2>&1
  fi
  local coll="$selfdir/$key.collinearity"
  echo "[08d_kaks]   self-collinear pairs: $(grep -vc '^#' "$coll")"

  # 3) Ks (BioPerl script; run in scratch so temp files land there)
  local out="$OUTDIR/$key.kaks.collinearity"
  if [[ ! -s "$out" ]]; then
    ( cd "$SCRATCH" && perl "$KAKS_SCRIPT" -i "$coll" -d "$cds" -o "$out" ) \
      > "$SCRATCH/$key.kaks.log" 2>&1
  fi
  echo "[08d_kaks]   -> $out"
}

for key in $(read_cfg steps.dup_mode.species | tr -d "[]',"); do
  run_one "$key"
done

# --- per-class paralog samples (tandem/proximal/dispersed/transposed) ---
# WGD is covered by the self-collinearity runs above; the other classes need
# sampled paralog pairs so Ks can be compared ACROSS classes.
/usr/local/python3.12/bin/python3 "$SCRIPT_DIR/08d_build_class_samples.py" --config "$CONFIG"
# concatenate all genomes' CDS (gene-ID headers) for the sample Ks runs
cat "$SCRATCH"/*.cds.gene.fa > "$SCRATCH/all.cds.fa"
for pf in "$OUTDIR"/samples/*.pairs; do
  [[ -e "$pf" ]] || continue
  cls="$(basename "$pf" .pairs)"
  out="$OUTDIR/sample_${cls}.kaks"
  if [[ ! -s "$out" ]]; then
    ( cd "$SCRATCH" && perl "$KAKS_SCRIPT" -i "$pf" -d "$SCRATCH/all.cds.fa" -o "$out" ) \
      > "$SCRATCH/sample_${cls}.kaks.log" 2>&1
  fi
  echo "[08d_kaks]   sample $cls -> $out"
done

# --- summary ---
/usr/local/python3.12/bin/python3 "$SCRIPT_DIR/08d_ks_summary.py" --config "$CONFIG"
echo "[08d_kaks] done -> $OUTDIR/ks_summary.tsv"
