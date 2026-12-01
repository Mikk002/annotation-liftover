#!/usr/bin/env bash
# =============================================================================
# Step 08c — Duplication-mode classification (MCScanX duplicate_gene_classifier)
# -----------------------------------------------------------------------------
# [NEW 11-27] 每个基因组做 SELF 比对（DIAMOND self-BLASTP），再跑 MCScanX 的
# `duplicate_gene_classifier`，得到 4 类原生重复模式：
#   WGD/segmental · tandem · proximal · dispersed（+ singleton）
# 然后由 08c_merge_dup_mode.py 结合 OrthoFinder paralog 推导第 5 类 transposed。
#
# ⚠️ duplicate_gene_classifier 的输入是「单基因组自比对」，不是跨物种比对。
#    现有 work/06_mcscanx/* 全是跨物种 run，不能直接喂给它。
#
# 用法:
#   bash pipeline/scripts/08c_duplication_mode.sh [config.yaml]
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
CLASSIFIER="$(dirname "$MCSCANX_BIN")/duplicate_gene_classifier"
DIAMOND="$(read_cfg tools.diamond)"
OUTDIR="$(read_cfg steps.dup_mode.outdir)"
NORM_DIR="$(read_cfg steps.dup_mode.norm_dir)"
EVALUE="$(read_cfg steps.mcscanx.evalue)"
MAX_HITS="$(read_cfg steps.mcscanx.max_hits_per_gene)"
THREADS="$(read_cfg steps.dup_mode.threads 2>/dev/null || echo 16)"
PROXIMAL_N="$(read_cfg steps.dup_mode.proximal_n 2>/dev/null || echo 10)"

[[ "$OUTDIR"   != /* ]] && OUTDIR="$PIPELINE_ROOT/$OUTDIR"
[[ "$NORM_DIR" != /* ]] && NORM_DIR="$PIPELINE_ROOT/$NORM_DIR"
DIAMOND="$(eval echo "$DIAMOND")"

mkdir -p "$OUTDIR"

# species code = 2-char tag whose first 2 chars are unique per founder
species_code() {
  case "$1" in
    nipMSU) echo "MS" ;;
    nipT2T) echo "AG" ;;
    zh11)   echo "ZH" ;;
    r9311)  echo "R9" ;;
    *)      echo "${1:0:2}" ;;
  esac
}

# --- helper: build a gene-position GFF (gene rows only, MCScanX format) ------
# ⚠️ MCScanX .gff is 3 columns: chromosome \t gene_name \t position (1-based
#    gene start). A 4-column file is silently mis-parsed.
build_pos_gff() {
  local in_gff="$1" out_gff="$2" code="$3"
  awk -F'\t' -v code="$code" 'BEGIN{OFS="\t"} !/^#/ && $3=="gene" {
    id=""; n=split($9,a,";");
    for(i=1;i<=n;i++){ if(a[i] ~ /^ID=/){ id=substr(a[i],4); break } }
    print code $1, id, $4
  }' "$in_gff" > "$out_gff"
}

run_one() {
  local key="$1"
  local dir="$OUTDIR/$key"
  mkdir -p "$dir"
  echo "[08c_dup_mode] === $key ==="

  local gff="$NORM_DIR/$key.gff3"
  local pep="$NORM_DIR/$key.pep.fa"
  local code
  code="$(species_code "$key")"

  build_pos_gff "$gff" "$dir/$key.gff" "$code"

  # self-BLASTP (DIAMOND); strip isoform suffix so IDs match the GFF gene IDs
  if [[ ! -s "$dir/$key.blast" ]]; then
    "$DIAMOND" makedb --in "$pep" -d "$dir/$key.db" >> "$dir/diamond.log" 2>&1
    "$DIAMOND" blastp -q "$pep" -d "$dir/$key.db" \
      -o "$dir/self.blast" -e "$EVALUE" -k "$MAX_HITS" --threads "$THREADS" \
      --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore \
      >> "$dir/diamond.log" 2>&1
    awk -F'\t' 'BEGIN{OFS="\t"} {sub(/\.[0-9]+$/,"",$1); sub(/\.[0-9]+$/,"",$2); print}' \
      "$dir/self.blast" > "$dir/$key.blast"
  fi

  # run classifier (reads {prefix}.blast + {prefix}.gff -> {prefix}.gene_type)
  ( cd "$dir" && "$CLASSIFIER" "$key" -n "$PROXIMAL_N" ) > "$dir/classifier.log" 2>&1
  echo "[08c_dup_mode]   -> $dir/$key.gene_type"
}

# --- run per genome ---
for key in $(read_cfg steps.dup_mode.species | tr -d "[]',"); do
  run_one "$key"
done

# --- merge + transposed derivation ---
/usr/local/python3.12/bin/python3 "$SCRIPT_DIR/08c_merge_dup_mode.py" --config "$CONFIG"
echo "[08c_dup_mode] done -> $OUTDIR/dup_mode.tsv"
