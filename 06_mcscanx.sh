#!/usr/bin/env bash
# =============================================================================
# Step 06 — MCScanX synteny (validate NIP + infer ZH11)
# -----------------------------------------------------------------------------
# FRAMEWORK §2.2. 对 3 个 founder 做两两共线性分析：
#   run1: nipMSU vs nipT2T   (validate_nip  — 验证官方 crosswalk)
#   run2: zh11   vs nipT2T   (infer_zh11    — 推断 ZH11 映射)
#   run3: zh11   vs nipMSU   (infer_zh11    — 交叉验证)
#
# ⭐ 输入 = 归一化 GFF 的 gene positions + all-vs-all protein similarity
# ⭐ 不用于重建 NIP 映射（官方 crosswalk 是 ground truth）
#
# 用法:
#   bash pipeline/scripts/06_mcscanx.sh [config.yaml]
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

MCSCANX="$(read_cfg tools.mcscanx)"
DIAMOND="$(read_cfg tools.diamond)"
OUTDIR="$(read_cfg steps.mcscanx.outdir)"
NORM_DIR="$(read_cfg steps.normalize.outdir)"
EVALUE="$(read_cfg steps.mcscanx.evalue)"
MAX_HITS="$(read_cfg steps.mcscanx.max_hits_per_gene)"
MATCH_SCORE="$(read_cfg steps.mcscanx.match_score)"
MATCH_SIZE="$(read_cfg steps.mcscanx.match_size)"
GAP_PENALTY="$(read_cfg steps.mcscanx.gap_penalty)"
OVERLAP_WINDOW="$(read_cfg steps.mcscanx.overlap_window)"
MAX_GAPS="$(read_cfg steps.mcscanx.max_gaps)"
THREADS="$(read_cfg steps.mcscanx.threads 2>/dev/null || echo 16)"

[[ "$OUTDIR"   != /* ]] && OUTDIR="$PIPELINE_ROOT/$OUTDIR"
[[ "$NORM_DIR" != /* ]] && NORM_DIR="$PIPELINE_ROOT/$NORM_DIR"
DIAMOND="$(eval echo "$DIAMOND")"

mkdir -p "$OUTDIR"

# --- helper: build a gene-position GFF (gene rows only, MCScanX format) ------
# ⚠️ MCScanX .gff is 3 columns: chromosome \t gene_name \t position (1-based
#    gene start). A 4-column file (with end coord) is silently mis-parsed and
#    yields 0 collinear blocks.
# ⚠️ With `-b 2` (inter-species) MCScanX groups species by the FIRST 2 CHARS of
#    the chromosome name (`mol.substr(0,2)`). Our normalized prefixes
#    `nipMSU_`/`nipT2T_` both start with "ni" → every pair is discarded → 0
#    blocks. So rewrite the seqid to a species code whose first 2 chars differ.
build_pos_gff() {
  local in_gff="$1" out_gff="$2" code="$3"
  awk -F'\t' -v code="$code" 'BEGIN{OFS="\t"} !/^#/ && $3=="gene" {
    id=""; n=split($9,a,";");
    for(i=1;i<=n;i++){ if(a[i] ~ /^ID=/){ id=substr(a[i],4); break } }
    print code $1, id, $4
  }' "$in_gff" > "$out_gff"
}

# --- helper: run one pairwise MCScanX ----------------------------------------
# species code = 2-char tag whose first 2 chars are unique per founder
# (MCScanX `-b 2` groups species by mol.substr(0,2)).
species_code() {
  case "$1" in
    nipMSU) echo "MS" ;;
    nipT2T) echo "AG" ;;
    zh11)   echo "ZH" ;;
    r9311)  echo "R9" ;;
    *)      echo "${1:0:2}" ;;
  esac
}

run_pair() {
  local name="$1" a_key="$2" b_key="$3"
  local dir="$OUTDIR/$name"
  mkdir -p "$dir"
  echo "[06_mcscanx] === $name : $a_key vs $b_key ==="

  local a_gff="$NORM_DIR/$a_key.gff3"
  local b_gff="$NORM_DIR/$b_key.gff3"
  local a_pep="$NORM_DIR/$a_key.pep.fa"
  local b_pep="$NORM_DIR/$b_key.pep.fa"
  local a_code b_code
  a_code="$(species_code "$a_key")"
  b_code="$(species_code "$b_key")"

  # combined gene positions (MCScanX wants one GFF, both species)
  build_pos_gff "$a_gff" "$dir/${a_key}.pos.gff" "$a_code"
  build_pos_gff "$b_gff" "$dir/${b_key}.pos.gff" "$b_code"
  cat "$dir/${a_key}.pos.gff" "$dir/${b_key}.pos.gff" > "$dir/combined.gff"

  # all-vs-all protein similarity via DIAMOND (both directions)
  # ⚠️ MCScanX matches BLAST IDs against the GFF gene IDs, so strip the
  #    `.isoform` suffix from transcript IDs before feeding it.
  # ⚠️ DIAMOND defaults to 1 thread — always pass --threads. Also NEVER
  #    redirect stderr to /dev/null: DIAMOND writes progress + errors there,
  #    and swallowing it hides hangs (e.g. the '.'-in-query infinite loop).
  if [[ ! -s "$dir/combined.blast" ]]; then
    "$DIAMOND" makedb --in "$b_pep" -d "$dir/${b_key}.db" >> "$dir/diamond.log" 2>&1
    "$DIAMOND" blastp -q "$a_pep" -d "$dir/${b_key}.db" \
      -o "$dir/fwd.blast" -e "$EVALUE" -k "$MAX_HITS" --threads "$THREADS" \
      --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore \
      >> "$dir/diamond.log" 2>&1
    "$DIAMOND" makedb --in "$a_pep" -d "$dir/${a_key}.db" >> "$dir/diamond.log" 2>&1
    "$DIAMOND" blastp -q "$b_pep" -d "$dir/${a_key}.db" \
      -o "$dir/rev.blast" -e "$EVALUE" -k "$MAX_HITS" --threads "$THREADS" \
      --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore \
      >> "$dir/diamond.log" 2>&1
    # strip isoform suffix so IDs match the GFF gene IDs
    awk -F'\t' 'BEGIN{OFS="\t"} {sub(/\.[0-9]+$/,"",$1); sub(/\.[0-9]+$/,"",$2); print}' \
      "$dir/fwd.blast" "$dir/rev.blast" > "$dir/combined.blast"
  fi
  echo "[06_mcscanx]   blast hits: $(wc -l < "$dir/combined.blast")"

  # MCScanX  (options: -k match_score -s match_size -g gap_penalty
  #           -m max_gaps -w overlap_window -e evalue -b patterns)
  ( cd "$dir" && "$MCSCANX" combined \
      -k "$MATCH_SCORE" -s "$MATCH_SIZE" -g "$GAP_PENALTY" \
      -m "$MAX_GAPS" -w "$OVERLAP_WINDOW" -e "$EVALUE" -b 2 ) \
      > "$dir/mcscanx.log" 2>&1 || true

  if [[ -s "$dir/combined.collinearity" ]]; then
    local nblocks ngenes
    nblocks="$(grep -c '^## Alignment' "$dir/combined.collinearity" || true)"
    ngenes="$(grep -m1 'Number of collinear genes' "$dir/combined.collinearity" | grep -oE '[0-9]+' | head -1 || true)"
    echo "[06_mcscanx]   collinear blocks: ${nblocks:-0}, collinear genes: ${ngenes:-0}"
  else
    echo "[06_mcscanx]   WARNING: no collinearity output"
  fi
}

# --- pairwise runs -----------------------------------------------------------
# ⭐ Config-driven: NIP-internal validation pair + every non-anchor founder
#    (from steps.liftoff.targets) vs both anchors. Mirrors _common.mcscanx_pairs.
read_pairs() {
  /usr/bin/python3 - "$CONFIG" <<'PY'
import sys, yaml
cfg = yaml.safe_load(open(sys.argv[1]))
st = cfg["steps"]
anchor = st["liftoff"]["reference"]
tgts = st["liftoff"].get("targets") or [st["liftoff"]["target"]]
pairs = [("nipMSU_vs_nipT2T", "nipMSU", "nipT2T")]
for t in tgts:
    pairs.append((f"{t}_vs_{anchor}", t, anchor))
    pairs.append((f"{t}_vs_nipMSU", t, "nipMSU"))
for name, a, b in pairs:
    print(f"{name}\t{a}\t{b}")
PY
}

while IFS=$'\t' read -r pname pa pb; do
  [[ -z "$pname" ]] && continue
  run_pair "$pname" "$pa" "$pb"
done < <(read_pairs)

echo "[06_mcscanx] complete"
