#!/usr/bin/env bash
# =============================================================================
# Step 07b — OrthoFinder v3 FULL run (gene trees + species tree + orthologs)
# -----------------------------------------------------------------------------
# ⭐ 与 step 07（2.5.5 `-og`）并存：本脚本跑**完整** v3 分析，产出 pairwise
#    ortholog + gene duplication 证据，供下游区分 ortholog / paralog。
#
# 输入 = pipeline 自己的代表转录本蛋白组（由 07b_build_rep_proteomes.py 生成）。
# 锚点 = nipT2T（不含 nipMSU）。
# 输出 = work/07_orthofinder/of3_run/Results_<date>/（全新目录，不覆盖 2.5.5）。
#
# 用法:
#   bash pipeline/scripts/07b_orthofinder_v3.sh [config.yaml]
#   # 或经 Slurm:
#   sbatch --partition=debug --cpus-per-task=64 --mem=128G --time=72:00:00 \
#     --wrap="cd <repo> && bash pipeline/scripts/07b_orthofinder_v3.sh pipeline/config.yaml"
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
CONFIG="${1:-$PIPELINE_ROOT/config.yaml}"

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

OUTDIR="$(read_cfg steps.orthofinder_v3.outdir)"
INPUT_DIR="$(read_cfg steps.orthofinder_v3.input_dir)"
THREADS="$(read_cfg steps.orthofinder_v3.threads)"
INFLATION="$(read_cfg steps.orthofinder_v3.mcl_inflation)"
SEARCH="$(read_cfg steps.orthofinder_v3.search_method)"
GTREE="$(read_cfg steps.orthofinder_v3.gene_tree_method)"
MSA="$(read_cfg steps.orthofinder_v3.msa_program)"
TREE="$(read_cfg steps.orthofinder_v3.tree_method)"
ENV="$(read_cfg steps.orthofinder_v3.env)"

[[ "$OUTDIR"    != /* ]] && OUTDIR="$PIPELINE_ROOT/$OUTDIR"
[[ "$INPUT_DIR" != /* ]] && INPUT_DIR="$PIPELINE_ROOT/$INPUT_DIR"
ENV="$(eval echo "$ENV")"

OF_PYTHON="$ENV/bin/python"
ORTHOFINDER="$ENV/bin/orthofinder"

[[ -x "$OF_PYTHON" ]] || { echo "[07b] ERROR: missing $OF_PYTHON" >&2; exit 1; }
[[ -x "$ORTHOFINDER" ]] || { echo "[07b] ERROR: missing $ORTHOFINDER" >&2; exit 1; }
[[ -d "$INPUT_DIR" ]] || { echo "[07b] ERROR: missing input dir $INPUT_DIR" >&2; exit 1; }

# ⚠️ OrthoFinder shells out to diamond/famsa/fasttree/mcl by bare name.
export PATH="$ENV/bin:$PATH"

echo "[07b] orthofinder = $ORTHOFINDER"
echo "[07b] version     = $("$OF_PYTHON" "$ORTHOFINDER" --version 2>&1 | tail -1)"
echo "[07b] input dir   = $INPUT_DIR"
echo "[07b] threads     = $THREADS, inflation = $INFLATION, search = $SEARCH"
echo "[07b] gene tree   = $GTREE (msa=$MSA, tree=$TREE)"
echo "[07b] output dir  = $OUTDIR"

# ⚠️ OrthoFinder refuses a non-default `-o` dir that already exists — it must
#    NOT exist at all (v3.2 errors even on an empty dir). So we do NOT mkdir it;
#    we only ensure its PARENT exists and write the log alongside it.
OUT_PARENT="$(dirname "$OUTDIR")"
mkdir -p "$OUT_PARENT"
rm -rf "$OUTDIR"
LOG="$OUT_PARENT/orthofinder_v3.log"

# ⭐ FULL run: NO `-og`. `-M msa -pof` → gene trees + species tree + pairwise
#    orthologs + duplication events. No `-s` → STAG infers the species tree.
"$OF_PYTHON" "$ORTHOFINDER" \
  -f "$INPUT_DIR" \
  -t "$THREADS" -a "$THREADS" \
  -S "$SEARCH" -I "$INFLATION" \
  -M "$GTREE" -A "$MSA" -T "$TREE" \
  -pof \
  -o "$OUTDIR" 2>&1 | tee "$LOG"

# --- locate results ----------------------------------------------------------
RESULTS="$(find "$OUTDIR" -maxdepth 2 -type d -name 'Results_*' 2>/dev/null | sort | tail -1 || true)"
if [[ -z "$RESULTS" ]]; then
  echo "[07b] WARNING: no Results_* dir found" >&2
  exit 0
fi
echo "[07b] results = $RESULTS"

# --- validation --------------------------------------------------------------
/usr/local/python3.12/bin/python3 - "$RESULTS" <<'PY'
import os, sys
res = sys.argv[1]
checks = [
    ("Orthogroups/Orthogroups.tsv", "file"),
    ("Orthologs", "dir"),
    ("Gene_Duplication_Events/Duplications.tsv", "file"),
    ("Resolved_Gene_Trees", "dir"),
    ("Species_Tree", "dir"),
    ("Phylogenetic_Hierarchical_Orthogroups", "dir"),
]
for rel, kind in checks:
    p = os.path.join(res, rel)
    ok = os.path.isfile(p) if kind == "file" else os.path.isdir(p)
    print(f"  {rel:48s}: {'present' if ok else 'MISSING'}")
PY

echo "[07b] complete"
