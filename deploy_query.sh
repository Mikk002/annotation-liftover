#!/usr/bin/env bash
# deploy_query.sh — refresh the read-only shared panGC query deployment.
#
# Copies the current 4-genome DB + query scripts + config + tutorial + crosswalk
# from the source repo into the shared deployment, rewrites the CLI shebangs to
# the deployment Python, fixes group-readable permissions, clears __pycache__,
# and prints a verification block.
#
# Idempotent: plain overwrite; safe to re-run.
#
# Usage:
#   bash pipeline/scripts/deploy_query.sh
#   bash pipeline/scripts/deploy_query.sh --db pipeline/work/10_query/pangc.sqlite.bak_9311
#
# ⚠️ The deployment is a read-only SNAPSHOT. Never edit files in $DST directly —
#    edit the source repo and re-run this script.
set -euo pipefail

SRC=/syngenta/home/s1380988/panGC
DST=/syngenta/project/ricegab/scratch/s1380988/panGene_query
DEPLOY_PY=/usr/local/python3.12/bin/python3

DB_REL="pipeline/work/10_query/pangc.sqlite"
while [[ $# -gt 0 ]]; do
  case "$1" in
    --db) DB_REL="$2"; shift 2 ;;
    -h|--help) sed -n '2,20p' "$0"; exit 0 ;;
    *) echo "unknown arg: $1" >&2; exit 2 ;;
  esac
done

echo "=== panGC query deployment refresh ==="
echo "  SRC = $SRC"
echo "  DST = $DST"
echo "  DB  = $DB_REL"
echo

# ── sanity ────────────────────────────────────────────────────────────────
[[ -d "$SRC/pipeline" ]] || { echo "ERROR: source pipeline/ not found" >&2; exit 1; }
[[ -f "$SRC/$DB_REL" ]] || { echo "ERROR: DB not found: $SRC/$DB_REL" >&2; exit 1; }
[[ -x "$DEPLOY_PY" ]] || { echo "ERROR: deployment python not found: $DEPLOY_PY" >&2; exit 1; }

# ── ensure target dirs ────────────────────────────────────────────────────
mkdir -p "$DST/pipeline/scripts" \
         "$DST/pipeline/work/10_query" \
         "$DST/pipeline/work/13_isoform_divergence" \
         "$DST/pipeline/data/nipT2T"

# ── copy payload ──────────────────────────────────────────────────────────
echo "[1/5] copying DB (this is the big one)…"
cp -f "$SRC/$DB_REL" "$DST/pipeline/work/10_query/pangc.sqlite"

echo "[2/5] copying scripts + config + tutorial + crosswalk + R11 sidecar…"
cp -f "$SRC/pipeline/scripts/query.py"          "$DST/pipeline/scripts/query.py"
cp -f "$SRC/pipeline/scripts/query_agent.py"    "$DST/pipeline/scripts/query_agent.py"
cp -f "$SRC/pipeline/scripts/_common.py"        "$DST/pipeline/scripts/_common.py"
cp -f "$SRC/pipeline/scripts/13_isoform_divergence.py" "$DST/pipeline/scripts/13_isoform_divergence.py"
cp -f "$SRC/pipeline/config.yaml"               "$DST/pipeline/config.yaml"
cp -f "$SRC/pipeline/QUERY_AGENT_TUTORIAL.md"   "$DST/pipeline/QUERY_AGENT_TUTORIAL.md"
cp -f "$SRC/pipeline/data/nipT2T/AGIS2LOC2RAP.csv" "$DST/pipeline/data/nipT2T/AGIS2LOC2RAP.csv"
# R11 sidecar (optional): copy when present so --name shows isoform divergence.
if [[ -f "$SRC/pipeline/work/13_isoform_divergence/isoform_divergence.json" ]]; then
  cp -f "$SRC/pipeline/work/13_isoform_divergence/isoform_divergence.json" \
        "$DST/pipeline/work/13_isoform_divergence/isoform_divergence.json"
fi

echo "[3/5] rewriting CLI shebangs -> $DEPLOY_PY…"
for f in query.py query_agent.py 13_isoform_divergence.py; do
  sed -i "1s|^#!.*|#!$DEPLOY_PY|" "$DST/pipeline/scripts/$f"
done

echo "[4/5] clearing __pycache__…"
rm -rf "$DST/pipeline/scripts/__pycache__"

echo "[5/5] fixing permissions (g+rX)…"
chmod -R g+rX "$DST"
chmod +x "$DST/pipeline/scripts/query.py" "$DST/pipeline/scripts/query_agent.py" \
         "$DST/pipeline/scripts/13_isoform_divergence.py"

# ── verification ──────────────────────────────────────────────────────────
echo
echo "=== verification ==="
DB_BYTES=$(stat -c %s "$DST/pipeline/work/10_query/pangc.sqlite")
DB_MB=$(( DB_BYTES / 1024 / 1024 ))
echo "  DB size:            ${DB_MB} MB"
echo "  query.py --9311:    $(grep -c -- '--9311' "$DST/pipeline/scripts/query.py") occurrence(s)"
echo "  query.py schema_v2: $(grep -c 'schema_version' "$DST/pipeline/scripts/query.py") occurrence(s)"
echo "  config r9311:       $(grep -c 'r9311' "$DST/pipeline/config.yaml") occurrence(s)"
echo "  agent 9311:         $(grep -c '9311' "$DST/pipeline/scripts/query_agent.py") occurrence(s)"
echo "  R11 script:         $(test -f "$DST/pipeline/scripts/13_isoform_divergence.py" && echo present || echo MISSING)"
echo "  R11 sidecar:        $(test -f "$DST/pipeline/work/13_isoform_divergence/isoform_divergence.json" && echo present || echo absent)"
echo "  shebang:            $(head -1 "$DST/pipeline/scripts/query.py")"
echo "  perms:              $(stat -c '%A %U:%G' "$DST/pipeline/scripts/query.py")"
echo
echo "=== smoke test (--name OsSPL14) ==="
"$DEPLOY_PY" "$DST/pipeline/scripts/query.py" --name OsSPL14 2>&1 | head -20 || true
echo
echo "✓ deployment refreshed."
