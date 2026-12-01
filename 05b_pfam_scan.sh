#!/usr/bin/env bash
# 05b_pfam_scan.sh — Pfam domain annotation via hmmscan (sidecar, idempotent).
#
# Purpose: provide domain evidence for conflict class C (native missing exon /
#          domain). Reads normalized protein FASTA, writes a per-domain TSV.
#
# Output: work/05b_pfam/{founder}.pfam.tsv
#   columns: protein_id  pfam_acc  pfam_name  env_from  env_to  evalue  score  coverage
#
# Idempotent: skips when the output exists and is non-empty.
#
# Usage:
#   bash pipeline/scripts/05b_pfam_scan.sh --founder zh11
#   bash pipeline/scripts/05b_pfam_scan.sh --founder r9311 --cpu 16
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
CONFIG="$ROOT/pipeline/config.yaml"

FOUNDER=""
CPU=8
FORCE=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --founder) FOUNDER="$2"; shift 2 ;;
    --cpu)     CPU="$2"; shift 2 ;;
    --force)   FORCE=1; shift ;;
    -h|--help)
      sed -n '2,20p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
      exit 0 ;;
    *) echo "unknown arg: $1" >&2; exit 2 ;;
  esac
done

if [[ -z "$FOUNDER" ]]; then
  echo "ERROR: --founder is required" >&2
  exit 2
fi

# ---- read config (python is the single source of truth for YAML) ----
read -r PFAM_DIR HMM EVALUE COV HMMSCAN < <(
  python3 - "$CONFIG" <<'PY'
import sys, yaml
c = yaml.safe_load(open(sys.argv[1]))
cc = c["conflict_classify"]
p = cc["pfam"]
print(cc["pfam_dir"], p["hmm"], p["evalue_max"], p["coverage_min"], p["hmmscan"])
PY
)

PEP="$ROOT/pipeline/work/01_norm/${FOUNDER}.pep.fa"
OUTDIR="$ROOT/pipeline/$PFAM_DIR"
OUT="$OUTDIR/${FOUNDER}.pfam.tsv"
RAW="$OUTDIR/${FOUNDER}.pfam.domtbl"

mkdir -p "$OUTDIR"

if [[ ! -s "$PEP" ]]; then
  echo "ERROR: protein FASTA not found: $PEP" >&2
  exit 1
fi

if [[ -s "$OUT" && "$FORCE" -eq 0 ]]; then
  echo "[skip] $OUT exists ($(wc -l < "$OUT") lines). Use --force to rerun."
  exit 0
fi

if ! command -v "$HMMSCAN" >/dev/null 2>&1; then
  echo "ERROR: hmmscan not found in PATH: $HMMSCAN" >&2
  echo "  Install: conda create -n hmmer -c bioconda hmmer" >&2
  exit 1
fi

if [[ ! -r "$HMM" ]]; then
  echo "ERROR: Pfam HMM not readable: $HMM" >&2
  exit 1
fi

echo "[info] founder=$FOUNDER cpu=$CPU"
echo "[info] pep=$PEP"
echo "[info] hmm=$HMM"
echo "[info] out=$OUT"

# ---- run hmmscan ----
# --domtblout: per-domain table (one line per domain hit)
# --noali: skip alignments (smaller output, faster)
# --cut_ga: use Pfam gathering thresholds (curated, preferred over raw E-value)
echo "[run] hmmscan ..."
"$HMMSCAN" \
  --cpu "$CPU" \
  --domtblout "$RAW" \
  --noali \
  --cut_ga \
  "$HMM" "$PEP" > /dev/null

# ---- parse domtblout -> TSV ----
# domtblout columns (1-based):
#   1 target name (pfam acc)   2 target accession   3 tlen
#   4 query name (protein)     5 query accession    6 qlen
#   7 full E-value             8 full score         9 full bias
#  10 #  of             11 of               12 c-Evalue  13 i-Evalue
#  14 domain score      15 domain bias       16 hmm from   17 hmm to
#  18 ali from          19 ali to            20 env from   21 env to
#  22 acc               23 description
python3 - "$RAW" "$OUT" "$EVALUE" "$COV" <<'PY'
import sys

raw, out, ev_max, cov_min = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])

rows = []
with open(raw) as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        p = line.split()
        if len(p) < 22:
            continue
        pfam_acc = p[1] if p[1] != "-" else p[0]
        pfam_name = p[0]
        protein = p[3]
        qlen = int(p[5])
        i_evalue = float(p[12])
        score = float(p[13])
        env_from, env_to = int(p[19]), int(p[20])
        if i_evalue > ev_max:
            continue
        span = abs(env_to - env_from) + 1
        coverage = span / qlen if qlen else 0.0
        if coverage < cov_min:
            continue
        rows.append((protein, pfam_acc, pfam_name, env_from, env_to,
                     i_evalue, score, coverage))

rows.sort(key=lambda r: (r[0], r[3], r[1]))
with open(out, "w") as fh:
    fh.write("protein_id\tpfam_acc\tpfam_name\tenv_from\tenv_to\t"
             "evalue\tscore\tcoverage\n")
    for r in rows:
        fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t"
                 f"{r[5]:.3e}\t{r[6]:.1f}\t{r[7]:.3f}\n")

n_prot = len({r[0] for r in rows})
print(f"[done] {len(rows)} domain hits across {n_prot} proteins -> {out}")
PY

echo "[done] $OUT"
