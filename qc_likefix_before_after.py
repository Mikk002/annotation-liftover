#!/usr/bin/env python3
"""
QC — genome-wide before/after diff for the Layer 2 `LIKE`/`ESCAPE` fix.

Compares two `evidence_summary` CSV snapshots (before / after the fix) and
reports, per founder prefix and per status column:

  * value-distribution shifts (how many genes moved into each status),
  * the number of genes whose status CHANGED,
  * the direction of change (gained vs lost evidence),
  * the specific genes the fix was diagnosed on.

Usage:
  python3 scripts/qc_likefix_before_after.py \
      work/10_query/_qc_before_after/evidence_summary.before.csv \
      work/10_query/_qc_before_after/evidence_summary.after.csv
"""
from __future__ import annotations

import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

STATUS_COLS = [
    "existence_status", "coding_status", "orthology_status", "structure_status",
    "protein_status", "regulation_status", "function_status",
    "overall_confidence",
]
BASIS_COLS = ["existence_basis", "coding_basis", "orthology_basis", "protein_basis"]
SPOTLIGHT = ["zh11_G029791", "r9311_G030466"]


def load(path: Path) -> dict[str, dict]:
    with open(path, newline="") as fh:
        return {r["gene_key"]: r for r in csv.DictReader(fh)}


def prefix_of(gk: str) -> str:
    return gk.split("_", 1)[0]


def dist(rows: dict[str, dict], col: str) -> Counter:
    return Counter(r[col] for r in rows.values())


def main() -> int:
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    before = load(Path(sys.argv[1]))
    after = load(Path(sys.argv[2]))

    print("=" * 78)
    print("panGC Layer 2 QC — LIKE/ESCAPE fix before/after")
    print("=" * 78)
    print(f"rows: before={len(before)}  after={len(after)}  "
          f"delta={len(after) - len(before):+d}")
    only_b = set(before) - set(after)
    only_a = set(after) - set(before)
    print(f"gene_keys only in before: {len(only_b)}   only in after: {len(only_a)}")

    # ── per-column distribution shift ───────────────────────────────────
    for col in STATUS_COLS:
        db, da = dist(before, col), dist(after, col)
        keys = sorted(set(db) | set(da))
        changed = sum(1 for k in before if before[k][col] != after[k][col])
        print(f"\n── {col}  (changed genes: {changed}) ──")
        for k in keys:
            b, a = db.get(k, 0), da.get(k, 0)
            flag = "  <<<" if b != a else ""
            print(f"   {str(k):28s} {b:8d} -> {a:8d}  ({a - b:+d}){flag}")

    # ── per-founder breakdown of the two key columns ────────────────────
    for col in ("existence_status", "coding_status"):
        print(f"\n{'=' * 78}\nper-founder {col} (before -> after)\n{'=' * 78}")
        founders = sorted({prefix_of(k) for k in after})
        for pfx in founders:
            b = Counter(r[col] for k, r in before.items() if prefix_of(k) == pfx)
            a = Counter(r[col] for k, r in after.items() if prefix_of(k) == pfx)
            keys = sorted(set(b) | set(a))
            parts = "  ".join(f"{k}:{b.get(k, 0)}->{a.get(k, 0)}" for k in keys)
            print(f"   {pfx:8s} {parts}")

    # ── basis-string shifts (the smoking gun: 'no miniprot evidence') ───
    print(f"\n{'=' * 78}\ncoding_basis — top shifts\n{'=' * 78}")
    db, da = dist(before, "coding_basis"), dist(after, "coding_basis")
    for k in sorted(set(db) | set(da), key=lambda x: -(abs(da.get(x, 0) - db.get(x, 0)))):
        b, a = db.get(k, 0), da.get(k, 0)
        if b != a:
            print(f"   {str(k)[:60]:60s} {b:8d} -> {a:8d}  ({a - b:+d})")

    # ── spotlight genes ─────────────────────────────────────────────────
    print(f"\n{'=' * 78}\nspotlight genes\n{'=' * 78}")
    for gk in SPOTLIGHT:
        b, a = before.get(gk), after.get(gk)
        print(f"\n{gk}")
        if not b or not a:
            print(f"   MISSING (before={bool(b)} after={bool(a)})")
            continue
        for col in STATUS_COLS + BASIS_COLS:
            if b[col] != a[col]:
                print(f"   {col:22s} {b[col]!r}  ->  {a[col]!r}")
        if all(b[c] == a[c] for c in STATUS_COLS + BASIS_COLS):
            print("   (no change)")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
