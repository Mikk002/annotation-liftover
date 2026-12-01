#!/usr/bin/env python3
"""
Step 19b — Duplication-architecture statistics from the gene master table.

Consumes (read-only):
  work/19_gene_master/gene_master.tsv
  work/08b_gene_level/ortholog_pairs.tsv

Emits (work/19_gene_master/):
  og_dup_concordance.tsv        R2 — per-orthogroup dup_class concordance
  relationship_x_dupclass.tsv   R3 — contingency table + chi-square + Cramer's V
  pav_x_dupclass.tsv            R4 — PAV enrichment (odds ratio + CI + p)

All statistics are hand-written (no scipy/statsmodels dependency).

⚠️ `pav=unassigned` is excluded from R4 (it is not a presence/absence state).

Usage:
  python3 pipeline/scripts/19b_dup_stats.py --config pipeline/config.yaml
"""
from __future__ import annotations

import argparse
import csv
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import ensure_dir, load_config, resolve, setup_logging  # noqa: E402

log = setup_logging()

DUP_CLASSES = ["WGD/segmental", "tandem", "proximal", "dispersed",
               "singleton", "transposed"]
RELATIONSHIPS = ["1:1", "1:many", "many:1", "many:many"]


def read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    if not path.exists():
        raise SystemExit(f"ERROR: input not found: {path}")
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return list(reader.fieldnames or []), [dict(r) for r in reader]


# ---------------------------------------------------------------------------
# Statistics helpers (stdlib only)
# ---------------------------------------------------------------------------
def chi2_sf_1df(x: float) -> float:
    """Survival function of chi-square with 1 df: P(X > x) = erfc(sqrt(x/2))."""
    if x <= 0:
        return 1.0
    return math.erfc(math.sqrt(x / 2.0))


def chi2_stat_2x2(a: int, b: int, c: int, d: int, yates: bool = True) -> float:
    """Chi-square statistic for a 2x2 table [[a,b],[c,d]]."""
    n = a + b + c + d
    if n == 0:
        return 0.0
    num = n * (abs(a * d - b * c) - (n / 2.0 if yates else 0.0)) ** 2
    den = (a + b) * (c + d) * (a + c) * (b + d)
    if den == 0:
        return 0.0
    return max(0.0, num / den)


def chi2_contingency(rows: list[list[int]]) -> tuple[float, int, float]:
    """Chi-square test of independence for an r x c table.

    Returns (statistic, dof, p_value). The p-value uses the Wilson-Hilferty
    approximation to the chi-square distribution (accurate for dof >= 2).
    """
    r = len(rows)
    c = len(rows[0]) if r else 0
    if r < 2 or c < 2:
        return 0.0, 0, 1.0
    row_tot = [sum(row) for row in rows]
    col_tot = [sum(rows[i][j] for i in range(r)) for j in range(c)]
    n = sum(row_tot)
    if n == 0:
        return 0.0, 0, 1.0
    stat = 0.0
    for i in range(r):
        for j in range(c):
            exp = row_tot[i] * col_tot[j] / n
            if exp > 0:
                stat += (rows[i][j] - exp) ** 2 / exp
    dof = (r - 1) * (c - 1)
    return stat, dof, _chi2_sf(stat, dof)


def _chi2_sf(x: float, dof: int) -> float:
    """Chi-square survival function via the regularized upper incomplete gamma.

    Uses the Wilson-Hilferty normal approximation, which is accurate to ~1e-3
    for dof >= 2 and adequate for reporting.
    """
    if dof <= 0:
        return 1.0
    if dof == 1:
        return chi2_sf_1df(x)
    # Wilson-Hilferty: (x/dof)^(1/3) ~ N(1 - 2/(9*dof), 2/(9*dof))
    z = ((x / dof) ** (1.0 / 3.0) - (1.0 - 2.0 / (9.0 * dof))) / math.sqrt(
        2.0 / (9.0 * dof)
    )
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def cramers_v(stat: float, n: int, r: int, c: int) -> float:
    if n == 0:
        return 0.0
    denom = n * (min(r, c) - 1)
    if denom <= 0:
        return 0.0
    return math.sqrt(stat / denom)


def odds_ratio_ci(a: int, b: int, c: int, d: int) -> tuple[float, float, float]:
    """Odds ratio + 95% CI (Woolf log method) for table [[a,b],[c,d]].

    a = exposed & case, b = exposed & control,
    c = unexposed & case, d = unexposed & control.
    Uses a 0.5 continuity correction when any cell is zero.
    """
    if min(a, b, c, d) == 0:
        a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    or_val = (a * d) / (b * c)
    se = math.sqrt(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d)
    lo = math.exp(math.log(or_val) - 1.959963985 * se)
    hi = math.exp(math.log(or_val) + 1.959963985 * se)
    return or_val, lo, hi


# ---------------------------------------------------------------------------
# R2 — cross-species dup_class concordance
# ---------------------------------------------------------------------------
def build_concordance(master: list[dict[str, str]], outdir: Path) -> None:
    by_og: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in master:
        og = r["orthogroup"]
        if og:
            by_og[og].append(r)

    rows = []
    pattern_counts: Counter = Counter()
    for og in sorted(by_og):
        members = by_og[og]
        species_present = sorted({m["species"] for m in members})
        classes = sorted({m["dup_class"] for m in members})
        concordant = len(classes) == 1
        if concordant:
            pattern = "all_same"
        elif len(classes) == len(species_present):
            pattern = "lineage_specific"
        else:
            pattern = "partial"
        pattern_counts[pattern] += 1
        rows.append({
            "orthogroup": og,
            "n_species_present": str(len(species_present)),
            "n_members": str(len(members)),
            "dup_class_set": ";".join(classes),
            "concordant": "true" if concordant else "false",
            "pattern": pattern,
        })

    out = outdir / "og_dup_concordance.tsv"
    cols = ["orthogroup", "n_species_present", "n_members", "dup_class_set",
            "concordant", "pattern"]
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    log.info("wrote %s (%d OGs)", out.name, len(rows))

    # summary
    n_og = len(rows)
    n_conc = pattern_counts.get("all_same", 0)
    with open(outdir / "og_dup_concordance_summary.txt", "w") as fh:
        fh.write("panGC step 19b — cross-species dup_class concordance\n")
        fh.write("=" * 60 + "\n\n")
        fh.write(f"orthogroups with >=1 member: {n_og}\n")
        fh.write(f"concordant (all members same dup_class): {n_conc} "
                 f"({100.0 * n_conc / n_og:.1f}%)\n\n")
        fh.write("-- pattern distribution --\n")
        for p in ("all_same", "partial", "lineage_specific"):
            fh.write(f"  {p}: {pattern_counts.get(p, 0)}\n")
        fh.write("\n-- definitions --\n")
        fh.write("- all_same: every member gene has the same dup_class\n")
        fh.write("- lineage_specific: each species has exactly one distinct class\n")
        fh.write("  and all species differ\n")
        fh.write("- partial: anything else\n")
        fh.write("- genes with no orthogroup are excluded (they cannot be\n")
        fh.write("  compared across species)\n")


# ---------------------------------------------------------------------------
# R3 — relationship x dup_class
# ---------------------------------------------------------------------------
def build_relationship_table(master: list[dict[str, str]],
                             pairs_path: Path, outdir: Path) -> None:
    _, pairs = read_tsv(pairs_path)
    dup_of = {(r["species"], r["gene"]): r["dup_class"] for r in master}

    table: dict[str, Counter] = {rel: Counter() for rel in RELATIONSHIPS}
    n_unresolved = 0
    for p in pairs:
        rel = p["relationship"]
        if rel not in table:
            continue
        cls = dup_of.get((p["species_pair"].split("__v__")[0], p["gene_a"]), "")
        if not cls:
            n_unresolved += 1
            continue
        table[rel][cls] += 1

    # long-format output
    out = outdir / "relationship_x_dupclass.tsv"
    with open(out, "w", newline="") as fh:
        fh.write("relationship\tdup_class\tn_pairs\n")
        for rel in RELATIONSHIPS:
            for cls in DUP_CLASSES:
                fh.write(f"{rel}\t{cls}\t{table[rel].get(cls, 0)}\n")

    # chi-square on the 4 x 6 matrix
    matrix = [[table[rel].get(cls, 0) for cls in DUP_CLASSES]
              for rel in RELATIONSHIPS]
    stat, dof, pval = chi2_contingency(matrix)
    n_total = sum(sum(row) for row in matrix)
    v = cramers_v(stat, n_total, len(RELATIONSHIPS), len(DUP_CLASSES))

    with open(outdir / "relationship_x_dupclass_summary.txt", "w") as fh:
        fh.write("panGC step 19b — relationship x dup_class\n")
        fh.write("=" * 60 + "\n\n")
        fh.write(f"pairs used: {n_total}\n")
        fh.write(f"pairs with unresolved dup_class: {n_unresolved}\n\n")
        fh.write("-- contingency table (rows=relationship, cols=dup_class) --\n")
        fh.write("relationship\t" + "\t".join(DUP_CLASSES) + "\ttotal\n")
        for rel, row in zip(RELATIONSHIPS, matrix):
            fh.write(rel + "\t" + "\t".join(str(x) for x in row)
                     + f"\t{sum(row)}\n")
        fh.write("\n-- test --\n")
        fh.write(f"chi-square: {stat:.3f}\n")
        fh.write(f"dof: {dof}\n")
        fh.write(f"p-value: {pval:.3e}\n")
        fh.write(f"Cramer's V: {v:.4f}\n\n")
        fh.write("-- caveats --\n")
        fh.write("- unit = one ortholog pair; dup_class taken from gene_a\n")
        fh.write("  (gene_b's class is available in gene_master.tsv for a\n")
        fh.write("  sensitivity check)\n")
        fh.write("- p-value uses the Wilson-Hilferty approximation for dof >= 2\n")
    log.info("wrote %s (%d pairs, chi2=%.1f, p=%.2e)", out.name, n_total, stat,
             pval)


# ---------------------------------------------------------------------------
# R4 — PAV enrichment
# ---------------------------------------------------------------------------
def build_pav_enrichment(master: list[dict[str, str]], outdir: Path) -> None:
    # exclude unassigned: it is not a presence/absence state
    usable = [r for r in master if r["pav"] in ("core", "dispensable")]
    n_excluded = len(master) - len(usable)

    by_class: dict[str, Counter] = defaultdict(Counter)
    for r in usable:
        by_class[r["dup_class"]][r["pav"]] += 1

    total_core = sum(c["core"] for c in by_class.values())
    total_disp = sum(c["dispensable"] for c in by_class.values())

    out = outdir / "pav_x_dupclass.tsv"
    with open(out, "w", newline="") as fh:
        fh.write("dup_class\tn_core\tn_dispensable\tor_dispensable_vs_core\t"
                 "ci_low\tci_high\tchi2\tp_value\n")
        for cls in DUP_CLASSES:
            a = by_class[cls]["dispensable"]      # in class, dispensable
            b = by_class[cls]["core"]             # in class, core
            c = total_disp - a                    # outside class, dispensable
            d = total_core - b                    # outside class, core
            or_val, lo, hi = odds_ratio_ci(a, b, c, d)
            stat = chi2_stat_2x2(a, b, c, d, yates=True)
            pval = chi2_sf_1df(stat)
            fh.write(f"{cls}\t{b}\t{a}\t{or_val:.4f}\t{lo:.4f}\t{hi:.4f}\t"
                     f"{stat:.3f}\t{pval:.3e}\n")

    with open(outdir / "pav_x_dupclass_summary.txt", "w") as fh:
        fh.write("panGC step 19b — PAV enrichment by dup_class\n")
        fh.write("=" * 60 + "\n\n")
        fh.write(f"genes used: {len(usable)}\n")
        fh.write(f"genes excluded (pav=unassigned): {n_excluded}\n")
        fh.write(f"  core: {total_core}\n")
        fh.write(f"  dispensable: {total_disp}\n\n")
        fh.write("-- per-class counts --\n")
        fh.write("dup_class\tn_core\tn_dispensable\tpct_dispensable\n")
        for cls in DUP_CLASSES:
            core = by_class[cls]["core"]
            disp = by_class[cls]["dispensable"]
            tot = core + disp
            pct = 100.0 * disp / tot if tot else 0.0
            fh.write(f"{cls}\t{core}\t{disp}\t{pct:.2f}\n")
        fh.write("\n-- interpretation --\n")
        fh.write("- OR > 1 means genes of this dup_class are MORE likely to be\n")
        fh.write("  dispensable than genes of other classes.\n")
        fh.write("- CI is the Woolf 95% interval on the log odds ratio.\n")
        fh.write("- p-value is a two-sided chi-square with Yates correction (1 df).\n")
        fh.write("- pav=unassigned genes are EXCLUDED: they are in no orthogroup,\n")
        fh.write("  so presence/absence cannot be judged.\n")
    log.info("wrote %s (%d genes used, %d excluded)", out.name, len(usable),
             n_excluded)


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC step 19b dup statistics")
    ap.add_argument("--config", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    st = cfg["steps"]["gene_master"]
    outdir = ensure_dir(resolve(cfg, st["outdir"]))
    master_path = outdir / "gene_master.tsv"
    pairs_path = resolve(cfg, st["gene_summary"]).parent / "ortholog_pairs.tsv"

    _, master = read_tsv(master_path)
    log.info("loaded gene_master.tsv: %d rows", len(master))

    build_concordance(master, outdir)
    build_relationship_table(master, pairs_path, outdir)
    build_pav_enrichment(master, outdir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
