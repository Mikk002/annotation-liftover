#!/usr/bin/env python3
"""
Step 19c — Full Ks recompute + Gaussian-mixture fitting for WGD dating.

Consumes (read-only):
  work/08d_kaks/{sp}.kaks.collinearity   per-genome self-collinearity with Dn/Ds
  work/08c_dup_mode/dup_mode.tsv         gene -> dup_class

Emits (work/19_gene_master/):
  ks_pairs_full.tsv   every Ks>0 pair with its dup_class (no sampling)
  ks_fit.json         GMM fit (k=1..3) on the WGD/segmental class + BIC
  ks_fit_summary.txt  human-readable report

Why: the 08d summary used `samples/*.pairs` capped at 2,000 pairs per class,
which truncates the distribution tails. This step uses ALL pairs.

⚠️ Ks = the Ds column (col 6) of the MCScanX Ks output, matching
   `08d_ks_summary.py::load_kaks`.

⚠️ No absolute age is reported: converting Ks to Myr needs a synonymous
   substitution rate (lambda) that is lineage- and study-dependent. Reporting a
   fabricated age would be worse than reporting Ks.

Usage:
  python3 pipeline/scripts/19c_ks_full_fit.py --config pipeline/config.yaml
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import ensure_dir, load_config, resolve, setup_logging  # noqa: E402

log = setup_logging()

DUP_CLASSES = ["WGD/segmental", "tandem", "proximal", "dispersed",
               "singleton", "transposed"]
KS_CLIP = 3.0          # density plots clip here; the tail is counted, not dropped
EM_MAX_ITER = 200
EM_TOL = 1e-8


def load_dup_classes(path: Path) -> dict[str, str]:
    """Parse dup_mode.tsv -> {gene: dup_class}."""
    out: dict[str, str] = {}
    if not path.exists():
        raise SystemExit(f"ERROR: dup_mode.tsv not found: {path}")
    with open(path) as fh:
        fh.readline()
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 4:
                out[p[1]] = p[3]
    return out


def load_kaks(path: Path) -> list[tuple[str, str, float, float]]:
    """Parse a *.kaks.collinearity -> [(gene_a, gene_b, ks, ka)].

    Data rows: `  blk-i:\\tgeneA\\tgeneB\\tevalue\\tDn\\tDs`. Ks = Ds (col 6),
    Ka = Dn (col 5). Rows with Ds <= 0 are skipped.
    """
    out: list[tuple[str, str, float, float]] = []
    if not path.exists():
        raise SystemExit(f"ERROR: kaks file not found: {path}")
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 6:
                continue
            try:
                ka = float(p[4])
                ks = float(p[5])
            except ValueError:
                continue
            if ks > 0:
                out.append((p[1], p[2], ks, ka))
    return out


# ---------------------------------------------------------------------------
# 1-D Gaussian mixture via EM (stdlib only, deterministic init)
# ---------------------------------------------------------------------------
def _log_gauss(x: float, mu: float, sigma: float) -> float:
    if sigma <= 0:
        return -1e300
    z = (x - mu) / sigma
    return -0.5 * z * z - math.log(sigma) - 0.5 * math.log(2.0 * math.pi)


def fit_gmm(xs: list[float], k: int) -> dict:
    """Fit a 1-D k-component Gaussian mixture by EM.

    Deterministic initialisation: component means are placed at evenly spaced
    quantiles of the data (no RNG), so repeated runs give identical output.
    """
    n = len(xs)
    if n < k * 5:
        return {"k": k, "ok": False, "reason": "too few points"}

    s = sorted(xs)
    mus = [s[min(n - 1, int((i + 0.5) * n / k))] for i in range(k)]
    sd_all = math.sqrt(sum((x - sum(xs) / n) ** 2 for x in xs) / max(1, n - 1))
    sigmas = [max(sd_all / k, 1e-3) for _ in range(k)]
    weights = [1.0 / k] * k

    prev_ll = -1e300
    for _ in range(EM_MAX_ITER):
        # E-step
        resp = [[0.0] * k for _ in range(n)]
        for i, x in enumerate(xs):
            logs = [math.log(max(weights[j], 1e-300)) + _log_gauss(x, mus[j], sigmas[j])
                    for j in range(k)]
            m = max(logs)
            denom = sum(math.exp(l - m) for l in logs)
            for j in range(k):
                resp[i][j] = math.exp(logs[j] - m) / denom
        # log-likelihood
        ll = 0.0
        for i, x in enumerate(xs):
            logs = [math.log(max(weights[j], 1e-300)) + _log_gauss(x, mus[j], sigmas[j])
                    for j in range(k)]
            m = max(logs)
            ll += m + math.log(sum(math.exp(l - m) for l in logs))
        # M-step
        for j in range(k):
            nj = sum(resp[i][j] for i in range(n))
            if nj < 1e-9:
                continue
            weights[j] = nj / n
            mus[j] = sum(resp[i][j] * xs[i] for i in range(n)) / nj
            var = sum(resp[i][j] * (xs[i] - mus[j]) ** 2 for i in range(n)) / nj
            sigmas[j] = max(math.sqrt(var), 1e-3)
        if abs(ll - prev_ll) < EM_TOL:
            prev_ll = ll
            break
        prev_ll = ll

    n_params = 3 * k - 1          # weights (k-1 free) + mu + sigma per component
    bic = -2.0 * prev_ll + n_params * math.log(n)
    comps = sorted(
        [{"mu": mus[j], "sigma": sigmas[j], "weight": weights[j]} for j in range(k)],
        key=lambda c: c["mu"],
    )
    return {"k": k, "ok": True, "loglik": prev_ll, "bic": bic,
            "n_params": n_params, "components": comps}


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC step 19c full Ks + GMM fit")
    ap.add_argument("--config", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    st = cfg["steps"]["gene_master"]
    outdir = ensure_dir(resolve(cfg, st["outdir"]))
    kaks_dir = resolve(cfg, cfg["steps"]["kaks"]["outdir"])
    dup_mode_path = resolve(cfg, st["dup_mode"])

    dup_of = load_dup_classes(dup_mode_path)
    log.info("loaded dup_class for %d genes", len(dup_of))

    # --- R5: full Ks pairs ---
    rows: list[tuple[str, str, str, str, float, float]] = []
    n_dropped = 0
    per_class: dict[str, list[float]] = defaultdict(list)
    for kaks_file in sorted(kaks_dir.glob("*.kaks.collinearity")):
        sp = kaks_file.name.split(".")[0]
        pairs = load_kaks(kaks_file)
        log.info("%s: %d pairs with Ks>0", kaks_file.name, len(pairs))
        for a, b, ks, ka in pairs:
            cls = dup_of.get(a, "")
            if not cls:
                n_dropped += 1
                continue
            rows.append((sp, a, b, cls, ks, ka))
            per_class[cls].append(ks)

    rows.sort(key=lambda r: (r[0], r[3], r[1], r[2]))
    out_tsv = outdir / "ks_pairs_full.tsv"
    with open(out_tsv, "w", newline="") as fh:
        fh.write("species\tgene_a\tgene_b\tdup_class\tks\tka\n")
        for r in rows:
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]:.10g}\t{r[5]:.10g}\n")
    log.info("wrote %s (%d pairs, %d dropped: no dup_class)", out_tsv.name,
             len(rows), n_dropped)

    # --- R6: GMM fit on WGD/segmental ---
    wgd = per_class.get("WGD/segmental", [])
    fits = [fit_gmm(wgd, k) for k in (1, 2, 3)]
    ok_fits = [f for f in fits if f.get("ok")]
    best = min(ok_fits, key=lambda f: f["bic"]) if ok_fits else None

    # WGD peak = the highest-weight component of the best fit
    wgd_peak = None
    if best:
        top = max(best["components"], key=lambda c: c["weight"])
        wgd_peak = top["mu"]

    fit_obj = {
        "class": "WGD/segmental",
        "n": len(wgd),
        "ks_clip_for_plots": KS_CLIP,
        "n_above_clip": sum(1 for x in wgd if x > KS_CLIP),
        "best_k": best["k"] if best else None,
        "components": best["components"] if best else [],
        "bic": {str(f["k"]): (f["bic"] if f.get("ok") else None) for f in fits},
        "wgd_peak_ks": wgd_peak,
        "lambda_note": (
            "No absolute age computed: Ks -> Myr requires a synonymous "
            "substitution rate (lambda) that is lineage- and study-dependent. "
            "Report Ks only."
        ),
    }
    with open(outdir / "ks_fit.json", "w") as fh:
        json.dump(fit_obj, fh, indent=2)
        fh.write("\n")
    log.info("wrote ks_fit.json (best_k=%s, wgd_peak_ks=%s)",
             fit_obj["best_k"], wgd_peak)

    # --- summary ---
    with open(outdir / "ks_fit_summary.txt", "w") as fh:
        fh.write("panGC step 19c — full Ks recompute + GMM fit\n")
        fh.write("=" * 60 + "\n\n")
        fh.write(f"total pairs (Ks>0, dup_class resolved): {len(rows)}\n")
        fh.write(f"pairs dropped (gene_a has no dup_class): {n_dropped}\n\n")
        fh.write("-- per-class pair counts (FULL, not sampled) --\n")
        fh.write("dup_class\tn_pairs\tks_median\tks_p90\n")
        for cls in DUP_CLASSES:
            vals = sorted(per_class.get(cls, []))
            if not vals:
                fh.write(f"{cls}\t0\tNA\tNA\n")
                continue
            med = vals[len(vals) // 2]
            p90 = vals[int(0.9 * (len(vals) - 1))]
            fh.write(f"{cls}\t{len(vals)}\t{med:.4f}\t{p90:.4f}\n")
        fh.write("\n-- GMM fit on WGD/segmental --\n")
        fh.write(f"n: {len(wgd)}\n")
        for f in fits:
            if f.get("ok"):
                fh.write(f"  k={f['k']}: BIC={f['bic']:.1f}  "
                         f"components={[(round(c['mu'], 3), round(c['weight'], 3)) for c in f['components']]}\n")
            else:
                fh.write(f"  k={f['k']}: not fitted ({f.get('reason')})\n")
        if best:
            fh.write(f"\nbest k (lowest BIC): {best['k']}\n")
            fh.write(f"WGD peak Ks (highest-weight component mu): {wgd_peak:.4f}\n")
        fh.write("\n-- caveats --\n")
        fh.write("- Ks = Ds column of the MCScanX Ks output (matches 08d_ks_summary).\n")
        fh.write("- This step uses ALL pairs; 08d's ks_summary used a 2,000-pair\n")
        fh.write("  per-class sample, which truncates the tails.\n")
        fh.write("- No absolute age: lambda is not assumed.\n")
        fh.write(f"- {fit_obj['n_above_clip']} WGD pairs have Ks > {KS_CLIP} and are\n")
        fh.write("  counted here but clipped in the density figure.\n")
    log.info("wrote ks_fit_summary.txt")

    return 0


if __name__ == "__main__":
    sys.exit(main())
