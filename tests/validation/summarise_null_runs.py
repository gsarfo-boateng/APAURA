#!/usr/bin/env python3
"""Summarise ModeratedDmBootstrapDiagnostics null runs written by run_6v6_check.sh.

Reads OUT/oracle_<stream>.tsv and OUT/trained_<stream>.tsv (same genes in both modes),
prints false-positive rates with exact 95% intervals, rates by quarter of true precision,
a paired comparison of trained versus oracle, and the two pre-registered decisions.
Standard library only.

    python3 tests/validation/summarise_null_runs.py OUT
"""
import csv
import glob
import math
import os
import sys

ALPHA, NOMINAL = 0.05, 0.05


def log_pmf(k, n, p):
    if p <= 0:
        return 0.0 if k == 0 else -math.inf
    if p >= 1:
        return 0.0 if k == n else -math.inf
    return (math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
            + k * math.log(p) + (n - k) * math.log1p(-p))


def upper_tail(k, n, p):
    """P(X >= k) for X ~ Binomial(n, p)."""
    return min(1.0, sum(math.exp(log_pmf(i, n, p)) for i in range(k, n + 1)))


def lower_tail(k, n, p):
    """P(X <= k) for X ~ Binomial(n, p)."""
    return min(1.0, sum(math.exp(log_pmf(i, n, p)) for i in range(0, k + 1)))


def bisect(f, target, increasing):
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if (f(mid) < target) == increasing:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def clopper_pearson(k, n):
    lower = 0.0 if k == 0 else bisect(lambda p: upper_tail(k, n, p), 0.025, True)
    upper = 1.0 if k == n else bisect(lambda p: lower_tail(k, n, p), 0.025, False)
    return lower, upper


def read(out, mode):
    rows = {}
    for path in sorted(glob.glob(os.path.join(out, f"{mode}_*.tsv"))):
        stream = os.path.basename(path)[len(mode) + 1:-4]
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                p = float(r["p"])
                if math.isnan(p):
                    continue
                rows[(stream, r["gene"])] = (float(r["phi1_true"]), p)
    return rows


def main(out):
    data = {mode: read(out, mode) for mode in ("oracle", "trained")}
    if not data["oracle"] or not data["trained"]:
        sys.exit(f"no oracle_*.tsv / trained_*.tsv in {out}")
    shared = sorted(set(data["oracle"]) & set(data["trained"]))
    # Quarter edges from the true precision of the shared genes (identical in both modes).
    phis = sorted(data["oracle"][key][0] for key in shared)
    edges = [phis[len(phis) * q // 4] for q in (1, 2, 3)]

    def quarter(phi):
        return sum(phi >= e for e in edges)

    print("6v6 unequal dispersion, fresh null genes (streams 1..), B = 199")
    print(f"genes with a p-value in both modes: {len(shared)}\n")
    print("mode     genes  reject@0.05  rate    exact 95% CI      P(rate<=0.05)  reject@0.01  quarters, lowest precision first")
    decisions = {}
    for mode in ("oracle", "trained"):
        ps = [data[mode][key] for key in shared]
        n = len(ps)
        k = sum(p <= ALPHA for _, p in ps)
        k01 = sum(p <= 0.01 for _, p in ps)
        lo, hi = clopper_pearson(k, n)
        tail = upper_tail(k, n, NOMINAL)
        qn, qk = [0] * 4, [0] * 4
        for phi, p in ps:
            q = quarter(phi)
            qn[q] += 1
            qk[q] += p <= ALPHA
        qs = "  ".join(f"{qk[q] / qn[q]:.3f}" for q in range(4))
        print(f"{mode:8s} {n:5d}  {k:11d}  {k / n:.4f}  [{lo:.4f}, {hi:.4f}]  {tail:13.2e}  {k01 / n:11.4f}  {qs}")
        decisions[mode] = (k / n, lo, hi, tail)

    b = sum(data["trained"][key][1] <= ALPHA < data["oracle"][key][1] for key in shared)
    c = sum(data["oracle"][key][1] <= ALPHA < data["trained"][key][1] for key in shared)
    paired = upper_tail(b, b + c, 0.5) if b + c else 1.0
    print(f"\npaired, same genes: rejected by trained only {b}, by oracle only {c}; one-sided exact p (trained > oracle) = {paired:.3g}")

    rate, lo, hi, tail = decisions["oracle"]
    print("\nDecision 1, bootstrap null model (oracle: true precision given):")
    if tail < 0.01:
        print(f"  EXCESS IS REAL: oracle rate {rate:.4f}, 95% CI [{lo:.4f}, {hi:.4f}] excludes 0.05.")
        print("  Fix the null model or the nested generator under unequal dispersion before the prior.")
    elif hi <= 0.0714:
        print(f"  CONSISTENT WITH NOMINAL: oracle rate {rate:.4f}, 95% CI [{lo:.4f}, {hi:.4f}].")
        print("  The 400-gene 0.072 was noise; the bootstrap itself is calibrated here.")
    else:
        print(f"  INCONCLUSIVE: oracle rate {rate:.4f}, 95% CI [{lo:.4f}, {hi:.4f}]. Run more streams.")
    print("Decision 2, precision estimation (trained prior versus true precision):")
    if paired < 0.05 and b > c:
        print("  THE PRIOR ADDS FALSE POSITIVES: fix the prior (smoother, heavier low-precision tail).")
    else:
        print("  No significant excess from the trained prior at 6v6.")
    print("Rules fixed before the run: decision 1 'real' if P(rate<=0.05) < 0.01; decision 2 if paired p < 0.05 with trained > oracle.")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
