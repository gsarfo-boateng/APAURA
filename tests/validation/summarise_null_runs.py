#!/usr/bin/env python3
"""Summarise ModeratedDmBootstrapDiagnostics null runs written by run_null_check.sh.

Reads OUT/oracle_<stream>.tsv and OUT/trained_<stream>.tsv (same genes in both modes) and
OUT/settings.tsv (design; absent in runs of the original run_6v6_check.sh, which were 6v6 disp).
Prints false-positive rates with exact 95% intervals, rates by quarter of true precision,
a paired comparison of trained versus oracle, and a verdict for each mode. Standard library only.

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


SCENARIOS = {"equal": "equal dispersion and depth", "depth": "unequal depth", "disp": "unequal dispersion"}


def settings(out):
    path = os.path.join(out, "settings.tsv")
    if not os.path.exists(path):
        return {"n": "6", "scenario": "disp", "draws": "199"}
    with open(path) as fh:
        return dict(line.rstrip("\n").split("\t", 1) for line in fh if "\t" in line)


def verdict(rate, lo, hi, tail):
    """Same rule for both modes, fixed before any run with this script."""
    if tail < 0.01:
        return f"ABOVE NOMINAL: {rate:.4f}, 95% CI [{lo:.4f}, {hi:.4f}] excludes 0.05."
    if hi <= 0.0714:
        return f"CONSISTENT WITH 0.05: {rate:.4f}, 95% CI [{lo:.4f}, {hi:.4f}]."
    return f"INCONCLUSIVE: {rate:.4f}, 95% CI [{lo:.4f}, {hi:.4f}]. Run more streams."


def main(out):
    cfg = settings(out)
    design = f"{cfg['n']}v{cfg['n']} {SCENARIOS.get(cfg['scenario'], cfg['scenario'])}"
    data = {mode: read(out, mode) for mode in ("oracle", "trained")}
    if not data["oracle"] or not data["trained"]:
        sys.exit(f"no oracle_*.tsv / trained_*.tsv in {out}")
    shared = sorted(set(data["oracle"]) & set(data["trained"]))
    # Quarter edges from the true precision of the shared genes (identical in both modes).
    phis = sorted(data["oracle"][key][0] for key in shared)
    edges = [phis[len(phis) * q // 4] for q in (1, 2, 3)]

    def quarter(phi):
        return sum(phi >= e for e in edges)

    print(f"{design}, fresh null genes (streams 1..), B = {cfg['draws']}")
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

    print("\nVerdicts")
    print("  Bootstrap null model (oracle, true precision given):  " + verdict(*decisions["oracle"]))
    print("  Kernel as used (trained prior):                       " + verdict(*decisions["trained"]))
    if paired < 0.05 and b > c:
        print(f"  Cost of estimating precision: trained rejects more than oracle "
              f"({decisions['trained'][0] - decisions['oracle'][0]:+.4f}, paired p = {paired:.3g}).")
    else:
        print("  Cost of estimating precision: no significant difference between trained and oracle.")
    print("Rules: 'above nominal' if P(rate<=0.05) < 0.01; 'consistent' if the CI upper limit <= 0.0714;")
    print("       otherwise inconclusive. Trained above nominal with oracle consistent: estimating precision")
    print("       is the cause (the prior or the per-gene precision likelihood; the oracle cannot tell which).")
    print("       Both above nominal: the bootstrap null model is the cause.")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
