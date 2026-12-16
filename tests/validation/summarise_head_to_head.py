#!/usr/bin/env python3
"""Summarise ThreeSeqHeadToHead runs written by run_head_to_head.sh.

Reads OUT/<scenario>_<stream>.tsv and OUT/settings.tsv. For each scenario, on the genes where
both tests give a p-value: false-positive rate on null genes with exact 95% intervals, power on
true changes, and what each test calls at FDR <= 0.05 (BH within each batch, as run-3seq does).
Standard library only.

    python3 tests/validation/summarise_head_to_head.py OUT
"""
import csv
import glob
import math
import os
import sys

from summarise_null_runs import clopper_pearson, upper_tail

SCENARIOS = [("equal", "equal dispersion and depth"), ("depth", "unequal depth"), ("disp", "unequal dispersion")]
METHODS = [("p_default", "run-3seq default"), ("p_bootstrap", "bootstrap")]
BAR = 0.0714


def label(lo, hi):
    """Fixed before the run."""
    if hi < 0.05:
        return "conservative"
    if lo <= 0.05:
        return "at 5%"
    if hi <= BAR:
        return "slightly high, within the bar"
    if lo > BAR:
        return "too high"
    return "unclear, run more batches"


def bh(ps):
    m = len(ps)
    order = sorted(range(m), key=lambda i: ps[i])
    q, running = [0.0] * m, 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        running = min(running, ps[i] * m / rank)
        q[i] = running
    return q


def read(out, scenario):
    batches = []
    for path in sorted(glob.glob(os.path.join(out, f"{scenario}_*.tsv"))):
        with open(path) as fh:
            rows = [r for r in csv.DictReader(fh, delimiter="\t")]
        batches.append(rows)
    return batches


def main(out):
    with open(os.path.join(out, "settings.tsv")) as fh:
        cfg = dict(line.rstrip("\n").split("\t", 1) for line in fh if "\t" in line)
    n = cfg["n"]
    print(f"{n}v{n} head-to-head on the same genes: {cfg['streams']} batches x {cfg['genes']} genes per scenario, "
          f"20% true changes, B = {cfg['draws']}\n")
    labels = {}
    for scenario, name in SCENARIOS:
        batches = read(out, scenario)
        if not batches:
            continue
        both, dropped = [], {m: 0 for m, _ in METHODS}
        for rows in batches:
            keep = []
            for r in rows:
                ok = True
                for m, _ in METHODS:
                    if math.isnan(float(r[m])):
                        dropped[m] += 1
                        ok = False
                if ok:
                    keep.append(r)
            both.append(keep)
        nulls = [r for rows in both for r in rows if r["truth"] == "null"]
        changes = [r for rows in both for r in rows if r["truth"] == "change"]
        print(f"{name}: {len(nulls)} null genes, {len(changes)} true changes "
              f"(no p-value: default {dropped['p_default']}, bootstrap {dropped['p_bootstrap']})")
        print("  test               false pos @0.05   rate    exact 95% CI      @0.01    power @0.05   "
              "at FDR<=0.05: called  false  realized FDR")
        for m, title in METHODS:
            k = sum(float(r[m]) <= 0.05 for r in nulls)
            k01 = sum(float(r[m]) <= 0.01 for r in nulls)
            lo, hi = clopper_pearson(k, len(nulls))
            power = sum(float(r[m]) <= 0.05 for r in changes) / len(changes)
            called = false = 0
            for rows in both:
                q = bh([float(r[m]) for r in rows])
                for r, qi in zip(rows, q):
                    if qi <= 0.05:
                        called += 1
                        false += r["truth"] == "null"
            fdr = false / called if called else float("nan")
            labels[(scenario, m)] = label(lo, hi)
            print(f"  {title:17s}  {k:6d}/{len(nulls):<6d}  {k / len(nulls):.4f}  [{lo:.4f}, {hi:.4f}]  "
                  f"{k01 / len(nulls):.4f}   {power:.3f}         {called:6d}  {false:5d}  {fdr:.4f}")
        b = sum(float(r["p_bootstrap"]) <= 0.05 < float(r["p_default"]) for r in nulls)
        c = sum(float(r["p_default"]) <= 0.05 < float(r["p_bootstrap"]) for r in nulls)
        paired = upper_tail(max(b, c), b + c, 0.5) * 2 if b + c else 1.0
        print(f"  null genes rejected by only one test: default only {c}, bootstrap only {b}; "
              f"two-sided exact p = {min(1.0, paired):.3g}")
        print(f"  false-positive rate: default {labels[(scenario, 'p_default')]}; "
              f"bootstrap {labels[(scenario, 'p_bootstrap')]}\n")

    bad = [s for s, _ in SCENARIOS if labels.get((s, "p_default")) in ("too high", "unclear, run more batches")]
    better = [s for s in bad if labels.get((s, "p_bootstrap")) not in ("too high", "unclear, run more batches")]
    print("Reading")
    if not bad:
        print("  The run-3seq default is within the bar in every scenario: good enough at this design.")
    elif better:
        print(f"  The default is too high or unclear in {', '.join(better)} where the bootstrap is not: the bootstrap is the")
        print("  better-calibrated test here; use it as a sensitivity check on real data.")
    else:
        print(f"  The default is too high or unclear in {', '.join(bad)}, and the bootstrap is no better there.")
    draws, genes = int(cfg["draws"]), int(cfg["genes"])
    floor = 1 / (draws + 1)
    print(f"Note: bootstrap p-values cannot go below 1/(B+1) = {floor:.4f}. BH at 0.05 then calls nothing unless at least")
    print(f"      {math.ceil(genes * floor / 0.05)} genes in a batch of {genes} reach that floor, so the bootstrap's FDR columns")
    print("      reflect B, not the test. Its false-positive rate and power at 0.05 are not affected.")
    print("Rules: 'at 5%' if the 95% CI contains 0.05; 'within the bar' if above 0.05 with CI upper <= 0.0714;")
    print("       'too high' if the CI lower limit > 0.0714; 'unclear' otherwise; 'conservative' if CI upper < 0.05.")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
