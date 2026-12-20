#!/usr/bin/env python3
"""Summarise QlHeadToHead runs: OUT/<n>_<scenario>_<stream>.tsv. Each method over its own family;
false-positive rate with exact 95% CI, power, BH 0.05 calls per batch and realized FDR as the
mean over batches of V/max(R,1). Standard library only.

    python3 tests/validation/summarise_ql.py OUT
"""
import csv, glob, math, os, re, sys
sys.dont_write_bytecode = True
from summarise_null_runs import clopper_pearson  # noqa: E402
from summarise_head_to_head import bh, label  # noqa: E402


def main(out):
    groups = {}
    for path in sorted(glob.glob(os.path.join(out, "*_*_*.tsv"))):
        m = re.match(r"(\d+)_(\w+)_(\d+)\.tsv$", os.path.basename(path))
        if m:
            groups.setdefault((int(m.group(1)), m.group(2)), []).append(path)
    print("n  scenario  method        null   false+  rate    95% CI            power  calls/batch  FDR (mean V/R) +- SE  verdict")
    for (n, scen) in sorted(groups):
        batches = []
        for p in groups[(n, scen)]:
            with open(p) as fh:
                batches.append(list(csv.DictReader(fh, delimiter="\t")))
        methods = [c for c in batches[0][0] if c.startswith("p_")]
        for meth in methods:
            fam = [[r for r in rows if not math.isnan(float(r[meth]))] for rows in batches]
            nul = [r for rows in fam for r in rows if r["truth"] == "null"]
            ch = [r for rows in fam for r in rows if r["truth"] == "change"]
            k = sum(float(r[meth]) <= .05 for r in nul)
            lo, hi = clopper_pearson(k, len(nul))
            pw = sum(float(r[meth]) <= .05 for r in ch) / max(len(ch), 1)
            fdp, calls = [], []
            for rows in fam:
                q = bh([float(r[meth]) for r in rows])
                c = [r for r, qi in zip(rows, q) if qi <= .05]
                calls.append(len(c)); fdp.append(sum(r["truth"] == "null" for r in c) / max(len(c), 1))
            b = len(fdp); mu = sum(fdp) / b
            se = math.sqrt(sum((x - mu) ** 2 for x in fdp) / (b - 1) / b) if b > 1 else float("nan")
            print(f"{n:<2} {scen:<9} {meth[2:]:<12} {len(nul):5d}  {k:6d}  {k/len(nul):.4f}  [{lo:.4f}, {hi:.4f}]  {pw:.3f}  {sum(calls)/b:9.1f}    {mu:.4f} +- {se:.4f}      {label(lo, hi)}")
    print("Bar: rate CI upper <= 0.0714 and realized FDR <= 0.07 in every 3v3 and 6v6 row.")


if __name__ == "__main__":
    main(sys.argv[1])
