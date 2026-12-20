#!/usr/bin/env python3
"""Compare gene-level calls between APAURA run-3seq outputs and an external table.

Usage:
  python3 tests/validation/compare_gene_calls.py \
      --run ql-dm=results_ql --run moderated-dm=results_mdm \
      --external DEXSeq=dexseq_gene_q.tsv --external-gene-col groupID --external-q-col qvalue \
      [--fdr 0.05] [--out comparison.tsv]

Each --run is LABEL=DIR, where DIR is a run-3seq output directory (apa.tsv,
details/apa.tsv, details/pas_counts.tsv). The external table is any TSV with a
gene identifier column and a gene-level q-value column (for DEXSeq, the output
of perGeneQValue). The external table is an independent comparator, not truth.

Reported:
  * genes tested and called (FDR <= --fdr) per method
  * pairwise overlap and Jaccard index of called sets, among genes tested by both
  * Spearman correlation of -log10(p or q) among genes tested by both
  * APA direction agreement between APAURA runs, among genes called by both
  * median APD, |delta WPI| and gene coverage for called genes, per method
"""

import argparse
import csv
import math
import statistics
import sys


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def number(value):
    try:
        x = float(value)
    except (TypeError, ValueError):
        return math.nan
    return x


def load_run(directory):
    genes = {}
    for row in read_tsv(f"{directory}/apa.tsv"):
        genes[row["gene_id"]] = {
            "p": number(row.get("pvalue")),
            "q": number(row.get("fdr")),
            "direction": row.get("apa_direction", "NA"),
        }
    for row in read_tsv(f"{directory}/details/apa.tsv"):
        gene = genes.setdefault(row["gene_id"], {"p": math.nan, "q": math.nan, "direction": "NA"})
        gene["apd"] = number(row.get("apd"))
        gene["delta_wpi"] = number(row.get("delta_wpi"))
        gene["call"] = row.get("apa_change") == "yes"
    coverage = {}
    try:
        counts = read_tsv(f"{directory}/details/pas_counts.tsv")
    except FileNotFoundError:
        counts = []
    fixed = {"site_id", "chrom", "pos0", "strand", "gene_id", "gene_name", "region"}
    for row in counts:
        total = sum(number(v) for k, v in row.items() if k not in fixed and math.isfinite(number(v)))
        coverage[row["gene_id"]] = coverage.get(row["gene_id"], 0.0) + total
    for gene_id, gene in genes.items():
        gene["coverage"] = coverage.get(gene_id, math.nan)
    return genes


def load_external(path, gene_col, q_col):
    genes = {}
    for row in read_tsv(path):
        q = number(row.get(q_col))
        gene_id = row.get(gene_col)
        if gene_id is None:
            sys.exit(f"column {gene_col!r} not found in {path}")
        for part in gene_id.split("+"):
            current = genes.get(part)
            if current is None or (math.isfinite(q) and (not math.isfinite(current["q"]) or q < current["q"])):
                genes[part] = {"p": q, "q": q, "direction": "NA", "apd": math.nan,
                               "delta_wpi": math.nan, "coverage": math.nan}
    return genes


def tested(genes):
    return {g for g, v in genes.items() if math.isfinite(v["q"])}


def called(genes, fdr, use_call_flag):
    out = set()
    for g, v in genes.items():
        if not math.isfinite(v["q"]) or v["q"] > fdr:
            continue
        if use_call_flag and not v.get("call", True):
            continue
        out.add(g)
    return out


def ranks(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    result = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        for k in range(i, j + 1):
            result[order[k]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return result


def spearman(x, y):
    if len(x) < 3:
        return math.nan
    rx, ry = ranks(x), ranks(y)
    mx, my = statistics.fmean(rx), statistics.fmean(ry)
    sxy = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    sxx = sum((a - mx) ** 2 for a in rx)
    syy = sum((b - my) ** 2 for b in ry)
    return sxy / math.sqrt(sxx * syy) if sxx > 0 and syy > 0 else math.nan


def strength(v):
    p = v["p"] if math.isfinite(v["p"]) else v["q"]
    return -math.log10(max(p, 1e-300))


def median(values):
    values = [v for v in values if math.isfinite(v)]
    return statistics.median(values) if values else math.nan


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--run", action="append", default=[], help="LABEL=run-3seq output directory")
    parser.add_argument("--external", help="LABEL=TSV of external gene-level q-values")
    parser.add_argument("--external-gene-col", default="groupID")
    parser.add_argument("--external-q-col", default="qvalue")
    parser.add_argument("--fdr", type=float, default=0.05)
    parser.add_argument("--out", help="optional per-gene TSV")
    args = parser.parse_args()

    methods = {}
    is_apaura = {}
    for item in args.run:
        label, _, directory = item.partition("=")
        methods[label] = load_run(directory)
        is_apaura[label] = True
    if args.external:
        label, _, path = args.external.partition("=")
        methods[label] = load_external(path, args.external_gene_col, args.external_q_col)
        is_apaura[label] = False
    if len(methods) < 1:
        sys.exit("give at least one --run")

    tested_sets = {m: tested(g) for m, g in methods.items()}
    called_sets = {m: called(g, args.fdr, is_apaura[m]) for m, g in methods.items()}

    print(f"FDR threshold {args.fdr}")
    print("method\ttested\tcalled\tmedian_APD\tmedian_abs_dWPI\tmedian_coverage")
    for m, genes in methods.items():
        c = called_sets[m]
        print(f"{m}\t{len(tested_sets[m])}\t{len(c)}\t"
              f"{median(genes[g].get('apd', math.nan) for g in c):.3f}\t"
              f"{median(abs(genes[g].get('delta_wpi', math.nan)) for g in c):.3f}\t"
              f"{median(genes[g].get('coverage', math.nan) for g in c):.0f}")

    names = list(methods)
    print("\nmethod_a\tmethod_b\tboth_tested\tcalled_a\tcalled_b\tcalled_both\tjaccard\tspearman_strength"
          "\tdirection_agree")
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = names[i], names[j]
            common = tested_sets[a] & tested_sets[b]
            ca, cb = called_sets[a] & common, called_sets[b] & common
            both = ca & cb
            union = ca | cb
            jaccard = len(both) / len(union) if union else math.nan
            pairs = [(strength(methods[a][g]), strength(methods[b][g])) for g in common]
            rho = spearman([p[0] for p in pairs], [p[1] for p in pairs])
            if is_apaura[a] and is_apaura[b] and both:
                agree = sum(methods[a][g]["direction"] == methods[b][g]["direction"] for g in both)
                direction = f"{agree}/{len(both)}"
            else:
                direction = "NA"
            print(f"{a}\t{b}\t{len(common)}\t{len(ca)}\t{len(cb)}\t{len(both)}\t{jaccard:.3f}\t{rho:.3f}\t{direction}")

    if args.out:
        all_genes = sorted(set().union(*[set(g) for g in methods.values()]))
        with open(args.out, "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            header = ["gene_id"]
            for m in names:
                header += [f"{m}_q", f"{m}_called"]
                if is_apaura[m]:
                    header += [f"{m}_direction", f"{m}_apd", f"{m}_coverage"]
            writer.writerow(header)
            for g in all_genes:
                row = [g]
                for m in names:
                    v = methods[m].get(g, {})
                    row += [v.get("q", "NA"), "yes" if g in called_sets[m] else "no"]
                    if is_apaura[m]:
                        row += [v.get("direction", "NA"), v.get("apd", "NA"), v.get("coverage", "NA")]
                writer.writerow(row)
        print(f"\nper-gene table: {args.out}")


if __name__ == "__main__":
    main()
