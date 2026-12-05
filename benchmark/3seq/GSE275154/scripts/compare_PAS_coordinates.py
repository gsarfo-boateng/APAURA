import pandas as pd
import numpy as np
from pathlib import Path

ROOT = Path("/Volumes/Extreme_SSD/APAURA_Benchmark/Results/3seq/GSE275154")
OUT = ROOT/"Comparison"

a = pd.read_csv(ROOT/"APAURA/details/pas_counts.tsv",sep="\t")
l = pd.read_csv(ROOT/"LAPA/retained_clusters_counts.tsv",sep="\t")

KEY = ["chrom","strand","gene_id"]

for d in [a,l]:
    assert d.site_id.is_unique
    assert d.pos0.notna().all()
    assert d.strand.isin(["+","-"]).all()
    d["pos0"] = d.pos0.astype(int)

ag = {k:x.sort_values("pos0") for k,x in a.groupby(KEY)}
lg = {k:x.sort_values("pos0") for k,x in l.groupby(KEY)}

shared = sorted(set(ag)&set(lg))

print("APAURA catalog:",len(a))
print("LAPA catalog:",len(l))
print("Shared gene/chromosome/strand groups:",len(shared))

summary = []

for tolerance in [10,20,50]:
    matches = []

    for key in shared:
        aa = list(ag[key][["site_id","pos0"]].itertuples(index=False,name=None))
        ll = list(lg[key][["site_id","pos0"]].itertuples(index=False,name=None))

        i = j = 0

        while i<len(aa) and j<len(ll):
            aid,ap = aa[i]
            lid,lp = ll[j]

            if ap<lp-tolerance:
                i += 1
            elif lp<ap-tolerance:
                j += 1
            else:
                matches.append((*key,aid,ap,lid,lp,abs(ap-lp)))
                i += 1
                j += 1

    m = pd.DataFrame(matches,columns=[
        "chrom","strand","gene_id",
        "APAURA_site","APAURA_pos0",
        "LAPA_site","LAPA_pos0","distance_bp"])

    assert m.APAURA_site.is_unique
    assert m.LAPA_site.is_unique

    n = len(m)

    m.to_csv(OUT/f"PAS_matches_{tolerance}bp.tsv",
        sep="\t",index=False)

    summary.append({
        "tolerance_bp":tolerance,
        "APAURA_sites":len(a),
        "LAPA_sites":len(l),
        "matched_sites":n,
        "matched_genes":m.gene_id.nunique(),
        "APAURA_unmatched":len(a)-n,
        "LAPA_unmatched":len(l)-n,
        "APAURA_matched_pct":100*n/len(a),
        "LAPA_matched_pct":100*n/len(l),
        "Jaccard":n/(len(a)+len(l)-n)
    })

summary = pd.DataFrame(summary)

assert summary.matched_sites.is_monotonic_increasing

summary.to_csv(OUT/"PAS_coordinate_concordance.tsv",
    sep="\t",index=False)

print("\n===== PAS COORDINATE CONCORDANCE =====")
print(summary.to_string(index=False))

print("\n===== COMPARISON COMPLETE =====")
