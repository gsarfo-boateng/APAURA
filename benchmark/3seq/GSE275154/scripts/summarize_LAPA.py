import numpy as np
import pandas as pd
from pathlib import Path

ROOT = Path("/Volumes/Extreme_SSD/APAURA_Benchmark/Results/3seq/GSE275154")
A = ROOT/"APAURA"
L = ROOT/"LAPA"
OUT = ROOT/"Comparison"

OUT.mkdir(exist_ok=True)

CTRL = ["CTRL_1","CTRL_2","CTRL_3"]
U1 = ["U1_1","U1_2","U1_3"]
SAMPLES = CTRL+U1

def read(path):
    return pd.read_csv(path,sep="\t",low_memory=False)

def save(df,name):
    df.to_csv(OUT/f"{name}.tsv",sep="\t",index=False)

def tested(x):
    return np.isfinite(pd.to_numeric(x,errors="coerce"))

def calculate_usage(df):
    df = df.copy()
    counts = df[SAMPLES].apply(pd.to_numeric)

    assert np.isfinite(counts).all().all()
    assert counts.ge(0).all().all()

    totals = counts.groupby(df.gene_id).transform("sum")
    valid = totals.gt(0).all(axis=1)

    df = df.loc[valid].copy()
    counts = counts.loc[valid]
    totals = totals.loc[valid]

    pau = counts.div(totals)

    for sample in SAMPLES:
        df[f"{sample}_PAU"] = pau[sample]

    df["control_usage"] = pau[CTRL].mean(axis=1)
    df["case_usage"] = pau[U1].mean(axis=1)
    df["delta_usage"] = df.case_usage-df.control_usage
    df["abs_delta"] = df.delta_usage.abs()

    effects = df.groupby("gene_id").agg(
        harmonized_tvd=("abs_delta","sum"),
        max_site_delta=("abs_delta","max"),
        evaluable_sites=("gene_id","size")).reset_index()

    effects["harmonized_tvd"] *= 0.5

    assert effects.harmonized_tvd.between(0,1+1e-8).all()

    return df,effects

def ipa_labels(x):
    return x.fillna("").str.split("+",regex=False).apply(
        lambda a: "IPA" in a)

# =========================================================
# APAURA
# =========================================================

ag = read(A/"apa.tsv")
ad = read(A/"details/apa.tsv")
ac = read(A/"details/pas_counts.tsv")
ast = read(A/"apa_sites.tsv")
dm = read(A/"details/three_seq_dm.tsv")

assert ag.gene_id.is_unique
assert ad.gene_id.is_unique
assert dm.gene_id.is_unique
assert ac.site_id.is_unique

ag = ag.rename(columns={"effect_size":"native_effect"})

ag["tested"] = tested(ag.fdr)
ag["significant"] = ag.tested & ag.fdr.le(0.05)

ag["native_candidate"] = (
    ag.significant & ag.native_effect.ge(0.10))

ag["IPA_changed"] = ipa_labels(ag.changed_mechanisms)

au,ae = calculate_usage(ac)

ag = ag.merge(ae,on="gene_id",how="left",
    validate="one_to_one")

ag["harmonized_candidate"] = (
    ag.significant & ag.harmonized_tvd.ge(0.10))

save(ag,"APAURA_gene_results")
save(au,"APAURA_replicate_mean_usage")

print("\n===== APAURA DM STATUS =====")
print(dm.status.value_counts(dropna=False).to_string())

print("\n===== APAURA DM CONVERGENCE =====")
print(dm.converged.value_counts(dropna=False).to_string())

print("\n===== APAURA NUMERICAL ZERO VALUES =====")
print("Gene pvalue zeros:",ag.pvalue.eq(0).sum())
print("Gene FDR zeros:",ag.fdr.eq(0).sum())
print("PAS pvalue zeros:",ast.pvalue.eq(0).sum())
print("PAS FDR zeros:",ast.fdr.eq(0).sum())

print("\n===== APAURA EFFECT COMPARISON =====")

print(ag[["native_effect","harmonized_tvd"]].corr(
    method="spearman").to_string())

# Native mechanism-specific IPA direction
cols = [
    "gene_id","ipa_direction","control_ipa_usage",
    "case_ipa_usage","delta_ipa_usage",
    "mechanism_directions","apa_change"
]

ipa_a = ag.merge(ad[cols],on="gene_id",
    validate="one_to_one")

save(ipa_a,"APAURA_IPA_all_genes")

print("\n===== APAURA NATIVE IPA DIRECTIONS =====")

print(ipa_a.loc[ipa_a.significant & ipa_a.IPA_changed,
    "ipa_direction"].value_counts(dropna=False).to_string())

# =========================================================
# LAPA + DEXSeq
# =========================================================

lc = read(L/"retained_clusters_counts.tsv")
ls = read(L/"DEXSeq_sites.tsv")
lg = read(L/"DEXSeq_genes.tsv")

assert lg.gene_id.is_unique
assert ls.site_id.is_unique

lu,le = calculate_usage(ls)

lg = lg.merge(le,on="gene_id",how="left",
    validate="one_to_one")

lg["tested"] = tested(lg.fdr)
lg["significant"] = lg.tested & lg.fdr.le(0.05)

lg["harmonized_candidate"] = (
    lg.significant & lg.harmonized_tvd.ge(0.10))

save(lg,"LAPA_gene_results")
save(lu,"LAPA_replicate_mean_usage")

# Descriptive aggregate intronic usage
intronic = lu[lu.feature.str.lower().eq("intron")]

ipa_l = intronic.groupby("gene_id").agg(
    control_ipa_usage=("control_usage","sum"),
    case_ipa_usage=("case_usage","sum"),
    n_intronic_pas=("site_id","size")).reset_index()

ipa_l["delta_ipa_usage"] = (
    ipa_l.case_ipa_usage-ipa_l.control_ipa_usage)

ipa_l = ipa_l.merge(lg,on="gene_id",validate="one_to_one")

save(ipa_l,"LAPA_IPA_all_genes")

print("\n===== LAPA PAS FEATURE CLASSES =====")
print(pd.crosstab(ls.feature,ls.padj.le(0.05)))

# =========================================================
# DIRECTION-SPECIFIC IPA
# =========================================================

ipa_summary = []

for threshold in [0.10,0.15]:
    for direction in ["gain","loss"]:

        if direction=="gain":
            da = ipa_a.delta_ipa_usage.gt(threshold)
            dl = ipa_l.delta_ipa_usage.gt(threshold)
        else:
            da = ipa_a.delta_ipa_usage.lt(-threshold)
            dl = ipa_l.delta_ipa_usage.lt(-threshold)

        aa = ipa_a[
            ipa_a.significant &
            ipa_a.IPA_changed &
            ipa_a.ipa_direction.eq(direction) & da
        ].copy()

        ll = ipa_l[ipa_l.significant & dl].copy()

        aa["abs_delta_ipa"] = aa.delta_ipa_usage.abs()
        ll["abs_delta_ipa"] = ll.delta_ipa_usage.abs()

        aa = aa.sort_values(["fdr","abs_delta_ipa"],
            ascending=[True,False])

        ll = ll.sort_values(["fdr","abs_delta_ipa"],
            ascending=[True,False])

        tag = f"{direction}_{int(threshold*100)}pct"

        save(aa,f"APAURA_IPA_{tag}")
        save(ll,f"LAPA_IPA_{tag}")

        shared = set(aa.gene_id)&set(ll.gene_id)

        ipa_summary.append({
            "threshold":threshold,
            "direction":direction,
            "APAURA_native_IPA_label":len(aa),
            "LAPA_descriptive_IPA":len(ll),
            "shared_genes":len(shared)
        })

ipa_summary = pd.DataFrame(ipa_summary)

save(ipa_summary,"IPA_direction_summary")

print("\n===== IPA DIRECTION SUMMARY =====")
print(ipa_summary.to_string(index=False))

# =========================================================
# TOOL SUMMARY
# =========================================================

summary = pd.DataFrame([
    {
        "method":"APAURA",
        "catalog_sites":len(ac),
        "catalog_genes":ac.gene_id.nunique(),
        "tested_genes":ag.tested.sum(),
        "significant_genes":ag.significant.sum(),
        "native_candidates":ag.native_candidate.sum(),
        "harmonized_evaluable":ag.harmonized_tvd.notna().sum(),
        "harmonized_candidates":ag.harmonized_candidate.sum(),
        "significant_PAS":ast.fdr.le(0.05).sum(),
        "runtime_seconds":974.17,
        "peak_RSS_GiB":18176360448/2**30
    },
    {
        "method":"LAPA+DEXSeq",
        "catalog_sites":len(lc),
        "catalog_genes":lc.gene_id.nunique(),
        "tested_genes":lg.tested.sum(),
        "significant_genes":lg.significant.sum(),
        "native_candidates":np.nan,
        "harmonized_evaluable":lg.harmonized_tvd.notna().sum(),
        "harmonized_candidates":lg.harmonized_candidate.sum(),
        "significant_PAS":ls.padj.le(0.05).sum(),
        "runtime_seconds":350.55+64.28+218.22,
        "peak_RSS_GiB":10615865344/2**30
    }
])

save(summary,"tool_summary")

print("\n===== FINAL TOOL SUMMARY =====")
print(summary.to_string(index=False))

# =========================================================
# JOINTLY TESTED GENES
# =========================================================

joint = ag[ag.tested].merge(lg[lg.tested],
    on="gene_id",suffixes=("_APAURA","_LAPA"),
    validate="one_to_one")

joint_effect = joint.dropna(subset=[
    "harmonized_tvd_APAURA","harmonized_tvd_LAPA"
]).copy()

concordance = []

for label,x,y,z in [
    ("FDR_only","significant_APAURA",
     "significant_LAPA",joint),
    ("Harmonized_TVD_10pct","harmonized_candidate_APAURA",
     "harmonized_candidate_LAPA",joint_effect)
]:

    both = int((z[x]&z[y]).sum())
    union = int((z[x]|z[y]).sum())

    concordance.append({
        "criterion":label,
        "jointly_evaluable":len(z),
        "APAURA":int(z[x].sum()),
        "LAPA":int(z[y].sum()),
        "intersection":both,
        "union":union,
        "Jaccard":both/union if union else np.nan
    })

concordance = pd.DataFrame(concordance)

save(joint,"jointly_tested_genes")
save(concordance,"gene_concordance")

print("\n===== CROSS-TOOL GENE CONCORDANCE =====")
print(concordance.to_string(index=False))

print("\n===== HARMONIZED EFFECT CORRELATION =====")

print(joint_effect[[
    "harmonized_tvd_APAURA","harmonized_tvd_LAPA"
]].corr(method="spearman").to_string())

print("\n===== FINAL SUMMARY COMPLETE =====")
