import gzip
import csv
import numpy as np
import pandas as pd
from pathlib import Path

out = Path("/Volumes/Extreme_SSD/APAURA_Benchmark/Results/single_cell/miR375/SCAPE")
dest = out / "Differential"
dest.mkdir(exist_ok=True)

matrix = out / "res.gene.cnt.tsv.gz"
meta = pd.read_csv(out / "metadata/cells.tsv", sep="\t", dtype=str)

samples = ["WT_set1","WT_set2","KO_set1","KO_set2"]

with gzip.open(matrix,"rt") as f:
    cells = next(csv.reader(f))[1:]

assert len(cells) == 6212
assert len(set(cells)) == len(cells)

print("Metadata columns:",meta.columns.tolist())

# Identify the metadata column containing the exact cell IDs
matches = []

for col in meta.columns:
    ids = meta[col].astype(str)

    if ids.is_unique and set(ids) == set(cells):
        matches.append((col,ids))

# Alternatively reconstruct IDs from separate sample and barcode columns
if not matches:
    for sc in meta.columns:
        if not set(meta[sc].dropna()).issubset(samples):
            continue

        for bc in meta.columns:
            if bc == sc:
                continue

            ids = meta[sc].astype(str) + "__" + meta[bc].astype(str)

            if ids.is_unique and set(ids) == set(cells):
                matches.append((sc+"+"+bc,ids))

assert matches, "No exact metadata-to-matrix barcode match"

name,ids = matches[0]
meta["benchmark_cell"] = ids

meta = meta.set_index("benchmark_cell").loc[cells].copy()

assert "cell_type" in meta.columns, meta.columns.tolist()

meta["sample"] = [x.split("__",1)[0] for x in cells]
meta["condition"] = meta["sample"].str.split("_").str[0]

assert meta["cell_type"].notna().all()
assert set(meta["sample"]) == set(samples)

types = sorted(meta["cell_type"].unique())

assert "ALL" not in types

print("Matched barcode field:",name)
print("Matched cells:",len(meta))
print("Cell types:",types)

groups = ["ALL"] + types
indices = {}
qc = []

for group in groups:
    for sample in samples:
        mask = meta["sample"].eq(sample)

        if group != "ALL":
            mask &= meta["cell_type"].eq(group)

        idx = np.flatnonzero(mask.to_numpy())
        indices[group,sample] = idx

        qc.append({
            "cell_type":group,
            "sample":sample,
            "condition":sample.split("_")[0],
            "n_cells":len(idx)
        })

pd.DataFrame(qc).to_csv(
    dest / "cell_composition.tsv",
    sep="\t",index=False)

meta.to_csv(dest / "matched_cells.tsv",sep="\t")

first = True
n_sites = 0
total_counts = np.zeros(len(samples),dtype=np.int64)

for block in pd.read_csv(matrix,chunksize=128):

    assert list(block.columns[1:]) == cells

    x = block.iloc[:,1:].to_numpy(dtype=np.float64)

    assert np.isfinite(x).all()
    assert (x >= 0).all()
    assert np.equal(x,np.floor(x)).all()

    x = x.astype(np.int64)

    p = block["pa_info"].str.split(":",expand=True)

    assert p.shape[1] == 7

    sites = pd.DataFrame({
        "site_id":block["pa_info"].values,
        "chrom":p[0].values,
        "position":pd.to_numeric(p[1]).values,
        "beta":pd.to_numeric(p[2]).values,
        "strand":p[3].values,
        "gene_id":p[5].values,
        "utr_id":p[6].values
    })

    frames = []

    for group in groups:
        z = sites.copy()
        z.insert(0,"cell_type",group)

        for sample in samples:
            z[sample] = x[:,indices[group,sample]].sum(axis=1)

        if group == "ALL":
            total_counts += z[samples].sum().to_numpy()

        frames.append(z)

    pd.concat(frames,ignore_index=True).to_csv(
        dest / "pseudobulk_counts.tsv.gz",
        sep="\t",index=False,
        compression="gzip",
        mode="w" if first else "a",
        header=first)

    first = False
    n_sites += len(block)

    print("Processed PAS:",n_sites,flush=True)

assert n_sites == 25452

print("\n===== TOTAL ASSIGNED COUNTS =====")
print(dict(zip(samples,total_counts.tolist())))

print("\nPASS: SCAPE pseudobulk aggregation")
