#!/usr/bin/env python3
"""Compare released and reporting-only JARs on generated repository fixtures."""
import csv
import subprocess
import sys
from pathlib import Path

old, new, out, closure = (Path(x).resolve() for x in sys.argv[1:])
root = Path(__file__).resolve().parents[2]
out.mkdir(parents=True, exist_ok=False)
def run(jar, dest, args):
    with dest.with_suffix(".log").open("w") as f:
        subprocess.run(["java","-jar",str(jar),*map(str,args),"--out",str(dest)],
                       cwd=root, stdout=f, stderr=subprocess.STDOUT, check=True)
def read(p):
    with p.open(newline="") as f:
        d=csv.DictReader(f,delimiter="\t")
        return d.fieldnames,list(d)
def same(a,b):
    assert a.read_bytes()==b.read_bytes(), (a,b)
def check(name,args,labels=True,sc=False,bulk=False):
    a,b=out/(name+"_original"),out/(name+"_revised")
    run(old,a,args);run(new,b,args)
    for x in ("apa_events.tsv","apa_sites.tsv"):
        same(a/x,b/x)
    h,x=read(a/"apa.tsv");k,y=read(b/"apa.tsv")
    assert h==k and len(x)==len(y)
    for g,t in zip(x,y):
        assert all(g[c]==t[c] for c in h
                   if not(labels and c in {"primary_mechanism","changed_mechanisms"})),(name,g,t)
    if sc:
        assert {p.name for p in b.iterdir()}=={"apa.tsv","apa_events.tsv","apa_sites.tsv","run_info.txt","details"}
        for p in a.glob("*.tsv"):
            if p.name not in {"apa.tsv","apa_events.tsv","apa_sites.tsv"}:
                same(p,b/"details"/p.name)
    elif bulk:
        same(a/"details/pas_counts.tsv",b/"details/pas_counts.tsv")
    else:
        files={p.name for p in (a/"details").glob("*.tsv")}
        assert files=={p.name for p in (b/"details").glob("*.tsv")}
        assert {"pas.tsv","pas_coverage.tsv"}.issubset(files)
        for f in sorted(files): same(a/"details"/f,b/"details"/f)
    print(f"PASS {name}: all canonical numeric values and non-label columns identical; detailed quantification/native SC tables identical")
for mode in ("run-3seq","run-direct","run-isoquant"):
    args=[mode,"--samples","examples/isoquant/samples.tsv" if mode=="run-isoquant" else "examples/samples.tsv",
          "--gtf","examples/mini.gtf","--control","control","--case","treated","--cluster-distance","0",
          "--min-gene-reads","10","--min-site-reads","5","--min-pau",".01"]
    if mode=="run-3seq": args+=["--protocol","pas-seq"]
    check(mode,args,bulk=True)
    if mode=="run-direct": check("dm_permutation",args+["--gene-test","dm-permutation"],labels=False,bulk=True)
check("short_read",["short-read","--samples","examples/shortread/samples.tsv",
                   "--gtf","examples/shortread/mini_shortread.gtf","--control","control","--case","treated",
                   "--min-sample-evidence","10","--min-informative-replicates","2","--write-diagnostics"],labels=False)
for model in ("js-permutation","ql-dm"):
    check("sc_"+model,["sc","compare","--sites","tests/sc_synthetic/sites.tsv","--samples",closure/"sc_samples.tsv",
          "--counts",closure/"sc_counts.tsv","--control","control","--treated","treated",
          "--min-sample-count","1","--min-condition-count","2","--gene-test",model],sc=True)
print("PASS: all modes preserve original canonical statistical, quantification and effect results")
