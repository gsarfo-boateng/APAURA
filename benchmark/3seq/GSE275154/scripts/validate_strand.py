import csv,pysam
from pathlib import Path
from bisect import bisect_right,bisect_left
from collections import defaultdict,Counter

base = Path("/Volumes/Extreme_SSD/APAURA_Benchmark")
root = base/"Results/3seq/GSE275154"
gtf = base/"references/hg19_mm9/gencode.v19.annotation.gtf"

genes = defaultdict(list)
ends = defaultdict(set)

with open(gtf) as f:
    for line in f:
        if line.startswith("#"):
            continue
        a = line.rstrip().split("\t")
        if len(a)!=9 or a[6] not in ("+","-"):
            continue
        chrom,feature,strand = a[0],a[2],a[6]
        start,end = int(a[3])-1,int(a[4])
        if feature=="gene":
            genes[(chrom,strand)].append((start,end))
        elif feature=="transcript":
            ends[(chrom,strand)].add(end if strand=="+" else start)

index = {}

for key,intervals in genes.items():
    merged = []
    for start,end in sorted(intervals):
        if merged and start<=merged[-1][1]:
            merged[-1][1] = max(end,merged[-1][1])
        else:
            merged.append([start,end])
    index[key] = ([x[0] for x in merged],[x[1] for x in merged])

ends = {k:sorted(v) for k,v in ends.items()}

def contains(key,pos):
    starts,stops = index.get(key,([],[]))
    i = bisect_right(starts,pos)-1
    return i>=0 and pos<stops[i]

def near_end(key,pos,window=50):
    sites = ends.get(key,[])
    i = bisect_left(sites,pos-window)
    return i<len(sites) and sites[i]<=pos+window

with open(root/"metadata/samples.tsv") as f:
    samples = list(csv.DictReader(f,delimiter="\t"))

rows = []

for sample in samples:
    c = Counter()
    with pysam.AlignmentFile(sample["bam"],"rb") as bam:
        for r in bam.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue

            c["reads"] += 1
            chrom = r.reference_name
            strand = "-" if r.is_reverse else "+"
            opposite = "+" if r.is_reverse else "-"
            mid = (r.reference_start+r.reference_end-1)//2
            pas = r.reference_start if r.is_reverse else r.reference_end

            same = contains((chrom,strand),mid)
            opp = contains((chrom,opposite),mid)

            if same and not opp:
                c["sense"] += 1
            elif opp and not same:
                c["antisense"] += 1
            elif same and opp:
                c["ambiguous"] += 1
            else:
                c["outside_gene"] += 1

            if near_end((chrom,strand),pas):
                c["same_strand_3p"] += 1

            if near_end((chrom,opposite),pas):
                c["opposite_strand_3p"] += 1

    informative = c["sense"]+c["antisense"]
    pct = 100*c["sense"]/informative if informative else 0

    rows.append({
        "sample":sample["sample"],
        "condition":sample["condition"],
        "reads":c["reads"],
        "sense":c["sense"],
        "antisense":c["antisense"],
        "ambiguous":c["ambiguous"],
        "outside_gene":c["outside_gene"],
        "informative":informative,
        "sense_pct":round(pct,4),
        "same_strand_3p_50bp":c["same_strand_3p"],
        "opposite_strand_3p_50bp":c["opposite_strand_3p"]})

    print(rows[-1],flush=True)

with open(root/"QC/strand_concordance.tsv","w") as f:
    w = csv.DictWriter(f,fieldnames=list(rows[0]),
        delimiter="\t",lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

print("===== STRAND QC COMPLETE =====")
