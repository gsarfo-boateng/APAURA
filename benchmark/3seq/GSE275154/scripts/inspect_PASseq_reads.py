import gzip,csv,re
from pathlib import Path
from collections import Counter
from itertools import islice

root = Path("/Volumes/Extreme_SSD/APAURA_Benchmark/Results/3seq/GSE275154")

with open(root/"metadata/fastq_samples.tsv") as f:
    samples = list(csv.DictReader(f,delimiter="\t"))

for sample in samples:
    lengths = Counter()
    linkers = Counter()
    tails = Counter()
    linker = polyA = polyT = 0

    print("\n=====",sample["sample"],"=====")

    with gzip.open(sample["fastq"],"rt") as f:
        for i,line in enumerate(islice(f,200000)):
            if i%4 != 1:
                continue

            s = line.strip().upper()
            lengths[len(s)] += 1
            linkers[s[:6]] += 1
            linker += s.startswith("CATGGG")

            a = re.search(r"A{10,}",s[6:])
            t = re.search(r"T{10,}",s[6:])

            if a:
                polyA += 1
                tails[a.start()+6] += 1

            if t:
                polyT += 1

            if i<24:
                print(s)

    n = sum(lengths.values())
    assert n>0

    print("Reads examined:",n)
    print("Read lengths:",lengths.most_common(5))
    print("Top 6nt linkers:",linkers.most_common(10))
    print("CATGGG linker:",round(100*linker/n,2),"%")
    print("PolyA >=10 nt:",round(100*polyA/n,2),"%")
    print("PolyT >=10 nt:",round(100*polyT/n,2),"%")
    print("PolyA start positions:",tails.most_common(10))
