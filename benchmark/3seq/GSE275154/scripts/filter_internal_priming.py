import csv
import pysam
from pathlib import Path
from collections import Counter
from functools import lru_cache

base = Path("/Volumes/Extreme_SSD/APAURA_Benchmark")
root = base/"Results/3seq/GSE275154"
bamdir = base/"BAM/3seq/GSE275154"
ref = base/"references/hg19_mm9/hg19_mm9.fa"

fa = pysam.FastaFile(str(ref))
complement = str.maketrans("ACGTN","TGCAN")

@lru_cache(maxsize=250000)
def downstream(chrom, endpoint, reverse):
    if reverse:
        if endpoint < 10:
            return None
        seq = fa.fetch(chrom,endpoint-10,endpoint)
        seq = seq.upper().translate(complement)[::-1]
    else:
        if endpoint+10 > fa.get_reference_length(chrom):
            return None
        seq = fa.fetch(chrom,endpoint,endpoint+10).upper()

    return seq if len(seq)==10 and set(seq)<=set("ACGT") else None

assert "AAAAAA" in "GAAAAAATGC"
assert "GCATTTTTTC".translate(complement)[::-1] == "GAAAAAATGC"

with open(root/"metadata/fastq_samples.tsv") as f:
    samples = list(csv.DictReader(f,delimiter="\t"))

summary = []
sheet = []

for s in samples:
    sample = s["sample"]
    source = bamdir/f"{sample}.sorted.bam"
    dest = bamdir/f"{sample}.filtered.bam"
    tmp = bamdir/f"{sample}.filtered.tmp.bam"

    stats = Counter()
    downstream.cache_clear()

    print(f"===== {sample} =====",flush=True)

    with pysam.AlignmentFile(str(source),"rb") as inp:
        with pysam.AlignmentFile(str(tmp),"wb",template=inp) as out:

            for read in inp.fetch(until_eof=True):
                stats["total_alignments"] += 1

                if (read.is_unmapped or read.is_secondary
                    or read.is_supplementary or read.is_qcfail):
                    stats["excluded_flags"] += 1
                    continue

                if read.mapping_quality < 10:
                    stats["low_mapq"] += 1
                    continue

                if read.has_tag("NH") and read.get_tag("NH") != 1:
                    stats["multimapping"] += 1
                    continue

                chrom = read.reference_name

                if chrom.startswith("mm9_"):
                    stats["mouse_spikein"] += 1
                    continue

                stats["human_before_priming_filter"] += 1

                # Require an aligned nucleotide at the cleavage-side end.
                cigar = read.cigartuples

                if not cigar:
                    stats["invalid_endpoint"] += 1
                    continue

                terminal = cigar[0] if read.is_reverse else cigar[-1]

                if terminal[0] not in (0,7,8):
                    stats["invalid_endpoint"] += 1
                    continue

                endpoint = (
                    read.reference_start if read.is_reverse
                    else read.reference_end)

                seq = downstream(chrom,endpoint,read.is_reverse)

                if seq is None:
                    stats["invalid_window"] += 1
                    continue

                if "AAAAAA" in seq or seq.count("A") >= 7:
                    stats["internal_priming"] += 1
                    continue

                out.write(read)
                stats["retained_human"] += 1

                stats["minus" if read.is_reverse else "plus"] += 1

    assert stats["retained_human"] > 0

    pysam.quickcheck(str(tmp))
    tmp.replace(dest)
    pysam.index("-@", "4", str(dest))

    stats["sample"] = sample
    stats["condition"] = s["group"]

    human = stats["human_before_priming_filter"]

    stats["internal_priming_pct"] = round(
        100*stats["internal_priming"]/human,4) if human else 0

    stats["human_retention_pct"] = round(
        100*stats["retained_human"]/human,4) if human else 0

    summary.append(dict(stats))
    sheet.append([sample,s["group"],str(dest)])

    print(dict(stats),flush=True)

columns = [
    "sample","condition","total_alignments","excluded_flags",
    "low_mapq","multimapping","mouse_spikein",
    "human_before_priming_filter","invalid_endpoint","invalid_window",
    "internal_priming","retained_human","plus","minus",
    "internal_priming_pct","human_retention_pct"
]

with open(root/"QC/internal_priming_summary.tsv","w") as f:
    w = csv.DictWriter(f,fieldnames=columns,
        delimiter="\t",restval=0,lineterminator="\n")
    w.writeheader()
    w.writerows(summary)

with open(root/"metadata/samples.tsv","w") as f:
    w = csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow(["sample","condition","bam"])
    w.writerows(sheet)

fa.close()
print("===== INTERNAL PRIMING FILTER COMPLETE =====")
