#!/bin/bash
set -euo pipefail

BASE=/Volumes/Extreme_SSD/APAURA_Benchmark
OUT="$BASE/Results/3seq/GSE275154"
REF="$BASE/references/hg19_mm9"
SRC=/Volumes/Extreme_SSD/APAURA_release_0.10.2
JAR="$OUT/provenance/APAURA.jar"

mkdir -p "$OUT/provenance" "$OUT/logs"

if [[ ! -s "$JAR" ]]; then
    cp "$SRC/target/APAURA.jar" "$JAR"
fi

expected=a8b64f544b8522475ba018f231f3ddaa23741f8cc86172c463f804ac46f8528d
actual=$(shasum -a 256 "$JAR" | awk '{print $1}')

[[ "$actual" == "$expected" ]]

python - "$OUT" <<'PY'
import csv,sys,pysam
from pathlib import Path
from collections import Counter

root = Path(sys.argv[1])

with open(root/"QC/strand_concordance.tsv") as f:
    qc = list(csv.DictReader(f,delimiter="\t"))

assert len(qc)==6
for r in qc:
    assert float(r["sense_pct"])>=80,r
    assert int(r["informative"])>=10000,r
    assert int(r["same_strand_3p_50bp"])>int(r["opposite_strand_3p_50bp"]),r

with open(root/"metadata/samples.tsv") as f:
    samples = list(csv.DictReader(f,delimiter="\t"))

assert Counter(s["condition"] for s in samples)=={"CTRL":3,"U1":3}
assert len({s["sample"] for s in samples})==6

for s in samples:
    pysam.quickcheck(s["bam"])
    with pysam.AlignmentFile(s["bam"],"rb") as b:
        assert b.has_index(),s
        assert b.mapped>0,s
        print(s["sample"],s["condition"],b.mapped,"PASS")

print("PASS: All benchmark inputs")
PY

java -jar "$JAR" version

/usr/bin/time -l java -Xmx48g -jar "$JAR" run-3seq \
    --samples "$OUT/metadata/samples.tsv" \
    --gtf "$REF/gencode.v19.annotation.gtf" \
    --protocol pas-seq \
    --strand-mode alignment \
    --control CTRL \
    --case U1 \
    --cluster-distance 20 \
    --cluster-representative mode \
    --min-gene-reads 10 \
    --min-site-reads 5 \
    --min-pau 0.01 \
    --min-mapq 10 \
    --keep-duplicates \
    --min-delta-pau 0.10 \
    --min-ale-switch 0.10 \
    --min-ipa-delta 0.10 \
    --min-tutr-shift 0.10 \
    --min-internal-exon-delta 0.10 \
    --wpi-threshold 0.10 \
    --fdr 0.05 \
    --out "$OUT/APAURA" \
    2>&1 | tee "$OUT/logs/APAURA_run3seq.log"

for f in apa.tsv apa_sites.tsv; do
    test -s "$OUT/APAURA/$f"
    [[ $(wc -l < "$OUT/APAURA/$f") -gt 1 ]]
done

touch "$OUT/logs/APAURA_run3seq.done"

echo "===== APAURA PAS-SEQ COMPLETE ====="
