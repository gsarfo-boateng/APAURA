#!/usr/bin/env bash

set -euo pipefail

BASE=/Volumes/Extreme_SSD/APAURA_Benchmark
FASTQ="$BASE/FASTQ/direct_RNA/GSE158985"
BAM="$BASE/BAM/direct_RNA/GSE158985"
REF="$BASE/references/mm10_Ensembl84"
OUT="$BASE/Results/direct_RNA/GSE158985"
GTF="$REF/Mus_musculus.GRCm38.84.filtered.gtf"
JAR=/Volumes/Extreme_SSD/APAURA/target/APAURA.jar

mkdir -p "$BAM" "$OUT"/{metadata,logs}

command -v minimap2 || { echo "ERROR: minimap2 not installed"; exit 1; }
command -v samtools

test -s "$GTF"
test -s "$JAR"

FASTA="$REF/Mus_musculus.GRCm38.dna.primary_assembly.fa"

test -s "$FASTA"

echo "Reference: $FASTA"
echo "Annotation: $GTF"

printf 'sample\tcondition\tbam\n' \
    > "$OUT/metadata/samples.tsv"

printf 'sample\taccession\tcondition\tfastq\n' \
    > "$OUT/metadata/sample_manifest.tsv"

for entry in \
    "WT_1:SRR14777530:WT" \
    "WT_2:SRR14777531:WT" \
    "KO_1:SRR14777532:KO" \
    "KO_2:SRR14777533:KO"; do

    IFS=: read -r sample srr condition <<< "$entry"

    reads="$FASTQ/${srr}_1.fastq.gz"
    alignment="$BAM/${sample}.sorted.bam"

    test -s "$reads"

    printf '%s\t%s\t%s\n' \
        "$sample" "$condition" "$alignment" \
        >> "$OUT/metadata/samples.tsv"

    printf '%s\t%s\t%s\t%s\n' \
        "$sample" "$srr" "$condition" "$reads" \
        >> "$OUT/metadata/sample_manifest.tsv"

    if [[ -s "$alignment" && -s "$alignment.bai" ]] && \
       samtools quickcheck "$alignment"; then
        echo "SKIPPING COMPLETED: $sample"
        continue
    fi

    echo "===== ALIGNING $sample: $srr ====="

    {
        /usr/bin/time -l bash -o pipefail -c '
            minimap2 -t 5 -ax splice -uf -k14 "$1" "$2" |
            samtools sort -@ 1 -m 2G -o "$3" -
        ' bash "$FASTA" "$reads" "$alignment.tmp.bam"

        samtools quickcheck -v "$alignment.tmp.bam"

        mv "$alignment.tmp.bam" "$alignment"

        samtools index -@ 2 "$alignment"

    } 2>&1 | tee "$OUT/logs/${sample}.alignment.log"

    samtools flagstat -@ 2 "$alignment" \
        > "$OUT/logs/${sample}.flagstat.txt"

done

echo "===== APAURA DIRECT RNA ====="

{
    java -jar "$JAR" version
    minimap2 --version
    samtools --version
    shasum -a 256 "$JAR"
} > "$OUT/metadata/software_versions.txt"

java -jar "$JAR" run-direct --help \
    > "$OUT/metadata/APAURA_direct_help.txt" 2>&1

/usr/bin/time -l java -Xmx16g -jar "$JAR" run-direct \
    --samples "$OUT/metadata/samples.tsv" \
    --gtf "$GTF" \
    --control WT \
    --case KO \
    --out "$OUT/APAURA" \
    2>&1 | tee "$OUT/logs/APAURA_direct.log"

echo "===== DIRECT RNA BENCHMARK COMPLETE ====="

ls -lh "$OUT/APAURA"

