#!/bin/bash
set -euo pipefail

BASE=/Volumes/Extreme_SSD/APAURA_Benchmark
REF="$BASE/references/hg19_mm9"
OUT="$BASE/Results/3seq/GSE275154"
TRIM="$BASE/Trimmed/3seq/GSE275154"
BAM="$BASE/BAM/3seq/GSE275154"
INDEX="$REF/STAR_index"

mkdir -p "$TRIM" "$BAM" "$OUT/logs" "$OUT/QC"

for f in Genome SA SAindex genomeParameters.txt chrName.txt; do
    test -s "$INDEX/$f"
done

tail -n +2 "$OUT/metadata/fastq_samples.tsv" |
while IFS=$'\t' read -r sample group gsm srr fastq; do

    echo "========== $sample =========="

    test -s "$fastq"

    trimmed="$TRIM/$sample.trimmed.fastq.gz"

    if [[ ! -s "$trimmed" || ! -f "$OUT/logs/$sample.trim.done" ]]; then

        echo "===== TRIMMING ====="

        cutadapt -j 4 \
            -g '^CATGGG' \
            -e 0.17 --no-indels \
            --discard-untrimmed \
            --json "$OUT/QC/$sample.linker.json" \
            -o - "$fastq" \
            2> "$OUT/logs/$sample.linker.log" |
        cutadapt -j 4 \
            -a 'A{10}' \
            -O 10 -e 0 --no-indels \
            --discard-untrimmed \
            --minimum-length 25 \
            --json "$OUT/QC/$sample.polyA.json" \
            -o "$trimmed.tmp.fastq.gz" - \
            > "$OUT/logs/$sample.polyA.log" 2>&1

        gzip -t "$trimmed.tmp.fastq.gz"
        mv "$trimmed.tmp.fastq.gz" "$trimmed"

        touch "$OUT/logs/$sample.trim.done"
    fi

    if [[ ! -s "$BAM/$sample.sorted.bam" || ! -f "$OUT/logs/$sample.align.done" ]]; then

        echo "===== STAR ALIGNMENT ====="

        mkdir -p "$BAM/$sample"

        /usr/bin/time -l STAR \
            --runThreadN 12 \
            --genomeDir "$INDEX" \
            --outTmpDir "$HOME/APAURA_STAR_tmp/GSE275154_${sample}_STARtmp" \
            --readFilesIn "$trimmed" \
            --readFilesCommand gzip -dc \
            --alignEndsType EndToEnd \
            --outFilterMultimapNmax 1 \
            --outSAMtype BAM SortedByCoordinate \
            --outSAMattributes NH HI AS nM \
            --limitBAMsortRAM 34359738368 \
            --outFileNamePrefix "$BAM/$sample/" \
            > "$OUT/logs/$sample.STAR.log" 2>&1

        mv "$BAM/$sample/Aligned.sortedByCoord.out.bam" \
            "$BAM/$sample.sorted.bam"

        samtools quickcheck -v "$BAM/$sample.sorted.bam"
        samtools index -@ 4 "$BAM/$sample.sorted.bam"

        cp "$BAM/$sample/Log.final.out" \
            "$OUT/QC/$sample.STAR.final.txt"

        touch "$OUT/logs/$sample.align.done"
    fi

    echo "PASS: $sample"

done

echo "===== ALL SIX ALIGNMENTS COMPLETE ====="
