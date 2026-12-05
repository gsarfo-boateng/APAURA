#!/bin/bash
set -euo pipefail

BASE=/Volumes/Extreme_SSD/APAURA_Benchmark
REF="$BASE/references/hg19_mm9"
OUT="$BASE/Results/3seq/GSE275154"
TRIM="$BASE/Trimmed/3seq/GSE275154"
BAM="$BASE/BAM/3seq/GSE275154"
INDEX="$REF/STAR_index"
TMP="$HOME/APAURA_STAR_tmp"
FAILED="$OUT/failed_runs/STAR_zero_reads"

mkdir -p "$TMP" "$FAILED"

for sample in CTRL_1 CTRL_2 CTRL_3 U1_1 U1_2 U1_3; do

    echo "========== $sample =========="

    trimmed="$TRIM/$sample.trimmed.fastq.gz"
    plain="$TRIM/$sample.STAR.input.fastq"
    final="$BAM/$sample.sorted.bam"
    marker="$OUT/logs/$sample.align.validated.done"

    expected=$(python -c '
import json,sys
print(json.load(open(sys.argv[1]))["read_counts"]["output"])
' "$OUT/QC/$sample.polyA.json")

    test "$expected" -gt 0
    test -s "$trimmed"

    if [[ -f "$marker" && -s "$final" && -s "$final.bai" ]]; then
        if samtools quickcheck "$final"; then
            mapped=$(samtools idxstats "$final" | awk '{n+=$3}END{print n+0}')
            if [[ "$mapped" -gt 0 ]]; then
                echo "SKIP: Validated alignment exists"
                continue
            fi
        fi
    fi

    rm -f "$marker" "$OUT/logs/$sample.align.done"

    echo "Expected reads: $expected"

    for f in "$OUT/logs/$sample.STAR.log" \
             "$OUT/QC/$sample.STAR.final.txt"; do
        if [[ -f "$f" ]]; then
            if [[ ! -e "$FAILED/${f##*/}" ]]; then cp "$f" "$FAILED/"; fi
        fi
    done

    echo "===== DECOMPRESSING TRIMMED FASTQ ====="

    /usr/bin/gzip -dc "$trimmed" > "$plain.tmp"
    mv "$plain.tmp" "$plain"

    lines=$(wc -l < "$plain")

    if [[ $((lines % 4)) -ne 0 ]]; then
        echo "ERROR: Invalid FASTQ line count"
        exit 1
    fi

    actual=$((lines / 4))

    echo "Verified FASTQ reads: $actual"

    if [[ "$actual" -ne "$expected" ]]; then
        echo "ERROR: Cutadapt and FASTQ read counts differ"
        exit 1
    fi

    work=$(mktemp -d "$BAM/$sample/realign.XXXXXX")
    tmp=$(mktemp -d "$TMP/GSE275154_${sample}.XXXXXX")

    echo "===== STAR ALIGNMENT ====="

    /usr/bin/time -l "${HOME}/miniforge3/envs/apaura_star_fixed/bin/STAR" \
        --runThreadN 12 \
        --genomeDir "$INDEX" \
        --outTmpDir "$tmp/STARtmp" \
        --readFilesIn "$plain" \
        --alignEndsType EndToEnd \
        --outFilterMultimapNmax 1 \
        --outSAMtype BAM SortedByCoordinate \
        --outSAMattributes NH HI AS nM \
        --limitBAMsortRAM 34359738368 \
        --outFileNamePrefix "$work/" \
        > "$OUT/logs/$sample.STAR.validated.log" 2>&1

    echo "===== VALIDATING ALIGNMENT ====="

    candidate="$work/Aligned.sortedByCoord.out.bam"

    test -s "$candidate"
    samtools quickcheck -v "$candidate"

    input=$(awk -F'|' '/Number of input reads/{
        gsub(/[[:space:]]/,"",$2); print $2
    }' "$work/Log.final.out")

    if [[ "$input" != "$expected" ]]; then
        echo "ERROR: STAR input=$input; expected=$expected"
        exit 1
    fi

    samtools index -@ 4 "$candidate"

    mapped=$(samtools idxstats "$candidate" |
        awk '{n+=$3}END{printf "%.0f\n",n}')

    if [[ "$mapped" -le 0 ]]; then
        echo "ERROR: STAR produced no mapped alignments"
        exit 1
    fi

    mv -f "$candidate" "$final"
    mv -f "$candidate.bai" "$final.bai"

    cp "$work/Log.final.out" "$OUT/QC/$sample.STAR.final.txt"

    rm -f "$plain"

    rmdir "$tmp" 2>/dev/null || true

    touch "$OUT/logs/$sample.align.done" "$marker"

    echo "Input reads: $input"
    echo "Mapped alignments: $mapped"

    ls -lh "$final"

    echo "PASS: $sample"

done

echo "===== ALL SIX VALIDATED ALIGNMENTS COMPLETE ====="
