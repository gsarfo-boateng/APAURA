#!/bin/bash
set -euo pipefail

BASE=/Volumes/Extreme_SSD/APAURA_Benchmark
REF="$BASE/references/hg19_mm9"
OUT="$BASE/Results/3seq/GSE275154"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

/usr/bin/time -l lapa \
    --alignment "$OUT/metadata/LAPA_samples.csv" \
    --fasta "$REF/hg19_mm9.fa" \
    --annotation "$REF/gencode.v19.LAPA.gtf" \
    --chrom_sizes "$REF/hg19_mm9.chrom.sizes" \
    --counting_method end \
    --mapq 10 \
    --output_dir "$OUT/LAPA" \
    2>&1 | tee "$OUT/logs/LAPA.log"

echo "===== LAPA PAS DISCOVERY COMPLETE ====="
