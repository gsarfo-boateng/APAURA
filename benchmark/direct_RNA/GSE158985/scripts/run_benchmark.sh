#!/usr/bin/env bash
set -euo pipefail
BASE=/Volumes/Extreme_SSD/APAURA_Benchmark
ROOT="$BASE/Results/direct_RNA/GSE158985"
OUT="$ROOT/Final_Benchmark"
REF="$BASE/references/mm10_Ensembl84"
FA="$REF/Mus_musculus.GRCm38.dna.primary_assembly.fa"
GTF="$REF/Mus_musculus.GRCm38.84.filtered.gtf"
WORKTREE=/Volumes/Extreme_SSD/APAURA_release_0.10.2
JAR="$WORKTREE/target/APAURA.jar"
SCRIPTS="$(cd "$(dirname "$0")" && pwd)"
BAM="$BASE/BAM/direct_RNA/GSE158985"
mkdir -p "$OUT"/{logs,metadata,APALORD,IsoQuant,Comparison,Figures}
export BASE ROOT OUT FA GTF SCRIPTS
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
SAMPLES=(WT_1 WT_2 KO_1 KO_2)
for f in "$FA" "$GTF" "$JAR"; do test -s "$f"; done
for s in "${SAMPLES[@]}"; do samtools quickcheck -v "$BAM/$s.sorted.bam"; done
printf 'sample\tcondition\tbam\n' > "$OUT/metadata/samples.tsv"
printf 'sample,dataset,path\n' > "$OUT/metadata/lapa_samples.csv"
for s in "${SAMPLES[@]}"; do
    printf '%s\t%s\t%s\n' "$s" "${s%_*}" "$BAM/$s.sorted.bam" >> "$OUT/metadata/samples.tsv"
    printf '%s,%s,%s\n' "$s" "${s%_*}" "$BAM/$s.sorted.bam" >> "$OUT/metadata/lapa_samples.csv"
done
printf 'sample\tcondition\tGSM\tSRR\nWT_1\tWT\tGSM5368724\tSRR14777530\nWT_2\tWT\tGSM5368725\tSRR14777531\nKO_1\tKO\tGSM5368726\tSRR14777532\nKO_2\tKO\tGSM5368727\tSRR14777533\n' > "$OUT/metadata/accessions.tsv"
# Compare against original verified sample sheet: do not silently change the design.
python3 - "$ROOT/metadata/samples.tsv" "$OUT/metadata/samples.tsv" <<'PY'
import csv,sys,os
with open(sys.argv[1]) as f: old=list(csv.DictReader(f,delimiter='\t'))
with open(sys.argv[2]) as f: new=list(csv.DictReader(f,delimiter='\t'))
assert len(old)==len(new)==4
for a in new:
    b=[r for r in old if r.get('sample')==a['sample']]
    assert len(b)==1 and b[0]['condition']==a['condition'], (a,b)
    p=next((b[0][k] for k in ('bam','file','path') if k in b[0]),None)
    assert p and os.path.realpath(p)==os.path.realpath(a['bam']), (a,b)
PY
{
  date -u; uname -a; sysctl -n hw.ncpu hw.memsize 2>/dev/null || true
  java -jar "$JAR" version; java -version; samtools --version
  git -C "$WORKTREE" log -1 --oneline; git -C "$WORKTREE" status --short
  shasum -a 256 "$JAR" "$GTF" "$FA" "$OUT/metadata/samples.tsv"
} > "$OUT/metadata/provenance.txt" 2>&1
# Preserve uncommitted source changes as provenance; not modifying repo.
git -C "$WORKTREE" diff HEAD -- src pom.xml > "$OUT/metadata/APAURA_source_diff.patch"
if [[ -f "$OUT/metadata/APAURA_benchmark.jar" ]]; then
    cmp -s "$JAR" "$OUT/metadata/APAURA_benchmark.jar" || { echo "JAR changed; use a new benchmark directory" >&2; exit 1; }
else
    cp "$JAR" "$OUT/metadata/APAURA_benchmark.jar"
fi
JAR="$OUT/metadata/APAURA_benchmark.jar"
if [[ ! -s "$FA.fai" ]]; then samtools faidx "$FA"; fi
cut -f1,2 "$FA.fai" > "$OUT/metadata/chrom.sizes"
run() {
    local name="$1"; shift
    if [[ -f "$OUT/logs/$name.done" ]]; then echo "Already completed: $name"; return; fi
    printf '%q ' "$@" > "$OUT/logs/$name.command"; printf '\n' >> "$OUT/logs/$name.command"
    /usr/bin/time -l "$@" 2>&1 | tee "$OUT/logs/$name.log"
    touch "$OUT/logs/$name.done"
}
# Use unchanged v0.10.1 release candidate; main benchmark uses existing default KS.
run APAURA java -Xmx32g -jar "$JAR" run-direct --samples "$OUT/metadata/samples.tsv" --gtf "$GTF" --control WT --case KO --gene-test ks --cluster-distance 20 --out "$OUT/APAURA"
run APAURA_Common_DM java -Xmx32g -jar "$JAR" run-direct --samples "$OUT/metadata/samples.tsv" --gtf "$GTF" --control WT --case KO --gene-test common-dm --cluster-distance 20 --out "$OUT/APAURA_Common_DM"
# Separate environments avoid NumPy/Pandas conflicts with LAPA's old dependencies.
CONDA="${CONDA_EXE:-conda}"
if [[ "${1:-all}" == apaura ]]; then exit 0; fi
if [[ "${1:-all}" == all || "${1:-all}" == lapa ]]; then
  "$CONDA" run -n apaura_lapa lapa --help > "$OUT/metadata/LAPA_help.txt"
  "$CONDA" run -n apaura_lapa python -m pip freeze > "$OUT/metadata/LAPA_packages.txt"
  git -C "$BASE/tools/LAPA" rev-parse HEAD > "$OUT/metadata/LAPA_commit.txt"
  # End counting (not soft-clipped poly(A) tail requirement) for native RNA.
  run LAPA "$CONDA" run --no-capture-output -n apaura_lapa lapa --alignment "$OUT/metadata/lapa_samples.csv" --fasta "$FA" --annotation "$GTF" --chrom_sizes "$OUT/metadata/chrom.sizes" --counting_method end --mapq 10 --output_dir "$OUT/LAPA"
  test -s "$OUT/LAPA/polyA_clusters.bed"
  run LAPA_counts "$CONDA" run --no-capture-output -n apaura_lapa python "$SCRIPTS/lapa_counts.py" "$OUT"
fi
if [[ "${1:-all}" == all || "${1:-all}" == apalord ]]; then
  # APALORD expects OUT.corrected_reads.bed and OUT.read_assignments.tsv; run separate samples.
  "$CONDA" run -n apaura_isoquant python -m pip freeze > "$OUT/metadata/IsoQuant_packages.txt"
  "$CONDA" run -n apaura_isoquant isoquant --version > "$OUT/metadata/IsoQuant_version.txt" 2>&1
  "$CONDA" run -n apaura_isoquant isoquant --full_help > "$OUT/metadata/IsoQuant_help.txt" 2>&1
  for s in "${SAMPLES[@]}"; do
    run "IsoQuant_$s" "$CONDA" run --no-capture-output -n apaura_isoquant isoquant --output "$OUT/IsoQuant/$s" --prefix OUT --genedb "$GTF" --reference "$FA" --complete_genedb --data_type nanopore --bam "$BAM/$s.sorted.bam" --threads 8 --gene_quantification unique_only --transcript_quantification unique_only --splice_correction_strategy default_ont --no_secondary --no_gzip --large_output read_assignments corrected_bed
  done
  git -C "$BASE/tools/APALORD" rev-parse HEAD > "$OUT/metadata/APALORD_commit.txt"
  run APALORD Rscript "$SCRIPTS/run_apalord.R"
fi
if [[ "${1:-all}" == all || "${1:-all}" == compare ]]; then
  run LAPA_DEXSeq Rscript "$SCRIPTS/lapa_dexseq.R"
  run comparison "$CONDA" run --no-capture-output -n apaura_compare python "$SCRIPTS/compare.py" "$OUT"
fi
printf '\nCompleted requested stage: %s\nOutputs: %s\n' "${1:-all}" "$OUT"
