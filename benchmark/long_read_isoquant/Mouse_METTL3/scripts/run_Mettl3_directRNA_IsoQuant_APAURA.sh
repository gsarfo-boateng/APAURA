#!/usr/bin/env bash
set -Eeuo pipefail

trap 'rc=$?; echo "ERROR line ${LINENO}: ${BASH_COMMAND} (exit ${rc})" >&2' ERR

# APAURA v0.10.1 — direct RNA / IsoQuant test
# LOCAL_SAMPLE_001 = CLL Mettl3WT
# LOCAL_SAMPLE_002 = CLL Mettl3KO
# LOCAL_SAMPLE_003 = NM  Mettl3WT
# LOCAL_SAMPLE_004 = NM  Mettl3KO

APAURA_ROOT="/PATH_TO_MOUNT/Extreme_SSD/APAURA"
APAURA="${APAURA_ROOT}/APAURA.jar"
if [[ ! -s "$APAURA" && -s "${APAURA_ROOT}/target/APAURA.jar" ]]; then
    APAURA="${APAURA_ROOT}/target/APAURA.jar"
fi

ISOQUANT_ROOT="/PATH_TO_MOUNT/George/Dalmas/Isoquant_results"

# IMPORTANT: set this to the exact GTF/reference coordinate system used by IsoQuant.
GTF="${GTF:-}"

OUTROOT="${ISOQUANT_ROOT}/APAURA_v0.10.1"
SHEETDIR="${OUTROOT}/sample_sheets"
LOGDIR="${OUTROOT}/logs"
mkdir -p "$OUTROOT" "$SHEETDIR" "$LOGDIR"

CLUSTER_DISTANCE=20
CLUSTER_REPRESENTATIVE="mode"
MIN_GENE_READS=10
MIN_SITE_READS=5
MIN_PAU=0.01
MIN_DELTA_PAU=0.10
FDR=0.05
WPI_THRESHOLD=0.10
MIN_INTERNAL_EXON_DELTA=0.10
MIN_ALE_SWITCH=0.10
MIN_IPA_DELTA=0.10
MIN_TUTR_SHIFT=0.10
FORCE="${FORCE:-0}"

[[ -s "$APAURA" ]] || { echo "ERROR: APAURA JAR not found" >&2; exit 1; }

if [[ -z "$GTF" ]]; then
    echo "ERROR: GTF is not set." >&2
    echo "Inspect the original IsoQuant logs first:" >&2
    echo "  grep -HniE 'reference|genome|gtf|annotation|gencode' ${ISOQUANT_ROOT}/S-2883_*/isoquant.log | head -100" >&2
    echo "Then export GTF=/path/to/exact_annotation.gtf and rerun." >&2
    exit 1
fi

[[ -s "$GTF" ]] || { echo "ERROR: GTF not found: $GTF" >&2; exit 1; }

java -jar "$APAURA" --version

isoquant_dir () {
    local sample="$1"
    printf '%s\n' "${ISOQUANT_ROOT}/${sample}/OUT"
}

check_isoquant () {
    local sample="$1"
    local dir bed
    dir="$(isoquant_dir "$sample")"
    bed="${dir}/OUT.corrected_reads.bed"
    [[ -d "$dir" ]] || { echo "ERROR: missing directory: $dir" >&2; return 1; }
    [[ -s "$bed" ]] || { echo "ERROR: missing corrected BED: $bed" >&2; return 1; }
    printf '%-14s %8s  %s\n' "$sample" "$(du -h "$bed" | awk '{print $1}')" "$bed"
}

count_rows () {
    local f="$1"
    if [[ -s "$f" ]]; then
        local n
        n="$(wc -l < "$f")"
        (( n > 0 )) && echo $((n - 1)) || echo 0
    else
        echo NA
    fi
}

for sample in LOCAL_SAMPLE_001 LOCAL_SAMPLE_002 LOCAL_SAMPLE_003 LOCAL_SAMPLE_004; do
    check_isoquant "$sample"
done

run_comparison () {
    local comparison="$1"
    local control="$2"
    local case_condition="$3"
    local sheet="$4"
    local out="${OUTROOT}/${comparison}"
    local log="${LOGDIR}/${comparison}.log"

    echo
    echo "============================================================"
    echo "APAURA run-isoquant: $comparison"
    echo "CONTROL: $control"
    echo "CASE:    $case_condition"
    echo "============================================================"
    column -t -s $'\t' "$sheet" || cat "$sheet"

    if [[ "$FORCE" != "1" && -s "${out}/apa.tsv" && -s "${out}/apa_sites.tsv" && -s "${out}/pas_counts.tsv" ]]; then
        echo "[APAURA COMPLETE] Existing outputs detected: $out"
        return
    fi

    mkdir -p "$out"

    cmd=(
        java -jar "$APAURA" run-isoquant
        --samples "$sheet"
        --gtf "$GTF"
        --out "$out"
        --control "$control"
        --case "$case_condition"
        --cluster-distance "$CLUSTER_DISTANCE"
        --cluster-representative "$CLUSTER_REPRESENTATIVE"
        --min-gene-reads "$MIN_GENE_READS"
        --min-site-reads "$MIN_SITE_READS"
        --min-pau "$MIN_PAU"
        --min-delta-pau "$MIN_DELTA_PAU"
        --fdr "$FDR"
        --wpi-threshold "$WPI_THRESHOLD"
        --min-internal-exon-delta "$MIN_INTERNAL_EXON_DELTA"
        --min-ale-switch "$MIN_ALE_SWITCH"
        --min-ipa-delta "$MIN_IPA_DELTA"
        --min-tutr-shift "$MIN_TUTR_SHIFT"
    )

    printf '  %q' "${cmd[@]}"; echo
    "${cmd[@]}" 2>&1 | tee "$log"

    echo "Completed: $comparison"
    for f in pas_all.bed pas.bed pas_counts.tsv pau.tsv apa_sites.tsv apa.tsv apa_architecture.tsv run_info.txt; do
        [[ -s "${out}/${f}" ]] && printf '  %-25s %s lines\n' "$f" "$(wc -l < "${out}/${f}")"
    done
}

CLL_SHEET="${SHEETDIR}/CLL_Mettl3WT_vs_Mettl3KO.tsv"
cat > "$CLL_SHEET" <<EOF2
sample	condition	isoquant_dir
LOCAL_SAMPLE_001	CLL_Mettl3WT	$(isoquant_dir LOCAL_SAMPLE_001)
LOCAL_SAMPLE_002	CLL_Mettl3KO	$(isoquant_dir LOCAL_SAMPLE_002)
EOF2

run_comparison "CLL_Mettl3WT_vs_Mettl3KO" "CLL_Mettl3WT" "CLL_Mettl3KO" "$CLL_SHEET"

NM_SHEET="${SHEETDIR}/NM_Mettl3WT_vs_Mettl3KO.tsv"
cat > "$NM_SHEET" <<EOF2
sample	condition	isoquant_dir
LOCAL_SAMPLE_003	NM_Mettl3WT	$(isoquant_dir LOCAL_SAMPLE_003)
LOCAL_SAMPLE_004	NM_Mettl3KO	$(isoquant_dir LOCAL_SAMPLE_004)
EOF2

run_comparison "NM_Mettl3WT_vs_Mettl3KO" "NM_Mettl3WT" "NM_Mettl3KO" "$NM_SHEET"

echo
echo "============================================================"
echo "APAURA ISOQUANT TEST COMPLETE"
echo "============================================================"
printf '%-32s %-12s %-12s %-12s\n' COMPARISON APA_ROWS SITE_ROWS PAS_ROWS
for comparison in CLL_Mettl3WT_vs_Mettl3KO NM_Mettl3WT_vs_Mettl3KO; do
    out="${OUTROOT}/${comparison}"
    printf '%-32s %-12s %-12s %-12s\n' \
        "$comparison" \
        "$(count_rows "${out}/apa.tsv")" \
        "$(count_rows "${out}/apa_sites.tsv")" \
        "$(count_rows "${out}/pas_counts.tsv")"
done

echo
echo "NOTE: each comparison is currently 1-vs-1; treat inferential P/FDR values as exploratory because biological replicate variability cannot be estimated."
echo
echo "Citation: Boateng-Sarfo G. APAURA: Alternative Polyadenylation Architecture, Usage, and Regulatory Analysis. Version 0.10.1, 2026."
