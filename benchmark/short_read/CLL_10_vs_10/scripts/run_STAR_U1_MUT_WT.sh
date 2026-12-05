#!/usr/bin/env bash

# ============================================================
# STAR ALIGNMENT
# U1_MUT vs U1_WT CLL RNA-seq
#
# Input:
#   10 U1_WT paired-end FASTQ samples
#   10 U1_MUT paired-end FASTQ samples
#
# Reference:
#   GRCh38 primary assembly
#   GENCODE v49
#
# Workflow:
#   FASTQ
#      |
#      v
#   STAR
#      |
#      v
#   Unsorted BAM
#      |
#      v
#   samtools sort
#      |
#      v
#   coordinate-sorted BAM
#      |
#      v
#   samtools index
#
# The resulting BAM files will subsequently be used by APA-Scan.
# ============================================================


set -Eeuo pipefail


# ============================================================
# ERROR REPORTING
# ============================================================

trap '
    rc=$?
    echo
    echo "============================================================"
    echo "ERROR"
    echo "============================================================"
    echo "Line: ${LINENO}"
    echo "Command: ${BASH_COMMAND}"
    echo "Exit code: ${rc}"
    echo "============================================================"
    exit ${rc}
' ERR


# ============================================================
# PROJECT PATHS
# ============================================================

PROJECT="/PATH_TO_MOUNT/George/CLL_Map_fastq"

WT_DIR="${PROJECT}/U1_WT"
MUT_DIR="${PROJECT}/U1_MUT"

OUTDIR="${PROJECT}/STAR_GRCh38"
LOGDIR="${PROJECT}/logs"

STAR_INDEX="/PATH_TO_MOUNT/George/Erica/Human_Lymphiod/reference/STAR_GRCh38_GENCODEv49"


# ============================================================
# COMPUTATIONAL RESOURCES
# ============================================================

# STAR alignment threads
STAR_THREADS=16

# samtools sorting threads
SORT_THREADS=8

# Memory PER samtools sort thread.
#
# 8 threads x 3 GB ~= 24 GB maximum sorting-buffer allocation.
#
# This is intentionally kept well below the workstation's
# 62 GiB physical memory.

SORT_MEM="3G"


# ============================================================
# SAMPLE DEFINITIONS
# ============================================================

WT_SAMPLES=(

    SRR14589085
    SRR14590377
    SRR14590486
    SRR14593605
    SRR14593786
    SRR14593803
    SRR14594867
    SRR14595092
    SRR14595095
    SRR14595578

)


MUT_SAMPLES=(

    SRR14588867
    SRR14589070
    SRR14590088
    SRR14590111
    SRR14593377
    SRR14593397
    SRR14593450
    SRR14593729
    SRR14594909
    SRR14602143

)


# ============================================================
# CREATE OUTPUT DIRECTORIES
# ============================================================

mkdir -p "$OUTDIR"
mkdir -p "$LOGDIR"

mkdir -p "${OUTDIR}/U1_WT"
mkdir -p "${OUTDIR}/U1_MUT"


# ============================================================
# CHECK REQUIRED SOFTWARE
# ============================================================

echo
echo "============================================================"
echo "SOFTWARE CHECK"
echo "============================================================"
echo


if ! command -v STAR >/dev/null 2>&1
then

    echo "ERROR: STAR is not available."
    echo
    echo "Activate the RNA_Seq conda environment:"
    echo
    echo "    conda activate RNA_Seq"
    echo

    exit 1

fi


if ! command -v samtools >/dev/null 2>&1
then

    echo "ERROR: samtools is not available."
    exit 1

fi


echo "STAR:"
which STAR
STAR --version

echo

echo "samtools:"
which samtools
samtools --version | head -1


# ============================================================
# CHECK STAR INDEX
# ============================================================

echo
echo "============================================================"
echo "REFERENCE CHECK"
echo "============================================================"
echo

echo "STAR index:"
echo "$STAR_INDEX"
echo


if [[ ! -d "$STAR_INDEX" ]]
then

    echo "ERROR: STAR index directory does not exist:"
    echo
    echo "$STAR_INDEX"
    echo

    exit 1

fi


# These are essential STAR index components.

for FILE in \
    Genome \
    SA \
    SAindex \
    chrLength.txt \
    chrName.txt \
    chrStart.txt \
    genomeParameters.txt

do

    if [[ ! -s "${STAR_INDEX}/${FILE}" ]]
    then

        echo "ERROR: Missing STAR index component:"
        echo
        echo "${STAR_INDEX}/${FILE}"
        echo

        exit 1

    fi

done


echo "STAR index looks complete."


# ============================================================
# CHECK FASTQ DIRECTORIES
# ============================================================

echo
echo "============================================================"
echo "FASTQ DIRECTORY CHECK"
echo "============================================================"
echo


if [[ ! -d "$WT_DIR" ]]
then

    echo "ERROR: U1_WT directory not found:"
    echo "$WT_DIR"

    exit 1

fi


if [[ ! -d "$MUT_DIR" ]]
then

    echo "ERROR: U1_MUT directory not found:"
    echo "$MUT_DIR"

    exit 1

fi


echo "U1_WT:"
echo "$WT_DIR"

echo

echo "U1_MUT:"
echo "$MUT_DIR"


# ============================================================
# VERIFY ALL FASTQ FILES BEFORE STARTING
# ============================================================

echo
echo "============================================================"
echo "CHECKING ALL 20 PAIRED-END LIBRARIES"
echo "============================================================"
echo


check_fastq_pair() {

    local SAMPLE="$1"
    local FASTQ_DIR="$2"

    local R1="${FASTQ_DIR}/${SAMPLE}_1.fastq"
    local R2="${FASTQ_DIR}/${SAMPLE}_2.fastq"


    if [[ ! -s "$R1" ]]
    then

        echo "ERROR: Missing/empty FASTQ:"
        echo "$R1"

        exit 1

    fi


    if [[ ! -s "$R2" ]]
    then

        echo "ERROR: Missing/empty FASTQ:"
        echo "$R2"

        exit 1

    fi


    printf "%-15s  OK\n" "$SAMPLE"

}


echo "U1_WT samples"
echo "------------------------------------------------------------"

for SAMPLE in "${WT_SAMPLES[@]}"
do

    check_fastq_pair "$SAMPLE" "$WT_DIR"

done


echo
echo "U1_MUT samples"
echo "------------------------------------------------------------"

for SAMPLE in "${MUT_SAMPLES[@]}"
do

    check_fastq_pair "$SAMPLE" "$MUT_DIR"

done


echo
echo "All FASTQ pairs were found."


# ============================================================
# ALIGNMENT FUNCTION
# ============================================================

run_star() {

    local SAMPLE="$1"
    local GROUP="$2"
    local FASTQ_DIR="$3"


    # --------------------------------------------------------
    # Input FASTQs
    # --------------------------------------------------------

    local R1="${FASTQ_DIR}/${SAMPLE}_1.fastq"
    local R2="${FASTQ_DIR}/${SAMPLE}_2.fastq"


    # --------------------------------------------------------
    # Sample output directory
    # --------------------------------------------------------

    local SAMPLE_DIR="${OUTDIR}/${GROUP}/${SAMPLE}"

    mkdir -p "$SAMPLE_DIR"


    # --------------------------------------------------------
    # STAR output filenames
    # --------------------------------------------------------

    local PREFIX="${SAMPLE_DIR}/${SAMPLE}."

    local UNSORTED_BAM="${PREFIX}Aligned.out.bam"

    local SORTED_BAM="${PREFIX}Aligned.sortedByCoord.out.bam"

    local BAI="${SORTED_BAM}.bai"

    local FINAL_LOG="${PREFIX}Log.final.out"

    local SORT_TMP="${SAMPLE_DIR}/${SAMPLE}.sorttmp"


    echo
    echo
    echo "============================================================"
    echo "SAMPLE"
    echo "============================================================"
    echo
    echo "Sample:       $SAMPLE"
    echo "Group:        $GROUP"
    echo
    echo "R1:"
    echo "$R1"
    echo
    echo "R2:"
    echo "$R2"
    echo
    echo "Output:"
    echo "$SAMPLE_DIR"
    echo


    # ========================================================
    # SKIP COMPLETED SAMPLE
    # ========================================================

    if [[ -s "$SORTED_BAM" && -s "$BAI" ]]
    then

        echo "Completed BAM and index already exist."
        echo
        echo "Skipping:"
        echo "$SAMPLE"

        return 0

    fi


    # ========================================================
    # REMOVE INCOMPLETE OUTPUT FROM PREVIOUS ATTEMPT
    # ========================================================

    echo "Checking for incomplete previous output..."


    if [[ -e "$UNSORTED_BAM" ]]
    then

        echo "Removing incomplete unsorted BAM:"
        echo "$UNSORTED_BAM"

        rm -f "$UNSORTED_BAM"

    fi


    if [[ -e "$SORTED_BAM" && ! -s "$BAI" ]]
    then

        echo "Removing incomplete sorted BAM:"
        echo "$SORTED_BAM"

        rm -f "$SORTED_BAM"

    fi


    rm -f "${SORT_TMP}"* 2>/dev/null || true


    # ========================================================
    # STAR ALIGNMENT
    #
    # IMPORTANT:
    #
    # STAR generates an UNSORTED BAM.
    #
    # We deliberately do NOT use:
    #
    #     --outSAMtype BAM SortedByCoordinate
    #
    # because STAR requested ~76 GB RAM for sorting one of
    # these libraries, exceeding available physical memory.
    #
    # Sorting is instead performed by samtools below with
    # controlled memory usage.
    # ========================================================

    echo
    echo "============================================================"
    echo "STAR ALIGNMENT"
    echo "============================================================"
    echo

    date

    STAR \
        --runThreadN "$STAR_THREADS" \
        --genomeDir "$STAR_INDEX" \
        --readFilesIn "$R1" "$R2" \
        --outFileNamePrefix "$PREFIX" \
        --outSAMtype BAM Unsorted \
        --outSAMattributes NH HI AS nM MD \
        --outFilterMultimapNmax 20 \
        --alignSJoverhangMin 8 \
        --alignSJDBoverhangMin 1 \
        --outFilterMismatchNmax 999 \
        --outFilterMismatchNoverReadLmax 0.04 \
        --alignIntronMin 20 \
        --alignIntronMax 1000000 \
        --alignMatesGapMax 1000000


    # ========================================================
    # VERIFY STAR BAM
    # ========================================================

    if [[ ! -s "$UNSORTED_BAM" ]]
    then

        echo
        echo "ERROR: STAR did not generate:"
        echo "$UNSORTED_BAM"

        exit 1

    fi


    echo
    echo "STAR alignment completed."

    ls -lh "$UNSORTED_BAM"


    # ========================================================
    # SAMTOOLS SORT
    # ========================================================

    echo
    echo "============================================================"
    echo "SAMTOOLS COORDINATE SORT"
    echo "============================================================"
    echo

    echo "Threads: $SORT_THREADS"
    echo "Memory per thread: $SORT_MEM"
    echo


    samtools sort \
        -@ "$SORT_THREADS" \
        -m "$SORT_MEM" \
        -T "$SORT_TMP" \
        -o "$SORTED_BAM" \
        "$UNSORTED_BAM"


    # ========================================================
    # VERIFY SORTED BAM
    # ========================================================

    if [[ ! -s "$SORTED_BAM" ]]
    then

        echo
        echo "ERROR: samtools sort did not produce:"
        echo "$SORTED_BAM"

        exit 1

    fi


    echo
    echo "Coordinate sorting completed."

    ls -lh "$SORTED_BAM"


    # ========================================================
    # BAM INDEX
    # ========================================================

    echo
    echo "============================================================"
    echo "BAM INDEX"
    echo "============================================================"
    echo


    samtools index \
        -@ "$SORT_THREADS" \
        "$SORTED_BAM"


    if [[ ! -s "$BAI" ]]
    then

        echo
        echo "ERROR: BAM index was not created:"
        echo "$BAI"

        exit 1

    fi


    # ========================================================
    # BAM INTEGRITY CHECK
    # ========================================================

    echo
    echo "============================================================"
    echo "BAM INTEGRITY CHECK"
    echo "============================================================"
    echo


    samtools quickcheck -v "$SORTED_BAM"


    # ========================================================
    # VERIFY COORDINATE SORT ORDER
    # ========================================================

    SORT_ORDER="$(
        samtools view -H "$SORTED_BAM" \
        | grep '^@HD' \
        | tr '\t' '\n' \
        | grep '^SO:' \
        | head -1 \
        || true
    )"


    echo "Sort order: ${SORT_ORDER:-not reported}"


    if [[ "$SORT_ORDER" != "SO:coordinate" ]]
    then

        echo
        echo "ERROR: BAM is not reported as coordinate sorted."

        exit 1

    fi


    # ========================================================
    # BASIC BAM STATISTICS
    # ========================================================

    echo
    echo "BAM flagstat:"
    echo

    samtools flagstat "$SORTED_BAM"


    # ========================================================
    # STAR MAPPING SUMMARY
    # ========================================================

    if [[ -s "$FINAL_LOG" ]]
    then

        echo
        echo "STAR mapping summary:"
        echo

        grep -E \
            "Number of input reads|Uniquely mapped reads number|Uniquely mapped reads %|Number of reads mapped to multiple loci|% of reads mapped to multiple loci|% of reads unmapped" \
            "$FINAL_LOG" \
            || true

    fi


    # ========================================================
    # REMOVE LARGE UNSORTED BAM
    #
    # Only remove after:
    #
    #   1. sorting succeeded
    #   2. indexing succeeded
    #   3. quickcheck succeeded
    #   4. coordinate sorting was verified
    # ========================================================

    echo
    echo "Removing temporary unsorted BAM..."

    rm -f "$UNSORTED_BAM"

    rm -f "${SORT_TMP}"* 2>/dev/null || true


    # ========================================================
    # SAMPLE COMPLETE
    # ========================================================

    echo
    echo "============================================================"
    echo "SAMPLE COMPLETED"
    echo "============================================================"
    echo
    echo "Sample:"
    echo "$SAMPLE"
    echo
    echo "BAM:"
    echo "$SORTED_BAM"
    echo
    echo "BAI:"
    echo "$BAI"
    echo
    echo "Finished:"
    date
    echo

}


# ============================================================
# RUN U1_WT
# ============================================================

echo
echo
echo "############################################################"
echo "#"
echo "# U1_WT"
echo "#"
echo "############################################################"


for SAMPLE in "${WT_SAMPLES[@]}"
do

    run_star \
        "$SAMPLE" \
        "U1_WT" \
        "$WT_DIR"

done


# ============================================================
# RUN U1_MUT
# ============================================================

echo
echo
echo "############################################################"
echo "#"
echo "# U1_MUT"
echo "#"
echo "############################################################"


for SAMPLE in "${MUT_SAMPLES[@]}"
do

    run_star \
        "$SAMPLE" \
        "U1_MUT" \
        "$MUT_DIR"

done


# ============================================================
# FINAL VALIDATION
# ============================================================

echo
echo
echo "============================================================"
echo "FINAL VALIDATION"
echo "============================================================"
echo


N_WT_BAM="$(
    find "${OUTDIR}/U1_WT" \
        -type f \
        -name "*.Aligned.sortedByCoord.out.bam" \
        | wc -l
)"


N_MUT_BAM="$(
    find "${OUTDIR}/U1_MUT" \
        -type f \
        -name "*.Aligned.sortedByCoord.out.bam" \
        | wc -l
)"


N_WT_BAI="$(
    find "${OUTDIR}/U1_WT" \
        -type f \
        -name "*.Aligned.sortedByCoord.out.bam.bai" \
        | wc -l
)"


N_MUT_BAI="$(
    find "${OUTDIR}/U1_MUT" \
        -type f \
        -name "*.Aligned.sortedByCoord.out.bam.bai" \
        | wc -l
)"


echo "U1_WT BAMs:    $N_WT_BAM / 10"
echo "U1_WT indexes: $N_WT_BAI / 10"

echo

echo "U1_MUT BAMs:    $N_MUT_BAM / 10"
echo "U1_MUT indexes: $N_MUT_BAI / 10"


if [[ "$N_WT_BAM" -ne 10 ]] || \
   [[ "$N_MUT_BAM" -ne 10 ]] || \
   [[ "$N_WT_BAI" -ne 10 ]] || \
   [[ "$N_MUT_BAI" -ne 10 ]]
then

    echo
    echo "ERROR: Expected 10 complete BAMs per group."

    exit 1

fi


# ============================================================
# FINAL QUICKCHECK OF ALL BAM FILES
# ============================================================

echo
echo "Running final samtools quickcheck..."
echo


while IFS= read -r BAM
do

    echo "Checking:"
    echo "$BAM"

    samtools quickcheck -v "$BAM"

done < <(
    find "$OUTDIR" \
        -type f \
        -name "*.Aligned.sortedByCoord.out.bam" \
        | sort
)


# ============================================================
# LIST FINAL BAM FILES
# ============================================================

echo
echo "============================================================"
echo "FINAL BAM FILES"
echo "============================================================"
echo


find "$OUTDIR" \
    -type f \
    -name "*.Aligned.sortedByCoord.out.bam" \
    -printf '%p\t%k KB\n' \
    | sort


# ============================================================
# COMPLETE
# ============================================================

echo
echo
echo "============================================================"
echo "ALL 20 ALIGNMENTS COMPLETED SUCCESSFULLY"
echo "============================================================"
echo
echo "U1_WT:  10 BAMs"
echo "U1_MUT: 10 BAMs"
echo
echo "Output directory:"
echo "$OUTDIR"
echo
echo "These coordinate-sorted BAM files are ready for APA-Scan."
echo "============================================================"
