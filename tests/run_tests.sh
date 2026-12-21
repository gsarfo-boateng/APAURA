#!/usr/bin/env bash
set -euo pipefail

assert_re () {
  python3 - "$1" "$2" <<'PYRE'
import re
import sys

pattern = re.compile(sys.argv[1])

with open(sys.argv[2], encoding="utf-8") as fh:
    for line in fh:
        if pattern.search(line):
            sys.exit(0)

sys.exit(1)
PYRE
}

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

python3 tests/make_synthetic.py
python3 tests/make_bam.py
python3 tests/make_shortread_synthetic.py
python3 tests/make_shortread_bam.py
python3 tests/make_isoquant_synthetic.py
python3 tests/make_architecture_synthetic.py
if [[ -n "${APAURA_NATIVE_EXECUTABLE:-}" ]]; then
  test -x "$APAURA_NATIVE_EXECUTABLE"
else
  ./build.sh
fi
apaura() {
  if [[ -n "${APAURA_NATIVE_EXECUTABLE:-}" ]]; then
    "$APAURA_NATIVE_EXECUTABLE" "$@"
  else
    java -jar target/APAURA.jar "$@"
  fi
}

rm -rf tests/out_direct tests/out_isoquant tests/out_short_sam tests/out_short_bam

# Direct-RNA / true 3'-end regression test
apaura run-direct \
  --samples examples/samples.tsv \
  --gtf examples/mini.gtf \
  --control control --case treated \
  --cluster-distance 0 --min-total 1 \
  --min-gene-reads 10 --min-site-reads 5 --min-pau 0.01 \
  --gene-test permutation --out tests/out_direct
# Canonical direct-RNA output regression test.
awk -F'\t' '
NR == 1 {
    for (i = 1; i <= NF; i++) h[$i] = i
    next
}
$h["gene_id"] == "GENE1" &&
$h["apa_architecture"] == "TUTR" &&
$h["fdr"] != "NA" && ($h["fdr"] + 0) >= 0.3333333 && ($h["fdr"] + 0) <= 1 &&
$h["apa_direction"] == "shortening" &&
$h["changed_mechanisms"] == "none" &&
$h["primary_mechanism"] == "none" &&
$h["number_sites"] == "2" &&
($h["effect_size"] + 0) > 0.549999 &&
($h["effect_size"] + 0) < 0.550001 {
    found = 1
}
END {
    exit(found ? 0 : 1)
}' tests/out_direct/apa.tsv
python3 - <<'PYCHECK'
import csv,math
with open('tests/out_direct/apa.tsv') as f:
    row=next(r for r in csv.DictReader(f,delimiter='\t') if r['gene_id']=='GENE1')
assert math.isclose(float(row['pvalue']),1/3,abs_tol=1e-9)
with open('tests/out_direct/details/gene_permutation.tsv') as f:
    row=next(r for r in csv.DictReader(f,delimiter='\t') if r['gene_id']=='GENE1')
assert row['method']=='exact' and row['permutations']=='6'
PYCHECK

# The primary mechanism must also be represented in apa_events.tsv.
awk -F'\t' '
NR == 1 {
    for (i = 1; i <= NF; i++) h[$i] = i
    next
}
$h["gene_id"] == "GENE1" &&
$h["mechanism"] == "TUTR" &&
$h["pvalue"] == "NA" && $h["fdr"] == "NA" &&
$h["apa_direction"] == "shortening" &&
$h["number_sites"] == "2" &&
($h["effect_size"] + 0) > 0.549999 &&
($h["effect_size"] + 0) < 0.550001 {
    found = 1
}
END {
    exit(found ? 0 : 1)
}' tests/out_direct/apa_events.tsv

# Legacy-rich diagnostics are preserved under details/.
grep -q $'0.550000\t-0.550000' tests/out_direct/details/apa.tsv
grep -q 'ks_fdr' tests/out_direct/details/apa.tsv
# Beta-binomial site p/FDR: NA in canonical tables, kept under details/.
awk -F'\t' 'NR>1 && ($(NF-1)!="NA" || $NF!="NA") {bad=1} END {exit bad}' tests/out_direct/apa_sites.tsv
grep -q 'site_statistical_scope=beta-binomial site LRT is diagnostic only' tests/out_direct/run_info.txt
test "$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["site_id"]=="PAS0000001"{print $h["fdr"]}' tests/out_direct/details/apa_sites.tsv)" != NA
apaura ends --bam tests/synthetic.bam --out tests/synthetic.ends.tsv
grep -q $'chr1\t699\t700' tests/synthetic.ends.tsv
grep -q $'chr1\t899\t900' tests/synthetic.ends.tsv

# IsoQuant corrected_reads BED should reproduce the direct-end result.
apaura run-isoquant \
  --samples examples/isoquant/samples.tsv \
  --gtf examples/mini.gtf \
  --control control --case treated \
  --cluster-distance 0 \
  --gene-test permutation --out tests/out_isoquant
cmp tests/out_direct/apa.tsv tests/out_isoquant/apa.tsv
cmp tests/out_direct/apa_sites.tsv tests/out_isoquant/apa_sites.tsv

# Conventional short-read coverage engine: SAM
apaura short-read \
  --samples examples/shortread/samples.tsv \
  --gtf examples/shortread/mini_shortread.gtf \
  --control control --case treated \
  --min-sample-evidence 10 \
  --min-informative-replicates 2 \
  --write-diagnostics \
  --out tests/out_short_sam
awk -F'\t' '
  NR==1 {for(i=1;i<=NF;i++) c[$i]=i; next}
  $(c["apa_architecture"])=="TUTR" &&
  $(c["fdr"])!="NA" && $(c["fdr"])+0<=0.05 &&
  $(c["apa_direction"])=="shortening" &&
  $(c["changed_mechanisms"])=="TUTR" &&
  $(c["primary_mechanism"])=="TUTR" {ok=1}
  END {exit !ok}
' tests/out_short_sam/apa.tsv
test -s tests/out_short_sam/apa_events.tsv
test -s tests/out_short_sam/apa_sites.tsv
test -s tests/out_short_sam/details/apa_architecture.tsv
test -s tests/out_short_sam/details/apa_full.tsv
test -s tests/out_short_sam/details/apa_events_full.tsv
test -s tests/out_short_sam/details/apa_sites_full.tsv
! head -1 tests/out_short_sam/details/apa_full.tsv | grep -q 'n_tutr_groups'
head -1 tests/out_short_sam/details/apa_full.tsv | grep -q 'min_mechanism_fdr'

# Same engine through the internal BAM parser
apaura short-read \
  --samples examples/shortread/samples_bam.tsv \
  --gtf examples/shortread/mini_shortread.gtf \
  --control control --case treated \
  --min-sample-evidence 10 \
  --min-informative-replicates 2 \
  --write-diagnostics \
  --out tests/out_short_bam
awk -F'\t' '
  NR==1 {for(i=1;i<=NF;i++) c[$i]=i; next}
  $(c["apa_architecture"])=="TUTR" &&
  $(c["fdr"])!="NA" && $(c["fdr"])+0<=0.05 &&
  $(c["apa_direction"])=="shortening" &&
  $(c["changed_mechanisms"])=="TUTR" &&
  $(c["primary_mechanism"])=="TUTR" {ok=1}
  END {exit !ok}
' tests/out_short_bam/apa.tsv
cmp tests/out_short_sam/apa.tsv tests/out_short_bam/apa.tsv
cmp tests/out_short_sam/apa_events.tsv tests/out_short_bam/apa_events.tsv
cmp tests/out_short_sam/apa_sites.tsv tests/out_short_bam/apa_sites.tsv


# ============================================================
# Conventional RNA-seq: coverage-supported novel TUTR PAS
# ============================================================
rm -rf tests/novel_pas_synthetic tests/out_short_novel
mkdir -p tests/novel_pas_synthetic

cat > tests/novel_pas_synthetic/mini.gtf <<'EOF'
chrN	test	exon	101	300	.	+	.	gene_id "GENE_NOVEL"; transcript_id "TX_NOVEL"; gene_name "GENE_NOVEL"; gene_type "protein_coding";
chrN	test	CDS	101	150	.	+	0	gene_id "GENE_NOVEL"; transcript_id "TX_NOVEL"; gene_name "GENE_NOVEL"; gene_type "protein_coding";
EOF

python3 - <<'PYMAKE'
from pathlib import Path

out = Path("tests/novel_pas_synthetic")

def seq(n):
    return "A" * n

def qual(n):
    return "I" * n

def make_sam(path, n_short, n_long):
    with open(path, "w") as fh:
        fh.write("@HD\tVN:1.6\tSO:unsorted\n")
        fh.write("@SQ\tSN:chrN\tLN:1000\n")

        # Short alignments support only the proximal 100 nt.
        # Long alignments cover the complete 200-nt terminal exon.
        # APAURA uses the resulting CIGAR-aware coverage profile;
        # read endpoints themselves are not interpreted as PAS.
        for i in range(n_short):
            n = 100
            fh.write(
                f"short{i}\t0\tchrN\t101\t60\t{n}M\t*\t0\t0\t"
                f"{seq(n)}\t{qual(n)}\n"
            )

        for i in range(n_long):
            n = 200
            fh.write(
                f"long{i}\t0\tchrN\t101\t60\t{n}M\t*\t0\t0\t"
                f"{seq(n)}\t{qual(n)}\n"
            )

# All four biological samples support the same breakpoint near position 200.
# Conditions differ in distal continuation, allowing the resulting two-PAS
# TUTR event to flow through the normal differential machinery.
make_sam(out / "C1.sam", 35, 5)
make_sam(out / "C2.sam", 35, 5)
make_sam(out / "T1.sam", 25, 15)
make_sam(out / "T2.sam", 25, 15)

with open(out / "samples.tsv", "w") as fh:
    fh.write("sample\tcondition\tbam\n")
    fh.write(f"C1\tcontrol\t{(out / 'C1.sam').resolve()}\n")
    fh.write(f"C2\tcontrol\t{(out / 'C2.sam').resolve()}\n")
    fh.write(f"T1\ttreated\t{(out / 'T1.sam').resolve()}\n")
    fh.write(f"T2\ttreated\t{(out / 'T2.sam').resolve()}\n")
PYMAKE

apaura short-read \
  --samples tests/novel_pas_synthetic/samples.tsv \
  --gtf tests/novel_pas_synthetic/mini.gtf \
  --control control \
  --case treated \
  --novel-tutr-pas \
  --novel-window 50 \
  --novel-min-depth 10 \
  --novel-min-drop 0.50 \
  --novel-min-replicates 2 \
  --novel-cluster-distance 24 \
  --min-informative-replicates 2 \
  --min-sample-evidence 10 \
  --write-diagnostics \
  --out tests/out_short_novel

# Candidate diagnostics must exist and contain an accepted
# coverage-supported novel PAS.
test -s tests/out_short_novel/details/novel_pas_candidates.tsv

awk -F'\t' '
NR == 1 {
    for (i = 1; i <= NF; i++) h[$i] = i
    next
}
$h["gene_id"] == "GENE_NOVEL" &&
$h["site_origin"] == "novel" &&
$h["discovery_method"] == "coverage_breakpoint" &&
$h["supporting_samples"] == "4" &&
$h["status"] == "accepted" {
    found = 1
}
END {
    exit(found ? 0 : 1)
}' tests/out_short_novel/details/novel_pas_candidates.tsv

# A gene with one annotated PAS plus one accepted novel PAS must
# become a TUTR architecture while retaining one annotated PAS.
awk -F'\t' '
NR == 1 {
    for (i = 1; i <= NF; i++) h[$i] = i
    next
}
$h["gene_id"] == "GENE_NOVEL" &&
$h["apa_architecture"] == "TUTR" &&
$h["number_sites"] == "1" {
    found = 1
}
END {
    exit(found ? 0 : 1)
}' tests/out_short_novel/apa.tsv

# Architecture diagnostics must preserve the distinction between
# annotation-derived PAS count and the PAS universe actually analyzed.
awk -F'\t' '
NR == 1 {
    for (i = 1; i <= NF; i++) h[$i] = i
    next
}
$h["gene_id"] == "GENE_NOVEL" &&
$h["annotation_architecture"] == "TUTR" &&
$h["n_annotated_pas"] == "1" &&
$h["n_terminal_pas"] == "2" &&
$h["n_tutr_branches"] == "1" {
    found = 1
}
END {
    exit(found ? 0 : 1)
}' tests/out_short_novel/details/apa_architecture.tsv

# Both inferred proximal and annotated distal PAS must enter the
# site-level differential output.
awk -F'\t' '
NR == 1 {
    for (i = 1; i <= NF; i++) h[$i] = i
    next
}
$h["gene_id"] == "GENE_NOVEL" {
    n++
}
END {
    exit(n == 2 ? 0 : 1)
}' tests/out_short_novel/apa_sites.tsv


# Hierarchical APA architecture truth set: TUTR, ALE, IPA, and mixed TUTR+ALE.
rm -rf tests/out_architecture
apaura run-direct \
  --samples examples/architecture/samples.tsv \
  --gtf examples/architecture/architecture.gtf \
  --control control --case treated \
  --cluster-distance 0 --min-gene-reads 10 --min-site-reads 5 --min-pau 0.01 \
  --gene-test permutation --out tests/out_architecture

# Canonical architecture-output regression checks.
test -s tests/out_architecture/apa.tsv
test -s tests/out_architecture/apa_events.tsv
test -s tests/out_architecture/apa_sites.tsv
test -s tests/out_architecture/run_info.txt

grep -qx 'mode=run-direct' tests/out_architecture/run_info.txt

awk -F'\t' '
NR==1 {
    for(i=1;i<=NF;i++) h[$i]=i
    next
}
$h["gene_id"]=="TUTR1" &&
$h["apa_architecture"]=="TUTR" &&
$h["fdr"] != "NA" && ($h["fdr"] + 0) >= 0.3333333 && ($h["fdr"] + 0) <= 1 &&
$h["apa_direction"]=="shortening" &&
$h["changed_mechanisms"]=="none" &&
$h["primary_mechanism"]=="none" {
    found=1
}
END { exit(found ? 0 : 1) }
' tests/out_architecture/apa.tsv

awk -F'\t' '
NR==1 {
    for(i=1;i<=NF;i++) h[$i]=i
    next
}
$h["gene_id"]=="TUTR1" &&
$h["mechanism"]=="TUTR" &&
$h["pvalue"] == "NA" && $h["fdr"] == "NA" &&
$h["apa_direction"]=="shortening" {
    found=1
}
END { exit(found ? 0 : 1) }
' tests/out_architecture/apa_events.tsv

test -s tests/out_architecture/details/apa.tsv
test -s tests/out_architecture/details/apa_sites.tsv
test -s tests/out_architecture/details/apa_architecture.tsv
test -s tests/out_architecture/details/pau.tsv
# 2 vs 2: the permutation gene test cannot reach FDR <= 0.05, so apa_change is no; the mechanism calls are unchanged.
assert_re '^TUTR1\tTUTR1\tprotein_coding\tTUTR\tTUTR\tno\tshortening\tshortening\tnot_applicable\tnot_applicable\tnot_applicable\tTUTR:shortening\tTUTR\tTUTR=shortening' tests/out_architecture/details/apa.tsv
assert_re '^ALE1\tALE1\tprotein_coding\tALE\tALE\tno\tlengthening\tnot_applicable\tlengthening\tnot_applicable\tnot_applicable\tALE:lengthening\tALE\tALE=lengthening' tests/out_architecture/details/apa.tsv
assert_re '^IPA1\tIPA1\tprotein_coding\tSINGLE_PAS\tnone\tno\tgain\tnot_applicable\tnot_applicable\tgain\tnot_applicable\tIPA:gain\tIPA\tIPA=gain' tests/out_architecture/details/apa.tsv
assert_re '^MIX1\tMIX1\tprotein_coding\tmixed\tTUTR\+ALE\tno\tcomplex\tshortening\tlengthening\tnot_applicable\tnot_applicable\tmixed:complex\tALE\+TUTR\tALE=lengthening;TUTR=shortening' tests/out_architecture/details/apa.tsv
assert_re '^NODIR1\tNODIR1\tprotein_coding\tTUTR\tTUTR\tno\tredistribution\tredistribution\tnot_applicable\tnot_applicable\tnot_applicable\tTUTR:redistribution\tTUTR\tTUTR=redistribution' tests/out_architecture/details/apa.tsv
assert_re '^TUTRIPA1\tTUTRIPA1\tprotein_coding\tTUTR\tTUTR\tno\tcomplex\tshortening\tnot_applicable\tgain\tnot_applicable\tmulti_mechanism:complex\tIPA\+TUTR\tIPA=gain;TUTR=shortening' tests/out_architecture/details/apa.tsv
grep -q 'apa_direction' tests/out_architecture/details/apa_architecture.tsv
grep -q 'tutr_direction' tests/out_architecture/details/apa_architecture.tsv
grep -q 'ale_direction' tests/out_architecture/details/apa_architecture.tsv
grep -q 'ipa_direction' tests/out_architecture/details/apa_architecture.tsv
grep -q 'apa_event' tests/out_architecture/details/apa_architecture.tsv
grep -q 'termination_shift_index' tests/out_architecture/details/apa_architecture.tsv
grep -q 'ale_switch_index' tests/out_architecture/details/apa_architecture.tsv
grep -q 'delta_tutr_wpi' tests/out_architecture/details/apa_architecture.tsv

# Single-cell APA regression tests
rm -rf tests/sc_synthetic tests/out_sc_reference tests/out_sc_compare
mkdir -p tests/sc_synthetic

# Public CLI help
apaura sc --help > tests/sc_synthetic/sc_help.txt

grep -q 'gtf-sites' tests/sc_synthetic/sc_help.txt
grep -q 'import-sites' tests/sc_synthetic/sc_help.txt
grep -q 'merge-sites' tests/sc_synthetic/sc_help.txt
grep -q 'quantify' tests/sc_synthetic/sc_help.txt
grep -q 'reference' tests/sc_synthetic/sc_help.txt
grep -q 'compare' tests/sc_synthetic/sc_help.txt

for cmd in gtf-sites import-sites merge-sites quantify reference compare; do
  apaura sc "$cmd" --help >/dev/null
done

# Small transcript annotation with two PAS per gene.
cat > tests/sc_synthetic/mini.gtf <<'EOF'
chr1	test	gene	401	600	.	+	.	gene_id "GENE1"; gene_name "GENE1";
chr1	test	transcript	401	500	.	+	.	gene_id "GENE1"; transcript_id "GENE1_TX1"; gene_name "GENE1";
chr1	test	exon	401	500	.	+	.	gene_id "GENE1"; transcript_id "GENE1_TX1"; gene_name "GENE1";
chr1	test	transcript	401	600	.	+	.	gene_id "GENE1"; transcript_id "GENE1_TX2"; gene_name "GENE1";
chr1	test	exon	401	600	.	+	.	gene_id "GENE1"; transcript_id "GENE1_TX2"; gene_name "GENE1";
chr2	test	gene	1100	1300	.	-	.	gene_id "GENE2"; gene_name "GENE2";
chr2	test	transcript	1200	1300	.	-	.	gene_id "GENE2"; transcript_id "GENE2_TX1"; gene_name "GENE2";
chr2	test	exon	1200	1300	.	-	.	gene_id "GENE2"; transcript_id "GENE2_TX1"; gene_name "GENE2";
chr2	test	transcript	1100	1300	.	-	.	gene_id "GENE2"; transcript_id "GENE2_TX2"; gene_name "GENE2";
chr2	test	exon	1100	1300	.	-	.	gene_id "GENE2"; transcript_id "GENE2_TX2"; gene_name "GENE2";
EOF

# PAS catalog plus architecture sidecars.
apaura sc gtf-sites \
  --annotation tests/sc_synthetic/mini.gtf \
  --out tests/sc_synthetic/sites.tsv

test -s tests/sc_synthetic/sites.tsv
test -s tests/sc_synthetic/sites.site_architecture.tsv
test -s tests/sc_synthetic/sites.gene_architecture.tsv
test -s tests/sc_synthetic/sites.architecture_summary.tsv

# UMI-deduplication test: read1/read2 are the same molecule.
cat > tests/sc_synthetic/reads.sam <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:5000
@SQ	SN:chr2	LN:5000
read1	0	chr1	451	60	50M	*	0	0	AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA	*	CB:Z:CELL1	UB:Z:UMI1	GX:Z:GENE1
read2	0	chr1	451	60	50M	*	0	0	AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA	*	CB:Z:CELL1	UB:Z:UMI1	GX:Z:GENE1
read3	0	chr1	551	60	50M	*	0	0	AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA	*	CB:Z:CELL1	UB:Z:UMI2	GX:Z:GENE1
read4	0	chr1	551	60	50M	*	0	0	AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA	*	CB:Z:CELL2	UB:Z:UMI3	GX:Z:GENE1
read5	16	chr2	1200	60	50M	*	0	0	AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA	*	CB:Z:CELL1	UB:Z:UMI4	GX:Z:GENE2
read6	16	chr2	1100	60	50M	*	0	0	AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA	*	CB:Z:CELL2	UB:Z:UMI5	GX:Z:GENE2
EOF

apaura sc quantify \
  --sites tests/sc_synthetic/sites.tsv \
  --alignment tests/sc_synthetic/reads.sam \
  --sample-id TEST_SAMPLE \
  --gene-tag GX \
  --three-prime-by gene \
  --site-window 50 \
  --out tests/sc_synthetic/counts.tsv

test -s tests/sc_synthetic/counts.tsv

# Six alignments contain five unique UMIs.
awk -F'\t' '
  NR > 1 {total += $4}
  END {exit !(total == 5)}
' tests/sc_synthetic/counts.tsv

# Grouped reference generation.
cat > tests/sc_synthetic/cells.tsv <<'EOF'
barcode	sample_id	cell_type
CELL1	TEST_SAMPLE	TestCells
CELL2	TEST_SAMPLE	TestCells
EOF

apaura sc reference \
  --sites tests/sc_synthetic/sites.tsv \
  --counts tests/sc_synthetic/counts.tsv \
  --cells tests/sc_synthetic/cells.tsv \
  --group-by cell_type \
  --out tests/out_sc_reference

test -n "$(find tests/out_sc_reference -type f -print -quit)"

# Descriptive control-versus-treated comparison.
cat > tests/sc_synthetic/samples.tsv <<'EOF'
sample_id	condition
CTRL	control
TRT	treated
EOF

cat > tests/sc_synthetic/compare_counts.tsv <<'EOF'
sample_id	group	site_id	count
CTRL	ALL	GENE1_PAS1	30
CTRL	ALL	GENE1_PAS2	5
CTRL	ALL	GENE2_PAS1	5
CTRL	ALL	GENE2_PAS2	30
TRT	ALL	GENE1_PAS1	5
TRT	ALL	GENE1_PAS2	30
TRT	ALL	GENE2_PAS1	30
TRT	ALL	GENE2_PAS2	5
EOF

apaura sc compare \
  --sites tests/sc_synthetic/sites.tsv \
  --samples tests/sc_synthetic/samples.tsv \
  --counts tests/sc_synthetic/compare_counts.tsv \
  --control control \
  --treated treated \
  --no-interactions \
  --out tests/out_sc_compare

test -s tests/out_sc_compare/details/all_results.tsv
python3 - <<'PYLAYOUT'
from pathlib import Path
p=Path("tests/out_sc_compare")
assert {f.name for f in p.iterdir()}=={"apa.tsv","apa_events.tsv","apa_sites.tsv","run_info.txt","details"}
PYLAYOUT
test -s tests/out_sc_compare/details/all_results.with_architecture.tsv
test -s tests/out_sc_compare/details/observed_unreplicated_events.tsv
test -s tests/out_sc_compare/details/observed_unreplicated_events.with_architecture.tsv
test -s tests/out_sc_compare/details/apaura_usage.tsv
test -s tests/out_sc_compare/details/apaura_site_usage.tsv

grep -q 'OBSERVED_' tests/out_sc_compare/details/all_results.tsv
grep -q 'apa_architecture' tests/out_sc_compare/details/all_results.with_architecture.tsv
grep -q $'\tapd\tusage_jsd\t' tests/out_sc_compare/details/apaura_usage.tsv
grep -q $'\tcontrol_pau\ttreated_pau\tdelta_pau' tests/out_sc_compare/details/apaura_site_usage.tsv
assert_re '^ALL\tGENE1\tGENE1\tchr1\t\+\t2\tUNREPLICATED_OBSERVED_SHIFT\t1\t1\t35\t35\t0\.142857\t0\.857143\t0\.714286\t0\.714286\t.*\tyes\tno\tno\tlengthening\tlengthening\tobserved_lengthening\tobserved_lengthening\tdescriptive_only\t' tests/out_sc_compare/details/apaura_usage.tsv
assert_re '^ALL\tGENE2\tGENE2\tchr2\t-\t2\tUNREPLICATED_OBSERVED_SHIFT\t1\t1\t35\t35\t0\.857143\t0\.142857\t-0\.714286\t0\.714286\t.*\tyes\tno\tno\tshortening\tshortening\tobserved_shortening\tobserved_shortening\tdescriptive_only\t' tests/out_sc_compare/details/apaura_usage.tsv

# RBP motif-enrichment regression test
python3 tests/make_rbp_synthetic.py
rm -rf tests/out_rbp
apaura rbp-enrich \
  --sites examples/rbp/apa_sites.tsv \
  --genes examples/rbp/apa.tsv \
  --fasta examples/rbp/synthetic.fa \
  --motifs examples/rbp/motifs.meme \
  --upstream 20 --downstream 10 \
  --background-ratio 2 --permutations 200 --seed 7 \
  --out tests/out_rbp
assert_re '^TUTR:shortening\tPAS\tRBP_A\tRBP_A\t4\t8\t4\t0\t' tests/out_rbp/rbp.tsv
assert_re '^ALE:lengthening\tALE_acceptor\tRBP_C\tRBP_C\t4\t8\t4\t0\t' tests/out_rbp/rbp.tsv
grep -q 'relative_hit_starts' tests/out_rbp/rbp_hits.tsv
grep -q $'RBP_A\tRBP_A\t-10\t4' tests/out_rbp/rbp_profile.tsv

# QL-DM dispatch and canonical reporting for all bulk modes (2v2 and 3v3).
if [[ -n "${APAURA_NATIVE_EXECUTABLE:-}" ]]; then
  python3 tests/validation/check_ql_modes.py "$APAURA_NATIVE_EXECUTABLE"
else
  python3 tests/validation/check_ql_modes.py java -jar target/APAURA.jar
fi

# Experimental extension: real aligned-fragment/UMI fixtures; one small smoke batch.
rm -rf tests/out_ql_extensions_smoke
if [[ -n "${APAURA_NATIVE_EXECUTABLE:-}" ]]; then
  python3 tests/validation/check_ql_extensions.py --out tests/out_ql_extensions_smoke --genes 60 --batches 1 --designs 2 --scenarios equal -- "$APAURA_NATIVE_EXECUTABLE"
else
  python3 tests/validation/check_ql_extensions.py --out tests/out_ql_extensions_smoke --genes 60 --batches 1 --designs 2 --scenarios equal -- java -jar target/APAURA.jar
fi

echo 'All APAURA v1.0.0 synthetic tests passed.'
