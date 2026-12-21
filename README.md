# APAURA

> **APAURA v1.0.0 — first formal release.** The default for replicated count-based bulk comparisons is QL-DM; unreplicated comparisons retain descriptive effects. Earlier v0.10.1, v0.10.1-r2 and v0.10.1-r3 are development snapshots retained for provenance. See [statistical limitations](benchmark/LIMITATIONS.md) before interpreting nominal FDR. Source and release archives are GPL-3.0-only; see [NOTICE](NOTICE.md).

**Alternative Polyadenylation Architecture, Usage, and Regulatory Analysis**

[![Version](https://img.shields.io/badge/version-1.0.0-blue.svg)](#citation)
[![Java](https://img.shields.io/badge/Java-8%2B-orange.svg)](#portable-java-jar)
[![License](https://img.shields.io/badge/license-GPL--3.0--only-blue.svg)](LICENSE)

APAURA is a command-line toolkit for detecting, quantifying, classifying, and visualizing **alternative polyadenylation (APA)** from multiple RNA-sequencing data types.

APAURA supports:

- protocol-aware 3'-end sequencing;
- direct RNA / true 3'-end sequencing;
- IsoQuant long-read corrected reads;
- conventional short-read RNA-seq;
- single-cell APA analysis;
- RNA-binding-protein motif enrichment;
- publication-oriented APA locus visualization.
```text
   ___    ____   ___   _   _  ____    ___
  / _ \  |  _ \ / _ \ | | | ||  _ \  / _ \
 / /_\ \ | |_) / /_\ \| | | || |_) |/ /_\ \
/  _  _ \|  __/  _  _ | |_| ||  _ < |  _  |
\_/ \_/ /|_|   \_/ \_/ \___/ |_| \_\|_| |_|

Alternative Polyadenylation Architecture, Usage, and Regulatory Analysis

modes: run-3seq | run-direct | run-isoquant | short-read | sc | plot-region | rbp-enrich | ends
```
---

## Installation

APAURA v1.0.0 is distributed as **precompiled native executables for macOS, Linux and Windows** and as a **portable Java JAR**. Each archive contains `BUILD_INFO.txt` with the source commit, platform and build toolchain.

For most users, the native executable is recommended because **a JVM is not required for native bulk and source-backed single-cell Java commands** (BAM/CRAM streaming and paired short-read processing require samtools; plot-region requires R and its packages). The explicit historical embedded single-cell backend is JVM-only.

Download the appropriate file from:

**[APAURA v1.0.0 GitHub Release](https://github.com/gsarfo-boateng/APAURA/releases/tag/v1.0.0)**

### macOS Apple Silicon

For Apple Silicon Macs including M1, M2, M3, and M4:

Download:

```text
apaura-v1.0.0-macos-arm64.tar.gz
```

Extract:

```bash
tar -xzf apaura-v1.0.0-macos-arm64.tar.gz
```

Make APAURA executable:

```bash
chmod +x apaura
```

Check the installation:

```bash
./apaura version
```

Show help:

```bash
./apaura --help
```

The executables are not notarized. If you have verified the release checksum and your institution allows it, you can remove the quarantine attribute:

```bash
xattr -d com.apple.quarantine apaura
```

Then run:

```bash
./apaura --help
```

### macOS Intel

Download:

```text
apaura-v1.0.0-macos-x64.tar.gz
```

Extract:

```bash
tar -xzf apaura-v1.0.0-macos-x64.tar.gz
```

Make APAURA executable:

```bash
chmod +x apaura
```

Check the installation:

```bash
./apaura version
```

### Linux x86-64

For standard Intel/AMD Linux systems:

Download:

```text
apaura-v1.0.0-linux-x64.tar.gz
```

Extract:

```bash
tar -xzf apaura-v1.0.0-linux-x64.tar.gz
```

Make APAURA executable:

```bash
chmod +x apaura
```

Check the installation:

```bash
./apaura version
```

### Linux ARM64

Download:

```text
apaura-v1.0.0-linux-arm64.tar.gz
```

Extract:

```bash
tar -xzf apaura-v1.0.0-linux-arm64.tar.gz
```

Make APAURA executable:

```bash
chmod +x apaura
```

Check the installation:

```bash
./apaura version
```

### Windows x86-64

Download:

```text
apaura-v1.0.0-windows-x64.zip
```

Alternatively download the standalone `apaura-v1.0.0-windows-x64.exe` and rename it to `apaura.exe`. For the archive, extract it (for example with File Explorer, or in PowerShell):

```powershell
Expand-Archive apaura-v1.0.0-windows-x64.zip -DestinationPath apaura
```

Check the installation:

```powershell
.\apaura\apaura.exe version
```

Windows does not ship samtools, so BAM/CRAM input and paired-end short-read processing need a samtools build on your `PATH` (or `--samtools FILE`). `plot-region` needs R. Windows SmartScreen may warn that the executable is unsigned. Verify the SHA-256 against the release before deciding whether to run it; follow your institution’s security policy.

### Add APAURA to your PATH

To run APAURA from any directory without typing `./apaura`, place the executable in a directory on your `PATH`.

For a user-level installation:

```bash
mkdir -p "$HOME/bin"
```

```bash
mv apaura "$HOME/bin/"
```

Add the directory to your shell configuration if necessary:

```bash
export PATH="$HOME/bin:$PATH"
```

For `zsh`, this can be added permanently with:

```bash
echo 'export PATH="$HOME/bin:$PATH"' >> ~/.zshrc
```

Reload the shell:

```bash
source ~/.zshrc
```

APAURA can then be called directly:

```bash
apaura version
```

```bash
apaura --help
```

For a system-wide Linux installation:

```bash
sudo mv apaura /usr/local/bin/apaura
```

### Verify SHA-256 checksums

Each release archive, raw native executable and JAR has an entry in `SHA256SUMS.txt` and an individual `.sha256` file. Standalone `BUILD_INFO-*.txt` files identify the exact tag, source commit, platform and tested scope. Native archives include the executable, license and notices.

On macOS:

```bash
shasum -a 256 -c apaura-v1.0.0-macos-arm64.tar.gz.sha256
```

On Linux:

```bash
sha256sum -c apaura-v1.0.0-linux-x64.tar.gz.sha256
```

---

## Portable Java JAR

APAURA is also distributed as:

```text
APAURA-v1.0.0.jar
```

The portable JAR requires **Java 8 or newer**.

Check Java:

```bash
java -version
```

Check APAURA:

```bash
java -jar APAURA-v1.0.0.jar version
```

Show help:

```bash
java -jar APAURA-v1.0.0.jar --help
```

For example:

```bash
java -jar APAURA-v1.0.0.jar run-3seq --samples samples.tsv --gtf annotation.gtf --protocol quantseq-rev --control control --case treated --out results
```

The native executable and Java JAR expose the same APAURA command interface.

---

## Build from source

Most users do **not** need to build APAURA from source.

Developers can clone the repository:

```bash
git clone https://github.com/gsarfo-boateng/APAURA.git
```

```bash
cd APAURA
```

Build and test:

```bash
mvn clean package
```

APAURA also provides:

```bash
./build.sh
```

The standard Maven build produces:

```text
target/APAURA.jar
```

To build a native executable, use a GraalVM distribution providing `native-image`:

```bash
mvn clean package -Pnative
```

The native build produces:

```text
target/apaura
```

---

## Quick start

After installation:

```bash
apaura --help
```

Available top-level commands include:

```text
ends
run-direct
run-3seq
run-isoquant
short-read
run-short
sc
rbp-enrich
plot-region
citation
version
```

Command-specific help is available with:

```bash
apaura run-3seq --help
```

```bash
apaura run-direct --help
```

```bash
apaura run-isoquant --help
```

```bash
apaura short-read --help
```

```bash
apaura sc --help
```

```bash
apaura rbp-enrich --help
```

```bash
apaura plot-region --help
```

---

## Main capabilities

| Task | Input | APAURA command |
|---|---|---|
| Protocol-aware 3'-end sequencing APA | Aligned BAM/SAM + GTF | `run-3seq` |
| Direct RNA / true 3'-end APA | BAM/SAM + GTF | `run-direct` |
| IsoQuant long-read APA | IsoQuant corrected reads + GTF | `run-isoquant` |
| Conventional short-read RNA-seq APA | BAM/SAM + GTF | `short-read` |
| Single-cell APA | Single-cell alignments + PAS reference + metadata | `sc` |
| Publication-oriented locus visualization | APAURA results or BAM/SAM + GTF | `plot-region` |
| RBP motif enrichment | APAURA results + FASTA + MEME motifs | `rbp-enrich` |
| Transcript-end extraction | BAM/SAM | `ends` |

---

## APA model

APAURA follows a layered model:

```text
poly(A) sites
      ↓
poly(A)-site usage
      ↓
terminal APA architecture
      ↓
mechanism-specific differential APA
      ↓
candidate regulatory mechanisms
```

APAURA separates **terminal APA architecture** from the **APA mechanism that changes between biological conditions**.

This allows tandem 3' UTR APA, alternative last exon usage, and intronic polyadenylation to remain biologically distinct rather than being collapsed into a single proximal-versus-distal score.

### Terminal APA architecture

| Architecture | Interpretation |
|---|---|
| `SINGLE_PAS` | One resolved terminal exon group with one retained terminal PAS |
| `TUTR` | One resolved terminal exon group with multiple retained PAS |
| `ALE` | Multiple resolved terminal exon groups without tandem PAS within a group |
| `mixed` / `MIXED` | Multiple terminal exon groups with tandem PAS in at least one group |
| `UNRESOLVED` | Retained PAS cannot be assigned completely to reconciled terminal structure |

**IPA is not an `apa_architecture` value.**

Intronic polyadenylation is quantified as a separate termination mechanism. A gene can therefore show IPA gain or loss independently of its terminal architecture.

### Direction of change

```text
TUTR → shortening / lengthening / no_directional_shift
ALE  → proximal_switch / distal_switch / switch
IPA  → gain / loss
multiple changing mechanisms → complex
```

Mechanism-specific fields such as `tutr_direction`, `ale_direction`, and `ipa_direction` preserve simultaneous effects occurring within the same gene.

---

# Analysis modes

## 1. Protocol-aware 3'-end sequencing

Use `run-3seq` for aligned libraries in which read-end geometry represents or closely tracks transcript cleavage/polyadenylation sites.

Examples include:

```text
3SEQ
3P-seq
PAS-seq
PolyA-seq
3'READS
3'READS+
PAT-seq
A-seq
A-seq2
SAPAS
3T-fill
PAPERCLIP
2P-seq
PA-seq
WTTS-seq
MAPS
3PC
EXPRESS
QuantSeq
```

Supported protocol names are:

```text
3seq
3p-seq
pas-seq
polyaseq
3reads
3reads+
pat-seq
a-seq
a-seq2
sapas
3t-fill
paperclip
2p-seq
pa-seq
wtts-seq
maps
3pc
exprss
quantseq-fwd
quantseq-rev
quantseq-ffpe
generic
```

Example:

```bash
apaura run-3seq --samples samples.tsv --gtf annotation.gtf --protocol quantseq-rev --control control --case treated --out results_3seq
```

Generic endpoint mode:

```bash
apaura run-3seq --samples samples.tsv --gtf annotation.gtf --protocol generic --control control --case treated --out results_3seq
```

### Sample sheet

```text
sample	condition	bam
CTL_1	control	/absolute/path/CTL_1.bam
CTL_2	control	/absolute/path/CTL_2.bam
CTL_3	control	/absolute/path/CTL_3.bam
TRT_1	treated	/absolute/path/TRT_1.bam
TRT_2	treated	/absolute/path/TRT_2.bam
TRT_3	treated	/absolute/path/TRT_3.bam
```

Accepted alignment path column names include:

```text
bam
file
path
```

Relative paths are resolved relative to the sample sheet.

`run-3seq` performs:

- protocol-aware endpoint extraction;
- PAS clustering;
- PAS annotation;
- PAS counting;
- poly(A)-site usage estimation;
- TUTR/ALE/IPA interpretation;
- PAS-level differential testing;
- gene-level compositional testing.

### Gene-level inference

The default for `run-3seq`, `run-direct` and `run-isoquant` is `--gene-test auto`: QL-DM when both selected conditions have at least two biological samples, otherwise the descriptive APD permutation route (gene p/FDR are NA). Method selection uses only the declared sample counts, not observed effect sizes or p-values. Explicit `--gene-test ql-dm` and `--gene-test permutation` override the default but still require at least two evaluable biological samples per condition for gene inference. No biological-replicate t-test or read-level fallback is substituted for an unreplicated design. QL-DM at 2 vs 2 has limited calibration and power; interpret its nominal FDR cautiously.

With `--gene-test permutation`, first normalize each biological sample over its retained PAS, then give the sample vectors equal weight within each condition. The statistic is the total variation distance (APD) between the two mean vectors. The test compares the observed APD with APDs obtained by reallocating whole samples to groups of the same sizes. APAURA applies Benjamini–Hochberg correction to all eligible genes in this comparison.

The null requires independent samples that are exchangeable across conditions. Pairing, batch effects and condition-dependent noise or depth can invalidate unrestricted permutations. Each tested gene needs at least two active PAS, at least two replicates per group, retained evidence in every selected sample and sufficient prefilter depth for every label allocation.

The smallest attainable exact p-value in a balanced design is `2 / choose(2n, n)`. At two or three samples per group this is 1/3 or 0.10 respectively. Neither design can reach 5% FDR with this symmetric test. Report APD, direction and coverage. A lack of calls at that resolution leaves biological differences unresolved. See `details/gene_permutation.tsv` for the tested family, eligibility, tail count and resolution.

`--gene-test ql-dm` in `run-3seq`, `run-direct` and `run-isoquant` is a provisional quasi-likelihood test of the whole PAS composition. It computes the Dirichlet-multinomial likelihood ratio at a common working precision, divides it by the gene's Pearson quasi-dispersion after empirical-Bayes squeezing towards a scaled-F prior estimated across genes (the limma/edgeR quasi-likelihood approach), and refers the ratio to F(K-1, d0 + d), with BH across tested genes. Unlike exact APD permutation it can reach FDR 0.05 with three samples per group. In simulation (`tests/validation/run_ql_check.sh`; batches of 2,000 genes, 20% true changes) with 50-300 reads per gene per sample, its null rejection rate at 0.05 was 4.0-5.8% at 3 vs 3 and 6 vs 6 and realized FDR was 3.4-4.3% with equal variability or unequal depth. When one condition was four times as overdispersed, realized FDR was 7.1% at 6 vs 6 but 14% +- 3% at 3 vs 3, and 34% +- 12% at 3 vs 3 when depth also differed (12-14 calls per batch). At 3'-seq-like depth (1,000-20,000 reads per gene per sample; scenarios `deep`, `deepdisp`, `deepboth`) realized FDR was 3.3-5.7% at 3 vs 3 and 6 vs 6 in every scenario, including unequal overdispersion, and 5.0-7.0% at 2 vs 2. With PAS compositions drawn from a logistic-normal rather than a Dirichlet-multinomial model (`lnorm`, `lnormdisp`, `lnormdeep`, `lnormdeepdisp`), realized FDR was 3.9-7.4% at 3 vs 3, 4.6-5.7% at 6 vs 6 and, at 3'-seq-like depth, 5.4-8.1% at 2 vs 2. The inflation under unequal variability is therefore a low-depth problem. Calibration holds on average over genes, as for any empirical-Bayes test: genes more overdispersed than is typical reject up to about 8% of nulls at 0.05, and deep genes with little overdispersion are conservative. The nominal q-values are not a guarantee of realized FDR. Its significance applies to gene-level PAS usage only: it does not test individual PAS or mechanisms, and a gene that fails it loses its gene-level APA call. Diagnostics are in `details/three_seq_ql.tsv` (3'-seq) or `details/gene_ql.tsv` (direct RNA/IsoQuant). The long-read routes share the same raw-count inference kernel; end-to-end synthetic parity is not biological or protocol-specific calibration. At least two nonzero samples per condition are required per gene. Long-read data with only 2 vs 2 have particularly limited validation and power.

Use `run-3seq --gene-test moderated-dm` only for explicit exploratory comparisons with earlier versions. Its asymptotic test produced excess false positives in simulations. The opt-in `dm-permutation` route uses a different statistic and adds site and mechanism tests under exchangeability. Under QL-DM and APD permutation, canonical site and event p-values and FDRs are NA. Gene significance alone cannot establish independent mechanism significance. Compact `changed_mechanisms` and `primary_mechanism` report observed changes among gene candidates, using the configured mechanism effects and gene-wide weighted ranking; see [output semantics](docs/OUTPUT_SCHEMA.md).

### Current `run-3seq` boundaries

Protocol presets currently primarily encode **protocol-specific endpoint geometry**.

Protocol-specific UMI parsing and FASTA-based internal-priming filtering are not yet implemented.

Not every named protocol preset has been independently benchmarked. Assay-specific validation is therefore recommended when applying APAURA to a new protocol.

See:

[`docs/TUTORIAL_3SEQ.md`](docs/TUTORIAL_3SEQ.md)

---

## 2. Direct RNA / true 3'-end analysis

Use `run-direct` when aligned read ends represent true or direct transcript 3' ends.

Example:

```bash
apaura run-direct --samples samples.tsv --gtf annotation.gtf --control control --case treated --out direct_results
```

To preserve exact single-nucleotide cleavage coordinates:

```bash
apaura run-direct --samples samples.tsv --gtf annotation.gtf --control control --case treated --cluster-distance 0 --out direct_results
```

---

## 3. IsoQuant long-read analysis

APAURA can analyze IsoQuant corrected-read output.

Example sample sheet:

```text
sample	condition	isoquant_dir
CTL_1	control	/absolute/path/CTL_1_isoquant
CTL_2	control	/absolute/path/CTL_2_isoquant
TRT_1	treated	/absolute/path/TRT_1_isoquant
TRT_2	treated	/absolute/path/TRT_2_isoquant
```

Run:

```bash
apaura run-isoquant --samples isoquant_samples.tsv --gtf annotation.gtf --control control --case treated --out isoquant_results
```

---

## 4. Conventional short-read RNA-seq

Use `short-read` for conventional fragmented RNA-seq.

Example:

```bash
apaura short-read --samples samples.tsv --gtf annotation.gtf --control control --case treated --library reverse --out short_read_results
```

Valid library modes are:

```text
unstranded
forward
reverse
```

Short-read fragment ends are **not interpreted directly as cleavage sites**.

APAURA instead uses:

- transcript-aware annotation;
- CIGAR-aware coverage;
- annotated terminal PAS structure;
- terminal exon group usage;
- intronic termination evidence;
- TUTR, ALE, and IPA-specific models.

---

# Single-cell APA

APAURA provides a platform-agnostic single-cell APA workflow through:

```bash
apaura sc --help
```

The workflow is organized as:

```text
annotation or external PAS calls
              ↓
      gtf-sites / import-sites
              ↓
          merge-sites
              ↓
           quantify
              ↓
          reference
              ↓
           compare
              ↓
cell-context-aware APA results
```

| Command | Purpose |
|---|---|
| `sc gtf-sites` | Build a strand-aware candidate PAS catalog from GTF/GFF |
| `sc import-sites` | Import PAS calls generated externally |
| `sc merge-sites` | Merge PAS catalogs into a consensus reference |
| `sc quantify` | Assign single-cell molecules to PAS and perform UMI-aware quantification |
| `sc reference` | Build grouped PAS-usage reference tables |
| `sc compare` | Compare PAS usage between biological conditions |

## Biological replication principle

APAURA keeps **cellular resolution** separate from **biological replication**.

The hierarchy is:

```text
molecule
   ↓
cell
   ↓
cell group / cell type
   ↓
biological sample
   ↓
condition
```

Cells from the same biological sample are not treated as independent biological replicates.

For grouped analyses, PAS counts are summarized within biological sample before condition-level inference.

When adequate biological replication is unavailable, APAURA reports descriptive `OBSERVED_*` remodeling classes rather than treating cells as independent biological replicates.

---

## Build a PAS catalog

```bash
apaura sc gtf-sites --annotation annotation.gtf --out sites.tsv
```

The default clustering distance is 24 nt.

A custom value can be specified:

```bash
apaura sc gtf-sites --annotation annotation.gtf --cluster-bp 24 --out sites.tsv
```

Typical outputs include:

```text
sites.tsv
sites.site_architecture.tsv
sites.gene_architecture.tsv
sites.architecture_summary.tsv
```

Single-cell architecture classes include:

```text
SINGLE_PAS
TUTR
ALE
MIXED
UNRESOLVED
```

---

## Import external PAS calls

```bash
apaura sc import-sites --help
```

This permits experimentally derived or externally detected PAS catalogs to be incorporated into APAURA.

---

## Merge PAS catalogs

```bash
apaura sc merge-sites --help
```

Possible PAS sources include:

```text
annotation-derived transcript ends
+
3'-end sequencing
+
direct RNA sequencing
+
external APA callers
```

---

## Quantify PAS usage

Example:

```bash
apaura sc quantify --sites sites.tsv --alignment sample.bam --sample-id SAMPLE_1 --gene-tag GX --three-prime-by gene --site-window 50 --out SAMPLE_1.counts.tsv
```

The core count representation is:

```text
sample_id	barcode	site_id	count
```

For example:

```text
sample_id	barcode	site_id	count
SAMPLE_1	CELL001	GENE1_PAS1	1
SAMPLE_1	CELL001	GENE1_PAS2	3
SAMPLE_1	CELL002	GENE1_PAS1	2
```

Molecules are UMI-deduplicated before PAS counts are written.

---

## Build grouped reference tables

Example cell metadata:

```text
barcode	sample_id	cell_type
CELL001	SAMPLE_1	B_cell
CELL002	SAMPLE_1	B_cell
CELL003	SAMPLE_1	T_cell
```

Run:

```bash
apaura sc reference --sites sites.tsv --counts counts.tsv --cells cells.tsv --group-by cell_type --out reference_results
```

Multiple grouping variables can be used:

```bash
apaura sc reference --sites sites.tsv --counts counts.tsv --cells cells.tsv --group-by cell_type,cell_subtype --out reference_results
```

The conceptual aggregation is:

```text
sample × cell group × gene × PAS
```

---

## Compare biological conditions

Example biological sample table:

```text
sample_id	condition
CTRL_1	control
CTRL_2	control
TRT_1	treated
TRT_2	treated
```

Run:

```bash
apaura sc compare --sites sites.tsv --samples samples.tsv --counts counts.tsv --control control --treated treated --out comparison_results
```

Cell-context-aware comparison:

```bash
apaura sc compare --sites sites.tsv --samples samples.tsv --counts counts.tsv --cells cells.tsv --group-by cell_type --control control --treated treated --out comparison_results
```

Important options include:

```text
--min-sample-count
--min-condition-count
--min-delta
--min-jsd
--fdr
--distribution-permutations
--min-interaction
--no-interactions
```

### Single-cell comparison outputs

The result root contains `apa.tsv`, `apa_events.tsv`, `apa_sites.tsv`, `run_info.txt` and `details/`. Native usage, classification, architecture, specificity, interaction and matrix files are preserved under `details/`, with no duplicate root copies. For example, use `details/apaura_usage.tsv` for native statistical evidence.

### Single-cell remodeling metrics

APAURA summarizes:

```text
UTR index
    directional proximal ↔ distal movement

entropy
    concentration or dispersion of PAS usage

Jensen-Shannon divergence
    redistribution of the complete PAS-usage distribution

dominant PAS switch
    change in the most frequently used PAS
```

### Unreplicated classifications

Possible descriptive classes include:

```text
OBSERVED_SHORTENING
OBSERVED_LENGTHENING
OBSERVED_COMPLEX_SWITCH
NO_MAJOR_OBSERVED_SHIFT
LOW_COVERAGE
```

`OBSERVED_*` indicates that the classification describes observed samples and is not presented as replicate-supported population inference.

---

# RBP motif enrichment

APAURA can test sequence motifs around regulated PAS and ALE splice-acceptor regions.

Example:

```bash
apaura rbp-enrich --sites results/apa_sites.tsv --genes results/apa.tsv --fasta genome.fa --motifs rbp_motifs.meme --out rbp_results
```

RBP enrichment identifies **candidate regulatory associations**.

It does not by itself establish direct RBP binding or causality.

Typical outputs include:

```text
rbp.tsv
rbp_hits.tsv
rbp_profile.tsv
rbp_windows.tsv
rbp_run_info.txt
```

---

# Locus visualization

`plot-region` is APAURA's publication-oriented locus renderer.

It can operate using completed APAURA results or directly from BAM/SAM alignments and a GTF.

## Plot completed APAURA results

```bash
apaura plot-region --results results --gene HNRNPA2B1 --samples samples.tsv --gtf annotation.gtf --control U1_WT --case U1_MUT --library reverse --show-replicates --show-overview --format pdf --out plots/HNRNPA2B1
```

Depending on the analysis, figures may include:

- whole-gene coverage;
- terminal-region coverage;
- biological replicate tracks;
- tested PAS;
- ΔPAU;
- TUTR direction;
- IPA usage;
- ALE changes;
- terminal APA architecture;
- annotated terminal-exon structure.

## Standalone BAM/SAM + GTF visualization

A completed APAURA analysis is not required.

```bash
apaura plot-region --samples samples.tsv --gtf annotation.gtf --gene HNRNPA2B1 --control U1_WT --case U1_MUT --library reverse --show-replicates --show-overview --format pdf --out plots/HNRNPA2B1
```

Standalone mode does **not** perform differential APA testing.

Without completed APAURA results, formal ΔPAU, TUTR, ALE, IPA, and APA architecture calls are not inferred from the plot alone.

## Multiple genes

```bash
apaura plot-region --samples samples.tsv --gtf annotation.gtf --gene HNRNPA2B1,PLA2G12A,TMEM254 --control U1_WT --case U1_MUT --library reverse --show-overview --format pdf --out plots
```

Using a gene list:

```bash
apaura plot-region --samples samples.tsv --gtf annotation.gtf --genes-file genes.txt --control U1_WT --case U1_MUT --library reverse --out plots
```

## Genomic region

```bash
apaura plot-region --samples samples.tsv --gtf annotation.gtf --region chr7:26170000-26197000 --control U1_WT --case U1_MUT --library reverse --format pdf --out plots/chr7_region
```

### Optional plotting dependencies

`plot-region` additionally requires:

- `Rscript`;
- `samtools`;
- `ggplot2`;
- `dplyr`;
- `readr`;
- `stringr`;
- `purrr`;
- `tibble`;
- `patchwork`;
- `rtracklayer`;
- `GenomicRanges`.

Install R dependencies with:

```r
install.packages(c("ggplot2", "dplyr", "readr", "stringr", "purrr", "tibble", "patchwork"))

if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c("rtracklayer", "GenomicRanges"))
```

---

# Primary outputs

## Canonical APA output

APAURA analyses use a canonical output structure centered on:

```text
apa.tsv
apa_events.tsv
apa_sites.tsv
```

### `apa.tsv`

Gene-level APA summary containing overall architecture, direction, effect sizes, statistical evidence, and mechanism-level summaries.

### `apa_events.tsv`

Event-level TUTR, ALE, and IPA interpretation.

### `apa_sites.tsv`

PAS-level usage and differential evidence.

Additional detailed and diagnostic outputs may be written under:

```text
details/
```

---

## Direct RNA / 3'-end / IsoQuant supporting outputs

Depending on mode, supporting files can include:

```text
pas_all.bed
pas.bed
pas_counts.tsv
pau.tsv
apa_architecture.tsv
run_info.txt
```

See:

[`docs/OUTPUT_SCHEMA.md`](docs/OUTPUT_SCHEMA.md)

---

# Core quantities

For PAS `k` in gene `g`, sample `s`:

```text
PAU_gks = C_gks / Σ_j C_gjs
```

PAS-level differential usage is:

```text
delta_PAU = mean(PAU_case) - mean(PAU_control)
```

Within a TUTR-capable terminal branch, PAS are ordered proximal-to-distal in transcript orientation and assigned normalized positions `x_k`.

The weighted positional index is:

```text
TUTR_WPI = Σ_k PAU_k × x_k
```

Therefore:

```text
delta_tutr_wpi > 0 → distal movement / lengthening
delta_tutr_wpi < 0 → proximal movement / shortening
```

Usage redistribution can also be summarized using total-variation distance:

```text
TVD = 0.5 × Σ_k |PAU_case,k - PAU_control,k|
```

ALE and IPA are quantified independently so branch switching and intronic termination are not collapsed into a TUTR positional statistic.

---

# Statistical methods

APAURA uses mechanism-appropriate statistical models and effect-size summaries.

Methods include:

- gene-level QL-DM for replicated bulk PAS counts (provisional), biological-sample APD permutation as an alternative, and explicit experimental moderated DM for `run-3seq`
- exploratory beta-binomial likelihood-ratio diagnostics for replicated PAS-usage comparisons
- Fisher's exact testing only for genuine experimental 1-vs-1 designs;
- Benjamini-Hochberg multiple-testing correction;
- weighted positional indices for TUTR and ALE;
- total-variation distance;
- Jensen-Shannon divergence;
- weighted isotonic regression for short-read terminal-coverage deconvolution;
- tie-aware distributional statistics where appropriate.

Replicated designs lacking sufficient evaluable replicate support remain `not_tested` rather than being converted to a 1-vs-1 fallback test.

Statistical significance should be interpreted together with effect size and biological direction.

---

# `run-3seq` output contract

For replicated `run-3seq` analyses, the primary hierarchy is:

```text
apa.tsv
    gene-level APA summary

apa_events.tsv
    TUTR/ALE/IPA event interpretation

apa_sites.tsv
    PAS-level PAU and delta_PAU with statistical columns set to NA by default

details/three_seq_ql.tsv
    QL-DM diagnostics for replicated designs

details/gene_permutation.tsv
    APD permutation diagnostics when that route is selected
```

For evaluable multi-PAS genes, canonical `apa.tsv` reports:

```text
effect_size = APD
pvalue = selected gene test p-value (NA if ineligible)
fdr = BH-adjusted gene p-value
```

Use `apa_sites.tsv` to identify the individual PAS contributing to a gene-level compositional change.

---

# Testing and validation

Run Java unit tests with:

```bash
mvn test
```

Run the synthetic regression suite with:

```bash
bash tests/run_tests.sh
```

APAURA v1.0.0 includes synthetic regression coverage for:

- SAM and BAM reading;
- true 3'-end/direct-RNA analysis;
- protocol-aware `run-3seq`;
- IsoQuant input;
- short-read TUTR;
- ALE;
- IPA;
- mixed TUTR + ALE architecture;
- multi-mechanism TUTR + IPA changes;
- no-directional-shift cases;
- RBP motif enrichment;
- single-cell analysis;
- statistical utilities.

For the validated release:

```text
All APAURA v1.0.0 synthetic tests passed.
```

Synthetic tests verify implementation against constructed truth. They do not independently establish sensitivity, specificity, or calibration across every biological dataset or sequencing protocol.

Real-data benchmarking remains important.

---

# Current boundaries

APAURA v1.0.0 has several intentional boundaries:

- conventional fragmented RNA-seq endpoints are not treated as direct cleavage-site observations;
- short-read analysis is annotation-guided rather than a general de novo PAS breakpoint-discovery engine;
- `run-3seq` does not currently perform protocol-specific UMI parsing;
- `run-3seq` does not currently provide a complete FASTA-based internal-priming filtering framework;
- not every named 3'-end protocol preset has been independently benchmarked;
- standalone `plot-region` is a visualization mode and does not perform differential APA testing;
- standalone locus plotting requires GTF annotation to resolve transcript structure;
- RBP motif enrichment reports candidate sequence associations rather than direct binding or causality;
- the built-in sequential BAM reader implements the BAM fields required by APAURA rather than providing a complete random-access BAM API.

---

# Documentation

Detailed documentation is available in:

- [`docs/INSTALLATION.md`](docs/INSTALLATION.md)
- [`docs/QUICKSTART.md`](docs/QUICKSTART.md)
- [`docs/ALGORITHM.md`](docs/ALGORITHM.md)
- [`docs/ARCHITECTURE_MODEL.md`](docs/ARCHITECTURE_MODEL.md)
- [`docs/OUTPUT_SCHEMA.md`](docs/OUTPUT_SCHEMA.md)
- [`docs/STRANDEDNESS.md`](docs/STRANDEDNESS.md)
- [`docs/VALIDATION.md`](docs/VALIDATION.md)
- [`docs/TROUBLESHOOTING.md`](docs/TROUBLESHOOTING.md)
- [`docs/DEVELOPMENT.md`](docs/DEVELOPMENT.md)
- [`docs/TUTORIAL_3SEQ.md`](docs/TUTORIAL_3SEQ.md)
- [`docs/TUTORIAL_SHORT_READ.md`](docs/TUTORIAL_SHORT_READ.md)
- [`docs/TUTORIAL_DIRECT_RNA.md`](docs/TUTORIAL_DIRECT_RNA.md)
- [`docs/TUTORIAL_ISOQUANT.md`](docs/TUTORIAL_ISOQUANT.md)
- [`docs/TUTORIAL_PLOT_REGION.md`](docs/TUTORIAL_PLOT_REGION.md)
- [`docs/TUTORIAL_RBP_ENRICHMENT.md`](docs/TUTORIAL_RBP_ENRICHMENT.md)
- [`docs/TUTORIAL_BATCH_COMPARISONS.md`](docs/TUTORIAL_BATCH_COMPARISONS.md)
- [`docs/RELEASE_CHECKLIST.md`](docs/RELEASE_CHECKLIST.md)

---

# Citation

Print the citation with:

```bash
apaura citation
```

Please cite:

> **Boateng-Sarfo G, Niewold E, Sigor S, Wang L. APAURA: Alternative Polyadenylation Architecture, Usage, and Regulatory Analysis. Version 1.0.0, 2026.**

A machine-readable citation is provided in:

[`CITATION.cff`](CITATION.cff)

---

# License

APAURA source code on the current development branch is distributed under the **GNU General Public License v3.0 only (GPL-3.0-only)**.

You may use, study, modify, and redistribute APAURA under the terms of GPLv3. Distributed modified or derivative versions must comply with the GPLv3 source-code and licensing requirements.

See [`LICENSE`](LICENSE).

## Licensing history

The previously published **APAURA v0.10.1** release was originally distributed under the MIT License. Rights already granted under that release remain governed by those terms.

Current development and future distributions from this branch are licensed under **GPL-3.0-only**.

Copyright © 2026 George Boateng-Sarfo



## Statistical reporting update

APAURA v1.0.0 retains the three canonical TSV headers.
See [statistical methods](docs/STATISTICAL_METHODS.md) and
[experimental common DM](docs/experimental-common-dm.md).

For historical review records see [FINAL_REVIEW_LIMITATIONS.md](docs/history/FINAL_REVIEW_LIMITATIONS.md). Statistical calibration remains open; recovered-source licensing is resolved as documented in NOTICE.md.

### Statistical scope and limitations

The optional `--gene-test dm-permutation` reference route for direct RNA, IsoQuant and 3'-end sequencing uses label-blind pooled DM scores and sample-label permutations with separate gene, site and mechanism BH families. It requires exchangeable independent biological samples and has limited small-cohort resolution. It does not replace or certify the historical moderated DM LRT. Single-cell source comparison now uses a single JS distribution family; Welch and within-sample context/interaction contrasts are diagnostic only. See [statistical review limitations](docs/STATISTICAL_METHODS.md) before interpreting any p-values or FDRs. Short-read pseudo-count calibration and complete biological validation remain open.

### Optional QL-DM methods

In v1.0.0, `short-read --gene-test ql-dm` and
`sc compare --gene-test ql-dm` request provisional event-level and
biological-sample pseudobulk QL-DM inference, respectively. Short-read defaults
to moderated DM; single-cell comparison defaults to sample-label JS permutation.
Neither extension has established general FDR control; see the [statistical review](docs/STATISTICAL_METHODS.md)
for eligibility, output semantics and the limited calibration screen.

The [CLL 10-vs-10 calibration](benchmark/CLL_CALIBRATION.md) supports retaining moderated DM for short-read gene-level inference in that setting; event-level calibration remains limited. Both short-read methods report provisional nominal statistics.

## Final validation

The 21 December 2026 audit-corrected benchmark results and statistical scope are recorded in [benchmark/FINAL_VALIDATION.md](benchmark/FINAL_VALIDATION.md). Earlier review-era documents are preserved in [docs/history](docs/history/README.md).
