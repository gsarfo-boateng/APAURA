# Quick start

> **Review candidate:** Read [current methods and validation boundaries](REVIEW_CANDIDATE_DISTRIBUTION.md) and [statistical review](STATISTICAL_REVIEW_CANDIDATE.md) alongside this document. Historical examples and significance values are not newly validated scientific results; use commit-specific output metadata.


## Short-read RNA-seq

```bash
apaura short-read \
  --samples samples.tsv \
  --gtf annotation.gtf \
  --control control \
  --case treated \
  --library reverse \
  --out results
```

## Direct RNA / true 3'-end

```bash
apaura run-direct \
  --samples samples.tsv \
  --gtf annotation.gtf \
  --control control \
  --case treated \
  --out direct_results
```

## IsoQuant

```bash
apaura run-isoquant \
  --samples isoquant_samples.tsv \
  --gtf annotation.gtf \
  --control control \
  --case treated \
  --out isoquant_results
```

## Plot one gene

```bash
apaura plot-region \
  --results results \
  --gene CD44 \
  --mode short-read \
  --samples samples.tsv \
  --gtf annotation.gtf \
  --control control \
  --case treated \
  --library reverse
```

## Plot many genes

```bash
apaura plot-region \
  --results results \
  --gene CD44,SF3B1,TIMP4,TCL1A \
  --mode short-read \
  --samples samples.tsv \
  --gtf annotation.gtf \
  --control control \
  --case treated \
  --library reverse \
  --format pdf
```

## RBP enrichment

```bash
apaura rbp-enrich \
  --sites results/apa_sites.tsv \
  --genes results/apa.tsv \
  --fasta genome.fa \
  --motifs rbp_motifs.meme \
  --out results/rbp
```

## Standalone locus visualization

A completed APAURA result directory is not required for coverage/annotation plotting:

```bash
apaura plot-region \
  --samples samples.tsv \
  --gtf annotation.gtf \
  --gene HNRNPA2B1 \
  --control control \
  --case treated \
  --library reverse \
  --show-overview \
  --format pdf \
  --out plots/HNRNPA2B1
```

Standalone mode visualizes BAM/SAM coverage and GTF-derived terminal structure. It does not perform differential APA testing and therefore does not make ΔPAU, TUTR, ALE, IPA, or formal APA-architecture calls without completed APAURA results.

See `docs/TUTORIAL_PLOT_REGION.md`.

## Protocol-aware 3′-end sequencing (`run-3seq`)

Prepare a tab-separated sample sheet:

```text
sample	condition	bam
WT_1	WT	/absolute/path/WT_1.bam
WT_2	WT	/absolute/path/WT_2.bam
KO_1	KO	/absolute/path/KO_1.bam
KO_2	KO	/absolute/path/KO_2.bam
```

Run:

```bash
java -jar APAURA.jar run-3seq \
  --samples /absolute/path/samples.tsv \
  --gtf /absolute/path/annotation.gtf \
  --protocol generic \
  --control WT \
  --case KO \
  --out /absolute/path/APAURA_3SEQ_WT_vs_KO
```

For reverse-oriented QuantSeq geometry:

```bash
java -jar APAURA.jar run-3seq \
  --samples /absolute/path/samples.tsv \
  --gtf /absolute/path/annotation.gtf \
  --protocol quantseq-rev \
  --control WT \
  --case KO \
  --out /absolute/path/APAURA_QuantSeq_WT_vs_KO
```

Primary outputs:

```text
apa.tsv
apa_events.tsv
apa_sites.tsv
details/gene_permutation.tsv
```

Use `apa.tsv` for gene APD and QL-DM p/FDR in replicated designs (at least two biological samples per condition). For an unreplicated design the default APD permutation route retains effects with NA gene p/FDR. Explicit APD permutation remains available; its exact p-values cannot reach 0.05 in balanced 2v2 or 3v3 designs. QL-DM is provisional, with limited 2v2 validation and potential FDR inflation under unequal dispersion. The default reports site usage and effects with unavailable site and event p-values.

See `docs/TUTORIAL_3SEQ.md` for the full tutorial.

Current boundaries: protocol-specific UMI parsing and FASTA-based internal-priming filtering are not yet implemented.
