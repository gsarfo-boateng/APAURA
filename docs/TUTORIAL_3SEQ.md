# Tutorial: protocol-aware 3′-end sequencing with `run-3seq`

> **Review candidate:** Read [current methods and validation boundaries](REVIEW_CANDIDATE_DISTRIBUTION.md) and [statistical review](STATISTICAL_REVIEW_CANDIDATE.md) alongside this document. Historical examples and significance values are not newly validated scientific results; use commit-specific output metadata.


This tutorial describes the APAURA `run-3seq` workflow for aligned 3′-end sequencing datasets.

`run-3seq` is intended for protocols in which an aligned read endpoint represents or closely tracks a transcript cleavage/polyadenylation endpoint. Examples include 3SEQ, PAS-seq, PolyA-seq, 3′READS/3′READS+, PAT-seq, A-seq/A-seq2, SAPAS, QuantSeq, and related 3′-end-enriched assays.

The current implementation is protocol-aware without claiming that every published protocol has been independently validated. Protocol presets primarily control endpoint geometry. Protocol-specific UMI parsing and FASTA-based internal-priming filtering are planned separately.

## 1. Requirements

You need:

- APAURA v0.10.1 or later with `run-3seq`;
- aligned BAM or SAM files for each biological sample;
- a matching GTF/GTF.GZ annotation;
- at least two independent biological replicates in each group for sample-label permutation, subject to the resolution limits in section 7
- at least two retained PAS per gene for gene-level compositional testing.

Check the command:

```bash
java -jar APAURA.jar run-3seq --help
```

## 2. Sample sheet

Create a tab-separated `samples.tsv`:

```text
sample	condition	bam
WT_1	WT	/absolute/path/WT_1.bam
WT_2	WT	/absolute/path/WT_2.bam
KO_1	KO	/absolute/path/KO_1.bam
KO_2	KO	/absolute/path/KO_2.bam
```

Absolute paths are recommended.

## 3. Protocol preset

A conservative starting point is:

```text
generic
```

Current recognized names include:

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

The presence of a name does not imply that every chemistry-specific rule has been fully modeled or independently benchmarked.

Implemented endpoint behavior includes:

- `generic`: transcript-oriented 3′ alignment endpoint;
- `quantseq-rev`: alignment 5′ endpoint with strand flipping to recover the biological transcript end.

Not yet implemented:

- FASTA-based internal-priming filtering;
- protocol-specific UMI extraction/deduplication.

## 4. Run APAURA

```bash
java -jar APAURA.jar run-3seq --samples /absolute/path/samples.tsv --gtf /absolute/path/annotation.gtf --protocol generic --control WT --case KO --out /absolute/path/APAURA_3SEQ_WT_vs_KO
```

Useful options:

```text
--cluster-distance INT
--cluster-representative mode|median
--min-gene-reads INT
--min-site-reads INT
--min-pau FLOAT
--min-mapq INT
--keep-duplicates
--strand-mode MODE
--annotation-slop INT
--min-delta-pau FLOAT
--min-ale-switch FLOAT
--fdr FLOAT
--wpi-threshold FLOAT
--min-internal-exon-delta FLOAT
--min-ipa-delta FLOAT
--min-tutr-shift FLOAT
```

Current defaults include a PAS clustering distance of 20 nt, minimum pooled gene support of 10 reads per condition, minimum pooled PAS support of 5 reads, minimum pooled PAU of 0.01, minimum MAPQ of 10, and FDR threshold of 0.05.

## 5. Workflow

```text
aligned BAM/SAM
    ↓
protocol-aware endpoint extraction
    ↓
PAS clustering
    ↓
GTF annotation
    ↓
PAS counting by biological replicate
    ↓
PAU estimation
    ↓
TUTR / ALE / IPA architecture and mechanism analysis
    ↓
PAS-level differential usage
    ↓
gene-level QL-DM (replicated) or descriptive APD (unreplicated)
    ↓
canonical APAURA output
```

## 6. Poly(A)-site usage

```text
PAU_gks = C_gks / sum_j C_gjs
```

and:

```text
delta_PAU_k = mean(PAU_case,k) - mean(PAU_control,k)
```

Positive ΔPAU indicates increased usage in the case condition; negative ΔPAU indicates decreased usage.

## 7. Gene-level inference

The default for `run-3seq`, `run-direct` and `run-isoquant` is `--gene-test auto`: QL-DM when both selected conditions have at least two biological samples, otherwise the descriptive APD permutation route (gene p/FDR are NA). Method selection uses only the declared sample counts, not observed effect sizes or p-values. Explicit `--gene-test ql-dm` and `--gene-test permutation` override the default but still require at least two evaluable biological samples per condition for gene inference. No biological-replicate t-test or read-level fallback is substituted for an unreplicated design. QL-DM at 2 vs 2 has limited calibration and power; interpret its nominal FDR cautiously.

With `--gene-test permutation`, first normalize each biological sample over its retained PAS, then give the sample vectors equal weight within each condition. The statistic is the total variation distance (APD) between the two mean vectors. The test compares the observed APD with APDs obtained by reallocating whole samples to groups of the same sizes. APAURA applies Benjamini–Hochberg correction to all eligible genes in this comparison.

The null requires independent samples that are exchangeable across conditions. Pairing, batch effects and condition-dependent noise or depth can invalidate unrestricted permutations. Each tested gene needs at least two active PAS, at least two replicates per group, retained evidence in every selected sample and sufficient prefilter depth for every label allocation.

The smallest attainable exact p-value in a balanced design is `2 / choose(2n, n)`. At two or three samples per group this is 1/3 or 0.10 respectively. Neither design can reach 5% FDR with this symmetric test. Report APD, direction and coverage. A lack of calls at that resolution leaves biological differences unresolved. See `details/gene_permutation.tsv` for the tested family, eligibility, tail count and resolution.

`--gene-test ql-dm` in `run-3seq`, `run-direct` and `run-isoquant` is a provisional quasi-likelihood test of the whole PAS composition. It computes the Dirichlet-multinomial likelihood ratio at a common working precision, divides it by the gene's Pearson quasi-dispersion after empirical-Bayes squeezing towards a scaled-F prior estimated across genes (the limma/edgeR quasi-likelihood approach), and refers the ratio to F(K-1, d0 + d), with BH across tested genes. Unlike exact APD permutation it can reach FDR 0.05 with three samples per group. In simulation (`tests/validation/run_ql_check.sh`; batches of 2,000 genes, 20% true changes) with 50-300 reads per gene per sample, its null rejection rate at 0.05 was 4.0-5.8% at 3 vs 3 and 6 vs 6 and realized FDR was 3.4-4.3% with equal variability or unequal depth. When one condition was four times as overdispersed, realized FDR was 7.1% at 6 vs 6 but 14% +- 3% at 3 vs 3, and 34% +- 12% at 3 vs 3 when depth also differed (12-14 calls per batch). At 3'-seq-like depth (1,000-20,000 reads per gene per sample; scenarios `deep`, `deepdisp`, `deepboth`) realized FDR was 3.3-5.7% at 3 vs 3 and 6 vs 6 in every scenario, including unequal overdispersion, and 5.0-7.0% at 2 vs 2. With PAS compositions drawn from a logistic-normal rather than a Dirichlet-multinomial model (`lnorm`, `lnormdisp`, `lnormdeep`, `lnormdeepdisp`), realized FDR was 3.9-7.4% at 3 vs 3, 4.6-5.7% at 6 vs 6 and, at 3'-seq-like depth, 5.4-8.1% at 2 vs 2. The inflation under unequal variability is therefore a low-depth problem. Calibration holds on average over genes, as for any empirical-Bayes test: genes more overdispersed than is typical reject up to about 8% of nulls at 0.05, and deep genes with little overdispersion are conservative. The nominal q-values are not a guarantee of realized FDR. Its significance applies to gene-level PAS usage only: it does not test individual PAS or mechanisms, and a gene that fails it loses its gene-level APA call. Diagnostics are in `details/three_seq_ql.tsv` (3'-seq) or `details/gene_ql.tsv` (direct RNA/IsoQuant). The long-read routes share the same raw-count inference kernel; end-to-end synthetic parity is not biological or protocol-specific calibration. At least two nonzero samples per condition are required per gene. Long-read data with only 2 vs 2 have particularly limited validation and power.

Use `run-3seq --gene-test moderated-dm` only for explicit exploratory comparisons with earlier versions. Its asymptotic test produced excess false positives in simulations. The opt-in `dm-permutation` route uses a different statistic and adds site and mechanism tests under exchangeability. Under QL-DM and APD permutation, canonical site and event p-values and FDRs are NA. Gene significance alone cannot identify a specific mechanism.

## 8. Effect size and direction

The canonical gene-level effect size is APD:

```text
APD = 0.5 × sum_k |PAU_case,k - PAU_control,k|
```

APD is unsigned.

For tandem 3′ UTR APA:

```text
delta_WPI > 0   distal shift / lengthening
delta_WPI < 0   proximal shift / shortening
```

Minus-strand genes are handled in transcript orientation.

## 9. Output files

```text
apa.tsv
apa_events.tsv
apa_sites.tsv
details/apa_architecture.tsv
details/pas_all.bed
details/pas.bed
details/pas_counts.tsv
details/pau.tsv
run_info.txt
details/
```

The selected test writes its diagnostics here (see `gene_test` in `run_info.txt`).

```text
details/three_seq_ql.tsv    # QL-DM
details/gene_permutation.tsv  # APD permutation
```

### `apa.tsv`

Primary gene-level table:

```text
pvalue = sample-label permutation p-value for APD
fdr = BH-adjusted gene p-value
effect_size = APD
```

### `apa_sites.tsv`

This table contains PAS-level PAU and ΔPAU. Only the optional DM permutation route reports site p-values and FDRs here.

### `apa_events.tsv`

Mechanism/event table for TUTR, ALE, IPA, and supported combinations.

### Optional moderated DM diagnostics in `details/three_seq_dm.tsv`

```text
gene_id
n_sites
n_control_evaluable
n_case_evaluable
pvalue
fdr
converged
common_precision
status
```

## 10. Recommended interpretation

Start with the gene-level test in `apa.tsv`:

```text
fdr <= 0.05
effect_size >= --min-delta-pau
```

Then inspect:

- `effect_size` for magnitude;
- `apa_direction` for direction;
- `changed_mechanisms` and `primary_mechanism` (observed labels under gene-only inference; independent support under `dm-permutation`);
- `apa_sites.tsv` for individual PAS (site `pvalue`/`fdr` are `NA` unless `dm-permutation`);
- `apa_events.tsv` for mechanism-level detail;
- `details/apa_sites.tsv` and `details/apa.tsv` for the exploratory beta-binomial site test and the calls gated on it.

## 11. Current limitations

1. FASTA-based internal-priming filtering is not yet implemented.
2. Protocol-specific UMI extraction and UMI-aware deduplication are not yet implemented.
3. Not every protocol preset has been independently benchmarked.
4. `run-3seq` expects aligned BAM/SAM input, not FASTQ.
5. Moderated gene-level DM requires biological replication and at least two retained PAS.
6. Gene-level support applies to overall usage. Check the test and eligibility before interpreting specific sites.

## 12. Reproducibility

Preserve:

- APAURA version;
- exact command line;
- protocol preset;
- genome build;
- GTF release;
- sample sheet;
- filtering thresholds;
- `run_info.txt`;
- complete result directory.

## 13. Help

```bash
java -jar APAURA.jar run-3seq --help
```

See also:

```text
README.md
docs/ALGORITHM.md
docs/ARCHITECTURE_MODEL.md
docs/OUTPUT_SCHEMA.md
```
