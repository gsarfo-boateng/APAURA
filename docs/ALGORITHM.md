# Algorithm overview

> **Review candidate:** Read [current methods and validation boundaries](REVIEW_CANDIDATE_DISTRIBUTION.md) and [statistical review](STATISTICAL_REVIEW_CANDIDATE.md) alongside this document. Historical examples and significance values are not newly validated scientific results; use commit-specific output metadata.


APAURA uses a common conceptual hierarchy:

```text
PAS -> PAU -> APA architecture -> differential APA -> candidate regulators
```

The evidence model depends on sequencing technology.

## Annotation and terminal families

APAURA loads transcript models from the GTF and organizes terminal structures in transcript orientation. Redundant/overlapping terminal annotations are reconciled into terminal families before quantification.

## Short-read evidence

Conventional fragmented RNA-seq does not provide direct cleavage evidence. APAURA therefore uses CIGAR-aware coverage/evidence across annotated terminal structures and annotated PAS groups rather than interpreting ordinary aligned read ends as cleavage sites.

### Fragment-aware conventional short-read evidence (audit candidate)

For paired-end SAM/BAM inputs the short-read pipeline uses `samtools collate` (standard mode, not fast mode) to group records by QNAME in a private temporary directory. SAMtools must be available on PATH for paired-end short-read runs; single-end runs need no SAMtools. Temporary data use the Java temporary directory (`-Djava.io.tmpdir=...` before `-jar` can select another filesystem). Input files are never modified. Paired-end and single-end primary records must not be mixed in one input; QNAME must uniquely identify a template in each sample. Duplicate primary mate records in one QNAME group are rejected, including ambiguous collisions across read groups. Secondary and supplementary records are excluded.

Coverage is the union of usable aligned mate blocks, never the entire insert. An overlapping fragment contributes each genomic base at most once and each common segment or IPA evidence window at most once; both mates can contribute distinct observed bases. ALE support is collected across both usable mates, and a fragment supporting multiple branches of one event is not assigned to a branch. Junction evidence is evaluated on each actual alignment separately, not on the gap between mates. A fragment with one usable mate can contribute that mate; a fragment with two usable mates on different references or conflicting inferred transcript strands is excluded. Same-reference discordant orientation in unstranded libraries is not further filtered by insert geometry. Existing output columns ending in `reads` retain their names but count fragments in conventional short-read analysis. Novel-PAS coverage uses the same fragment union. `run_info.txt` records these semantics. This correction does not validate the coverage-derived pseudo-count sampling model or fix CIGAR junction classification; those require separate audits. Paired-end SAMtools collation needs temporary disk space and is repeated if novel discovery and quantification both run.

## Direct/true 3'-end evidence

When transcript-oriented aligned 3' ends are biologically meaningful, endpoint evidence can be extracted directly and nearby sites can be clustered.

The audit candidate uses `pooled_peak_radius_v1` for `run-direct`, `run-isoquant` and `run-3seq`. Endpoints are pooled across samples and separated by chromosome and strand. Within each connected component, coordinates are ranked by decreasing pooled read count (ties: increasing genomic coordinate). A coordinate becomes a peak anchor if it is farther than `--cluster-distance` from every previously selected anchor. After all anchors have been selected, each observed coordinate is assigned to the nearest anchor (ties: smaller genomic coordinate). Sample counts are conserved at clustering. The existing mode or weighted-median representative option is applied within each partition; the representative may differ from the anchor when median is selected.

`--cluster-distance` now denotes an inclusive radius in nucleotides; the difference between the largest and smallest observed coordinates of a cluster cannot exceed twice this radius. The half-open cluster bounds in `details/pas.bed` give the covered span as `cluster_end - cluster_start` (maximum `2 * radius + 1` bases). `run_info.txt` records the strategy and maximum coordinate span. Radius zero keeps different coordinates separate. This is a deterministic bounded-clustering candidate, not a validated universal cleavage peak caller. Low-support isolated or bridging coordinates can still form separate candidate clusters; downstream count/usage filters remain in place. Sites closer than the radius can merge, unequal depth can affect anchor selection, and broad biological cleavage distributions can split. Compare sensitivity to radius and truth sets before release. The historical v0.10.1 JAR remains the reference for the original single-linkage procedure. Short-read novel-PAS clustering and the single-cell engine are unchanged.

### Strand and annotation diagnostics (audit candidate)

`run-direct`, `run-isoquant` and `run-3seq` accept `alignment`, `flip`, `plus`, and `minus`; the legacy alias `auto` means `alignment`, not automatic inference. All named 3-prime sequencing presets except `quantseq-rev` currently use the generic transcript-oriented endpoint geometry. `quantseq-rev` uses the physical alignment 5-prime end and a preset strand flip. A user-requested flip changes the generic endpoint and strand, but changes only the reported strand for the physical 5-prime mode. Protocol names do not establish the correct orientation after preprocessing; verify the chemistry and the sequenced mate. Internal-priming recommendations and preset default clustering distances are advisory metadata, not additional filtering. Paired-end 3-prime protocol mate selection, UMIs and internal priming require separate validation.

For each sample, the endpoint pipeline reports retained evidence, counts on annotated chromosome names, and read-weighted assignment of pooled PAS clusters before PAS filtering. Nonempty endpoint inputs sharing no chromosome names with the GTF are rejected. Partial chromosome mismatch, zero retained endpoints and assignment below 20% are reported as warnings. These are diagnostic heuristics, not inference about the cause of low assignment. No automatic chromosome renaming or strand flipping is performed.

Short-read quantification reports the number of usable fragments that overlap TUTR, IPA or ALE exonic target windows exclusively on the requested strand, exclusively opposite, or both. The fraction matching among the exclusive categories is diagnostic only (junction-only ALE evidence and ambiguous overlaps are excluded); concordance is unavailable for unstranded libraries. Concordance below 20% or near 50% (40–60%, with at least 20 exclusive fragments for the latter) triggers a warning for a stranded library. No overlap with nonempty target windows also triggers a warning; this is not equivalent to zero shared genome-wide chromosome names. The diagnostic does not modify counts or choose strandedness. Empty short-read transcript annotations are rejected. These messages are printed to stderr; retain the full run log.

### Command-line validation (audit candidate)

The Java commands `ends`, `run-direct`, `run-isoquant`, `run-3seq`, `short-read` (alias `run-short`), `rbp-enrich`, `plot-region`, `version` and `citation` validate option names and whether options require values. Unknown or repeated options, unexpected positional arguments, missing or blank values, and non-boolean flag values are rejected before analysis. Value options may use `--key value` or `--key=value`; flags accept bare `--flag` or explicit `true`/`false`. Java double-valued options parsed through `Args.getDouble` reject NaN and infinity. The legacy `--min-architecture-shift` alias remains accepted. This does not yet enforce every biological parameter range or mutually exclusive option combination. `sc` retains raw argument forwarding to its bundled engines; their CLI validation requires a separate source audit. Help retains its existing early-exit behavior.

## PAU

```text
PAU_gks = C_gks / sum_j C_gjs
```

```text
delta_PAU_k = mean(PAU_case,k) - mean(PAU_control,k)
```

## WPI

Sites are ordered proximal-to-distal in transcript orientation and mapped to normalized positions `x_k` from 0 to 1:

```text
WPI = sum_k PAU_k * x_k
```

```text
delta_WPI = WPI_case - WPI_control
```

```text
delta_WPI > 0 -> distal movement
delta_WPI < 0 -> proximal movement
```

## APD

```text
APD = 0.5 * sum_k |PAU_case,k - PAU_control,k|
```

APD is unsigned and captures overall redistribution. A group can have substantial APD while `delta_WPI` is near zero.

## Replicate-aware short-read statistics

APAURA separates observed effect from inferential support.

For replicated experiments:

1. count total biological replicates;
2. count replicates with any evidence;
3. count informative replicates;
4. require the configured minimum informative support;
5. use beta-binomial testing when supported;
6. do not rescue sparse replicated events with pooled Fisher testing.

Genuine 1-vs-1 experiments can use Fisher's exact test.

BH correction is applied over finite tested p-values.

Statuses include:

```text
ok
insufficient_replicate_support
insufficient_evidence
```

## IPA

```text
delta_ipa_usage = case_ipa_usage - control_ipa_usage
```

Positive values indicate relative IPA gain in the case condition; negative values indicate loss.

## RBP enrichment

APAURA extracts defined sequence windows around regulated features and scores supplied motifs against foreground/background sequence sets. These outputs are candidate regulatory associations, not direct binding evidence.

## Bulk PAS composition and sample-label inference

The default for `run-3seq`, `run-direct` and `run-isoquant` is `--gene-test auto`: QL-DM when both selected conditions have at least two biological samples, otherwise the descriptive APD permutation route (gene p/FDR are NA). Method selection uses only the declared sample counts, not observed effect sizes or p-values. Explicit `--gene-test ql-dm` and `--gene-test permutation` override the default but still require at least two evaluable biological samples per condition for gene inference. No biological-replicate t-test or read-level fallback is substituted for an unreplicated design. QL-DM at 2 vs 2 has limited calibration and power; interpret its nominal FDR cautiously.

With `--gene-test permutation`, first normalize each biological sample over its retained PAS, then give the sample vectors equal weight within each condition. The statistic is the total variation distance (APD) between the two mean vectors. The test compares the observed APD with APDs obtained by reallocating whole samples to groups of the same sizes. APAURA applies Benjamini–Hochberg correction to all eligible genes in this comparison.

The null requires independent samples that are exchangeable across conditions. Pairing, batch effects and condition-dependent noise or depth can invalidate unrestricted permutations. Each tested gene needs at least two active PAS, at least two replicates per group, retained evidence in every selected sample and sufficient prefilter depth for every label allocation.

The smallest attainable exact p-value in a balanced design is `2 / choose(2n, n)`. At two or three samples per group this is 1/3 or 0.10 respectively. Neither design can reach 5% FDR with this symmetric test. Report APD, direction and coverage. A lack of calls at that resolution leaves biological differences unresolved. See `details/gene_permutation.tsv` for the tested family, eligibility, tail count and resolution.

`--gene-test ql-dm` in `run-3seq`, `run-direct` and `run-isoquant` is a provisional quasi-likelihood test of the whole PAS composition. It computes the Dirichlet-multinomial likelihood ratio at a common working precision, divides it by the gene's Pearson quasi-dispersion after empirical-Bayes squeezing towards a scaled-F prior estimated across genes (the limma/edgeR quasi-likelihood approach), and refers the ratio to F(K-1, d0 + d), with BH across tested genes. Unlike exact APD permutation it can reach FDR 0.05 with three samples per group. In simulation (`tests/validation/run_ql_check.sh`; batches of 2,000 genes, 20% true changes) with 50-300 reads per gene per sample, its null rejection rate at 0.05 was 4.0-5.8% at 3 vs 3 and 6 vs 6 and realized FDR was 3.4-4.3% with equal variability or unequal depth. When one condition was four times as overdispersed, realized FDR was 7.1% at 6 vs 6 but 14% +- 3% at 3 vs 3, and 34% +- 12% at 3 vs 3 when depth also differed (12-14 calls per batch). At 3'-seq-like depth (1,000-20,000 reads per gene per sample; scenarios `deep`, `deepdisp`, `deepboth`) realized FDR was 3.3-5.7% at 3 vs 3 and 6 vs 6 in every scenario, including unequal overdispersion, and 5.0-7.0% at 2 vs 2. With PAS compositions drawn from a logistic-normal rather than a Dirichlet-multinomial model (`lnorm`, `lnormdisp`, `lnormdeep`, `lnormdeepdisp`), realized FDR was 3.9-7.4% at 3 vs 3, 4.6-5.7% at 6 vs 6 and, at 3'-seq-like depth, 5.4-8.1% at 2 vs 2. The inflation under unequal variability is therefore a low-depth problem. Calibration holds on average over genes, as for any empirical-Bayes test: genes more overdispersed than is typical reject up to about 8% of nulls at 0.05, and deep genes with little overdispersion are conservative. The nominal q-values are not a guarantee of realized FDR. Its significance applies to gene-level PAS usage only: it does not test individual PAS or mechanisms, and a gene that fails it loses its gene-level APA call. Diagnostics are in `details/three_seq_ql.tsv` (3'-seq) or `details/gene_ql.tsv` (direct RNA/IsoQuant). The long-read routes share the same raw-count inference kernel; end-to-end synthetic parity is not biological or protocol-specific calibration. At least two nonzero samples per condition are required per gene. Long-read data with only 2 vs 2 have particularly limited validation and power.

Use `run-3seq --gene-test moderated-dm` only for explicit exploratory comparisons with earlier versions. Its asymptotic test produced excess false positives in simulations. The opt-in `dm-permutation` route uses a different statistic and adds site and mechanism tests under exchangeability. Under QL-DM and APD permutation, canonical site and event p-values and FDRs are NA. Gene significance is not independent mechanism significance. Observed compact labels require gene FDR/APD and mechanism effect thresholds; primary ranking uses common-mass gene-wide weighting (see [output schema](OUTPUT_SCHEMA.md)).

For direct RNA and IsoQuant, `--gene-test ks` is descriptive only. The explicit `common-dm` route uses an experimental common precision and showed excess false positives in simulations.

The reference permutation statistic is the total variation distance (APD) between condition means of per-biological-sample normalized retained PAS counts. Whole sample labels are permuted with fixed group sizes. All assignments are evaluated when there are <=20,000; otherwise 9,999 uniform random assignments are drawn with a reproducible per-gene seed and the plus-one p-value `(b+1)/(B+1)`. No reads are permuted. The test requires at least two samples per group, retained PAS evidence from every selected sample and at least two active sites. Because existing gene-depth filtering depends on the condition labels, the reference test further requires that the sum of the smallest `min(n_control,n_case)` prefilter gene totals reaches `--min-gene-reads`; thus the depth filter would pass under every assignment. The upstream pooled site/usage filters depend on pooled selected samples, not the allocation. Genes failing the invariant eligibility checks retain descriptive results but no permutation p/FDR. BH is applied over all finite eligible gene p-values, including those whose permutation resolution is limited. The diagnostics are in `details/gene_permutation.tsv`.

The exact calculation includes the observed assignment and ties. The Monte Carlo minimum is 0.0001. The gene candidate flag requires gene BH at or below the configured FDR threshold and APD at or above `--min-delta-pau`. The FDR of a subset selected by effect size is not guaranteed by BH on the entire family.

### Statistical audit status (v1.0.0; historical calibration studies)

The asymptotic DM and site beta-binomial models remain experimental. Simulations showed inflated FDR. A finite fit and a small
q-value do not establish calibrated biological inference. Permutation is a
reference for exchangeable sample-level compositions, not a universal test
of equal means. Legacy site-derived mechanism flags are exploratory, not
mechanism-level adjusted tests. WPI uses ordinal PAS ranks, not physical
nucleotide distances; differences in WPI cannot be interpreted as changes
in 3' UTR length in bases. BH excludes unavailable NaN values, rejects
invalid probabilities, and adjusts the finite tested family. This policy
is distinct from validation summaries that deliberately retain untested
hypotheses as nonrejections in the full simulated family. Very small
asymptotic tail probabilities can underflow; do not rank tied zeros as
quantitatively different evidence. Short-read pseudo-count likelihood and
single-cell inference remain separate calibration problems.
