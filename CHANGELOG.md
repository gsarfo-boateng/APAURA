# Changelog

## [1.0.0]

### First formal release

- Final audit correction: test eligible zero-Pearson-dispersion genes using moderated dispersion; exclude zero dispersions from prior estimation. The audited bulk refresh preserves retained PAS counts and matches the independent replay. See [final benchmark validation](benchmark/FINAL_VALIDATION.md). Historical published v1.0.0 artifacts and source provenance are archived.

- `ql-dm`: genes whose replicates fit exactly (zero Pearson dispersion, e.g. a complete PAS switch, or identical replicates) are now tested instead of reported NA; they are excluded only from the empirical-Bayes prior estimate. Simulation scenarios at 3'-seq depth and with logistic-normal compositions added to `tests/validation/QlHeadToHead.java`; calibration text, runtime warnings and limitations updated to match.
- Include opt-in short-read event and single-cell pseudobulk QL-DM without changing their respective moderated DM and JS permutation defaults. Clarify single-cell support labels and compact short-read summary semantics without adding canonical columns. Archive the [CLL calibration](benchmark/CLL_CALIBRATION.md), including event-level limitations and the exact native statistical replay.

- Initial bulk inference implementation at source checkpoint b0f1828; finalized after the ac8d4a9 correction. Update the version, citation and cross-platform distribution; no change to statistical kernels. QL-DM is provisional, especially at 2 vs 2 and under unequal dispersion.
- Five native platforms and portable JAR; version/architecture checks, JVM and native integration tests, build provenance, checksums, GPL notices and draft publication after successful builds.

- `--gene-test ql-dm` in run-3seq, run-direct and run-isoquant: provisional quasi-likelihood Dirichlet-multinomial F test (empirical-Bayes Pearson quasi-dispersion, F reference distribution). Gene-level only; writes `details/three_seq_ql.tsv` (3'-seq) or `details/gene_ql.tsv` (long read); warns below three samples per condition. Default auto selects QL-DM when both selected conditions have at least two biological samples, APD permutation otherwise (NA gene p/FDR for unreplicated conditions). Explicit choices remain available. Synthetic balanced and unbalanced designs verify cross-mode parity and the selected method; author-reported GSE158985 concordance is in benchmark/LIMITATIONS.md. The 2v2 power and calibration and unequal-dispersion limitations remain. Short-read runtime explicitly warns about exploratory p/FDR. Simulation tools: `tests/validation/run_ql_check.sh`; comparison with external gene tables: `tests/validation/compare_gene_calls.py`.

- Canonical direct RNA, IsoQuant and 3'-seq tables no longer report the beta-binomial site LRT outside `--gene-test dm-permutation`: event/site `pvalue`/`fdr` are `NA`, with site tests kept under `details/`. Gene mechanism labels in gene-only routes describe observed usage in eligible candidates and are not independent mechanism significance.
- All permutation routes use Benjamini-Hochberg; single-cell Monte Carlo default raised to 9,999 draws.
- `apa_change` in `details/apa.tsv` and `details/apa_architecture.tsv` follows the gene test in every route (gene FDR <= threshold and APD >= `--min-delta-pau`); site-derived mechanism calls stay in `changed_mechanisms`. With two or three replicates per condition the permutation gene tests cannot reach FDR 0.05, so no gene is called.
- The `ModeratedDmBootstrap` validation kernel requires three replicates per condition unless validation code passes 2 explicitly; the head-to-head summary estimates realized FDR as the mean false-discovery proportion over batches, each method over its own testing family.
- Earlier review builds defaulted to biological-sample APD permutation in all three modes; `--gene-test moderated-dm` is an explicit experimental option with a warning. A warning reports when the design's smallest exact p-value exceeds the FDR threshold.
- Release builds add Windows x86-64 and a `BUILD_INFO.txt` in every archive; published as `v0.10.1-r3`.
- `run-3seq --gene-test moderated-dm|dm-permutation` named explicitly (`ks` kept as a deprecated alias); chi-square(1) p-values share the log-space tail used for q-values.
- `short-read --samtools FILE`; paired-end collation tests skip without samtools; release workflows install it; test runs no longer rewrite tracked example BAMs.
- Repaired annotation interval lookup, PAS clustering, sample identity, IsoQuant input handling, BGZF integrity, paired-fragment counting, strand/protocol checks and CLI validation.
- Retired formal pooled-read KS significance; use replicate-level APD permutation provisionally in direct RNA/IsoQuant, with common DM experimental.
- Corrected DM active-category degrees of freedom and boundary handling, improved finite-family adjustment and raw-count log-tail diagnostics.
- Added opt-in exchangeable DM-score reference with separate gene, PAS and conditional mechanism hypotheses and BH adjustment; asymptotic moderated DM/BB calibration and unequal-dispersion validity remain open.
- Recovered source-backed single-cell implementation; reject failed alignment streams, non-primary alignments, conflicting gene tags and undefined molecular identifiers; preserve BD and 10x compatibility and legacy UMI counting by default.
- Single-cell source engine is the JVM/native default; exact small-sample JS permutations and one primary testing family; Welch and interaction results diagnostic only.
- Expanded regression tests, canonical documentation and build-only four-platform workflows. Historical release tag and binaries are unchanged; published as `v0.10.1-r2` and `v0.10.1-r3`. Native plotting, cross-platform results, final biological benchmarks and scientific calibration remain open; recovered sc3UTR source licensing is resolved (sole author, GPL-3.0-only; see NOTICE.md).

See [review candidate distribution](docs/history/REVIEW_CANDIDATE_DISTRIBUTION.md) and [statistical limitations](docs/history/STATISTICAL_REVIEW_CANDIDATE.md).


### Statistical reporting update (version retained at 0.10.1)

- Expose long-read gene-level statistics independently of mechanism calls.
- Add experimental common-precision DM for direct RNA and IsoQuant.
- Clarify 3'-seq missingness, short-read omnibus and single-cell test selection.
- Preserve canonical headers; record statistical_reporting_revision=2.
- See docs/statistical-reporting.md for limitations.


### Added: protocol-aware 3′-end sequencing

- Added `run-3seq` for aligned 3′-end sequencing datasets with protocol-aware endpoint geometry.
- Added protocol presets for 3SEQ/PAS-seq/PolyA-seq/3′READS-family/PAT-seq/A-seq-family/SAPAS/QuantSeq and related assay names, with conservative preset semantics.
- Added replicated gene-level moderated Dirichlet-multinomial likelihood-ratio testing across retained PAS.
- Added BH-adjusted gene-level DM FDR and APD effect size to canonical `run-3seq` `apa.tsv`.
- Preserved PAS-level PAU, ΔPAU, and beta-binomial inference in `apa_sites.tsv`.
- Added `details/three_seq_dm.tsv` for gene-level DM diagnostics.
- Added synthetic validation for plus- and minus-strand TUTR redistribution, stable PAS usage, and single-PAS non-evaluability.
- Added `docs/TUTORIAL_3SEQ.md` and synchronized README/help documentation.
- Protocol-specific UMI parsing and FASTA-based internal-priming filtering remain deferred.

## [0.10.1] - 2026-10-06

- Added `SINGLE_PAS` and `UNRESOLVED` terminal-architecture states and reconciled terminal exon groups for long-read architecture assignment.
- Harmonized PAU, WPI, TVD/APD, and Jensen-Shannon usage summaries across bulk modalities and the integrated single-cell workflow.
- Restricted Fisher exact testing to genuine experimental 1-vs-1 designs; sparse replicated designs remain `not_tested` with `insufficient_replicate_support`.
- Enforced mechanism-specific significance support for TUTR, ALE, IPA, and internal-exon changes.
- Added real-data acceptance validation across short-read RNA-seq, IsoQuant, ONT direct RNA, and a PacBio statistical stress test, while retaining the existing single-cell cross-tool benchmark.


### Added

- Annotation-guided conventional short-read TUTR, ALE, mixed, and IPA analysis.
- Mechanism-specific APA direction reporting and multi-mechanism integration.
- RBP motif enrichment around PAS and ALE splice-acceptor windows.
- Publication-oriented `plot-region` command.
- Multi-gene, gene-file, region, whole-gene-overview, replicate-track, and strand-aware plotting.
- Standalone BAM/SAM + GTF locus visualization without a completed `--results` directory.
- Synthetic regression coverage for direct RNA, BAM/SAM, IsoQuant, short-read TUTR/ALE/IPA, mixed mechanisms, and RBP enrichment.

### Validation

- All APAURA v0.10.1 synthetic tests pass.
- Standalone plotting validated on a real HNRNPA2B1 short-read locus.

## Unreleased

### Plotting

- Strand-aware short-read locus coverage for forward/reverse paired-end libraries.
- Genomic x coordinates preserved for negative-strand genes.
- Optional negative-strand coverage mirroring as a display convention.
- Persistent `plot_normalization.tsv` cache.
- Multiple-gene plotting through comma-separated `--gene` and `--genes-file`.
- Condition-specific replicate faceting.
- Optional transcript-level gene models.

### Documentation

- Reworked README and tutorials.
- Added validation and release checklists.

## 0.10.1 - 2026

### Short-read APA

- Replicate-aware site testing.
- Minimum informative-replicate support.
- No pooled Fisher fallback for sparse replicated experiments.
- Fisher retained for genuine 1-vs-1 comparisons.
- Explicit `insufficient_replicate_support` and `insufficient_evidence` statuses.
- Separate observed and inferential APA direction.
- PAU/WPI SD fields.
- Compact default outputs with optional per-sample/diagnostic tables.

### IPA

- Replicate-support accounting in short-read IPA testing.
- Compact IPA event output with replicate-support fields.

### RBP

- Motif enrichment around regulated PAS and ALE splice acceptors.

### v1.0.0 reporting revision (mechanisms-layout-1)

- Populate observed mechanism labels in gene-only bulk routes without promoting site p-values.
- Consolidate single-cell comparison diagnostics under details; preserve all native tables and canonical numerical results.
- Record reporting provenance in run_info.txt.
