# APAURA v1.0.0

First formal APAURA release. Alternative Polyadenylation Architecture, Usage, and Regulatory Analysis.

## Capabilities

- Protocol-aware 3′-end sequencing, direct RNA and IsoQuant corrected reads.
- Conventional short-read and source-backed single-cell APA analysis.
- PAS usage, gene-level distribution changes, architecture annotation (TUTR, ALE, IPA and mixed), locus plotting and RBP motif enrichment.

## Statistical reporting

- `run-3seq`, `run-direct` and `run-isoquant` use `--gene-test auto`: QL-DM when both selected conditions have at least two biological samples; otherwise descriptive APD permutation with NA gene p/FDR. Explicit method choices remain available, with eligibility checks. No unreplicated biological significance is inferred.
- QL-DM uses a shared working DM precision, empirical-Bayes quasi-dispersion moderation, an F reference distribution and BH gene-level adjustment. Default site/event p/FDR are NA; diagnostic and effect tables remain available. Single-cell inference uses sample-level JS permutation, not cells as independent replicates. Short-read coverage-derived statistics remain exploratory.
- The audited December 2026 GSE275154 (3v3) and GSE158985 (2v2) analyses reported 7,491 and 129 genes at nominal QL-DM q <= 0.05, respectively; 6,713 and 123 also met APD >= 0.10. Retained PAS count matrices were unchanged. See [final validation](https://github.com/gsarfo-boateng/APAURA/blob/v1.0.0/benchmark/FINAL_VALIDATION.md) and [limitations](https://github.com/gsarfo-boateng/APAURA/blob/v1.0.0/benchmark/LIMITATIONS.md). DEXSeq concordance is not ground truth.

- Short-read defaults to moderated DM and single-cell defaults to sample-label JS permutation; optional `--gene-test ql-dm` is available in both. Short-read gene-level calibration in the CLL 10-vs-10 semi-synthetic study gave mean FDP of 3.01–3.15% for moderated DM versus 7.12–8.11% for QL-DM; event-level calibration remains limited. See [the full report](https://github.com/gsarfo-boateng/APAURA/blob/v1.0.0/benchmark/CLL_CALIBRATION.md).
- Reporting-only revision: bulk gene candidates carry observed mechanism labels with usage-weighted primary ranking; site/event p/FDR stay NA in gene-only routes. Single-cell compare retains native diagnostics once under details and presents the same canonical result-root files as bulk. No statistical tests or default models changed.
- Compact short-read summaries keep the original 15 columns and select direction, mechanism and effect from consistent supported native events. Gene omnibus p/FDR are unchanged. Single-cell count-based pseudobulk support remains provisional; no cell-level pseudoreplication is used.

- Final audit correction: eligible zero-Pearson-dispersion QL-DM genes are tested using moderated dispersion and omitted from prior estimation. The earlier published v1.0.0 build is superseded; its source ref and original binary/checksum archive are preserved for provenance. The final build uses the audit-corrected kernel.

## Distribution

- Native macOS ARM64 and x86-64, Linux ARM64 and x86-64, Windows x86-64, and a portable Java JAR.
- Raw executables and platform archives, exact source commit and toolchain build information, SHA-256 checksums, license and notices.
- Native executables do not require Java for source-backed core commands. BAM/CRAM streams and paired-end short-read processing can require samtools; plotting requires R and its packages. Native plotting and external dependencies are not universally validated. Executables are not signed or notarized.
- The prior v0.10.1 development snapshots retain their own immutable source tags and assets.

See the [README](https://github.com/gsarfo-boateng/APAURA/blob/v1.0.0/README.md) for installation and the [citation metadata](https://github.com/gsarfo-boateng/APAURA/blob/v1.0.0/CITATION.cff).

**Citation:** Boateng-Sarfo G, Niewold E, Sigor S, Wang L. APAURA: Alternative Polyadenylation Architecture, Usage, and Regulatory Analysis. Version 1.0.0, 2026.

License: GPL-3.0-only.
