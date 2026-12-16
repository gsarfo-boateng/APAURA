# APAURA 0.10.1 — review candidate distribution

This is development source incorporating the independent-review repairs through checkpoint `8de3015` (the Phase 4 consistency repairs, the moderated DM bootstrap validation kernel and the round 5 review fixes), plus documentation and build-only packaging. The internal version is intentionally unchanged; identify each package by its full source commit in `BUILD_INFO.txt` and SHA-256. It is not the published `v0.10.1` artifact. Keep that historical tag and all its assets immutable.

## Current behavior

- Direct RNA and IsoQuant: biological-sample APD permutation is the provisional default; `--gene-test ks` reports pooled ECDF effects descriptively with no pooled p/FDR; `common-dm` remains experimental.
- Dedicated 3'-end sequencing: the moderated DM LRT (`--gene-test moderated-dm`, the default) remains provisional; in a 3 vs 3 simulation it was liberal, with a realized FDR of 12–31% at a nominal 5% (see [limitations](../benchmark/LIMITATIONS.md), item 1). `--gene-test dm-permutation` in direct RNA, IsoQuant and 3'-seq is a separate opt-in exchangeability-based DM-score reference with separate BH-adjusted gene, PAS and mechanism families. It does not certify the old LRT or the beta-binomial LRT. See [statistical review](STATISTICAL_REVIEW_CANDIDATE.md).
- Canonical tables (direct RNA, IsoQuant, 3'-seq): with every gene test except `dm-permutation`, the beta-binomial site LRT and the mechanism calls gated on it are reported only under `details/`; see [output schema](OUTPUT_SCHEMA.md).
- `ModeratedDmBootstrap`, a condition-specific DM parametric bootstrap, is a validation kernel only; no command uses it. In simulation it is calibrated from three replicates per condition (`tests/validation/`), and it requires three per condition unless validation code asks for two. With 199 draws its p-values cannot fall below 0.005, so it supports calibration checks, not genome-wide BH discovery.
- Single cell: the corrected source engine is the default in both JVM and native execution. Secondary/supplementary records, ambiguous multi-gene tags and undefined molecular identifiers are rejected as documented. The legacy PAS-specific UMI deduplication policy remains the default; `--umi-conflict-policy discard` is experimental. The source comparison uses one JS distribution family with exact enumeration of up to 20,000 assignments; Welch and context/interaction statistics are diagnostics, not independent discovery routes. Small-sample resolution-limited evidence is explicitly identified. Historical embedded reproduction is JVM-only and does not contain the corrected quantifier; use the entire old JAR for exact historical output reproduction.
- Short-read coverage-derived inference, default asymptotic DM/BB and legacy mechanism significance remain provisional. The DM and beta-binomial likelihoods assume read counts; coverage-derived pseudo-counts do not follow them, so short-read p-values are not calibrated. Do not interpret synthetic regression success as scientific calibration or universal FDR control. Native plotting requires R and its dependencies; BAM/CRAM and paired-read processing require samtools.

## Validation and release boundary

The author-reported full Maven, JVM and macOS native synthetic tests and selected table parity passed at checkpoint `971bf0a`; for later checkpoints, including `8de3015`, use the build-only and release workflows' logs. The build-only workflow repeats these tests on all four intended native targets and records the exact checkout, logs and checksums. It never creates a GitHub Release or a tag. Linux, Intel Mac, native plotting, full biological benchmark reanalysis, unequal-dispersion inference, genome-wide FDR/power, short-read sampling and protocol chemistry remain open until independently verified. Recovered-source copyright and redistribution: resolved on 2026-12-15. sc3UTR is the author's sole work and is distributed under GPL-3.0-only; see [NOTICE](../NOTICE.md). No manuscript claims have been updated.

Build locally (GraalVM JDK 21, Maven, Python 3, samtools):

```bash
bash scripts/package_review_candidate.sh /absolute/path/outside/checkout
```

The existing public release is historical. Do not move `v0.10.1`, delete assets, or use `gh release upload --clobber`. A future stable release must have its own unambiguous identifier and documented scientific and licensing sign-off. `v0.10.1-r2` is a GitHub Release of this review candidate, with the same internal version and its own tag; the open gates above still apply to it.
