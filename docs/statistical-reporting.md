# Historical APAURA v0.10.1 statistical reporting update

> **Historical specification:** The text below records an earlier implementation, not the current default. The upcoming source uses provisional QL-DM for replicated bulk designs and the APD permutation route for unreplicated descriptive designs; pooled KS is descriptive only. Source-backed single-cell uses one JS family. The optional `dm-permutation` route and remaining limitations are documented in [the current statistical review](STATISTICAL_REVIEW_CANDIDATE.md).


The three canonical TSV headers remain 15/14/14 columns; single-cell adds group.
Physical schema version remains 1.0; run_info.txt records statistical_reporting_revision=2. Historical benchmark outputs are not overwritten.

- Direct RNA and IsoQuant: `--gene-test ks|common-dm` (CLI default `ks`).
  KS is an exploratory pooled discrete ECDF approximation. Common DM uses
  independent biological sample count vectors, an estimated common precision,
  moderated-fit eligibility and asymptotic likelihood-ratio inference. Missing
  DM results remain NA; no KS fallback. Gene candidate = gene FDR threshold
  plus APD threshold; no minimum site FDR required. Site-derived mechanism calls
  remain distinct from gene candidates.
- 3'-seq: existing moderated DM remains the gene test. APD and retained PAS
  count remain available when DM is unavailable; pvalue/fdr are NA.
- Short read: gene pvalue is the Bonferroni minimum of eligible replicated
  native event p-values (factor = all planned native events for the gene).
  BH includes all emitted genes; unavailable genes contribute p=1 internally
  and export NA. `effect_size` is the lowest raw-p eligible event effect,
  not whole-gene APD. `number_sites` is the annotation catalog PAS count.
  `details/gene_statistics.tsv` identifies the representative event.
  Native event/site tests and mechanism calls are retained. This omnibus
  depends on validity of component tests and their eligibility filters.
- Single cell: resolved two-PAS TUTR uses the existing replicated sample-WPI
  Welch test; multi-PAS TUTR and other gene architectures use the replicated
  sample-label permutation JS test. TUTR and one-to-one ALE events use the
  corresponding gene evidence when equivalent. No selection of the smallest
  q value, no pooled fallback. No invented events for
  Mixed/unresolved genes. Native harmonizer output remains in details.
  Exact permutation power is limited in small cohorts; Welch numerical
  edge cases and calibration are not addressed by this reporting change.
- All modes retain one pvalue and one fdr per canonical table. The hypotheses,
  effect sizes and adjustment families are documented per mode in run_info.txt.
  These values are not interchangeable across modalities. A gene-level
  significant result does not independently establish a significant mechanism.

Limitations: common-precision calibration is finite and model-dependent;
heterogeneous genes may have different overdispersion. Short-read and 3'-seq
DM calibration, and single-cell Welch edge cases, require further validation.
This release does not claim universal FDR control or cross-mode statistical
 equivalence. No paired designs or covariate adjustments are added.

The heterogeneous common-DM calibration screen did not pass. Common DM remains experimental and opt-in; pooled KS remains the exploratory long-read default.
