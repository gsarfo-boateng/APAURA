# Statistical methods and interpretation

APAURA v1.0.0 provides distinct statistical routes. The [algorithm](ALGORITHM.md)
describes their mathematical implementation and [limitations](../benchmark/LIMITATIONS.md)
documents the calibration evidence and assumptions. See [final validation](VALIDATION.md)
and the [real-data benchmark record](../benchmark/FINAL_VALIDATION.md).

- Count-based bulk (3'-end, direct RNA and IsoQuant): auto selects QL-DM for at
  least two biological samples per condition. Unreplicated designs retain
  descriptive effects, not formal biological inference. Mechanism labels in the
  default route are descriptive, not separately significant event tests.
- The optional APD and DM-score permutation routes require independent,
  exchangeable samples; exact resolution depends on the sample design.
- Short-read: moderated DM on coverage-derived evidence by default; nominal
  gene/event statistics and the optional QL-DM route remain exploratory. The
  CLL 10-vs-10 study is evidence for that design, not general calibration.
- Single-cell compare: JS sample-label permutation by default, using biological
  samples, not cells as replicates. Optional pseudobulk QL-DM is provisional.
  Interaction and Welch results remain diagnostics.

The final bulk QL-DM correction tests eligible genes with exactly zero Pearson
quasi-dispersion, including complete switches and identical usage; it excludes
these genes from the empirical-Bayes prior estimate and retains the moderated
positive dispersion for testing. The corrected gene testing family is used for
BH adjustment. Statistical assumptions and small-design limitations remain.

### Optional short-read and single-cell QL-DM methods


These opt-in methods are included in v1.0.0 without changing the short-read or
single-cell defaults. Their inclusion does not claim universal FDR control.

* `short-read --gene-test ql-dm` fits the common-working-precision QL-DM F test
  to the existing TUTR event pseudo-counts, ALE branch evidence and IPA
  specific/continuation evidence, separately by event family. The minimum
  informative biological samples per condition defaults to two for this
  option (three for the unchanged `moderated-dm` default). An explicit
  higher threshold is respected. No one-sample or pooled event fallback is
  used in the QL route. Site and branch diagnostics are unchanged at a fixed
  coverage/replicate threshold; their beta-binomial inference is provisional.
  The gene-level Bonferroni minimum over all planned events and BH over
  emitted genes are unchanged. `details/apa_events_full.tsv` identifies the
  actual event test, and `run_info.txt` records the selection.
* `sc compare --gene-test ql-dm` uses raw PAS UMI sums by biological sample
  and reported group (global or cell type), not cell-level tests. It fits
  common-precision QL-DM separately within each group; BH is also within each
  group. At least two informative samples per condition, all selected samples
  with positive counts meeting the per-sample cutoff, and the existing
  label-invariant minimum-condition-depth filter are required. Fit failures
  or ineligible genes have NA distribution p/q and canonical p/FDR; no
  pooled fallback. Welch and pooled statistics are descriptive diagnostics,
  and context/interaction statistics remain diagnostic. Default
  `--gene-test js-permutation` is unchanged. The QL route is source-backend
  only and has no block/paired-subject or covariate model.
* In single-cell usage tables, `formal_support=yes` on the explicitly
  selected QL route denotes **nominal model-based support**, not established
  FDR calibration. `evidence_status=provisional_ql_support` or
  `provisional_ql_not_significant` and the distribution-test identifier
  distinguish these results. Use the FDR and APD/observed direction together.
  Lack of support is not evidence of stability: a large effect without
  statistical support is labeled observed lengthening, shortening or
  redistribution, and small changes are labeled no major observed shift.
  Native observed replicated shifts are in `observed_replicated_events.tsv`,
  separate from unreplicated observations. Canonical `apa_direction`
  remains an observed-effect label when tested, and `not_tested` when
  inference is unavailable; it does not itself signify an FDR call.

Run the limited end-to-end calibration screen after building:

```bash
python3 tests/validation/check_ql_extensions.py --out /path/to/new/screen \
  --genes 180 --batches 2 --designs 2,3,6 -- java -jar target/APAURA.jar
```

The simulation generates single-end aligned fragments from annotated short
and long transcripts, alternative terminal branches and intronic
polyadenylation transcripts, plus independent sample-level PAS UMI counts.
It reports raw null rejection, power and realized false-discovery proportion
at BH 0.05 in equal-variability and unequal-depth/dispersion scenarios, with
one null-only single-cell group. It verifies raw quantification equality,
component method routing, BH families and suppression without replication.
It omits junction-spanning/paired fragments, alignment errors, alternative
cell compositions, donor correlations and complex architectures, and uses
a small number of genes and batches. It is a screen, not a universal
calibration certificate or a replacement for biological validation.

The [final CLL short-read calibration](../benchmark/CLL_CALIBRATION.md) supports retaining moderated DM as default. The optional single-cell QL-DM remains provisional.
