# APAURA 0.10.1 statistical review candidate (historical development record)

> Historical record for earlier builds. APAURA v1.0.0 uses QL-DM for replicated bulk comparisons and APD permutation for descriptive unreplicated comparisons. Earlier releases retain their historical defaults. See [the updated algorithm](../ALGORITHM.md) for scope and eligibility.


Base: uploaded consolidated source snapshot from commit 086f5e3. This is a single review candidate, not a released replacement. The previous corrected source backend remains the default and the existing historical embedded binaries remain available. The new wrapper and statistics are different from earlier releases; retain the old complete APAURA JAR when byte-for-byte historical reproduction is required.

## Scope and decisions

* The moderated DM LRT (now the explicit, experimental `run-3seq --gene-test moderated-dm`) and legacy BB fits are retained with explicit provisional status; the earlier candidate defaulted to biological-sample APD permutation. Their original calibration problem is not solved by renaming them or by passing software tests.
* `--gene-test ql-dm` for the three count-based bulk modes is a provisional quasi-likelihood DM F test (common working precision, Pearson quasi-dispersion squeezed by a limma-style scaled-F prior, F reference distribution). Simulation results and its unequal-dispersion limitation are in `benchmark/LIMITATIONS.md`, item 1. It is gene-level only and is selected by default when both conditions contain at least two biological samples. At 2 vs 2 validation and power remain limited; 1 vs 1 has no gene p/FDR. Synthetic integration tests check identical statistics for identical retained counts across all three modes; long-read biological calibration remains pending.
* `--gene-test dm-permutation` is an explicit reference route for `run-direct`, `run-isoquant`, and `run-3seq`. It is **not** the original expression-trended moderated DM LRT. It uses a DM likelihood score calibrated by sample-label randomization, requiring exchangeable independent biological-sample vectors. No patient blocking, unequal-condition dispersion validity, or depth-conditional inference guarantee is asserted.
* One pooled gene precision is estimated from the retained counts plus the pooled unretained remainder (when present), without group labels or information from other genes. A fixed log2 precision grid (20 * 2^k, k=-6,...,10) and weak quadratic penalty k^2/18 are tuning choices for the randomization statistic, **not** independently calibrated biological dispersion estimates or the previous moderation procedure. Null-fit DM scores are projected onto the simplex tangent space and standardized using pooled samples. This tuning is invariant under sample-label permutations. The same underlying gene precision is used for marginal two-category BB scores; conditional compositions use the corresponding fitted alpha mass. This does not validate the asymptotic BB LRT.
* Exact enumeration of all label allocations up to 20,000; otherwise 9,999 draws and plus-one p. Balanced symmetric statistics have minimum exact p=2/C(2n,n). In particular 2v2 and 3v3 have no possibility of raw p<=0.05. The method is not a power substitute for a calibrated model-based small-sample test. MC resolution also limits genome-wide discoveries.
* The gene hypothesis uses the full retained-PAS composition; PAS hypotheses use prefilter gene depth, as in existing site PAU. All selected samples must have count evidence. For the inherited condition-specific depth filter, the sum of the smallest group-size number of depths must meet the filter under every allocation. Ineligible tests are NA, with no fallback to an asymptotic test. BH (formerly BY) is applied separately over eligible gene, PAS and gene-mechanism hypothesis families. BH assumes positive regression dependence within a family, the usual genomics convention; neither BH nor BY repairs invalid individual p-values or gives selected cross-family subsets their own FDR guarantee.
* Mechanism tests in the new reference route: TUTR conditional branch compositions with Bonferroni across all planned multi-PAS branches (untestable branches still consume multiplicity); ALE conditional terminal-branch counts; IPA and internal-exon counts vs other retained PAS. Unresolved terminal structure does not provide a terminal mechanism test. The main event p/q is no longer the minimum site p/q in this route. Mechanism-specific effect metrics and directions are unchanged. The gene FDR/APD and mechanism FDR/effect calls are separate. Legacy modes retain the historical site-derived semantics, explicitly provisional.
* Single-cell comparison source engine uses one JS distribution test for all eligible genes (including two PAS), with BH per group (formerly BY). Welch p remains a diagnostic, not a second discovery route. All selected samples must meet sample evidence; the minimum possible condition depth must pass the filter for every allocation. Resolution-limited tests retain their exact p in details, with no canonical formal evidence; pooled/unreplicated tests remain descriptive. Context and interaction Welch contrasts remain reported but are diagnostic only (q=NA). This intentionally changes small-sample SC significance calls. Architecture and effect output retained; unresolved or mixed architecture does not acquire invented events.
* Log-space chi-square tail and BH are implemented. Long-read/3'-seq DM and BB diagnostic tables now retain natural log p/q even below ordinary floating-point underflow. Legacy probability columns can still underflow, and not all short-read or Fisher output paths use log probabilities. The full numerical-output gate therefore stays open.
* Short-read coverage pseudo-count inference still needs an independently justified sampling model/calibration. The metadata labels it provisional; this candidate does not change its quantification or claim that its p-values are now calibrated.

## Validation performed in the source workspace

All production Java sources compiled with the project's official full-source javac/JAR fallback (JDK 21, Java 8 target); the original full shell synthetic suite passed. The additional `tests/run_statistical_closure.sh` suite passed on direct, IsoQuant, 3'-seq, architecture and replicated single-cell cases. All 20 exact allocations for a fixed 3v3 count matrix satisfied the super-uniform rank check. Extreme chi-square log tails and log BH preserved ordering. A fresh fixed-seed 300-null/300-alternative-per-scenario smoke test is included; this is not genome-wide FDR validation. In the 6v6 matched-design null, raw rejection was 17/300; unequal condition depth 18/300; unequal dispersion 34/300. The last two scenarios are stress tests outside the exchangeability assumption. No claim of generalized DM/BB calibration is made. Maven and GraalVM native-image were unavailable in this workspace; the complete Maven/JUnit and native suites must be run on the Mac using the included script. No real biological data were available in the source archive.

## Review gate status

- Deterministic input/pipeline repairs and earlier Mac native integration: retained; complete updated native build still required.
- Single-cell Welch/JS union: corrected in source comparison/canonical path; synthetic validation passed. Exchangeability and context/interaction calibration remain scientific constraints.
- Moderate DM and marginal BB asymptotic calibration: OPEN. Exchangeable score reference available only when explicitly selected. Unequal-dispersion stress rejection demonstrates why this cannot replace a general model-based test.
- Mechanism inference: independent hypotheses implemented for `dm-permutation`; historical and short-read routes still provisional. Genome-wide calibration and biological validation OPEN.
- Log p/BH: improved in DM/BB raw-count paths; full legacy output coverage OPEN.
- Short-read sampling model: OPEN.
- Native plotting, Linux/other platforms, remote CI, protocol chemistry, complete benchmark reanalysis: OPEN. Recovered sc3UTR source licensing/copyright: resolved (NOTICE.md).
- Historical review-candidate publication was blocked at that checkpoint. This is not the final v1.0.0 software release decision; the scientific limitations remain applicable.

Do not regenerate manuscript results or publish this candidate as a calibrated release. The verification script archives the exact source, tests, JVM/native outputs and checksums. Biological benchmark inputs are not included; the existing results are untouched.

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

The [final CLL short-read calibration](../../benchmark/CLL_CALIBRATION.md) supports retaining moderated DM as default. The optional single-cell QL-DM remains provisional.
