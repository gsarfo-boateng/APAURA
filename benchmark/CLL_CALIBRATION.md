# Short-read CLL calibration (v1.0.0)

## Design and provenance

The U1 mutant versus U1 WT conventional short-read comparison contains 10 biological
samples per condition. The two statistical methods used identical retained PAS
quantification, coverage, PAU, ALE and IPA evidence at the same filters (minimum
sample evidence 10, minimum informative replicates 3). Native statistical replay
matched 100,341 event and 30,268 gene records for each model, with zero mismatches
in tested status, p/q or calls within the replay verifier's numerical tolerance (absolute 1e-12 or relative 5e-5, whichever is larger).

The semi-synthetic experiment resampled independently within the WT and MUT
empirical evidence pools. Each pool supplied 20 batches of 10,000 emitted genes,
plus the proportionate native event-only context. Each simulated comparison had
10 vs 10 pseudo-samples and 20% assigned alternative genes; the injected effect
redistributed up to 20% of evidence from one event feature to another. The two methods
were compared on the same generated evidence, with separate native BH families
for ALE, IPA and TUTR and gene-level Bonferroni-minimum/BH aggregation. Raw null
rejection is calculated among tested nulls; power includes all assigned positives,
including those not eligible for testing. FDP is zero in a batch with no calls.
The mean FDP across batches estimates FDR for this simulation design. MCSE measures
Monte Carlo uncertainty across these batches, not biological sampling uncertainty.

## Results

| Source pool | Model | Scope | Mean calls | Null p ≤ 0.05 | Mean FDP | MCSE (percentage points) | Power |
|---|---|---|---:|---:|---:|---:|---:|
| U1_MUT | moderated-dm | ALE | 558.45 | 7.16% | 12.00% | 0.42 | 82.52% |
| U1_MUT | moderated-dm | IPA | 584.20 | 4.23% | 4.85% | 0.27 | 81.81% |
| U1_MUT | moderated-dm | TUTR | 568.05 | 6.79% | 12.92% | 0.33 | 68.18% |
| U1_MUT | moderated-dm | gene | 1525.65 | 6.61% | 3.01% | 0.10 | 73.99% |
| U1_MUT | ql-dm | ALE | 577.85 | 8.62% | 15.02% | 0.45 | 82.41% |
| U1_MUT | ql-dm | IPA | 746.95 | 9.46% | 24.51% | 0.43 | 82.97% |
| U1_MUT | ql-dm | TUTR | 638.80 | 10.41% | 24.92% | 0.30 | 66.11% |
| U1_MUT | ql-dm | gene | 1590.90 | 13.30% | 8.11% | 0.18 | 73.09% |
| U1_WT | moderated-dm | ALE | 537.35 | 7.26% | 11.61% | 0.28 | 79.23% |
| U1_WT | moderated-dm | IPA | 561.75 | 4.41% | 6.24% | 0.20 | 77.62% |
| U1_WT | moderated-dm | TUTR | 528.25 | 7.16% | 13.50% | 0.32 | 63.28% |
| U1_WT | moderated-dm | gene | 1428.45 | 6.81% | 3.15% | 0.12 | 69.17% |
| U1_WT | ql-dm | ALE | 555.20 | 8.92% | 15.31% | 0.27 | 78.43% |
| U1_WT | ql-dm | IPA | 667.25 | 8.78% | 20.26% | 0.47 | 78.37% |
| U1_WT | ql-dm | TUTR | 586.05 | 10.20% | 25.13% | 0.58 | 60.71% |
| U1_WT | ql-dm | gene | 1462.80 | 12.23% | 7.12% | 0.17 | 67.93% |

## Interpretation

Moderated DM is retained as the default short-read event test. The gene-level
mean FDP was 3.15% (WT) and 3.01% (MUT) compared with 7.12% and 8.11% for optional
QL-DM; gene-level power was 69.17% and 73.99%, versus 67.93% and 73.09%.
Moderated DM raw gene-level null rejection was nevertheless 6.81% and 6.61%.
ALE and TUTR FDR exceeded 5% for both models; QL-DM was particularly liberal
at event level. IPA moderated DM achieved 6.24% and 4.85%. These results support
retaining the default in this workflow, not universal FDR control at gene or
event level. The actual cohort had 336 and 495 nominal gene discoveries,
respectively; the truth of these discoveries is unknown.

The simulations are conditional on the observed, coverage-derived evidence;
they do not regenerate fragments or alignments, reproduce sample-wide donor
correlations, establish a universal null distribution, or independently validate
the biological effects. No exchangeability-confirmed within-condition negative
control was requested. All short-read p/q values remain provisional. Event
statistics and the compact gene summary are distinct; apply the documented
effect threshold separately. No claim about count-based bulk QL-DM or
single-cell calibration follows from this coverage-based comparison.

## Reproduction

The exact aggregate tables are [summary](cll_calibration_summary.tsv) and
[native replay](cll_calibration_native_replay.tsv). The standalone validation
driver is [CLLCalibration.java](../tests/validation/CLLCalibration.java).
The original native result directories and sample sheet are required; private
cohort files and sample-level resampling assignments are not distributed.
Compile with the corresponding APAURA JAR and run:

```bash
mkdir -p classes output
javac -cp APAURA.jar -d classes tests/validation/CLLCalibration.java
java -Xmx32g -cp APAURA.jar:classes CLLCalibration \
  samples.tsv moderated-dm/ ql-dm/ output U1_WT U1_MUT 10 3 0 20 10000
```

Use the original statistical outputs produced by the short-read extension
checkpoint; the later compact-reporting correction does not change the native
statistical tests. The local archive retains input checksums, code, settings and
full batch results. The seed is 2026122001.
