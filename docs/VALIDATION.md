# APAURA v1.0.0 validation

The audited source checkpoint ac8d4a9 passed the full Maven/JVM build,
synthetic integration suite, statistical closure suite and real-data
bulk replay on 21 December 2026. Reprocessing both bulk benchmarks with
the audited build reproduced the retained PAS counts and audited model
statistics. The unaffected short-read and JS-permutation single-cell
results were retained.

See [final benchmark results](../benchmark/FINAL_VALIDATION.md),
[statistical methods](STATISTICAL_METHODS.md), [algorithm](ALGORITHM.md),
and [limitations](../benchmark/LIMITATIONS.md).
Earlier development validation is preserved in [history](history/README.md).

## Reproduction of software checks

From a clean checkout with Java, Maven, Python, and samtools installed:

```bash
mvn clean verify
bash tests/run_tests.sh
bash tests/run_statistical_closure.sh /path/to/new/closure-output
```

The release workflow builds and tests native macOS and Linux ARM64/x86-64,
Windows x86-64, and the portable JAR. Full Unix native integration and
Windows native smoke/design-routing checks are distinguished in build information.
Package checks verify architectures, build provenance, archives and hashes.
Native plotting and every possible external dependency are not universally tested.

## Statistical boundaries

Numerical and software correctness, cross-tool agreement, and empirical
calibration are different questions. The simulation and real-data
benchmarks do not establish universal FDR calibration. QL-DM small-sample
and variable-dispersion limitations, exchangeability requirements,
short-read coverage-model limitations, and single-cell permutation
resolution are documented in the linked resources.
