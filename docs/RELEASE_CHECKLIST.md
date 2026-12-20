# Release checklist

> **APAURA v1.0.0.** Preserve historical tags/assets. The release workflow builds the exact version tag, checks artifacts, and creates a draft release only after every required job succeeds. Review the draft and publish explicitly. Scientific limitations remain in [benchmark/LIMITATIONS.md](../benchmark/LIMITATIONS.md).

## Code

- [ ] Intended source changes committed.
- [ ] No debug code remains.
- [ ] No private workstation paths are hard-coded.
- [ ] Version and citation text agree.

## Full build

```bash
mvn clean package
./build.sh
```

- [ ] Zero unit-test failures.
- [ ] `./build.sh` succeeds.

## JAR contents

```bash
jar tf APAURA.jar | grep 'org/apaura/stats/MultipleTesting.class'
jar tf APAURA.jar | grep 'org/apaura/analysis/ShortReadDifferential.class'
```

- [ ] Required classes present.

## CLI

```bash
apaura --version
apaura --help
apaura short-read --help
apaura run-direct --help
apaura run-isoquant --help
apaura plot-region --help
apaura rbp-enrich --help
```

- [ ] Help matches actual behavior.
- [ ] Multi-gene plot syntax documented.
- [ ] `--library` documented correctly.
- [ ] Plot help states genomic x coordinates are preserved.

## R renderer

```bash
Rscript -e 'parse(file="src/main/resources/org/apaura/plot/APAURA_region_plot.R"); cat("R syntax OK\n")'
```

- [ ] Plus-strand plot inspected.
- [ ] Minus-strand plot inspected.
- [ ] Replicate colors do not mix.
- [ ] Normalization cache miss/hit verified.
- [ ] Multi-gene plotting verified.

## Integration tests

```bash
./tests/run_tests.sh
```

- [ ] Short-read smoke test.
- [ ] Direct-mode smoke test.
- [ ] IsoQuant smoke test.
- [ ] RBP-enrichment smoke test.

## Documentation

- [ ] README matches current CLI.
- [ ] Output schema matches writers.
- [ ] CHANGELOG updated.
- [ ] LICENSE present.
- [ ] CITATION.cff present.

## GitHub release

- [ ] Tag release.
- [ ] Verify portable JAR, five raw native binaries and five archives.
- [ ] Verify source commit and build information in each package.
- [ ] Verify SHA256SUMS.txt, license, notices and release notes.
- [ ] Review all platform logs, including Windows native routing tests (samtools-dependent coverage is not asserted on Windows).
- [ ] Publish the draft explicitly.

## `run-3seq` release checks

- [ ] `java -jar APAURA.jar run-3seq --help` succeeds.
- [ ] Protocol list in CLI help matches `ProtocolRegistry`.
- [ ] `generic` synthetic endpoint geometry passes.
- [ ] `quantseq-rev` synthetic endpoint geometry passes.
- [ ] Plus-strand TUTR synthetic gene has the expected direction and method-specific significance.
- [ ] Minus-strand TUTR synthetic gene has transcript-aware direction.
- [ ] Stable synthetic gene remains non-significant.
- [ ] Single-PAS synthetic gene is reported as `insufficient_sites`.
- [ ] `apa.tsv` uses gene-level QL-DM p/FDR and APD for eligible replicated designs by default. Unreplicated designs have NA gene p/FDR.
- [ ] Canonical site/event p/FDR are NA under the default routes; provisional localization diagnostics are retained under details/.
- [ ] `details/three_seq_ql.tsv` (3seq) or `details/gene_ql.tsv` (long read) is written with QL diagnostics; APD permutation writes `details/gene_permutation.tsv`.
- [ ] README, `docs/TUTORIAL_3SEQ.md`, QUICKSTART, OUTPUT_SCHEMA, ALGORITHM, and VALIDATION agree.
- [ ] Internal-priming and UMI limitations are stated explicitly.
- [ ] Full `mvn clean package` succeeds before release.
