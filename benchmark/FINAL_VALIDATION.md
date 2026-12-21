# APAURA v1.0.0 audited benchmark — 21 December 2026

Audit correction source: ac8d4a9. The subsequent documentation-only release
commit retains the same statistical source. No raw sequencing data or private
sample paths are distributed here.

The full Maven, synthetic integration and statistical closure checks passed.
Both prior QL-DM bulk diagnostics were first reproduced from retained PAS
counts; after the zero-dispersion correction the original bulk commands
were rerun and all audited p/q, effects, labels and diagnostics matched.
Retained PAS counts, PAU, canonical PAS and event tables were byte-identical.
Seven previously untested genes obtained statistics; five additional PAS-seq
genes met the nominal FDR and APD filters. No previous candidates were lost.

| Benchmark | Design | Output genes | Genes tested | Nominal q <= 0.05 | q <= 0.05 and effect >= 0.10 |
|---|---|---:|---:|---:|---:|
| GSE275154 (PAS-seq) | 3 vs 3 | 12840 | 11350 | 7491 | 6713 |
| GSE158985 (direct RNA) | 2 vs 2 | 8800 | 6287 | 129 | 123 |
| CLL U1 MUT vs WT (short-read) | 10 vs 10 | 30268 | 11611 | 336 | 264 |

QL-DM bulk effect is APD; the short-read summary effect is the reported
representative-event effect and is not necessarily the same quantity.
The CLL default moderated-DM result is retained and exploratory.
The default JS-permutation Mouse miR375 comparison has 13765 output genes
per global/cell-type group in both PAS-window settings (50 and 250 bp).
The 2-vs-2 exact permutation resolution is limited (minimum symmetric
p = 1/3); canonical gene FDR is unavailable, not evidence of no biological
change. These single-cell results were unaffected by the QL-DM correction.

## DEXSeq concordance

| Dataset | Universe | Universe size | APAURA discoveries | DEXSeq discoveries | Shared | Union | Jaccard |
|---|---|---:|---:|---:|---:|---:|---:|
| GSE275154 | Union of output genes | 12840 | 7491 | 6624 | 6536 | 7579 | 0.8623829 |
| GSE275154 | Jointly tested genes | 10975 | 7387 | 6624 | 6536 | 7475 | 0.8743813 |
| GSE158985 | Union of output genes | 8800 | 129 | 69 | 66 | 132 | 0.5000000 |
| GSE158985 | Jointly tested genes | 6236 | 129 | 69 | 66 | 132 | 0.5000000 |

Both methods used the nominal q threshold of 0.05 for overlap, without
APD filtering. DEXSeq agreement is not truth-label accuracy or experimental
FDR calibration. See [limitations](LIMITATIONS.md) for scope and
[CLL calibration](CLL_CALIBRATION.md) for the retained short-read setting.
The full input/output checksums, commands, audit impact and figure source
tables are retained in the manuscript benchmark provenance archive.
