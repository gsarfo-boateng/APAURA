# GSE275154 — human PAS-seq

> **Historical benchmark record:** Results and commands below describe prior runs. They have not been regenerated with the consolidated review candidate. See [current validation boundaries](../../../docs/REVIEW_CANDIDATE_DISTRIBUTION.md); do not treat historical p-values as validated new results.


[GSE275154](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE275154); Soles et al., DOI 10.1101/gad.353718.126. HEK293T, 25 µM control or U1 AMO, three biological replicates per group.

- CTRL_1: GSM8472186 / SRR30295120
- CTRL_2: GSM8472187 / SRR30295119
- CTRL_3: GSM8472188 / SRR30295118
- U1_1: GSM8472189 / SRR30295117
- U1_2: GSM8472190 / SRR30295116
- U1_3: GSM8472191 / SRR30295115

Workflow: inspect raw reads, trim linker and poly(A), build combined human GRCh37/hg19-compatible and prefixed mm9 reference, validated STAR 2.7.11b osx-arm64 build h2e74062_9, external genomic internal-priming filtering, strand validation, APAURA run-3seq, LAPA plus DEXSeq, summaries, coordinate concordance and R PDF plotting. The initial preprocessing script included an unsuccessful alignment stage: retain its successful trimming steps, but do not execute its obsolete alignment block. Use the corrected alignment-only script. Preserve final locally patched R plotting script.

See [methods](../../METHODS.md) and [limitations](../../LIMITATIONS.md). Only code and descriptions are shared; all analysis outputs are generated locally.
