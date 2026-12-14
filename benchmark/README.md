# APAURA v0.10.1 benchmark reproducibility archive

> **Historical benchmark record:** Results and commands below describe prior runs. They have not been regenerated with the consolidated review candidate. See [current validation boundaries](../docs/REVIEW_CANDIDATE_DISTRIBUTION.md); do not treat historical p-values as validated new results.


This code-only archive documents the five selected dataset groups. It contains analysis scripts and methodological descriptions, not sequencing data, reference sequences, result tables, figures or binaries.

| Mode | Dataset | Design | Public accession |
|---|---|---|---|
| Short-read | [CLL_10_vs_10](short_read/CLL_10_vs_10/) | U1_MUT vs U1_WT, 10 vs 10 | 20 SRA run IDs in dataset README; GEO series not verified |
| Long-read IsoQuant | [Mouse_METTL3](long_read_isoquant/Mouse_METTL3/) | CLL and NM METTL3 KO vs WT, 1 vs 1 each | No verified public accession |
| Direct RNA | [GSE158985](direct_RNA/GSE158985/) | Mettl14 KO vs WT, 2 vs 2 | GSE158985 |
| Single-cell | [miR375](single_cell/miR375/) | miR375 KO vs WT, 2 vs 2 libraries | GSE178826; GSE208224 |
| Dedicated 3′ sequencing | [GSE275154](3seq/GSE275154/) | U1 AMO vs control AMO, 3 vs 3 | GSE275154 |

[Methods](METHODS.md) · [Limitations](LIMITATIONS.md) · [Reproducibility](REPRODUCIBILITY.md) · [Statistical validation](statistical_validation/)

Only GSE158985 is included for direct RNA. The two earlier October cohorts used historical v0.10.1 builds; they must not be represented as if run with the later December reporting build. The frozen benchmark executable and public release artifact have distinct provenance. The calibration gate failed; nominal FDR values are not validated error rates. The manuscript working draft with numerical results is maintained separately, not part of this code-only archive.
