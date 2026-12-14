# CLL_10_vs_10 — conventional human short-read RNA-seq

> **Historical benchmark record:** Results and commands below describe prior runs. They have not been regenerated with the consolidated review candidate. See [current validation boundaries](../../../docs/REVIEW_CANDIDATE_DISTRIBUTION.md); do not treat historical p-values as validated new results.


U1_WT (control) versus U1_MUT (case), ten biological samples per condition. The benchmark sample sheet uses the following SRA runs. GEO series accession was not verified; do not assign a guessed series. Confirm public SRA metadata against the original sample sheet before sharing group assignments.

**U1_WT:** SRR14589085, SRR14590377, SRR14590486, SRR14593605, SRR14593786, SRR14593803, SRR14594867, SRR14595092, SRR14595095, SRR14595578.

**U1_MUT:** SRR14588867, SRR14589070, SRR14590088, SRR14590111, SRR14593377, SRR14593397, SRR14593450, SRR14593729, SRR14594909, SRR14602143.

Original `run_STAR_U1_MUT_WT.sh` generated GRCh38/GENCODE v49 coordinate-sorted BAMs. Archive the exact index/STAR commands and original final APAURA/comparator scripts; no guessed flags. APAURA short-read mode used `--control U1_WT --case U1_MUT --library reverse` with GENCODE v49 primary assembly annotation. Comparators included LABRAT, DaPars and APA-Scan. Keep the CLL-specific analysis only; combined scripts containing excluded datasets should be reviewed and split into a CLL-only copy with documented edits.

See [methods](../../METHODS.md) and [limitations](../../LIMITATIONS.md). The October results correspond to the historical build, not the later December binary.
