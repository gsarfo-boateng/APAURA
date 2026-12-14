# miR375 — mouse single-cell RNA-seq

> **Historical benchmark record:** Results and commands below describe prior runs. They have not been regenerated with the consolidated review candidate. See [current validation boundaries](../../../docs/REVIEW_CANDIDATE_DISTRIBUTION.md); do not treat historical p-values as validated new results.


[GSE178826](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178826) WT and [GSE208224](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208224) KO. Four biological libraries, 6,212 published cells; four runs per library are technical components, not independent replicates.

- WT_set1: GSM5398396 / SRR14904081–SRR14904084
- WT_set2: GSM5398397 / SRR14904085–SRR14904088
- KO_set1: GSM6339316 / SRR20205154–SRR20205157
- KO_set2: GSM6339317 / SRR20205150–SRR20205153

Use the original published cell labels, sample assignments and barcodes locally. Archive actual read preparation, reference/index generation, STAR alignment, barcode/UMI handling, APAURA quantification (50 and 250 bp), global and cell-type tests, Sierra, SCAPE preparation/inference/merge and DEXSeq, and final comparisons. Public source publication's Cell Ranger processing is not a substitute for the actual benchmark's STAR settings. SCAPE CPU Taichi inference used two parallel workers; cumulative worker-hours are not parallel wall time. No FASTQ, BAM, barcode tables, matrices, or intermediate pickle files included. See [methods](../../METHODS.md) and [limitations](../../LIMITATIONS.md).
