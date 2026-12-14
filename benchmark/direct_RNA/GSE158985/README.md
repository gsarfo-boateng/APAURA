# GSE158985 — mouse Mettl14 direct RNA

> **Historical benchmark record:** Results and commands below describe prior runs. They have not been regenerated with the consolidated review candidate. See [current validation boundaries](../../../docs/REVIEW_CANDIDATE_DISTRIBUTION.md); do not treat historical p-values as validated new results.


[GEO series GSE158985](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE158985); original paper DOI 10.1038/s41587-021-01136-7. Two WT and two KO mouse neural progenitor libraries. This is the only direct RNA dataset in scope.

- WT_1: GSM5368724 / SRR14777530
- WT_2: GSM5368725 / SRR14777531
- KO_1: GSM5368726 / SRR14777532
- KO_2: GSM5368727 / SRR14777533

Benchmark reference GRCm38/mm10, Ensembl84, filtered GTF. Align using `minimap2 -t 5 -ax splice -uf -k14` and `samtools sort -@ 1 -m 2G`; index and check BAMs. Run original `run_GSE158985_APAURA.sh` and reviewed local final workflow scripts. APAURA default pooled KS and optional experimental common DM, APALORD via IsoQuant, LAPA end counting plus DEXSeq. Preserve final corrected local workflow (including actual IsoQuant options and LAPA Apple Silicon compatibility changes); original template alone is not sufficient. See [methods](../../METHODS.md) and [limitations](../../LIMITATIONS.md).
