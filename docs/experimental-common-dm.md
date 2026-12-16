# Experimental common-precision gene inference (long reads)

`run-direct` and `run-isoquant` accept `--gene-test common-dm`. The CLI default is `--gene-test ks`. `--gene-test ks` retains exploratory pooled ECDF evidence.
The three canonical TSV headers are unchanged (15/14/14 columns).

For common-dm, `apa.tsv` contains overall APD, number of retained PAS,
and the common-precision DM likelihood-ratio p-value and BH FDR. A gene
candidate is defined by finite FDR <= the configured FDR threshold and
APD >= `--min-delta-pau`, independently of the mechanism calls. The latter
remain the existing site-derived evidence. `details/apa.tsv` retains the KS
diagnostics; its `apa_change` follows the same gene candidate rule, and the
site-derived mechanism calls stay in `changed_mechanisms`. `details/gene_dm.tsv`
contains the DM results and eligibility status. Missing DM results are NA,
never replaced by KS. Samples must be independent biological replicates;
no paired design or covariate adjustment is implemented by this option.

The common model reuses the existing moderated precision eligibility,
then refits valid genes with the shared precision. It does not silently
change the statistical engine for 3'-seq, short reads or single cells.
The current optimizer validity flag is not proof of strict convergence.

Development evidence (GSE158985-based homogeneous simulations, 2 vs 2,
true precision 20): common precision mixed FDR 3.91%, power 26%; moderated
DM 7.05%, 33%; capped precision 1.51%, 17.4%. Heterogeneous precision
calibration has not been confirmed. This is an opt-in experimental method,
not a validated release-wide default or a guarantee of FDR control.
