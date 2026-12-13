# APAURA 0.10.1 development audit checkpoint

This source retains the manuscript version 0.10.1; distinguish it from historical
artifacts by commit SHA and SHA-256. It is a development checkpoint, not a
statistically validated stable release. Do not move the existing v0.10.1 tag or
replace its assets. The original benchmark results remain frozen.

Regression repairs: nested annotation search, sample sheets and IsoQuant input
identity, BGZF reading, bounded peak-radius clustering, short-read fragments,
strand diagnostics, CLI validation, DM boundary and degrees of freedom, retirement
of pooled KS significance, replicate-permutation reference, finite-family BH,
single-sample DM optimization, neutral constant-hit RBP odds ratio, diagnostic
errors, canonical schema and native resource/CI configuration.

The intended gene-level model remains moderated DM. Existing asymptotic DM and
site beta-binomial inference show FDR inflation in development simulations;
reproducing DRIMSeq results does not establish statistical validity. Marginal
DM site tests are diagnostic. Mechanism-level and short-read pseudo-count
inference, log-p tails, single-cell source/provenance/statistics, protocol chemistry,
biological PAS accuracy, cross-platform native/plot validation, independent
statistical validation and real benchmark reanalysis remain open. The supplied
regression tests do not certify any of these open scientific gates. No new stable
release is authorized by this checkpoint.
