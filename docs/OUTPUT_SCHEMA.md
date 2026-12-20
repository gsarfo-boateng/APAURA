# APAURA 1.0.0 output schema

> **Statistical interpretation:** Read [current methods and validation boundaries](REVIEW_CANDIDATE_DISTRIBUTION.md) and [statistical review](STATISTICAL_REVIEW_CANDIDATE.md) alongside this document. Historical examples and significance values are not newly validated scientific results; use commit-specific output metadata.


The following compact direct RNA, IsoQuant and 3-prime sequencing headers are generated from CanonicalOutputWriter. NA denotes unavailable evidence, not proof of no change. Development commits using the same version are distinguished by commit SHA.

## `apa.tsv`

```text
chrom
start
end
strand
gene_id
gene_name
biotype
apa_architecture
apa_direction
changed_mechanisms
primary_mechanism
number_sites
effect_size
pvalue
fdr
```

## `apa_events.tsv`

```text
chrom
start
end
strand
gene_id
gene_name
biotype
event_id
mechanism
number_sites
apa_direction
effect_size
pvalue
fdr
```

## `apa_sites.tsv`

```text
chrom
position
strand
gene_id
gene_name
event_id
mechanism
feature_id
feature_rank
control_usage
case_usage
delta_usage
pvalue
fdr
```

## Semantics

All compact bulk coordinates are 1-based; BED is 0-based half-open. For direct RNA, IsoQuant and 3-prime end sequencing, gene table start/end span retained PASs; for conventional short-read they span the annotated gene. These are not interchangeable genomic intervals. `apa_change`, `status` and other diagnostic fields are not columns of compact `apa.tsv`. WPI is an ordinal rank-based index, not a nucleotide length. `details/` contains mode-specific counts, tests and diagnostics. See run_info.txt for mode and statistical method. Site-derived mechanism flags and minimum-site q-values are not formal gene or event-level significance. Current asymptotic moderated DM, beta-binomial, short-read pseudo-count and delegated single-cell inference remain exploratory pending calibration.

For direct RNA, IsoQuant and 3-prime end sequencing, every gene test except `dm-permutation` leaves the beta-binomial site LRT out of the canonical tables, because it is liberal at small n. There, `changed_mechanisms` and `primary_mechanism` in `apa.tsv`, and `pvalue` and `fdr` in `apa_events.tsv` and `apa_sites.tsv`, are `NA`. The site test and the calls gated on it stay in `details/apa_sites.tsv` and `details/apa.tsv`. `apa_direction` and `effect_size` are descriptive effect thresholds, not tests, and are always reported. With `--gene-test dm-permutation` these columns carry the permutation-calibrated mechanism and site tests. In every route, `apa_change` in `details/apa.tsv` and `details/apa_architecture.tsv` follows the gene candidate rule: finite gene FDR at or below the threshold and APD at or above `--min-delta-pau` (`no` when there is no gene FDR, as with `--gene-test ks`). The site-derived mechanism calls stay in `changed_mechanisms` and `mechanism_directions`. With two or three replicates per condition the permutation gene tests cannot reach FDR 0.05 (smallest p 1/3 and 0.1 for balanced designs), so no gene is called there.

## Single-cell and RBP

Single-cell compact tables prepend a `group` column to the corresponding bulk header. Single-cell `apaura_usage.tsv` and `apaura_site_usage.tsv` use their own schemas, distinct from bulk. The delegated engine also writes native tables. RBP `rbp.tsv` reports foreground/background counts, odds ratios, Fisher and permutation p/q values, and background mode. Constant motif presence or absence reports neutral odds ratio 1. See the exact generated headers in `OUTPUT_HEADERS.tsv`.

## Conventional short-read schema exceptions

Short-read `apa.tsv` follows the same 15-column canonical gene schema. `pvalue` and
`fdr` are the unchanged gene omnibus (Bonferroni minimum over all planned
native events, then BH over emitted genes). `changed_mechanisms` lists only
replicated native events passing their configured effect and event-family FDR
thresholds. `primary_mechanism` corresponds to the supported event with the
lowest event FDR, then raw p-value, then event ID. `effect_size` is the effect
of that same event; if no event is supported, it retains the lowest-p eligible
event effect (NA if no eligible event). It is not whole-gene APD. `apa_direction`
describes supported events only (complex for multiple mechanisms or conflicting
supported directions, stable when tested but no supported event, not_applicable
when untested). Stable here does not establish biological equivalence.
Gene-level significance and event-level support are distinct; neither the
displayed effect nor the primary mechanism necessarily belongs to the event
that determines the omnibus p-value. That lowest-p event remains identified in
`details/gene_statistics.tsv` under its existing `representative_event` column.
Native individual event and site tables, quantification, and statistical
calculations are unchanged.

### `apa_events.tsv`

```text
event_id
gene_id
gene_name
biotype
chrom
strand
event_type
start_1based
end_1based
control_usage
case_usage
delta_usage
effect_size
pvalue
fdr
direction
status
```

### `apa_sites.tsv`

```text
group_id
gene_id
gene_name
chrom
strand
site_id
pas_position_1based
site_rank
control_pau
case_pau
delta_pau
pvalue
fdr
status
```

Exact single-cell and bulk fixture headers are recorded in `OUTPUT_HEADERS.tsv`.
