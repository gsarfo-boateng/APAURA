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

All compact bulk coordinates are 1-based; BED is 0-based half-open. For direct RNA, IsoQuant and 3-prime end sequencing, every gene test except `dm-permutation` leaves the liberal beta-binomial site LRT out of the canonical tables. Site and event `pvalue`/`fdr` remain `NA`; legacy site tests and their gated calls remain in `details/apa_sites.tsv` and `details/apa.tsv`. The compact gene table instead reports **observed** mechanism labels in genes with eligible gene p/FDR, gene FDR at or below the configured threshold, and APD at or above `--min-delta-pau`. Each listed mechanism must pass its native observed-direction and configured effect gate (including ALE `switch`). `none` means an eligible gene fails the gene candidate rule; `not_tested` means the canonical gene test is unavailable; `unresolved` means a gene passes but no observed mechanism qualifies. Gene `apa_direction` and `effect_size` remain unchanged descriptive metrics. These labels are **not** independent mechanism significance. The `dm-permutation` route retains its separate permutation gene, site and mechanism hypothesis families and existing labels. In every bulk route, `apa_change` in native details follows the existing gene candidate rule.

For observed labels, `primary_mechanism` is the sole qualifying mechanism or, among multiple qualifying mechanisms, the largest gene-wide usage-weighted descriptive score. IPA and internal-exon scores are absolute changes in compartment PAU. Define C/T as the control/case mean full-gene PAS usage vectors, normalized to sum to one. ALE score = min(C terminal mass, T terminal mass) times the total variation distance (TV) of conditional terminal-family shares. TUTR score = sum over multi-PAS resolved terminal families of min(C family mass, T family mass) times TV of within-family site shares. A compartment or branch with zero common mass contributes zero. A score unavailable for any qualifying mechanism yields `unresolved`; a maximum tie within 1e-9 yields `multiple`. Scores do not sum to APD and are not statistical tests. The primary label is a ranking, not proof of causality. The schema and reported numerical scores are unchanged. `SINGLE_PAS` refers to one resolved terminal PAS, not necessarily one PAS across the gene. Exact symmetric permutation minimum p is 1/3 at 2v2 and 0.1 at 3v3, so FDR 0.05 is inaccessible in these designs.


## Single-cell and RBP

Single-cell compact tables prepend a `group` column to the corresponding bulk header. For `sc compare`, only `apa.tsv`, `apa_events.tsv`, `apa_sites.tsv`, `run_info.txt` and `details/` are produced at the result root. The native `details/apaura_usage.tsv`, `details/apaura_site_usage.tsv`, architecture annotations, matrices, interaction and context tables are preserved once in details, not duplicated at the root. Existing scripts must update these paths. Gene/eligible event inference is unchanged. Missing canonical evidence is labeled `not_tested`; eligible nonsupported genes `none`; supported genes without a resolvable mechanism `unresolved`. Single-cell only assigns TUTR or one-to-one ALE when the architecture supports the corresponding inference. All other SC subcommands retain their specialized output layouts. RBP `rbp.tsv` reports foreground/background counts, odds ratios, Fisher and permutation p/q values, and background mode. Constant motif presence or absence reports neutral odds ratio 1. See the exact generated headers in `OUTPUT_HEADERS.tsv`.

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
