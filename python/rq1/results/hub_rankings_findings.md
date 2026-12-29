# Hub ranking findings

Computed from the full `cancer_all.csv` (73,770 compound-target rows) via `rq1.network_metrics`,
`rq1.investigate_hub_rankings`, `rq1.compare_interaction_types`, and `rq1.research_attention`.

All correlations below are Spearman rank correlations with n=28 target proteins unless stated
otherwise, reported as rho (p-value, approximate 95% CI) - see `cancer_network.stats.spearman_with_ci`
for the method (Fisher z-transform with the Bonett-Wright standard error for Spearman correlations).
With only 28 proteins, confidence intervals are wide; a small rho should be read as "not
distinguishable from no relationship with this sample size," not as proof no relationship exists.

## Highest PPI degree (all-interaction BioGRID network)

1. EGFR (3180)
2. GSK3B (1631)
3. HDAC2 (1366)
4. HDAC1 (1135)
5. AR (959)
6. AKT1 (947)
7. HDAC6 (929)
8. ERBB2 (856)
9. CDK2 (789)
10. AURKA (775)

("All-interaction" - every BioGRID experimental system type, not a physical-only network; see
"Are the rankings robust to the interaction-type definition?" below.)

## Highest PPI betweenness (all-interaction BioGRID network)

1. EGFR
2. GSK3B
3. HDAC2
4. FLT3
5. AKT1
6. HDAC1
7. ERBB2
8. HDAC6
9. AURKA
10. AR

FLT3 is the one notable swap versus the degree ranking: it isn't in the degree top 10
(312, rank 14), but its betweenness (6.29e5) outranks proteins with far higher degree -
it sits on disproportionately many shortest paths between other proteins without being
directly connected to many of them itself.

## Do frequently-targeted proteins also rank high on PPI centrality?

- `N_Compounds` vs. `PPI_Degree_All`: rho = **0.083** (p = 0.673, 95% CI [-0.300, 0.443])
- `N_Compounds` vs. `PPI_Betweenness_All`: rho = **0.123** (p = 0.532, 95% CI [-0.263, 0.476])

Neither is statistically significant at n=28, and both confidence intervals are wide and
straddle zero - this data cannot rule out a moderate relationship, but it gives no evidence
for one either. EGFR and GSK3B are the exception (high on both), which is likely why the two
get conflated by default; most of the other 26 proteins don't follow that pattern. KDR and
CYP3A4 are the clearest counterexamples: both are in the top 3 by compound count (7482 and
4054 respectively), but KDR's PPI degree (135) and CYP3A4's (17) rank near the bottom of the 28.

## Compound-coverage vs. network-centrality rank divergence

This is a descriptive ranking measure, not a statistical test or a claim about therapeutic
value: `N_Compounds_Rank - PPI_Degree_Rank` (1 = highest in each ranking), in
`rq1/results/undersampled_hubs.csv`. A large positive value means a protein ranks far lower
on compound count than it does on PPI degree - nothing more.

| Protein | N_Compounds | Compound rank | PPI_Degree_All | PPI_Degree rank | Divergence |
|---|---|---|---|---|---|
| HDAC2 | 1187 | 24 | 1366 | 3 | 21 |
| AR | 1488 | 21 | 959 | 5 | 16 |
| CDK1 | 929 | 27 | 579 | 12 | 15 |
| CDK2 | 1431 | 23 | 789 | 9 | 14 |
| AURKB | 1475 | 22 | 766 | 11 | 11 |
| RET | 527 | 28 | 272 | 17 | 11 |
| ERBB2 | 1831 | 17 | 856 | 8 | 9 |
| PDGFRB | 1135 | 25 | 211 | 19 | 6 |
| HDAC6 | 2486 | 12 | 929 | 7 | 5 |
| AKT1 | 2781 | 10 | 947 | 6 | 4 |

HDAC2 has the largest divergence: rank 24 of 28 by compound count but rank 3 by PPI degree.
RET and CDK1 show the same pattern at a smaller scale. See `rq1/results/rank_divergence.png`
for the full picture - `N_Compounds` vs. `PPI_Degree_All` for all 28 proteins, with these
flagged.

## Are the rankings robust to the interaction-type definition?

BioGRID's `biogrid_human_ppi.tsv` is an **all-interaction network** - it includes both
physical interactions (direct protein binding) and genetic ones (functional relationships,
like synthetic lethality, that don't imply physical contact), so it is not itself a
conventional physical PPI network. Recomputing degree and betweenness on
`biogrid_human_ppi_physical.tsv` (physical-only) via `rq1.compare_interaction_types` gives:

- `PPI_Degree_All` vs. `PPI_Degree_Physical`: rho = **0.972** (p = 8.8e-18, 95% CI [0.928, 0.989])
- `PPI_Betweenness_All` vs. `PPI_Betweenness_Physical`: rho = **0.887** (p = 3.2e-10, 95% CI [0.738, 0.954])
- Top-10 by degree: 9 of 10 proteins the same (AKT1 only in the all-interaction top 10; AURKB
  only in the physical-only top 10).
- Top-10 by betweenness: 9 of 10 the same (FLT3 only all-interaction; CDK2 only physical-only).
- All 28 target proteins are present in both networks (`PPI_Node_Present_All`/
  `PPI_Node_Present_Physical` both `True` throughout) - none drop out when genetic
  interactions are excluded.

Unlike the compound-vs-centrality correlations above, both of these are large and highly
significant - the hub rankings are robust to this choice. EGFR is the biggest mover in
absolute terms (degree 3180 all-interaction vs. 1743 physical-only - still comfortably the
top hub either way, but close to half of its recorded interactions are genetic, not
physical). See `rq1/results/interaction_type_comparison.png` and
`rq1/results/interaction_type_comparison_summary.json`.

Note on where the physical/genetic proportions in the underlying network come from: of
1,424,104 raw human-only BioGRID interaction *records*, 92.3% are physical and 7.7% genetic;
but at the deduplicated-*edge* level the physical-only network is only 9.0% smaller
(1,159,345 to 1,054,536 edges), since many gene pairs with a genetic-type record are also
independently supported by a physical-type one. See `data/README.md` for the full
record-vs-edge breakdown.

## Does research attention explain any of this?

BioGRID degree is partly a function of how much a protein has been studied - more labs
running more experiments on a protein means more recorded interactions, independent of its
true biological connectivity. `rq1.research_attention` checks this using
`data/biogrid_gene_publication_counts.tsv` (distinct PubMed IDs per gene symbol, taken from
the same raw BioGRID release and the same gene-symbol field the PPI edges use - there's no
separate identifier-matching step to audit here, and the join was verified complete: all 28
target proteins matched).

- `PPI_Degree_All` vs. `N_Publications`: rho = **0.898** (p = 8.9e-11, 95% CI [0.761, 0.959]) -
  a strong, highly significant relationship. Fitting `log(1+PPI_Degree_All)` as a function of
  `log(1+N_Publications)` (ordinary least squares) gives slope \u2248 1.00, R\u00b2 = 0.79 - PPI degree
  scales roughly proportionally with publication count on a log scale. See
  `rq1/results/research_attention.png`.
- `N_Compounds` vs. `N_Publications`: rho = **0.042** (p = 0.832) - not significant. How
  heavily a protein has been studied in the literature has no detectable relationship with
  how many drugs this dataset tests against it.
- Attention-adjusted check: residualizing `log(PPI_Degree_All)` against `log(N_Publications)`
  (i.e. the part of PPI degree publication count doesn't explain) and correlating that
  against `N_Compounds` gives rho = **-0.037** (p = 0.851, 95% CI [-0.405, 0.341]) - essentially
  unchanged from the raw 0.083.

So: PPI degree in this network is substantially explained by research attention (R\u00b2 = 0.79),
but accounting for that doesn't change the headline finding - compound coverage and PPI
centrality remain uncorrelated whether or not publication count is controlled for. Raw
numbers in `rq1/results/research_attention_summary.json`; per-protein values (including
`log_n_publications` and `attention_adjusted_log_degree`) in `rq1/results/research_attention.csv`.
