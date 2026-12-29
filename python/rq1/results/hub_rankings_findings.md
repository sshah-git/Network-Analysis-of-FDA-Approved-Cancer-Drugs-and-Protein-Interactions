# Hub ranking findings

Computed from the full `cancer_all.csv` (73,770 compound-target rows) via `rq1.network_metrics`,
`rq1.investigate_hub_rankings`, and `rq1.compare_interaction_types`.

## Highest PPI degree (all interaction types)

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

## Highest PPI betweenness (all interaction types)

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

Weakly, at best. Spearman rank correlation between `N_Compounds` and:

- `PPI_Degree_All`: **0.083**
- `PPI_Betweenness_All`: **0.123**

Both are close to zero - compound coverage and real PPI centrality are nearly
independent across these 28 proteins. EGFR and GSK3B are the exception (high on both),
which is likely why the two get conflated by default; most of the other 26 proteins
don't follow that pattern. KDR and CYP3A4 are the clearest counterexamples: both are in
the top 3 by compound count (7482 and 4054 respectively), but KDR's PPI degree (135) and
CYP3A4's (17) rank near the bottom of the 28.

## Proteins with few compounds but unusually high PPI centrality

Ranked by how many compound-count positions a protein outranks on PPI degree
(`N_Compounds_Rank - PPI_Degree_Rank`, in `rq1/results/undersampled_hubs.csv`):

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

HDAC2 is the standout: it ranks 24th of 28 by compound count but 3rd by real PPI degree
(1366) - a protein this dataset's assays touch comparatively rarely, yet one of the most
connected nodes in the human interactome among the drug targets. RET and CDK1 show the
same pattern at a smaller scale, with even fewer compounds tested (527 and 929
respectively). These are the proteins most at risk of being overlooked by an analysis
that only looks at compound counts.

See `rq1/results/rank_divergence.png` for the full picture - `N_Compounds` vs.
`PPI_Degree_All` for all 28 proteins, with the undersampled hubs highlighted.

## Are the rankings robust to the interaction-type definition?

BioGRID distinguishes physical interactions (direct protein binding) from genetic ones
(functional relationships, like synthetic lethality, that don't imply physical contact).
Recomputing PPI degree and betweenness on a physical-interactions-only network
(`rq1.compare_interaction_types`) gives:

- Spearman correlation, `PPI_Degree_All` vs. `PPI_Degree_Physical`: **0.972**
- Spearman correlation, `PPI_Betweenness_All` vs. `PPI_Betweenness_Physical`: **0.887**
- Top-10 by degree: 9 of 10 proteins the same (AKT1 only in the all-types top 10; AURKB
  only in the physical-only top 10).
- Top-10 by betweenness: 9 of 10 the same (FLT3 only all-types; CDK2 only physical-only).
- All 28 target proteins are present in both PPI graphs - none drop out when genetic
  interactions are excluded (see `PPI_Node_Present_All`/`PPI_Node_Present_Physical`).

The hub rankings above are robust to this choice - the headline findings (weak
compound-count/centrality correlation; HDAC2, AR, CDK1 as undersampled hubs) hold on
either network definition. EGFR is the biggest mover in absolute terms (degree 3180 on
the all-types network vs. 1743 physical-only - still comfortably the top hub either way,
but almost half of its recorded interactions are genetic, not physical). See
`rq1/results/interaction_type_comparison.png` and
`rq1/results/interaction_type_comparison_summary.json` for the full comparison.
