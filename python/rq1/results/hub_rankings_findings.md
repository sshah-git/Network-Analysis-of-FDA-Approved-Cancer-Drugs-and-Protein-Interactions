# Hub ranking findings

Computed from the full `cancer_all.csv` (73,770 compound-target rows) via `rq1.network_metrics`,
`rq1.investigate_hub_rankings`, `rq1.compare_interaction_types`, and `rq1.research_attention`,
against the validated 29-protein target mapping (`rq1.validate_target_mapping` — see
"A note on the target mapping" at the end of this file).

All correlations below are Spearman rank correlations with n=29 target proteins unless stated
otherwise, reported as rho (p-value, approximate 95% CI) - see `cancer_network.stats.spearman_with_ci`
for the method (Fisher z-transform with the Bonett-Wright standard error for Spearman correlations).
With only 29 proteins, confidence intervals are wide; a small rho should be read as "not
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
8. SRC
9. HDAC6
10. AURKA

FLT3 is the one notable swap versus the degree ranking: it isn't in the degree top 10
(312, rank 17 of 29), but its betweenness (6.29e5) outranks proteins with far higher degree -
it sits on disproportionately many shortest paths between other proteins without being
directly connected to many of them itself. SRC - the protein `CHEMBL267` was corrected to map
to (see below) - makes the betweenness top 10 (rank 8) despite a middling degree (559, rank 13),
the same kind of bridging pattern.

## Do frequently-targeted proteins also rank high on PPI centrality?

- `N_Compounds` vs. `PPI_Degree_All`: rho = **0.006** (p = 0.976, 95% CI [-0.361, 0.372])
- `N_Compounds` vs. `PPI_Betweenness_All`: rho = **0.066** (p = 0.736, 95% CI [-0.309, 0.422])

Neither is statistically significant at n=29, and both confidence intervals are wide and
straddle zero - this data cannot rule out a moderate relationship, but it gives no evidence
for one either. KDR and CYP3A4 are the clearest counterexamples: both are in the top 6 by
compound count (7482 and 4054 respectively), but KDR's PPI degree (135) and CYP3A4's (17)
rank 22nd and last of the 29 proteins.

Both correlations' p-value and CI above use a large-sample (Fisher-z/t-test) approximation
that's only indicative at n=29. As a cross-check that doesn't rely on that approximation:
a 10,000-resample percentile bootstrap gives CI [-0.356, 0.373] for the degree correlation
and [-0.296, 0.415] for betweenness; a 10,000-shuffle permutation test gives p = 0.977 and
p = 0.734 respectively - both agree closely with the asymptotic numbers (`cancer_network.
stats.bootstrap_spearman_ci` / `permutation_pvalue_spearman`).

## Compound-coverage vs. network-centrality rank divergence

This is a descriptive ranking measure, not a statistical test or a claim about therapeutic
value: `N_Compounds_Rank - PPI_Degree_Rank` (1 = highest in each ranking), in
`rq1/results/undersampled_hubs.csv`. A large positive value means a protein ranks far lower
on compound count than it does on PPI degree - nothing more.

| Protein | N_Compounds | Compound rank | PPI_Degree_All | PPI_Degree rank | Divergence |
|---|---|---|---|---|---|
| HDAC2 | 1187 | 25 | 1366 | 3 | 22 |
| AR | 1488 | 22 | 959 | 5 | 17 |
| CDK1 | 929 | 28 | 579 | 12 | 16 |
| CDK2 | 1431 | 24 | 789 | 9 | 15 |
| GSK3B | 2096 | 15 | 1631 | 2 | 13 |
| AURKB | 1475 | 23 | 766 | 11 | 12 |
| RET | 527 | 29 | 272 | 18 | 11 |
| ERBB2 | 1831 | 18 | 856 | 8 | 10 |
| PDGFRB | 1135 | 26 | 211 | 20 | 6 |
| HDAC6 | 2486 | 12 | 929 | 7 | 5 |

HDAC2 has the largest divergence: rank 25 of 29 by compound count but rank 3 by PPI degree.
AR and CDK1 show the same pattern at a smaller scale. See `rq1/results/rank_divergence.png`
for the full picture - `N_Compounds` vs. `PPI_Degree_All` for all 29 proteins, with these
flagged.

## Are the rankings robust to the interaction-type definition?

BioGRID's `biogrid_human_ppi.tsv` is an **all-interaction network** - it includes both
physical interactions (direct protein binding) and genetic ones (functional relationships,
like synthetic lethality, that don't imply physical contact), so it is not itself a
conventional physical PPI network. Recomputing degree and betweenness on
`biogrid_human_ppi_physical.tsv` (physical-only) via `rq1.compare_interaction_types` gives:

- `PPI_Degree_All` vs. `PPI_Degree_Physical`: rho = **0.974** (p = 5.0e-19, 95% CI [0.936, 0.990])
- `PPI_Betweenness_All` vs. `PPI_Betweenness_Physical`: rho = **0.881** (p = 2.9e-10, 95% CI [0.729, 0.950])
- Top-10 by degree: 9 of 10 proteins the same (AKT1 only in the all-interaction top 10; AURKB
  only in the physical-only top 10).
- Top-10 by betweenness: 9 of 10 the same (FLT3 only all-interaction; AR only physical-only).
- All 29 target proteins are present in both networks (`PPI_Node_Present_All`/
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

The obvious way to check this - correlating `PPI_Degree_All` against
`data/biogrid_gene_publication_counts.tsv` (distinct PubMed IDs cited by a gene's own BioGRID
interaction records) - turns out to be close to circular: that publication count is generated
by the same curation process that produces PPI degree, so a strong correlation between the two
mostly just restates "proteins with more recorded interactions have more interactions cited."
It's better read as "BioGRID curation intensity" than independent research attention, and
checking against it alone would overstate how much attention explains the findings. `rq1.
research_attention` uses it only as a secondary comparison, and instead fetches a genuinely
independent measure via the Europe PMC REST API (`cancer_network/europepmc.py`,
`data/europepmc_gene_publication_counts.tsv`): the count of MEDLINE-indexed articles with a
gene's symbol in the title. (`AR`, `KIT`, and `MET` are flagged as ambiguous symbols that
collide with ordinary words/acronyms - see that script's docstring - but a sensitivity check
excluding all three, below, doesn't change the conclusion.)

- `PPI_Degree_All` vs. `N_EuropePMC_Title_Hits` (the independent measure): rho = **0.249**
  (p = 0.193, 95% CI [-0.136, 0.568]) - **not significant**. Fitting
  `log(1+PPI_Degree_All)` against `log(1+N_EuropePMC_Title_Hits)` (OLS) gives R² = **0.09**.
- `PPI_Degree_All` vs. `N_BioGRID_Curated_Publications` (the circular, BioGRID-internal
  measure): rho = 0.887 (p = 1.5e-10), R² = 0.79 - strong, as expected given how it's
  constructed, and not treated as evidence of genuine research-attention bias.
- `N_Compounds` vs. `N_EuropePMC_Title_Hits`: rho = **0.249** (p = 0.192) - not significant.
  How much independent literature attention a protein has received shows no detectable
  relationship with how many drugs this dataset tests against it.
- Partial Spearman correlation of `N_Compounds` vs. `PPI_Degree_All`, controlling for
  `N_EuropePMC_Title_Hits` (`cancer_network.stats.partial_spearman`, the same approach R's
  `ppcor::pcor.test` and Python's `pingouin.partial_corr` use): rho = **-0.060** (p = 0.763,
  df = 26) - essentially unchanged from the raw 0.006, and still not significant.
- Same partial correlation controlling for the BioGRID-internal count instead: rho = -0.041
  (p = 0.835) - also unchanged.
- Sensitivity check excluding the three flagged ambiguous symbols (AR, KIT, MET; n=26): rho =
  -0.116 (p = 0.582) - still null, confirming the result isn't driven by their noise.
- Both the raw correlation and the primary (EuropePMC-controlled) partial correlation above
  are cross-checked with a 10,000-resample bootstrap CI and a 10,000-permutation test, since
  the asymptotic p-value/CI is only an approximation at n=29: bootstrap CI [-0.356, 0.373] /
  permutation p=0.977 for the raw correlation, and bootstrap CI [-0.457, 0.316] / permutation
  p=0.761 for the partial correlation - both agree closely with the asymptotic numbers above
  (`cancer_network.stats.bootstrap_spearman_ci`/`bootstrap_partial_spearman_ci`,
  `permutation_pvalue_spearman`/`permutation_pvalue_partial_spearman`). The partial
  correlation's permutation test specifically uses a Freedman-Lane procedure rather than
  naively permuting `N_Compounds`: `N_Compounds` and `N_EuropePMC_Title_Hits` are themselves
  correlated (rho~0.25), and naively permuting `N_Compounds` would destroy that relationship
  too, rather than just the one being tested - a real theoretical problem for a conditional
  permutation test (Anderson & Legendre 1999; Legendre 2000), independent of its size in any
  one simulation. `tests/test_stats.py`'s 300-trial calibration tests are a fast regression
  guard; the more meaningful calibration evidence is a thorough validation
  (`tests/validate_freedman_lane_calibration.py`: a 12-condition grid across 3 sample sizes
  and 4 x-z correlation strengths at 2000 trials/cell, with deterministic seeding so the study
  reproduces exactly on rerun, plus three independent 1000-trial paired comparisons), which
  found Freedman-Lane well-calibrated under the linear-Gaussian conditions it tests: 11 of the
  12 grid cells' 95% Wilson CIs comfortably contain the nominal 5% alpha, and the twelfth
  (n=50, x-z correlation~0.9, rejection rate 6.1%, CI [5.1%, 7.2%]) is only marginally outside
  it - roughly the ~0.6 false exclusions that would be expected by chance alone if the 12
  cells were independent 95% intervals with their stated marginal coverage. They are not
  fully independent as implemented (the grid script reuses the same permutation-step seed
  sequence across all 12 cells, varying only the underlying simulated x/y/z data per cell), so
  that 0.6 figure is a rough sanity check, not a rigorous joint-probability claim. Freedman-
  Lane also retains ~97-98% power to detect a real injected partial effect. It did
  *not* find a reliable, reproducible difference between Freedman-Lane and the naive scheme
  in this particular linear-Gaussian simulation design: the three 1000-trial paired
  comparisons gave 13-vs-5 (naive rejecting more, p~0.10), 8-vs-9 (a coin flip, p=1.0), and
  17-vs-7 (naive rejecting more again, p=0.064) discordant pairs - two of three lean toward
  the naive scheme over-rejecting (the direction theory predicts), but none reaches
  significance individually, and the magnitude varies a lot between runs, consistent with a
  real-but-small gap that 1000 paired trials isn't quite powered to confirm, or with no
  detectable gap at all - this evidence alone can't distinguish those. An earlier, less
  careful 150-trial check that reported the naive scheme at ~8.7% vs. Freedman-Lane's ~5.3%
  was mostly Monte Carlo noise, not a reliable estimate, and has been corrected. Freedman-Lane
  remains the method used here because, unlike the naive scheme, it preserves the fitted
  rank(y)~rank(z) relationship from the reduced model rather than destroying it - a property
  that holds given the reduced-model-fit and residual-exchangeability assumptions
  (`cancer_network/stats.py`'s docstring), not an unconditional guarantee for any x-z
  relationship or residual structure. This simulation only demonstrates good calibration for
  a family of linear-Gaussian data-generating processes, not a proof of validity for every
  possible one - the real RQ1 data or a different confounding structure could easily behave
  differently than this toy simulation does. In this particular dataset the two methods
  happen to land on almost the same p-value
  regardless (0.761 either way) - the finding itself was already robust to this choice.

A further limitation of the Europe PMC measure itself, beyond the three flagged ambiguous
symbols: a title match only proves the gene symbol appears in the title, not that the article
is actually about that gene - the symbol could be a protein-family abbreviation, an assay or
technique acronym, or otherwise repurposed. This proxy is kept as the first independent
publication-count measure (it meaningfully avoids BioGRID's curation circularity), but a more
rigorous version would query by NCBI Gene ID with gene-specific search strategies incorporating
known synonyms/aliases (e.g. via PubTator3 or gene2pubmed) rather than a bare symbol-in-title
match - noted as future work, not attempted here. See `cancer_network/europepmc.py`.

So: the earlier characterization of this relationship (BioGRID-internal publication count vs.
PPI degree, R² = 0.79) measured curation intensity against itself, not research attention
against biology - it was not a meaningful check of whether "research attention" explains the
findings. Using Europe PMC's independent publication-count proxy instead, PPI degree is
**not** well explained by research attention (R² = 0.09, not significant), and the headline
finding - compound coverage and PPI centrality are uncorrelated - holds up whichever
publication measure is used to control for it. Raw numbers in
`rq1/results/research_attention_summary.json`; per-protein values in
`rq1/results/research_attention.csv`.

## A note on the target mapping

All 29 ChEMBL-target-ID → gene-symbol mappings used throughout this file were validated
against ChEMBL's own target records (`rq1.validate_target_mapping` - see
`rq1/results/target_mapping_validation.csv`). That check caught one real error inherited from
the upstream CandidateDrug4Cancer benchmark dataset itself: `CHEMBL267` had been mapped to
`GSK3B` (recorded as a duplicate of `CHEMBL262`, also `GSK3B`), but ChEMBL's current record for
`CHEMBL267` is `SRC` (UniProt P12931) - a different protein. Fixed in
`python/data/target_mapping.csv`; all numbers in this file reflect the corrected 29-protein set
(not the earlier, erroneous 28-gene-symbol version). See `python/docs/data_notes.md` and
`python/rq1/README.md`.
