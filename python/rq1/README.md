# RQ1 — Python

**RQ1**: To what extent does the number of cancer-associated compounds tested against a protein correspond to its network centrality within the human protein-protein interaction network? (The original framing - "which proteins act as central hubs in the drug-target interaction network" - undersold this: as "Network metrics, kept separate" below explains, a protein's position in that combined drug-target+PPI graph is driven mostly by how many compounds this dataset happens to test against it, not by real network biology. This refined question is what the analysis below, starting with "Network metrics, kept separate," actually answers.)

R version: [`../../RQ1-RQ4/`](../../RQ1-RQ4/) (combined with RQ4 there; split apart here - see [`../rq4/README.md`](../rq4/README.md)).

## What the script does

1. Load `cancer_all.csv`, map `Target_ID` to a gene symbol (`cancer_network/data.py:map_to_gene_symbols`, using `python/data/target_mapping.csv`), drop unmapped rows. The gene-symbol mapping is what lets the compound-target data join against BioGRID's protein identifiers.
2. Build a graph: drug nodes (ChEMBL_ID) + protein nodes (gene symbol), with drug-target edges plus protein-protein edges from the human BioGRID PPI list, restricted to the drug-target proteins.
3. Compute degree and betweenness centrality (`igraph`) on the combined graph; report the top 10 proteins by degree.
4. Render the top hubs and the target protein-protein subnetwork as figures (see Visuals below).

`python/data/target_mapping.csv`'s 29 ChEMBL target IDs are validated against ChEMBL's own target records (`rq1/validate_target_mapping.py`) and map to 29 distinct gene symbols - see "Validating the target mapping" below and `python/docs/data_notes.md`.

## Visuals

`rq1/visualize.py` generates two figures the original console-based output didn't have:

- **`results/top_hubs.png`** — horizontal bar chart of the top 10 hub proteins by degree, colored by betweenness, with exact values labeled.
- **`results/target_ppi_network.png`** — the protein-protein subnetwork among the 29 drug-target proteins, node size by degree and hub proteins highlighted, labeled by gene symbol. Much more legible than plotting the full ~55,000-node drug-protein-PPI graph directly.

## Network metrics, kept separate

`rq1.analysis`'s "Degree" is the degree in the *combined* drug+PPI graph - but as the figures above show, some of the biggest "hubs" (KDR, CYP3A4) have **zero** PPI edges to any other drug target. Their huge combined degree is entirely from compound count, not PPI biology. That's a real risk: a protein tested against by thousands of compounds looks like a central "hub" even with no genuine network centrality at all.

`rq1/network_metrics.py` separates this out into one table per target protein, so compound coverage and biological centrality can't get silently conflated:

- **`N_Compounds`** — distinct drugs tested against this target (a property of the dataset's assay coverage, not the protein's biology).
- **`PPI_Degree_All`** / **`PPI_Betweenness_All`** — centrality in the full human **all-interaction BioGRID network** (~21,000 proteins, not just the 29 drug targets, every experimental system type) - independent of the drug data entirely. Not itself a conventional physical PPI network - see `PPI_Degree_Physical` below.
- **`PPI_Degree_Physical`** / **`PPI_Betweenness_Physical`** — the same, on a physical-interactions-only BioGRID network, the closer match to a conventional PPI network (see "Interaction type robustness" below).
- **`PPI_Node_Present_All`** / **`PPI_Node_Present_Physical`** — whether the protein appears in that PPI graph at all. A missing protein (`False`) is not the same as one present with zero recorded partners (`True`, degree 0) - see `python/docs/data_notes.md`.
- **`Combined_Degree`** — degree in the combined drug+PPI graph (what `rq1.analysis` reports as "Degree"), included for comparison.

Computing betweenness across the full ~21,000-node human interactome twice (once per interaction-type graph) is the expensive part - expect several minutes.

## Interaction type robustness

BioGRID separates **physical** interactions (direct protein binding) from **genetic** ones (functional relationships, like synthetic lethality, that don't imply physical contact) - see `python/docs/data_notes.md`. `rq1/compare_interaction_types.py` checks whether the hub rankings above depend on which one "PPI network" means: Spearman correlation between `PPI_Degree_All` and `PPI_Degree_Physical`, and how much the top-10 lists overlap between the two. Short version: they're robust - Spearman ~0.97 (degree) / ~0.89 (betweenness), 9-of-10 top-hub overlap either way. Full write-up: [`results/hub_rankings_findings.md`](results/hub_rankings_findings.md); raw numbers in `results/interaction_type_comparison_summary.json`.

## Investigating the hub rankings

`rq1/investigate_hub_rankings.py` takes `network_metrics.csv` and asks: which proteins actually rank highest on real PPI centrality, do those line up with the proteins most tested against, and which proteins show the largest compound-coverage-versus-network-centrality rank divergence (a descriptive measure - see the function's docstring - not a statistical test or a claim about therapeutic value)? Correlations use Spearman rank correlation with significance (rho, n, p-value, approximate 95% CI via `cancer_network.stats.spearman_with_ci`) rather than a bare point estimate, since a small rho at n=29 doesn't by itself mean "no relationship." At only 29 proteins, that confidence interval is itself a large-sample approximation, so each correlation also reports a percentile-bootstrap CI and a permutation-test p-value (`cancer_network.stats.bootstrap_spearman_ci` / `permutation_pvalue_spearman`, which resample/shuffle the data directly rather than relying on the asymptotic formula) - all three methods agree closely here. These questions are asked against `PPI_Degree_All`/`PPI_Betweenness_All` (every interaction type) - see "Interaction type robustness" above for whether that choice matters.

Full write-up with the actual numbers: [`results/hub_rankings_findings.md`](results/hub_rankings_findings.md).

## Validating the target mapping

`python/data/target_mapping.csv`'s 29 ChEMBL-target-ID → gene-symbol pairs were originally inherited from the original project's manually curated `target_name_clean.csv`. `rq1/validate_target_mapping.py` checks every one of them against ChEMBL's own target records via the ChEMBL REST API: is the target a `SINGLE PROTEIN` (not a complex or family with multiple components), and does the project's claimed gene symbol match ChEMBL's official `GENE_SYMBOL` synonym for that target?

This caught one real error, inherited from the upstream CandidateDrug4Cancer benchmark dataset itself (not introduced by this project): `CHEMBL267` had been mapped to `GSK3B`, recorded as a "duplicate" of `CHEMBL262` (also `GSK3B`) - but ChEMBL's current record for `CHEMBL267` is `SRC` (UniProt P12931), a different protein. Fixed in `target_mapping.csv`; all 29 targets now confirmed `SINGLE PROTEIN` with a matching official gene symbol, 0 mismatches. Full results: `results/target_mapping_validation.csv` / `results/target_mapping_validation_summary.json`.

## Does research attention explain the findings?

BioGRID degree partly reflects how intensively a protein has been studied, not just its biology (TP53 is the extreme case - see `python/docs/data_notes.md`). But checking this against `data/biogrid_gene_publication_counts.tsv` (distinct PubMed IDs cited by a gene's own BioGRID interaction records) is close to circular - that count comes from the same curation process that produces PPI degree, so a strong correlation between them mostly restates "more recorded interactions cites more papers," not "attention explains centrality." `rq1/research_attention.py` instead fetches a genuinely independent measure via the Europe PMC REST API (`cancer_network/europepmc.py`): the count of MEDLINE-indexed articles with a gene's symbol in the title, written to `data/europepmc_gene_publication_counts.tsv`.

Against that independent measure, PPI degree is **not** well explained by research attention: fitting `log(1+PPI_Degree_All)` against `log(1+N_EuropePMC_Title_Hits)` gives R² = 0.09 (rho = 0.25, p = 0.19, not significant) - a world away from the R² = 0.79 the BioGRID-internal count gives, confirming that the BioGRID-internal figure was mostly measuring curation intensity against itself. The compound-vs-centrality finding above holds up controlling for either measure: a partial Spearman correlation (`cancer_network.stats.partial_spearman`, the same approach R's `ppcor::pcor.test`/Python's `pingouin.partial_corr` use) of `N_Compounds` vs. `PPI_Degree_All` controlling for `N_EuropePMC_Title_Hits` gives rho = -0.06 (p = 0.76, confirmed by a bootstrap CI and a Freedman-Lane permutation test - see "Methodology & limitations" below and `rq1/research_attention.py`), essentially unchanged from the raw 0.006 - see [`results/hub_rankings_findings.md`](results/hub_rankings_findings.md) for the full numbers, including a sensitivity check excluding three gene symbols (AR, KIT, MET) that collide with ordinary English words in Europe PMC's title search.

The Europe PMC title-hit count is itself an imperfect proxy beyond those three flagged symbols: a title match only proves the gene symbol appears in the title, not that the article is actually about that gene - a symbol can double as a protein-family abbreviation, assay/technique acronym, or other term. It's kept as a meaningful first independent measure (it doesn't share BioGRID's curation circularity), but a more rigorous version would query by NCBI Gene ID with gene-specific search strategies incorporating known synonyms/aliases (e.g. via PubTator3 or NCBI's gene2pubmed) rather than a bare symbol-in-title match - see `cancer_network/europepmc.py` for the full discussion. That's future work, not something done here.

## Methodology & limitations

A consolidated summary of the choices and caveats behind these results:

- **Sample size.** n=29 target proteins throughout. Every correlation is reported with its
  own significance test (rho, p-value, approximate 95% CI - `cancer_network.stats.spearman_with_ci`
  / `partial_spearman`), not a bare point estimate, because at this sample size a small rho
  cannot be distinguished from "truly no relationship" without one. A non-significant result
  here means "this data gives no evidence of a relationship," not "there is definitely no
  relationship" - the confidence intervals are wide enough that a moderate true effect
  wouldn't necessarily show up as significant. Because that CI and p-value are themselves a
  large-sample approximation that's only indicative at n=29, the two headline correlations
  (`N_Compounds` vs. `PPI_Degree_All`, and the partial correlation controlling for
  `N_EuropePMC_Title_Hits`) are cross-checked with a percentile bootstrap
  (`cancer_network.stats.bootstrap_spearman_ci`/`bootstrap_partial_spearman_ci`) and a
  permutation test - both agree closely with the asymptotic numbers here. For the partial
  correlation specifically, the permutation test uses a Freedman-Lane procedure
  (`cancer_network.stats.permutation_pvalue_partial_spearman`) rather than naively permuting
  `N_Compounds`: that variable is itself correlated with `N_EuropePMC_Title_Hits` (rho~0.25),
  and a naive permutation would destroy that relationship too, mis-calibrating the null
  distribution - a real theoretical problem (Anderson & Legendre 1999; Legendre 2000)
  independent of its size in any one simulation. `tests/test_stats.py` is a fast 300-trial
  regression guard; the more meaningful calibration evidence is `tests/validate_freedman_
  lane_calibration.py` (a 12-condition grid across sample sizes and x-z correlation strengths
  at 2000 trials/cell, with deterministic seeding so the study reproduces exactly on rerun,
  plus three 1000-trial paired comparisons), which finds Freedman-Lane well-calibrated under
  the linear-Gaussian conditions it tests - 11 of 12 grid cells' Wilson CIs comfortably
  contain the nominal 5% alpha, and the twelfth is only marginally outside it (roughly the
  number of false exclusions chance alone would produce if the 12 cells were independent 95%
  intervals with their stated marginal coverage - they aren't fully independent as
  implemented, since the grid reuses the same permutation seed sequence across cells, so this
  is a rough sanity check, not an exact probability) - and has power to detect a real effect
  (~97%). It did *not*, honestly, find a reliable, reproducible difference from the naive
  scheme it replaced in this particular simulation design: the three paired comparisons
  leaned (non-significantly) toward the naive scheme over-rejecting in two of three runs, but
  none reached significance and the sizes varied a lot run to run. Freedman-Lane is used
  regardless because, unlike the naive scheme, it preserves the fitted rank(y)~rank(z)
  relationship under the reduced model rather than destroying it - a property that holds
  given the reduced-model-fit and residual-exchangeability assumptions stated in
  `cancer_network/stats.py`'s docstring, not an unconditional guarantee for any x-z
  relationship or residual structure - see that docstring and
  `results/hub_rankings_findings.md` for the full, honest account of this investigation.
- **Degree vs. centrality.** The dataset's raw "Degree" (drug-target edges + PPI edges in one
  combined graph) conflates assay coverage with network biology - see "Network metrics, kept
  separate" above. All of the correlation/divergence analysis here uses `PPI_Degree_All`/
  `PPI_Betweenness_All` computed on the full ~21,000-node interactome instead, independent of
  the drug data.
- **Interaction type.** "PPI network" is ambiguous between BioGRID's all-interaction network
  (physical + genetic) and a physical-only one; both are computed and compared (see
  "Interaction type robustness"), and the hub rankings turn out to be robust to this choice.
- **Research attention.** The obvious way to check for publication-count bias - BioGRID's own
  per-gene publication count - is close to circular, since it's generated by the same curation
  process as PPI degree. An independent measure (Europe PMC title-hit counts) is used instead,
  with three known-ambiguous gene symbols (AR, KIT, MET) flagged and a sensitivity check
  excluding them - see "Does research attention explain the findings?" above. That measure is
  itself an approximation: a title match proves the symbol appears in the title, not that the
  article is about that specific gene (the three flagged symbols are the clearest cases, but
  not the only possible ones). A more rigorous version - NCBI Gene ID-based search with
  synonyms/aliases - is noted as future work rather than attempted here.
- **Target mapping.** All 29 ChEMBL-target-ID → gene-symbol pairs are validated against
  ChEMBL's own target records (`rq1.validate_target_mapping`), which caught and corrected one
  real mismapping inherited from the upstream dataset (`CHEMBL267`: `GSK3B` → `SRC`) - see
  "Validating the target mapping" above.
- **Remaining limitations not addressed here**: `N_Compounds` reflects this specific dataset's
  assay coverage (which targets CandidateDrug4Cancer happened to test), not drug-discovery
  interest in general; BioGRID interaction counts reflect its 5.0.264 release and will shift
  slightly between releases; and "hub" here always means graph-theoretic centrality in a
  curated interaction database, not a claim about biological importance or therapeutic
  potential.

## Run it

```bash
cd python
.venv/bin/python -m rq1.validate_target_mapping
.venv/bin/python -m rq1.analysis
.venv/bin/python -m rq1.visualize
.venv/bin/python -m rq1.network_metrics
.venv/bin/python -m rq1.fetch_independent_publication_counts
.venv/bin/python -m rq1.investigate_hub_rankings
.venv/bin/python -m rq1.compare_interaction_types
.venv/bin/python -m rq1.research_attention
```

Writes `target_mapping_validation.csv`, `target_mapping_validation_summary.json`, `top_hubs.csv`, `run_summary.json`, `top_hubs.png`, `target_ppi_network.png`, `network_metrics.csv`, `top_ppi_degree.csv`, `top_ppi_betweenness.csv`, `undersampled_hubs.csv`, `hub_rankings_summary.json`, `rank_divergence.png`, `interaction_type_comparison_summary.json`, `interaction_type_comparison.png`, `research_attention.csv`, `research_attention_summary.json`, and `research_attention.png` to `rq1/results/` (`fetch_independent_publication_counts` writes `data/europepmc_gene_publication_counts.tsv` instead, one level up).
