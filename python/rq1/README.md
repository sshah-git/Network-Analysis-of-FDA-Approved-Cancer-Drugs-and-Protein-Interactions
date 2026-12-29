# RQ1 — Python

**RQ1**: Which proteins act as central hubs in the drug-target interaction network?

R version: [`../../RQ1-RQ4/`](../../RQ1-RQ4/) (combined with RQ4 there; split apart here - see [`../rq4/README.md`](../rq4/README.md)).

## What the script does

1. Load `cancer_all.csv`, map `Target_ID` to a gene symbol (`cancer_network/data.py:map_to_gene_symbols`, using `python/data/target_mapping.csv`), drop unmapped rows. The gene-symbol mapping is what lets the compound-target data join against BioGRID's protein identifiers.
2. Build a graph: drug nodes (ChEMBL_ID) + protein nodes (gene symbol), with drug-target edges plus protein-protein edges from the human BioGRID PPI list, restricted to the drug-target proteins.
3. Compute degree and betweenness centrality (`igraph`) on the combined graph; report the top 10 proteins by degree.
4. Render the top hubs and the target protein-protein subnetwork as figures (see Visuals below).

One identifier detail worth knowing: CHEMBL262 and CHEMBL267 both map to the gene symbol `GSK3B` (two ChEMBL target records, same underlying gene) - see `python/docs/data_notes.md`. A drug tested against both still ends up as one edge to `GSK3B` in this gene-level graph, not two.

## Visuals

`rq1/visualize.py` generates two figures the original console-based output didn't have:

- **`results/top_hubs.png`** — horizontal bar chart of the top 10 hub proteins by degree, colored by betweenness, with exact values labeled.
- **`results/target_ppi_network.png`** — the protein-protein subnetwork among the 28 drug-target proteins, node size by degree and hub proteins highlighted, labeled by gene symbol. Much more legible than plotting the full ~55,000-node drug-protein-PPI graph directly.

## Network metrics, kept separate

`rq1.analysis`'s "Degree" is the degree in the *combined* drug+PPI graph - but as the figures above show, some of the biggest "hubs" (KDR, CYP3A4) have **zero** PPI edges to any other drug target. Their huge combined degree is entirely from compound count, not PPI biology. That's a real risk: a protein tested against by thousands of compounds looks like a central "hub" even with no genuine network centrality at all.

`rq1/network_metrics.py` separates this out into one table per target protein, so compound coverage and biological centrality can't get silently conflated:

- **`N_Compounds`** — distinct drugs tested against this target (a property of the dataset's assay coverage, not the protein's biology).
- **`PPI_Degree_All`** / **`PPI_Betweenness_All`** — centrality in the full human **all-interaction BioGRID network** (~21,000 proteins, not just the 28 drug targets, every experimental system type) - independent of the drug data entirely. Not itself a conventional physical PPI network - see `PPI_Degree_Physical` below.
- **`PPI_Degree_Physical`** / **`PPI_Betweenness_Physical`** — the same, on a physical-interactions-only BioGRID network, the closer match to a conventional PPI network (see "Interaction type robustness" below).
- **`PPI_Node_Present_All`** / **`PPI_Node_Present_Physical`** — whether the protein appears in that PPI graph at all. A missing protein (`False`) is not the same as one present with zero recorded partners (`True`, degree 0) - see `python/docs/data_notes.md`.
- **`Combined_Degree`** — degree in the combined drug+PPI graph (what `rq1.analysis` reports as "Degree"), included for comparison.

Computing betweenness across the full ~21,000-node human interactome twice (once per interaction-type graph) is the expensive part - expect several minutes.

## Interaction type robustness

BioGRID separates **physical** interactions (direct protein binding) from **genetic** ones (functional relationships, like synthetic lethality, that don't imply physical contact) - see `python/docs/data_notes.md`. `rq1/compare_interaction_types.py` checks whether the hub rankings above depend on which one "PPI network" means: Spearman correlation between `PPI_Degree_All` and `PPI_Degree_Physical`, and how much the top-10 lists overlap between the two. Short version: they're robust - Spearman ~0.97 (degree) / ~0.89 (betweenness), 9-of-10 top-hub overlap either way. Full write-up: [`results/hub_rankings_findings.md`](results/hub_rankings_findings.md); raw numbers in `results/interaction_type_comparison_summary.json`.

## Investigating the hub rankings

`rq1/investigate_hub_rankings.py` takes `network_metrics.csv` and asks: which proteins actually rank highest on real PPI centrality, do those line up with the proteins most tested against, and which proteins show the largest compound-coverage-versus-network-centrality rank divergence (a descriptive measure - see the function's docstring - not a statistical test or a claim about therapeutic value)? Correlations use Spearman rank correlation with significance (rho, n, p-value, approximate 95% CI via `cancer_network.stats.spearman_with_ci`) rather than a bare point estimate, since a small rho at n=28 doesn't by itself mean "no relationship." These questions are asked against `PPI_Degree_All`/`PPI_Betweenness_All` (every interaction type) - see "Interaction type robustness" above for whether that choice matters.

Full write-up with the actual numbers: [`results/hub_rankings_findings.md`](results/hub_rankings_findings.md).

## Does research attention explain the findings?

BioGRID degree partly reflects how intensively a protein has been studied, not just its biology (TP53 is the extreme case - see `python/docs/data_notes.md`). `rq1/research_attention.py` checks this against `data/biogrid_gene_publication_counts.tsv`: fits `log(1+PPI_Degree_All)` against `log(1+N_Publications)` (OLS), then re-correlates `N_Compounds` against the residuals (the part of PPI degree publication count doesn't explain) to see whether the compound-vs-centrality finding above survives controlling for research attention. Short version: PPI degree is strongly explained by publication count (R² = 0.79), but the compound-vs-centrality correlation is essentially unchanged after adjusting for it (0.083 raw vs. -0.037 adjusted, neither significant) - see [`results/hub_rankings_findings.md`](results/hub_rankings_findings.md) for the full numbers.

## Run it

```bash
cd python
.venv/bin/python -m rq1.analysis
.venv/bin/python -m rq1.visualize
.venv/bin/python -m rq1.network_metrics
.venv/bin/python -m rq1.investigate_hub_rankings
.venv/bin/python -m rq1.compare_interaction_types
.venv/bin/python -m rq1.research_attention
```

Writes `top_hubs.csv`, `run_summary.json`, `top_hubs.png`, `target_ppi_network.png`, `network_metrics.csv`, `top_ppi_degree.csv`, `top_ppi_betweenness.csv`, `undersampled_hubs.csv`, `hub_rankings_summary.json`, `rank_divergence.png`, `interaction_type_comparison_summary.json`, `interaction_type_comparison.png`, `research_attention.csv`, `research_attention_summary.json`, and `research_attention.png` to `rq1/results/`.
