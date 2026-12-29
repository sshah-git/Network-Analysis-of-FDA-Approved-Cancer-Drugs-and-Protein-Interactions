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

`rq1/network_metrics.py` separates this out into one table per target protein with four distinct quantities, so compound coverage and biological centrality can't get silently conflated:

- **`N_Compounds`** — distinct drugs tested against this target (a property of the dataset's assay coverage, not the protein's biology).
- **`PPI_Degree`** / **`PPI_Betweenness`** — centrality in the full human PPI network (~21,000 proteins, not just the 28 drug targets) - independent of the drug data entirely.
- **`Combined_Degree`** — degree in the combined drug+PPI graph (what `rq1.analysis` reports as "Degree"), included for comparison.

Computing betweenness across the full ~21,000-node, ~1.16M-edge human interactome (rather than just the tiny 28-node drug-target subgraph) is the expensive part - expect several minutes.

## Run it

```bash
cd python
.venv/bin/python -m rq1.analysis
.venv/bin/python -m rq1.visualize
.venv/bin/python -m rq1.network_metrics
```

Writes `top_hubs.csv`, `run_summary.json`, `top_hubs.png`, `target_ppi_network.png`, and `network_metrics.csv` to `rq1/results/`.
