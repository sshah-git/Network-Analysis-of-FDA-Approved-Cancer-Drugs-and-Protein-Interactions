# RQ1 + RQ4 — Python

- **RQ1**: Which proteins act as central hubs in the drug-target interaction network?
- **RQ4**: Which proteins are co-targeted by multiple drugs?

R version: [`../../RQ1-RQ4/`](../../RQ1-RQ4/).

## What the script does

1. Load `cancer_all.csv`, map `Target_ID` to a gene symbol (`cancer_network/data.py:map_to_gene_symbols`, using `python/data/target_mapping.csv`), drop unmapped rows. The gene-symbol mapping is what lets the compound-target data join against BioGRID's protein identifiers.
2. Build a graph: drug nodes (ChEMBL_ID) + protein nodes (gene symbol), with drug-target edges plus protein-protein edges from the human BioGRID PPI list, restricted to the drug-target proteins.
3. Compute degree and betweenness centrality (`igraph`) on the combined graph; report the top 10 proteins by degree (RQ1).
4. Count unique drugs per target, for targets hit by more than one drug (RQ4).
5. Render the top hubs and the target protein-protein subnetwork as figures (see Visuals below).

One identifier detail worth knowing: CHEMBL262 and CHEMBL267 both map to the gene symbol `GSK3B` (two ChEMBL target records, same underlying gene) - see `python/docs/data_notes.md`. A drug tested against both still ends up as one edge to `GSK3B` in this gene-level graph, not two.

## Visuals

`rq1/visualize.py` generates two figures the original console-based output didn't have:

- **`results/top_hubs.png`** — horizontal bar chart of the top 10 hub proteins by degree, colored by betweenness, with exact values labeled.
- **`results/target_ppi_network.png`** — the protein-protein subnetwork among the 28 drug-target proteins, node size by degree and hub proteins highlighted, labeled by gene symbol. Much more legible than plotting the full ~55,000-node drug-protein-PPI graph directly.

## Run it

```bash
cd python
.venv/bin/python -m rq1.reproduce_rq1
.venv/bin/python -m rq1.visualize
```

Writes `top_hubs.csv`, `co_targeted.csv`, `run_summary.json`, `top_hubs.png`, and `target_ppi_network.png` to `rq1/results/`.
