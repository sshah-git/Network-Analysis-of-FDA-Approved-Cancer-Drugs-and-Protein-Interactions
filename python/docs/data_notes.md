# Data and interpretation notes

## Dataset provenance

`data/CandidateDrug4Cancer/` corresponds to the benchmark described by Ye et al., *CandidateDrug4Cancer: An Open Molecular Graph Learning Benchmark on Drug Discovery for Cancer* (arXiv:2203.00836, 2022; GLB 2021 workshop version): 54,869 cancer-related molecules, 29 ChEMBL target IDs, and 73,770 compound-target pairs. It spans preclinical, clinical, and FDA-approved compounds — it's a broad drug-target-interaction benchmark, not an FDA-approved-only cohort. The binary `label` column is a pChEMBL >= 7.0 (~100nM) bioactivity threshold, not regulatory approval status. Keep the continuous `pChEMBL_Value` around for analyses where the threshold matters.

- `cancer_all.csv`: 73,770 rows, 54,869 unique compounds, 29 ChEMBL target IDs.
- `cancer_0.2.csv`: a 14,746-row subset of `cancer_all.csv`.
- The 29 ChEMBL target IDs map to 28 gene symbols — CHEMBL262 and CHEMBL267 both correspond to GSK3B. Keep ChEMBL target identity distinct from gene symbol when it matters; decide explicitly whether to aggregate to gene level.

## Identifier mapping

`python/data/target_mapping.csv` maps each ChEMBL target ID to a gene symbol (sourced from `RQ3/data/target_name_clean.csv`). It's a useful, already-curated starting point; for anything beyond this project's scope, re-verify specific records against ChEMBL/UniProt/HGNC, since some targets may be complexes or have multiple components.

## BioGRID interaction types and research attention

BioGRID's "Experimental System Type" column separates **physical** interactions
(direct protein binding - two-hybrid, co-affinity purification, etc.) from
**genetic** ones (a functional relationship, e.g. synthetic lethality, that
doesn't imply two proteins ever touch). `data/biogrid_human_ppi.tsv` includes
both (~68% physical, ~32% genetic of ~3.06M human-only records);
`data/biogrid_human_ppi_physical.tsv` is physical-only, kept as a separate file
rather than a replacement so `rq1/network_metrics.py` can compute centrality
against both and `rq1/compare_interaction_types.py` can check whether hub
rankings are robust to this choice, rather than assuming "PPI network" means
one specific thing.

Degree in BioGRID is also partly a function of how much a protein has been
studied, not purely its biological connectivity — a heavily-researched protein
like TP53 accumulates recorded interactions faster than an understudied one
with similar true connectivity. `data/biogrid_gene_publication_counts.tsv`
(distinct PubMed IDs per gene symbol, from the same raw BioGRID release) is a
first step toward checking whether centrality patterns persist after
accounting for this research-attention effect — not yet wired into any
analysis, since the adjustment methodology (e.g. regressing degree against
publication count) hasn't been decided yet.

A protein absent from a PPI graph entirely (no BioGRID record at all) is a
different situation from one present with zero recorded partners - the
`PPI_Node_Present_All` / `PPI_Node_Present_Physical` columns in
`rq1/results/network_metrics.csv` keep these distinguishable; `PPI_Degree`
alone reports 0 for both.

## Things worth being precise about across RQ1-4

- Node namespaces differ by layer: ChEMBL IDs, gene symbols, and UniProt accessions aren't interchangeable without an explicit conversion step.
- Compound-target associations, protein-protein physical interactions, and compound-compound shared-target projections answer different questions and have different degree interpretations — keep them distinct before combining into one graph.
- BioGRID releases change between versions (this project uses 5.0.264); interaction counts for a given protein subset can shift slightly between releases.
- "Bridge protein" (RQ3) as used in this project means a target hit by drugs from multiple Louvain communities — a cross-community label, not graph-theoretic betweenness/bridging in the PPI network. Worth stating explicitly if used in writeups.
