# Data and interpretation notes

## Dataset provenance

`data/CandidateDrug4Cancer/` corresponds to the benchmark described by Ye et al., *CandidateDrug4Cancer: An Open Molecular Graph Learning Benchmark on Drug Discovery for Cancer* (arXiv:2203.00836, 2022; GLB 2021 workshop version): 54,869 cancer-related molecules, 29 ChEMBL target IDs, and 73,770 compound-target pairs. It spans preclinical, clinical, and FDA-approved compounds — it's a broad drug-target-interaction benchmark, not an FDA-approved-only cohort. The binary `label` column is a pChEMBL >= 7.0 (~100nM) bioactivity threshold, not regulatory approval status. Keep the continuous `pChEMBL_Value` around for analyses where the threshold matters.

- `cancer_all.csv`: 73,770 rows, 54,869 unique compounds, 29 ChEMBL target IDs.
- `cancer_0.2.csv`: a 14,746-row subset of `cancer_all.csv`.
- The 29 ChEMBL target IDs map to 28 gene symbols — CHEMBL262 and CHEMBL267 both correspond to GSK3B. Keep ChEMBL target identity distinct from gene symbol when it matters; decide explicitly whether to aggregate to gene level.

## Identifier mapping

`python/data/target_mapping.csv` maps each ChEMBL target ID to a gene symbol (sourced from `RQ3/data/target_name_clean.csv`). It's a useful, already-curated starting point; for anything beyond this project's scope, re-verify specific records against ChEMBL/UniProt/HGNC, since some targets may be complexes or have multiple components.

## Things worth being precise about across RQ1-4

- Node namespaces differ by layer: ChEMBL IDs, gene symbols, and UniProt accessions aren't interchangeable without an explicit conversion step.
- Compound-target associations, protein-protein physical interactions, and compound-compound shared-target projections answer different questions and have different degree interpretations — keep them distinct before combining into one graph.
- BioGRID releases change between versions (this project uses 5.0.264); interaction counts for a given protein subset can shift slightly between releases.
- "Bridge protein" (RQ3) as used in this project means a target hit by drugs from multiple Louvain communities — a cross-community label, not graph-theoretic betweenness/bridging in the PPI network. Worth stating explicitly if used in writeups.
