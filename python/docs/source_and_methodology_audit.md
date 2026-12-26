# Source and methodology audit (29 November 2026)

## Dataset provenance
The supplied `CandidateDrug4Cancer` files correspond to the benchmark described by Ye et al., *CandidateDrug4Cancer: An Open Molecular Graph Learning Benchmark on Drug Discovery for Cancer* (arXiv:2203.00836, 2022; GLB 2021 workshop version). The benchmark describes 54,869 cancer-related molecules, 29 targets and 73,770 compound–target pairs. It explicitly spans preclinical, clinical and FDA-approved compounds; it is not an FDA-approved-drugs-only cohort. The binary labels are based on a pChEMBL threshold of 7.0 (approximately 100 nM), as stated in the paper's dataset description/figure caption. Preserve continuous `pChEMBL_Value` for primary analyses and treat the binary label as a secondary derived variable.

## Supplied data checks (previously run)
- `cancer_all.csv`: 73,770 rows; 54,869 unique compounds; 29 ChEMBL target IDs; 73,770 unique compound–target pairs.
- `cancer_0.2.csv`: 14,746 rows; verified as an exact source-row subset of `cancer_all.csv` using its original row index and floating-point tolerance.
- The 29 ChEMBL target IDs correspond to 28 unique gene symbols because CHEMBL262 and CHEMBL267 both map to GSK3B. Do not silently collapse these IDs: retain ChEMBL target identity in source-level tables, and explicitly decide whether to aggregate to gene-level for PPI analysis.

## Identifier mapping
The supplied repository contains `RQ3/data/target_name_clean.csv`, a manually curated mapping from each ChEMBL target ID to a gene symbol. A normalized copy is provided at `data/raw/target_mapping.csv`. It is a useful starting point, not yet publication-grade evidence. Before PPI integration, verify each ChEMBL target record and its component/accession against ChEMBL/UniProt, and verify gene symbols against HGNC. Record target type, organism, accession, mapping source and retrieval date. Some targets may be complexes or have multiple components; do not assume one target ID always means one protein.

## Important interpretation and design issues
1. CandidateDrug4Cancer is a broad cancer-related DTI benchmark, not a list of FDA-approved oncology drugs. Avoid describing its full molecule set as FDA-approved.
2. The original RQ2 code reads FDA product information and then assigns `drug_target_oncology <- drug_target_clean` without applying a successful oncology-only filter. Its resulting cohort is therefore not a verified FDA-approved oncology cohort. The saved `oncology_drugs.csv` contains only two product records (Onureg/azacitidine), indicating the name matching was incomplete.
3. Original RQ2 merges UniProt accessions from ChEMBL drug–target data with BioGRID official gene symbols without a demonstrated identifier conversion. These node namespaces must be reconciled before combining graphs.
4. RQ3's “bridge proteins” are targets hit by drugs in multiple Louvain drug communities. This is a cross-community target definition, not graph-theoretic betweenness/bridging in the PPI network.
5. The uploaded BioGRID archive is version 5.0.250, while the original RQ2 script references 5.0.251 and a tab3 file. Version and identifier format need to be recorded and harmonized.
6. Keep the network layers distinct: compound–target associations, protein–protein physical interactions, and compound–compound shared-target projections answer different questions and have different degree interpretations.

## Recommended analysis sequence
1. Reproduce the supplied dataset audit and source-row subset check.
2. Verify target mappings and preserve both ChEMBL target IDs and gene/accession IDs.
3. Rebuild a human physical PPI graph from BioGRID with explicit organism, experimental-system, interaction-type and duplicate-edge rules.
4. Analyze the compound–target bipartite graph using continuous pChEMBL values; state the edge inclusion threshold and sensitivity analyses.
5. Integrate layers only after ID mapping; compare target connectivity in the DTI layer with PPI degree/centrality as separate quantities.
6. Use null models/permutation tests and robustness checks before biological interpretation; correct enrichment p-values for multiple testing.
7. Consider DepMap/PRISM integration only after measuring compound, target and cancer-model overlap and confirming compatible identifiers.

## Current limitations
The mapping table is inherited from the undergraduate project and has not yet been independently verified. The source data's 29 targets are a selected benchmark panel, not an unbiased census of cancer targets. The current pipeline is a scaffold and audit, not a reproduced or publication-ready study. No novelty claim should be made until a focused literature review and a feasible analysis are completed.
