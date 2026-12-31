# RQ2 — Python

**RQ2 (primary):** Among FDA/EMA-approved cancer drugs with a resolvable human-protein mechanism of action, do drugs that share no direct molecular target nonetheless act on proteins that are close together in the human protein-protein interaction network — and are there cancer-gene-relevant network regions that current approved therapeutics reach rarely or not at all?

**RQ2b (secondary, exploratory):** Do investigational (non-approved) cancer compounds extend target coverage into PPI-network regions that approved drugs do not reach, and if so, where?

R version: [`../../RQ2/`](../../RQ2/). This is **not** a port of that R analysis — see "Why this isn't a port" below for a from-scratch reconstruction of why its results aren't usable as a starting point, matching the discipline RQ1 applied to the original drug-sensitivity framing.

Status: **Stage 1 complete, pending review.** Network-proximity analysis and community detection (Stages 2+) have not started — see "Planned next stages" below.

## Why this isn't a port

The original R RQ2 pipeline (`RQ2/rcode/`) has three fatal issues, reconstructed from the committed code and its actual output, not assumed:

1. **The "oncology" filter was built but never applied.** `network_rcode.R` constructs an oncology drug list from FDA data + a regex-scraped spreadsheet, then at the point it should restrict the drug-target table to that list, just assigns the unfiltered full ChEMBL `drug_mechanism` table instead. Verified directly: `RQ2/results/drug_target_oncology.csv` is byte-identical to `drug_target_network.csv`, and includes non-cancer drugs like ABCIXIMAB, OMEPRAZOLE, and ALPRAZOLAM.
2. **An ID-namespace bug makes the network-proximity question impossible to answer as written.** The bipartite drug-target graph's protein nodes are UniProt accessions; BioGRID's PPI graph is keyed by gene symbol. `igraph::union()`-ing them doesn't connect drug targets to the real PPI network at all — confirmed by checking `data/biogrid_human_ppi.tsv`'s actual node naming directly.
3. **Downstream of (2), the bridge-protein and enrichment code is dead or broken** (a betweenness join that's almost all `NA`, a `desc(..., na.rm=TRUE)` call that isn't valid R syntax, an enrichment branch gated on a variable that's never defined). This matches the results folder exactly: none of `protein_bridge_candidates.csv`, `top_bridge_table.csv`, or any `enrichment_*.csv` the script tries to produce are actually present.

Only the shared-target drug-drug Louvain projection ran end-to-end successfully, and even that was built on the wrong (unfiltered) drug population. It's kept as a baseline idea (Approach A below), rebuilt from scratch on a correctly-filtered population.

## Methodological refinements incorporated into this design

1. **Approved and investigational populations are built, documented, and analyzed separately**, never pooled into one network/community/null-model analysis (see "Population funnel" below). Reasoning: approved and investigational compounds differ systematically in evidentiary maturity, so merging them would conflate "where drugs have succeeded" with "where drugs are merely being tried."
2. **Every funnel stage's exact count is reported, with exclusion reasons** (see "Stage 1 results" below) — the 124-target figure from the planning discussion is reported here only as "single-human-protein targets referenced by approved-drug mechanisms with ANY component in a resolvable form," never as "the complete target set of approved cancer drugs."
3. **DGIdb cross-reference will be provenance-checked, not assumed independent**, before any Stage-2+ validation claim. (Not yet implemented — Stage 1 is ChEMBL-only. Noted here so the commitment isn't lost before Stage 3.)
4. **Shared-target and proximity community comparisons (Stage 2+) will state explicitly why their graph representations and drug populations are comparable** before computing ARI/NMI, rather than assuming it.
5. **Negative and sensitivity results are preserved as-is** — see "Known limitations" below for several explicitly reported imperfections that were not threshold-adjusted away.

## Data sources

- **ChEMBL (primary)** — queried live via its public REST API (`cancer_network/chembl.py`), CC BY-SA 3.0, no key required. Replaces the original pipeline's hardcoded local SQLite file.
- **DGIdb (secondary cross-reference)** — not yet used in Stage 1; reserved for Stage 3+ validation, with a provenance-independence check against ChEMBL before being treated as confirmatory (see refinement #3 above — ChEMBL is itself one of DGIdb's top aggregated sources).
- **Broad Institute Drug Repurposing Hub (supplementary)** — reserved as a tie-breaker for any approved/investigational disagreement between ChEMBL and DGIdb; not used in Stage 1.
- **BioGRID human PPI network** — `data/biogrid_human_ppi.tsv` (21,459 gene-symbol nodes), unchanged from RQ1/RQ4.
- **Cancer-gene background (COSMIC CGC + NCG)** — see Stage 0 below.

Not used as a primary source: **CandidateDrug4Cancer** (RQ1/RQ4's dataset). It's a 29-target bioactivity-prediction benchmark, not a general cancer drug-target map, and critically, RQ1/RQ4's existing code does not filter on the active/inactive `label` column — 56% of its rows are *inactive* assay results. Reusing that convention here would build "drug targets protein" edges out of compounds that didn't show activity.

## Stage 0 — cancer-gene reference background

- **COSMIC Cancer Gene Census** (~723 causally-implicated genes): requires free academic registration at `cancer.sanger.ac.uk/cosmic/register` (confirmed directly — the download endpoint 307-redirects to a login flow). **This is a manual, one-time human action item** — a script cannot complete it unattended. Not yet obtained. Action needed: register, accept the academic/non-commercial terms, download the Cancer Gene Census export, place it at `data/cosmic_cancer_gene_census.tsv`.
- **Network of Cancer Genes (NCG)**, current version 7.1 (~3,347 cancer driver genes + 95 "healthy driver" genes), freely downloadable with no registration in principle. **Attempted and currently unreachable**: `network-cancer-genes.org` (the only known current host, after `ncg.kcl.ac.uk` was found to redirect there) timed out on every connection attempt from this environment (DNS resolves, TCP connect hangs). Not a licensing or scope problem — a live availability one. Retry later, or fetch from a different network if this persists.

Neither cancer-gene background is in hand yet. This blocks the "underserved region" scan specifically (Stage 4 of the approved plan); it does not block Stages 1-3 (population funnel, shared-target projection, proximity + null model), which don't need a cancer-gene annotation.

## Stage 1 — approved/investigational drug-target population funnels

Run: `.venv/bin/python -m rq2.build_population` (fetches live from ChEMBL, cached under `data/chembl_raw/`; re-run with `force_refresh=True` to bypass the cache).

### Population definitions

| Stage | Definition |
|---|---|
| P0 | Any ChEMBL molecule with an oncology-relevant `drug_indication` row |
| P1 (approved) | P0 molecules that reached `max_phase_for_ind == 4` for ≥1 oncology indication |
| P2 (investigational) | Every other P0 molecule (never reached phase 4) |
| P1a / P2a | P1 / P2 molecules with ≥1 resolvable `drug_mechanism` record |
| **P1b / P2b (primary analysis population)** | P1a / P2a mechanisms whose target is a single human protein (ChEMBL `target_type == "SINGLE PROTEIN"`) with a gene symbol present in BioGRID |
| P1b-multi / P2b-multi (sensitivity population) | P1a / P2a mechanisms whose target is a human multi-protein family/complex — preserved separately, never merged into the primary edge table |

**The oncology filter itself** (`cancer_network.chembl.ONCOLOGY_MESH_TERMS`) is a documented 17-term keyword list over ChEMBL's `drug_indication.mesh_heading` field (Neoplasm, Leukemia, Lymphoma, Sarcoma, Carcinoma, Melanoma, Myeloma, Blastoma, Mesothelioma, Glioma, Teratoma, Thymoma, Chordoma, Carcinoid, Adenoma, Tumor, Tumour), not a full MeSH/EFO ontology traversal. This matters: filtering on "Neoplasm" alone (the obvious first attempt, and what an earlier exploratory pass used) matches only 12,074 rows / 3,302 molecules — checked directly, "Leukemia" alone adds ~2,046 more rows, "Carcinoma" ~3,108 more, almost entirely non-overlapping, because MeSH headings for these cancer types don't contain the literal substring "Neoplasm." The 17-term list closes most of that gap (full result below), but is not claimed to be provably exhaustive — every distinct `mesh_heading` actually matched is recorded in `results/mapping_audit.json` specifically so a still-missed term is visible and fixable, not silently wrong.

### Stage 1 results (from `results/mapping_audit.json`)

**Population sizes:**

| | Approved (P1) | Investigational (P2) |
|---|---|---|
| Distinct molecules | 499 | 3,442 |
| Mechanism-resolvable (…a) | 450 (90.2%) | 1,545 (44.9%) |
| **Primary edges (single-protein, P…b)** | **401 edges / 280 molecules / 138 genes** | **1,406 edges / 1,022 molecules / 487 genes** |
| Sensitivity edges (multi-protein) | 915 edges / 124 molecules / 271 genes | 2,533 edges / 349 molecules / 524 genes |

P0 totaled 3,941 distinct molecules / 22,888 indication rows / 255 distinct `mesh_heading` values matched (full list in the audit file — spot-checked, overwhelmingly legitimate cancer types).

**Mechanism-type breakdown** (what fraction of resolvable mechanisms are usable single-protein targets, vs. multi-protein, vs. excluded):

- Approved: 403 single-human-protein, 142 multi-protein-human, 88 non-human/other, 33 target records unavailable (of 666 mechanism rows fetched).
- Investigational: 1,409 single-human-protein, 397 multi-protein-human, 233 non-human/other, 107 target records unavailable (of 2,146 mechanism rows fetched).

**Exclusion reasons** (both populations; full counts in the audit file): non-human organism targets, ChEMBL `target_type` values that aren't protein-based (NUCLEIC-ACID, SMALL MOLECULE, MACROMOLECULE, OLIGOSACCHARIDE, LIPID, PROTEIN-PROTEIN INTERACTION, SUBCELLULAR, CELL-LINE, UNKNOWN), and a small number of resolvable single/multi-protein targets whose gene symbol isn't present in BioGRID (5 cases total across both populations).

**BioGRID mapping:** 21,459 gene-symbol nodes checked against; only 5 resolvable target gene symbols across both populations failed to match (essentially complete compatibility, unlike the original pipeline's UniProt-vs-symbol mismatch).

### Known limitations (reported, not adjusted away)

- **Mechanism coverage is much weaker for investigational compounds** (44.9%) than approved ones (90.2%) — expected, consistent with the earlier feasibility check, and a real constraint on how much RQ2b can conclude.
- **A small number of matched MeSH headings are not themselves malignant neoplasms**, caught by spot-checking the 255 matched headings: "Response Evaluation Criteria in Solid Tumors" (a trial-assessment standard, not a disease; 1 row/1 molecule), "Tumor Lysis Syndrome" (a treatment complication; 3 rows/3 molecules), "Pseudotumor Cerebri" and "Orbital Pseudotumor" (conditions that mimic a tumor but aren't neoplasms; 3 rows/3 molecules each), "Carcinoid Heart Disease" (a cardiac complication of carcinoid syndrome; 2 rows/2 molecules), "Giant Cell Tumor of Tendon Sheath" (typically benign; 3 rows/3 molecules), "Adenomatous Polyposis Coli" (a precancerous hereditary syndrome; 32 rows/30 molecules — the largest of these). Together these touch at most ~45 of 3,941 P0 molecules (~1.1%), and several likely also have a genuine cancer indication elsewhere in their row set, so the true contamination is smaller still — not corrected in this pass, flagged for a future cleanup rather than silently left unmentioned.
- **The MeSH keyword list is not proven exhaustive** — see above.
- **124 single-human-protein approved targets ≠ "the" target set of approved cancer drugs.** It's the count after the mechanism-resolvability and BioGRID-mapping funnel specifically — real approved cancer drugs exist whose mechanism isn't captured at all (chemotherapies without a discrete protein target, combination products, antibody-drug conjugates needing special handling) or whose target is multi-protein (kept in the separate sensitivity table, not this count).
- **ChEMBL's `target_type` classification is ChEMBL's own curation**, not independently re-derived — a `SINGLE PROTEIN` target's status rests on ChEMBL's own target-dictionary curation decisions.

## Planned next stages (pending review of Stage 1)

Per the approved RQ2 plan: Stage 2 (shared-target projection, Approach A baseline) and Stage 3 (network-proximity metrics + degree-preserving null model, Approach B) have not started. Community detection, cancer-gene-background underserved-region scanning, pathway enrichment, and DGIdb provenance-aware cross-validation all remain as previously planned and are not implemented yet.
