# RQ2 — Python

**RQ2 (primary):** Among drugs with a ChEMBL-recorded regulator-approved cancer indication and a resolvable human-protein mechanism of action, do drugs that share no direct molecular target nonetheless act on proteins that are close together in the human protein-protein interaction network — and are there cancer-gene-relevant network regions that current approved therapeutics reach rarely or not at all?

**RQ2b (secondary, exploratory):** Do investigational (non-approved) cancer compounds extend target coverage into PPI-network regions that approved drugs do not reach, and if so, where?

R version: [`../../RQ2/`](../../RQ2/). This is **not** a port of that R analysis — see "Why this isn't a port" below for a from-scratch reconstruction of why its results aren't usable as a starting point, matching the discipline RQ1 applied to the original drug-sensitivity framing.

Status: **Stage 1 complete (revised), pending review.** Network-proximity analysis and community detection (Stages 2+) have not started — see "Planned next stages" below.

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

## Stage 1 revision — mechanism-indication relevance, target-classification fix, indication provenance

After the initial Stage 1 results were reviewed, three issues were raised and addressed before any Stage 2 work. All three re-ran the full population build; the new/changed outputs are `molecule_indication_provenance.csv`, `molecule_indication_dominance.csv`, and new `mechanism_comment` / `indication_dominance_tier` columns on both single-protein and multi-protein edge tables.

### 1. Cancer-indication relevance of mechanisms

**The problem:** ChEMBL does not link a `drug_mechanism` record to a specific `drug_indication` record. A molecule with a cancer indication and a non-cancer indication has one (or a few) recorded mechanism(s), and nothing in ChEMBL's schema says which indication a given mechanism actually explains. Stage 1 implicitly treated every resolvable mechanism of every P0 molecule as cancer-relevant, which is not always true.

**What was investigated:** `mechanism`'s available fields (`mechanism_comment`, `disease_efficacy`, `direct_interaction`, `molecular_mechanism`) were checked directly against the cached Stage 1 data. `disease_efficacy` is uninformative here — it's `1` for 666/666 approved and 2,144/2,146 investigational rows, so it doesn't discriminate. `mechanism_comment` is free text and sparse (195/666 = 29% of approved, 583/2,146 = 27% of investigational rows have one), but where present it is often directly diagnostic.

**Concrete evidence the risk is real, not hypothetical** — found by manually inspecting the non-null `mechanism_comment` rows for explicit "indicated for \<context\>" language (see `mapping_audit.json`'s `illustrative_mechanism_indication_mismatches`, not an exhaustive sweep):

| Molecule | Oncology indication | Higher/equal-phase non-oncology indication(s) | Recorded mechanism | `mechanism_comment` |
|---|---|---|---|---|
| Linezolid | Hematologic Neoplasms (phase 2) | Infections, Pneumonia, Bacteremia (phase 4) | Bacterial 70S ribosome inhibitor | "Indicated for *Staphylococcus aureus*, ..." |
| Oxybutynin (both salts) | Prostatic/Breast Neoplasms (phase 2–3) | Overactive bladder, urge incontinence (phase 4) | Muscarinic M2/M3 antagonist | "Indicated for overactive bladder, M3 likely responsible" |
| Amantadine | Neoplasms (phase 2) | Parkinson Disease, Influenza (phase 4) | NMDA receptor antagonist | "Indicated for Parkinson's disease" |
| Tiotropium | Neoplasms (phase 2) | COPD, Asthma, Emphysema (phase 4) | Muscarinic M3 antagonist | "Indicated for COPD, M3 likely responsible" |
| Atropine | Breast Neoplasms (phase 2) | Mydriasis, poisoning (phase 4) | Muscarinic M2/M3 antagonist | "Indicated for mydriasis/bradycardia" |
| Pilocarpine | Head and Neck Neoplasms (phase 3) | Presbyopia (phase 3, **tied**) | Muscarinic M1/M3 agonist | "Indicated for miosis/dry mouth" |

Pilocarpine is kept deliberately as a counterexample: its cancer and non-cancer indications are phase-tied, so the dominance heuristic below calls it "oncology matches or exceeds," yet the mechanism comment makes clear the recorded mechanism (miosis/dry mouth) has nothing to do with an antitumor effect — the head-and-neck indication is almost certainly radiation-induced xerostomia (supportive care), not a cytotoxic use.

**What was built, since ChEMBL provides no ground truth to filter on:** a molecule-level proxy, `indication_dominance_tier` (`cancer_network.chembl` + `rq2/build_population.classify_indication_dominance`), computed from each P0 molecule's **full** (not oncology-filtered) `drug_indication` history:

- `oncology_only` — the molecule has no other recorded indication at all.
- `oncology_matches_or_exceeds_max_other_phase` — has other indications, none more clinically advanced than the oncology one.
- `non_oncology_indication_has_higher_phase` — at least one non-oncology indication is more advanced than the oncology one — the resolvable mechanism more plausibly belongs to that other use.

This is explicitly **not** a validated classifier of "is this mechanism cancer-relevant" (see the Pilocarpine case above) — it's the best available proxy given what ChEMBL records, and it is reported, not acted on: **no edge was dropped based on it.** Every single-protein and multi-protein edge row carries both `indication_dominance_tier` and the raw `mechanism_comment` so a reader can apply their own judgment.

**Result, among the primary edge populations (P1b/P2b):**

| | `oncology_only` | `oncology_matches_or_exceeds_max_other_phase` | `non_oncology_indication_has_higher_phase` |
|---|---|---|---|
| Approved (P1b, 280 molecules) | 83 | 197 | **0** |
| Investigational (P2b, 1,022 molecules) | 546 | 195 | **281 (27.5%)** |

The approved row's zero in the third column is **structural, not a finding**: P1 is *defined* as reaching `max_phase_for_ind == 4`, the ceiling, so no other indication can exceed it — it can only tie. The investigational number is the real result: **27.5% of investigational primary-edge molecules have a non-oncology indication that is more clinically advanced than their cancer trial**, meaning their one or two recorded ChEMBL mechanisms are plausibly explained by that other, more advanced use rather than by the cancer trial. This is a material, reportable limitation for RQ2b specifically, not something to paper over with a stricter threshold.

### 2. Multi-protein human classification bug fix

`classify_target`'s multi-protein branch (`cancer_network/chembl.py`) used to read `for comp in human_protein_components or protein_components:` — when a complex/family target had **zero** human protein components, it silently fell back to using ALL protein components regardless of species, which could misclassify an all-non-human complex as `multi_protein_human`. Fixed: that fallback is removed; zero human protein components now always classifies as `non_human_or_other` with `exclusion_reason="multi_protein_no_human_component"`. Four regression tests were added (`tests/test_chembl.py`): an all-non-human complex, a mixed-species complex (confirms only the human component's gene symbol is kept), an all-human complex (baseline), and a human complex with no gene-symbol synonym.

**Checked directly against this run's 791 target records:** none of the 141 PROTEIN FAMILY/COMPLEX/COMPLEX GROUP/CHIMERIC PROTEIN targets actually had protein components with zero human ones among them — the bug was real and is now fixed, but it changed nothing in this specific dataset (`mapping_audit.json`'s `multi_protein_human` counts are identical before/after). Reported for transparency rather than claimed as a correction that changed any number here; it remains a real latent-risk fix for future ChEMBL releases or population changes.

### 3. Indication-level provenance preserved

Two new files record exactly which indication(s) put each molecule in P0/P1/P2, and classify each matched `mesh_heading`:

- **`molecule_indication_provenance.csv`** — one row per (molecule, oncology `drug_indication` row): `molecule_chembl_id`, `molecule_name`, `population`, `drugind_id`, `mesh_heading`, `efo_term`, `max_phase_for_ind`, `heading_category`.
- **`molecule_indication_dominance.csv`** — one row per P0 molecule: indication counts, phases, `indication_dominance_tier`, and `any_malignant_oncology_heading`.

`heading_category` (`cancer_network.chembl.classify_mesh_heading`) replaces the earlier ad hoc "~45 of 3,941" spot-check with an exact, documented per-row classification of all 22,888 oncology-matched indication rows:

| Category | Rows |
|---|---|
| malignant_neoplasm_or_cancer_related (default) | 22,799 |
| precancerous_or_precursor_condition | 48 |
| benign_or_low_malignant_potential_neoplasm | 29 |
| non_neoplastic_despite_name | 6 |
| cancer_treatment_or_disease_complication | 5 |
| non_disease_methodology_term | 1 |

Inclusion thresholds were **not** changed based on this — every one of these rows is still in P0, per the instruction not to adjust results to look cleaner. What changed is precision: computing `any_malignant_oncology_heading` per molecule (rather than per row) shows only **10 of 3,941 P0 molecules (0.25%)** have *no* malignant-category heading at all among their recorded cancer indications — i.e., are in P0 solely because of a benign/precancerous/complication/methodology-term match. This is much smaller than the earlier "~45/3,941" estimate because that number conflated "touches a borderline heading somewhere" with "has no genuine cancer indication at all"; most molecules with a borderline heading (e.g., Adenomatous Polyposis Coli) also have a genuinely malignant heading elsewhere in their row set.

### Terminology correction

"FDA/EMA-approved" (in the RQ2 question and the P1 population-table row) has been replaced with "ChEMBL-recorded regulator-approved" throughout. ChEMBL's `max_phase_for_ind == 4` flag is ChEMBL's own phase curation and does not specify which regulator (FDA, EMA, or another national agency) granted approval — claiming FDA/EMA specifically overstated what the field actually records.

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
| P1 (ChEMBL-recorded regulator-approved) | P0 molecules that reached `max_phase_for_ind == 4` for ≥1 oncology indication — ChEMBL's own phase-4 flag, not independently confirmed against any specific regulator (FDA, EMA, or otherwise) |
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
- **A documented set of matched MeSH headings are not themselves malignant neoplasms** — see `heading_category` in "Stage 1 revision" above for the exact per-row breakdown (89 of 22,888 oncology rows across 5 non-malignant categories). Only 10 of 3,941 P0 molecules (0.25%) have no malignant-category heading at all; not corrected in this pass (inclusion thresholds unchanged), reported via `molecule_indication_provenance.csv`/`molecule_indication_dominance.csv` instead.
- **The MeSH keyword list is not proven exhaustive** — see above.
- **A recorded mechanism is not necessarily the mechanism responsible for a molecule's cancer indication** — see "Stage 1 revision" §1 above. 27.5% of investigational primary-edge molecules (P2b) have a non-oncology indication more clinically advanced than their cancer trial, meaning their resolvable ChEMBL mechanism more plausibly belongs to that other use. `indication_dominance_tier` and `mechanism_comment` are carried on every edge row as a documented, imperfect proxy signal (see the Pilocarpine counterexample) — not used to filter anything.
- **124 single-human-protein approved targets ≠ "the" target set of approved cancer drugs.** It's the count after the mechanism-resolvability and BioGRID-mapping funnel specifically — real approved cancer drugs exist whose mechanism isn't captured at all (chemotherapies without a discrete protein target, combination products, antibody-drug conjugates needing special handling) or whose target is multi-protein (kept in the separate sensitivity table, not this count).
- **ChEMBL's `target_type` classification is ChEMBL's own curation**, not independently re-derived — a `SINGLE PROTEIN` target's status rests on ChEMBL's own target-dictionary curation decisions.

## Planned next stages (pending review of Stage 1)

Per the approved RQ2 plan: Stage 2 (shared-target projection, Approach A baseline) and Stage 3 (network-proximity metrics + degree-preserving null model, Approach B) have not started. Community detection, cancer-gene-background underserved-region scanning, pathway enrichment, and DGIdb provenance-aware cross-validation all remain as previously planned and are not implemented yet.
