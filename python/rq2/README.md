# RQ2 — Python

**RQ2 (primary):** Among drugs with a ChEMBL-recorded regulator-approved cancer indication and a resolvable human-protein mechanism of action, do drugs that share no direct molecular target nonetheless act on proteins that are close together in the human protein-protein interaction network — and are there cancer-gene-relevant network regions that current approved therapeutics reach rarely or not at all?

**RQ2b (secondary, exploratory):** Do investigational (non-approved) cancer compounds extend target coverage into PPI-network regions that approved drugs do not reach, and if so, where?

R version: [`../../RQ2/`](../../RQ2/). This is **not** a port of that R analysis — see "Why this isn't a port" below for a from-scratch reconstruction of why its results aren't usable as a starting point, matching the discipline RQ1 applied to the original drug-sensitivity framing.

Status: **Stage 1 (revised), Stage 2, and Stage 3 complete, pending review.** See "Planned next stages" below for what's left.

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

## Stage 2 — shared-target drug-drug projection and community detection (Approach A)

Run: `.venv/bin/python -m rq2.stage2_shared_target` (reads Stage 1's edge/dominance CSVs; no network access). Writes `results/stage2_communities_<variant>.csv` and `results/stage2_audit.json`.

**What this measures and what it doesn't.** A drug-drug graph is built where an edge weight is the number of gene targets two drugs share directly. Louvain (`igraph.community_multilevel`) and Leiden (`igraph.community_leiden`, modularity objective) are run on it, each across 5 fixed seeds (`cancer_network.communities`, which seeds `igraph`'s RNG through Python's own `random` module — confirmed directly that without this, repeated calls on an identical graph give different partitions every time). **Community co-membership here is evidence of shared-target overlap only** — not of shared mechanism of action, clinical synergy, therapeutic equivalence, or clinical efficacy. It also says nothing about Approach B's question (whether *different* targets sit close together in the PPI network) — that's Stage 3, not run here. P1 (ChEMBL-recorded regulator-approved) status is likewise not treated as proof that a molecule's recorded mechanism explains its cancer indication — every row in every output CSV carries `indication_dominance_tier` and the molecule's name so this stays visible (see the Pilocarpine discussion in "Stage 1 revision" above — the point generalizes to Stage 2, not just to how edges were built).

### Parent-compound normalization

ChEMBL records distinct salt/hydrate/ester forms of the same active drug as separate `molecule_chembl_id` values — e.g. OSIMERTINIB and OSIMERTINIB MESYLATE, ERLOTINIB and ERLOTINIB HYDROCHLORIDE, or PEMETREXED and its disodium/tromethamine/monohydrate/dipotassium forms (5 separate ChEMBL records for one active compound). Found by inspecting the raw community membership: a "13-drug" antifolate community turned out to contain only 8 distinct active compounds once the 5 Pemetrexed salt forms and 2 Methotrexate forms were recognized as the same drug. Left uncorrected, this inflates a community's apparent drug count and projection density for any drug marketed under multiple salt forms — which, mechanically, is correlated with being a widely-used approved drug, so the distortion is worst exactly where community size looks most informative.

**The fix uses ChEMBL's own data, not a name-matching heuristic** (the user's concern about that was explicit and correct: name similarity is fragile and would risk false-merging distinct-but-related compounds). Every `drug_mechanism` record already carries `parent_molecule_chembl_id` — confirmed directly against this project's own cached data: 100% populated (no missing values) across all 666 approved + 2,146 investigational mechanism rows, and no multi-level chains (no parent ID is itself someone else's child). `cancer_network.chembl`'s fetch functions now propagate this field (plus a `parent_molecule_name` resolved for any parent not itself independently in P0) into every Stage 1 edge row, and Stage 2 (`_collapse_edges_to_parent` in `rq2/stage2_shared_target.py`) replaces each molecule's ID with its parent **after** any dominance-tier filtering (so exclusion still operates at ChEMBL's recorded molecule-record granularity) and **before** building the drug-drug projection.

**Measured impact** (`results/mapping_audit.json`'s `parent_compound_normalization`, and each Stage 2 variant's `parent_compound_collapse` in `stage2_audit.json`):

| Population | Molecule records | Parent compounds | Records collapsed |
|---|---|---|---|
| Approved (P1b) | 280 | 258 | 78 (28%) are a non-identity salt/form |
| Investigational (P2b) | 1,022 | 1,013 | 69 (7%) are a non-identity salt/form |

Approved drugs are disproportionately affected (28% vs. 7%) — consistent with marketed drugs more often having multiple registered salt forms than compounds still in trials.

**Robustness check, before vs. after the fix**: every previously reported qualitative conclusion still holds. Approved communities remain essentially deterministic (Leiden self-stability ARI/NMI = 1.000 unchanged; Louvain 0.993–1.000, down negligibly from 1.000). The investigational Leiden-more-stable-than-Louvain finding not only survives but is, if anything, clearer (`investigational_primary_full` mean ARI: Leiden 1.000 vs. Louvain 0.942, compared to 0.984 vs. 0.959 pre-fix). The dominance-tier exclusion still measurably reduces both stability and modularity. The named pharmacological communities below are unchanged in identity, just more precisely sized. **The numbers in every table from here on are post-collapse.**

### Five population variants, analyzed separately

Per the agreed refinements (approved/investigational never pooled; multi-protein and dominance-tier sensitivity analyses preserved, not silently dropped):

| Variant | Population | Drugs (parent compounds) | Projection edges | Isolates |
|---|---|---|---|---|
| `approved_primary` | P1b (single-protein, approved) | 258 | 793 | 42 |
| `approved_sensitivity_multiprotein` | P1b + P1b-multi | 337 | 1,230 | 42 |
| `investigational_primary_full` | P2b (single-protein), **all** of P2 regardless of dominance tier | 1,013 | 4,869 | 179 |
| `investigational_sensitivity_excl_dominant_other` | P2b, excluding the 281 molecules whose `indication_dominance_tier == non_oncology_indication_has_higher_phase` | 738 | 4,186 | 130 |
| `investigational_sensitivity_multiprotein` | P2b + P2b-multi, all of P2 | 1,253 | 9,210 | 156 |

`investigational_primary_full` is the primary RQ2b analysis; `investigational_sensitivity_excl_dominant_other` is a sensitivity check run **alongside** it, not a silent replacement — per the explicit instruction not to remove molecules with a less-confident dominance tier without reporting it. Of the 785 P2 molecules with that tier across all of P2, only 281 are actually in the P2b edge population being filtered here (the rest never had a resolvable single-protein mechanism in the first place, so they were never in this analysis to begin with).

Isolates (drugs sharing no target with any other drug in the population) are kept as singleton-community vertices, not dropped: ~16% of approved, ~13–18% of investigational.

### Community-detection results

| Variant | Communities (Louvain/Leiden) | Modularity | Louvain self-stability (mean ARI / NMI, 5 seeds) | Leiden self-stability (mean ARI / NMI) | Louvain-vs-Leiden agreement (ARI / NMI) |
|---|---|---|---|---|---|
| `approved_primary` | 78 / 77 | 0.836 | 0.993 / 0.998 | **1.000 / 1.000** | 1.000 / 1.000 |
| `approved_sensitivity_multiprotein` | 85 / 85 | 0.756 | 1.000 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 |
| `investigational_primary_full` | ~309 / ~309 | 0.786 / 0.788 | 0.942 / 0.994 | **1.000 / 1.000** | 0.915 / 0.992 |
| `investigational_sensitivity_excl_dominant_other` | ~211 / ~212 | 0.734 / 0.733 | 0.863 / 0.983 | **0.915 / 0.990** | 0.948 / 0.993 |
| `investigational_sensitivity_multiprotein` | ~300 / ~300 | 0.534 | 0.998 / 1.000 | 0.998 / 1.000 | 1.000 / 1.000 |

**The approved populations' community structure is essentially deterministic**: with only ~138–271 genes shared across 258–337 drugs, the projection is sparse enough that most components are small, unambiguous cliques (e.g., the EGFR inhibitors always land in the same community, regardless of seed or algorithm). This is a real result, not a failure of the method — it says the approved shared-target structure is simple, not that the analysis is broken.

**The investigational populations show the literature-predicted Louvain-vs-Leiden gap directly**: in both `investigational_primary_full` and the exclusion-sensitivity variant, **Leiden is consistently more self-stable across random seeds than Louvain** (1.000 vs. 0.942 mean ARI; 0.915 vs. 0.863 in the stricter sensitivity variant) — consistent with Traag, Waltman & van Eck (2019)'s finding that Louvain can produce badly-connected communities whose membership is sensitive to tie-breaking, while Leiden's connectivity guarantee makes it more reproducible. This is the first place in RQ2 where that literature motivation shows up as an empirical difference in this project's own data, not just a citation.

**Excluding the dominance-tier-flagged molecules changes the investigational community structure measurably**, not just its size: self-stability drops for both algorithms (Louvain mean ARI 0.942 → 0.863; Leiden 1.000 → 0.915) and modularity drops (0.786 → 0.734). This is reported as a sensitivity finding, not explained away — removing ~27% of the primary population changes which communities are stable, which is itself informative about how much of the apparent community structure depends on molecules whose mechanism-to-indication link is already the most questionable.

### Community-size and within-community shared-target summaries

"~78 communities" alone doesn't say whether that's 78 informative clusters or mostly singletons with a couple of large ones — so every variant now also gets a size-distribution breakdown and, for every community with ≥2 drugs, which gene(s) its members share *within that community* (a target shared by ≥2 drugs in that same community — a gene one member happens to also hit, with no other member sharing it, doesn't count). **This is a within-community shared-target report, not a causal account of why the community-detection algorithm grouped every member together** — modularity optimization groups a drug via its aggregate similarity to the whole community, not necessarily via any single reported gene, and a drug can connect to different members through different targets. Computed on the Leiden seed=0 partition (chosen over Louvain for this summary because of its connectivity guarantee, consistent with why it's the more defensible default throughout this document) via `cancer_network.communities.summarize_communities`, written to `results/stage2_community_summary_<variant>.csv` (full member lists and all within-community shared targets per community) and the top 10 largest per variant in `results/stage2_audit.json`.

**Size distribution (Leiden seed=0 partition, post parent-collapse):**

| Variant | Singleton (1) | Small (2–5) | Medium (6–20) | Large (>20) |
|---|---|---|---|---|
| `approved_primary` | 42 | 25 | 11 | 2 |
| `approved_sensitivity_multiprotein` | 42 | 29 | 11 | 3 |
| `investigational_primary_full` | 179 | 105 | 21 | 9 |
| `investigational_sensitivity_excl_dominant_other` | 130 | 65 | 13 | 8 |
| `investigational_sensitivity_multiprotein` | 156 | 114 | 23 | 11 |

Most communities are small or singleton — the handful of large communities carry most of the biological signal, which is exactly why the per-community shared-target detail matters more than the raw community count.

**The largest communities are immediately, specifically interpretable — not a reconstruction exercise:**

| Variant | Largest community | Size | Within-community shared targets (drugs sharing each) |
|---|---|---|---|
| `approved_primary` | #26 | 28 | KIT(12), FLT3(8), ABL1(6), RET(6), BRAF(5) — multi-target kinase inhibitors (sorafenib, pazopanib, nilotinib, dasatinib, imatinib, sunitinib, ...) |
| `approved_primary` | #3 | 26 | EGFR(15), ERBB2(12), TOP1(4), ERBB4(3) — EGFR/HER2-family inhibitors and antibodies (erlotinib, lapatinib, cetuximab, trastuzumab, osimertinib, ...) |
| `approved_primary` | #0 | 14 | AR(13), CYP17A1(2) — androgen-axis drugs (enzalutamide, abiraterone, bicalutamide, darolutamide, apalutamide, testosterone analogs) |
| `investigational_primary_full` | #1 | 91 | FLT3(25), MET(25), KDR(20), KIT(18), CSF1R(11) — multi-target kinase inhibitors |
| `investigational_primary_full` | #76 | 62 | EGFR(52), ERBB2(26), ERBB4(6), ERBB3(2) — EGFR/HER2-family inhibitors |
| `investigational_sensitivity_excl_dominant_other` | #65 | 36 | PDCD1(19), CD274(8), LAG3(6), CTLA4(4), HAVCR2(3) — immune-checkpoint axis (PD-1/PD-L1/LAG-3/CTLA-4/TIM-3) |

These are exactly the kind of recognizable pharmacological families a reader would expect (kinase inhibitors, HER-family antibodies, androgen-axis drugs, checkpoint inhibitors) — a useful face-validity check that the projection and community detection are doing something sensible, though it is **not** itself evidence for anything beyond "these drugs share these targets," per the caveat above.

### Known limitations (Stage 2)

- **Seeds 0–4 are a convenience sample of five, not an exhaustive stability characterization.** The self-stability numbers above should be read as "stable to at least this degree across these five seeds," not as a proven asymptotic property.
- **Modularity is reported per run here, without a null-model comparison in this section specifically.** Whether 0.53–0.84 modularity is more structure than a random graph with the same degree sequence would show is answered in the "Stage 3" section below, not here.
- **The multi-protein sensitivity variants merge single- and multi-protein edges into one graph for projection purposes only** — a multi-protein mechanism still contributes one edge per resolvable component gene (as in Stage 1), which can connect drugs through a shared protein-family target that isn't a literal single shared protein. This is exactly why it's a separate sensitivity variant and not folded into the primary result.
- **This analysis cannot and does not distinguish "two drugs are in the same community because they share a biologically central target" from "two drugs are in the same community because they share an incidental, non-dominant target"** — `indication_dominance_tier` is carried on every row precisely so this question stays open for a reader to pursue, not resolved by Stage 2 itself.
- **Excluding the 281 `non_oncology_indication_has_higher_phase` molecules does NOT produce a cancer-specific population**, and this must stay explicit in any eventual manuscript, not just in this README. `indication_dominance_tier` only flags molecules whose *overall clinical development* looks more advanced for a non-oncology use — it says nothing about whether the other three-quarters of the investigational population (`oncology_only`, 546 molecules, and `oncology_matches_or_exceeds_max_other_phase`, 195) have a resolved mechanism that is actually responsible for their cancer effect. Pilocarpine (Stage 1 revision, §1) is itself in the non-excluded `oncology_matches_or_exceeds_max_other_phase` tier, and its mechanism is for dry mouth/miosis, not an antitumor effect — the sensitivity variant reduces, but does not eliminate, this risk.
- **Parent-compound collapsing only corrects for ChEMBL's own recorded salt/form hierarchy** — it does not and cannot catch active compounds that ChEMBL registered as entirely separate molecules without a shared parent link (e.g. a prodrug vs. its active metabolite, if ChEMBL doesn't record that relationship), so some residual over-counting of distinct "drugs" may remain.

## Stage 3 — network-proximity metrics and degree-preserving null models (Approach B)

Stage 2 left two questions explicitly open (see its "Known limitations" above): is the observed modularity more than a random graph with the same degree sequence would show, and do target-disjoint drug pairs (invisible to Stage 2's shared-target projection entirely) sit closer together in the real human PPI network than chance predicts? `rq2/stage3_network_proximity.py` answers both, on the exact same 5 parent-collapsed population variants Stage 2 built (via a shared `build_variants()` helper factored out of `stage2_shared_target.py`, so the two stages can't silently drift onto different populations).

**Null model, and why it's network rewiring rather than gene-identity resampling.** Guney, Menche, Vidal & Barabási (2016, *Nat Commun* 7:10331) — the paper this design follows for the proximity metric itself — build their null by replacing each protein in a target set with a random other protein from the same degree bin, keeping the network fixed. That is combinatorially impractical to do per-pair here: with up to ~718,000 target-disjoint pairs in the largest variant, giving each one its own few-hundred-draw reference calibration isn't tractable. Instead, both analyses in this stage use **degree-preserving double-edge-swap rewiring of the network itself** (`igraph`'s `rewire()`, preserving every node's degree *exactly*, not just degree-bin-matched): the modularity null rewires the drug-drug projection graph (reshuffling the real edge-weight multiset onto the new edges, since rewiring clears edge attributes), and the proximity null rewires the full human PPI graph (keeping every drug's real target genes fixed). One batch of rewired-network draws answers the null question for *every* pair simultaneously (one gene-gene distance matrix per draw, reused for every drug pair via a vectorized closest-distance computation — the only reason this is tractable at this scale: two matrix multiplications instead of a per-pair Python loop, see the module docstring). This is a different, though equally standard and precedented (e.g. Menche et al. 2015 use network rewiring as one of their null variants), framing than Guney's: it tests "is this closer than expected given a random **network** with the same degree sequence," not "...given random **gene sets** with the same degree profile." Both null distributions are summarized by a z-score and a **normal-approximation p-value** (mean/SD estimated from 1,000 modularity draws or 50 proximity draws — not an exact permutation p-value; documented as an approximation, consistent with how `cancer_network/stats.py` already caveats its own asymptotic approximations elsewhere in this project).

**Why 50 proximity draws, not more.** Each draw costs a full BFS-based gene-gene distance recomputation on the ~21,000-node, ~1.1M-edge PPI graph — a few seconds per draw depending on the variant's target-gene universe size. A smoke test on `approved_primary` at 5 draws gave a wildly unstable mean z-score (24,983 — an artifact of estimating variance from too few samples) that collapsed to a stable 0.08 at 30 draws, matching the already-stable median (0.18, 0.30 respectively) — 50 is a documented compute-budget choice above that stability floor, not a claim of asymptotic precision, the same kind of "convenience sample, not exhaustive" caveat Stage 2 makes about its 5 community-detection seeds.

### Modularity: is it more than chance?

| Variant | Leiden modularity (observed) | Null mean (1,000 rewired draws) | z-score | p-value |
|---|---|---|---|---|
| `approved_primary` | 0.836 | 0.383 | 72.6 | <1e-300 |
| `approved_sensitivity_multiprotein` | 0.756 | 0.609 | 15.0 | 2.1e-51 |
| `investigational_primary_full` | 0.788 | 0.261 | 203.3 | <1e-300 |
| `investigational_sensitivity_excl_dominant_other` | 0.733 | 0.233 | 175.8 | <1e-300 |
| `investigational_sensitivity_multiprotein` | 0.534 | 0.354 | 48.8 | <1e-300 |

Louvain gives essentially the same picture (z of 73.2, 15.2, 207.9, 189.8, 49.6 respectively — all within a few percent of Leiden's). **Every variant's modularity is far beyond what a degree-preserving random graph would produce** — this isn't a borderline result in any variant, including the lowest-modularity one (`investigational_sensitivity_multiprotein` at 0.534, still z≈49). The shared-target community structure Stage 2 found is real structure, not an artifact of the degree sequence alone.

### Network proximity: do target-disjoint drug pairs sit closer than chance?

| Variant | Target-disjoint pairs tested | Significant (q<0.05) | Significant (q<0.10) | Median z-score |
|---|---|---|---|---|
| `approved_primary` | 29,540 | 10 (0.03%) | 17 (0.06%) | 0.20 |
| `approved_sensitivity_multiprotein` | 52,275 | 281 (0.54%) | 352 (0.67%) | 0.20 |
| `investigational_primary_full` | 463,796 | 185 (0.04%) | 400 (0.09%) | 0.14 |
| `investigational_sensitivity_excl_dominant_other` | 244,924 | 75 (0.03%) | 141 (0.06%) | 0.14 |
| `investigational_sensitivity_multiprotein` | 718,510 | 796 (0.11%) | 1,099 (0.15%) | 0.14 |

**The honest headline here is a small, non-overclaiming result, not a sweeping one.** The median target-disjoint pair sits almost exactly where a degree-preserving random network would predict (median z around 0.14–0.20, i.e., a fraction of a standard deviation from the null mean) — most drug pairs with no shared target are, in this specific topological sense, unremarkable. Only a small minority (0.03%–0.54% depending on variant) are significantly closer than chance after Benjamini-Hochberg FDR correction. This is the expected, defensible shape for this result: if a third to a half of all pairs had come back "significant," that would be a red flag for a null-model or multiple-testing problem, not evidence of some genuinely interesting phenomenon everywhere in the network.

Gene-to-PPI mapping coverage was high in every variant (0 genes dropped in 3 of 5 variants; 9/366 and 30/902 dropped in the two multi-protein sensitivity variants — see `n_target_genes_dropped_not_in_ppi` per variant in `stage3_audit.json`), and the real PPI graph had zero disconnected gene pairs among any variant's target-gene universe (no `inf` distances to handle).

**A concrete, honest look at the top hits** (`results/stage3_proximity_top_pairs_<variant>.csv`, sorted by p-value, top 25 per variant) surfaces a real limitation worth stating plainly: **many of the most "significant" pairs are not independent findings.** For example, `approved_primary`'s most significant pairs include ABARELIX-ZOLBETUXIMAB, ZOLBETUXIMAB-BUSERELIN, ZOLBETUXIMAB-HISTRELIN, and ZOLBETUXIMAB-LEUPROLIDE, all at the *exact same* z-score (-6.93) and closest distance (2.0) — because `d_c` for drugs with small target-gene sets often reduces to the shortest-path distance between a single pair of genes, and that same gene-pair distance recurs across every drug-pair combination that happens to share those two specific genes. **The count of "significant pairs" should be read as evidence about a smaller number of underlying gene-pair proximities, not as that many independent discoveries** — a reader drawing a biological conclusion from this table should look at the underlying target genes (in `drug_target_edges_<variant>.csv`), not just the drug-pair count.

### Known limitations (Stage 3)

- **Normal-approximation p-values, not exact permutation p-values.** Both null distributions (1,000 modularity draws, 50 proximity draws) are summarized by a mean/SD and converted to a p-value assuming approximate normality — the same approach `cancer_network/stats.py` uses elsewhere in this project, and subject to the same caveat: with z-scores in the hundreds for modularity, the assumption's accuracy in the extreme tail is unverifiable from 1,000 samples, though the qualitative conclusion (vastly more modular than chance) would survive any reasonable correction to the tail estimate.
- **Network-rewiring null, not gene-identity-resampling null.** As detailed above, this tests a different (related, equally standard) null-model question than Guney et al.'s original formulation. A reader who wants the gene-identity-resampling answer specifically would need a different (and, at this scale, far more computationally expensive) analysis.
- **Proximity "significant" pairs are not independent tests** of distinct biological hypotheses — many share the same underlying one or two target genes (see the ABARELIX/ZOLBETUXIMAB example above). FDR correction controls the false discovery rate across the tests actually run, but does not and cannot fix this non-independence; the raw "N significant pairs" count should not be read as "N independent discoveries."
- **50 proximity draws is a documented compute-budget floor, not an exhaustive calibration** — see "Why 50 proximity draws, not more" above.
- **This stage still says nothing about shared mechanism of action, clinical synergy, or efficacy** — exactly like Stage 2, a small network distance between two drugs' different targets is a topological observation, not a pharmacological or clinical claim.

## Planned next stages (pending review of Stage 3)

Cancer-gene-background underserved-region scanning (Stage 4 of the original plan), pathway enrichment, and DGIdb provenance-aware cross-validation all remain as previously planned and are not implemented yet.
