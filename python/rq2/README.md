# RQ2 — Python

**RQ2 (primary):** Among drugs with a ChEMBL-recorded regulator-approved cancer indication and a resolvable human-protein mechanism of action, do drugs that share no direct molecular target nonetheless act on proteins that are close together in the human protein-protein interaction network — and are there cancer-gene-relevant network regions that current approved therapeutics reach rarely or not at all?

**RQ2b (secondary, exploratory):** Do investigational (non-approved) cancer compounds extend target coverage into PPI-network regions that approved drugs do not reach, and if so, where?

R version: [`../../RQ2/`](../../RQ2/). This is **not** a port of that R analysis — see "Why this isn't a port" below for a from-scratch reconstruction of why its results aren't usable as a starting point, matching the discipline RQ1 applied to the original drug-sensitivity framing.

Status: **Stage 1 (revised) and Stage 2 complete, pending review.** Network-proximity analysis (Stage 3, Approach B) has not started — see "Planned next stages" below.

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

### Five population variants, analyzed separately

Per the agreed refinements (approved/investigational never pooled; multi-protein and dominance-tier sensitivity analyses preserved, not silently dropped):

| Variant | Population | Drugs | Projection edges | Isolates |
|---|---|---|---|---|
| `approved_primary` | P1b (single-protein, approved) | 280 | 867 | 42 |
| `approved_sensitivity_multiprotein` | P1b + P1b-multi | 368 | 1,359 | 42 |
| `investigational_primary_full` | P2b (single-protein), **all** of P2 regardless of dominance tier | 1,022 | 4,962 | 177 |
| `investigational_sensitivity_excl_dominant_other` | P2b, excluding the 281 molecules whose `indication_dominance_tier == non_oncology_indication_has_higher_phase` | 741 | 4,256 | 130 |
| `investigational_sensitivity_multiprotein` | P2b + P2b-multi, all of P2 | 1,268 | 9,370 | 155 |

`investigational_primary_full` is the primary RQ2b analysis; `investigational_sensitivity_excl_dominant_other` is a sensitivity check run **alongside** it, not a silent replacement — per the explicit instruction not to remove molecules with a less-confident dominance tier without reporting it. Of the 785 P2 molecules with that tier across all of P2, only 281 are actually in the P2b edge population being filtered here (the rest never had a resolvable single-protein mechanism in the first place, so they were never in this analysis to begin with).

Isolates (drugs sharing no target with any other drug in the population) are kept as singleton-community vertices, not dropped: 15% of approved, 17–18% of investigational.

### Community-detection results

| Variant | Communities (Louvain/Leiden) | Modularity | Louvain self-stability (mean ARI / NMI, 5 seeds) | Leiden self-stability (mean ARI / NMI) | Louvain-vs-Leiden agreement (ARI / NMI) |
|---|---|---|---|---|---|
| `approved_primary` | 80 / 80 | 0.841 | 1.000 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 |
| `approved_sensitivity_multiprotein` | 86 / 86 | 0.771 | 1.000 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 |
| `investigational_primary_full` | ~314 / ~314 | 0.786 | 0.959 / 0.996 | **0.984 / 0.999** | 0.945 / 0.993 |
| `investigational_sensitivity_excl_dominant_other` | ~214 / 215 | 0.730 | 0.858 / 0.982 | **0.920 / 0.990** | 0.952 / 0.993 |
| `investigational_sensitivity_multiprotein` | 304 / 304 | 0.532 | 0.997 / 0.999 | 0.998 / 1.000 | 1.000 / 1.000 |

**The approved populations' community structure is essentially deterministic** (ARI = NMI = 1.000 everywhere): with only 138–271 genes shared across 280–368 drugs, the projection is sparse enough that most components are small, unambiguous cliques (e.g., the five EGFR inhibitors always land in the same community, regardless of seed or algorithm). This is a real result, not a failure of the method — it says the approved shared-target structure is simple, not that the analysis is broken.

**The investigational populations show the literature-predicted Louvain-vs-Leiden gap directly**: in both `investigational_primary_full` and the exclusion-sensitivity variant, **Leiden is consistently more self-stable across random seeds than Louvain** (0.984 vs. 0.959 mean ARI; 0.920 vs. 0.858 in the stricter sensitivity variant) — consistent with Traag, Waltman & van Eck (2019)'s finding that Louvain can produce badly-connected communities whose membership is sensitive to tie-breaking, while Leiden's connectivity guarantee makes it more reproducible. This is the first place in RQ2 where that literature motivation shows up as an empirical difference in this project's own data, not just a citation.

**Excluding the dominance-tier-flagged molecules changes the investigational community structure measurably**, not just its size: self-stability drops for both algorithms (Louvain mean ARI 0.959 → 0.858; Leiden 0.984 → 0.920) and modularity drops (0.786 → 0.730). This is reported as a sensitivity finding, not explained away — removing ~27% of the primary population changes which communities are stable, which is itself informative about how much of the apparent community structure depends on molecules whose mechanism-to-indication link is already the most questionable.

### Community-size and shared-protein ("anchor gene") summaries

"80 communities" alone doesn't say whether that's 80 informative clusters or mostly singletons with a couple of large ones — so every variant now also gets a size-distribution breakdown and, for every community with ≥2 drugs, the specific gene(s) that actually explain its membership (an "anchor gene": a target shared by ≥2 drugs *within that same community* — a gene one member happens to also hit, with no other member sharing it, doesn't count). Computed on the Leiden seed=0 partition (chosen over Louvain for this summary because of its connectivity guarantee, consistent with why it's the more defensible default throughout this document) via `cancer_network.communities.summarize_communities`, written to `results/stage2_community_summary_<variant>.csv` (full member lists and all anchor genes per community) and the top 10 largest per variant in `results/stage2_audit.json`.

**Size distribution (Leiden seed=0 partition):**

| Variant | Singleton (1) | Small (2–5) | Medium (6–20) | Large (>20) |
|---|---|---|---|---|
| `approved_primary` | 42 | 23 | 13 | 2 |
| `approved_sensitivity_multiprotein` | 42 | 28 | 13 | 3 |
| `investigational_primary_full` | 177 | 107 | 21 | 9 |
| `investigational_sensitivity_excl_dominant_other` | 130 | 64 | 12 | 9 |
| `investigational_sensitivity_multiprotein` | 155 | 115 | 22 | 12 |

Most communities are small or singleton — the handful of large communities carry most of the biological signal, which is exactly why the per-community anchor-gene detail matters more than the raw community count.

**The largest communities are immediately, specifically interpretable — not a reconstruction exercise:**

| Variant | Largest community | Size | Anchor genes (drugs sharing each) |
|---|---|---|---|
| `approved_primary` | #7 | 31 | KIT(14), FLT3(11), RET(8), ABL1(5), BRAF(5) — multi-target kinase inhibitors (sorafenib, pazopanib, nilotinib, dasatinib, imatinib, sunitinib, ...) |
| `approved_primary` | #0 | 28 | EGFR(17), ERBB2(12), TOP1(4), ERBB4(3) — EGFR/HER2-family inhibitors and antibodies (erlotinib, lapatinib, cetuximab, trastuzumab, osimertinib, ...) |
| `approved_primary` | #1 | 14 | AR(13), CYP17A1(2) — androgen-axis drugs (enzalutamide, abiraterone, bicalutamide, darolutamide, apalutamide, testosterone analogs) |
| `approved_primary` | #27 | 13 | DHFR(8), TYMS(8), GART(5) — antifolate/antimetabolite chemotherapies (methotrexate, pemetrexed, raltitrexed, capecitabine, fluorouracil) |
| `investigational_primary_full` | #142 | 36 | PDCD1(19), CD274(8), LAG3(6), CTLA4(4), HAVCR2(3) — immune-checkpoint axis (PD-1/PD-L1/LAG-3/CTLA-4/TIM-3) |

These are exactly the kind of recognizable pharmacological families a reader would expect (kinase inhibitors, HER-family antibodies, androgen-axis drugs, antifolates, checkpoint inhibitors) — a useful face-validity check that the projection and community detection are doing something sensible, though it is **not** itself evidence for anything beyond "these drugs share these targets," per the caveat above.

### Known limitations (Stage 2)

- **Seeds 0–4 are a convenience sample of five, not an exhaustive stability characterization.** The self-stability numbers above should be read as "stable to at least this degree across these five seeds," not as a proven asymptotic property.
- **Modularity is reported per run, not compared against a null model.** Whether 0.53–0.84 modularity is more structure than a random graph with the same degree sequence would show is exactly Stage 3's degree-preserving null-model question, not answered here.
- **The multi-protein sensitivity variants merge single- and multi-protein edges into one graph for projection purposes only** — a multi-protein mechanism still contributes one edge per resolvable component gene (as in Stage 1), which can connect drugs through a shared protein-family target that isn't a literal single shared protein. This is exactly why it's a separate sensitivity variant and not folded into the primary result.
- **This analysis cannot and does not distinguish "two drugs are in the same community because they share a biologically central target" from "two drugs are in the same community because they share an incidental, non-dominant target"** — `indication_dominance_tier` is carried on every row precisely so this question stays open for a reader to pursue, not resolved by Stage 2 itself.
- **Excluding the 281 `non_oncology_indication_has_higher_phase` molecules does NOT produce a cancer-specific population**, and this must stay explicit in any eventual manuscript, not just in this README. `indication_dominance_tier` only flags molecules whose *overall clinical development* looks more advanced for a non-oncology use — it says nothing about whether the other three-quarters of the investigational population (`oncology_only`, 546 molecules, and `oncology_matches_or_exceeds_max_other_phase`, 195) have a resolved mechanism that is actually responsible for their cancer effect. Pilocarpine (Stage 1 revision, §1) is itself in the non-excluded `oncology_matches_or_exceeds_max_other_phase` tier, and its mechanism is for dry mouth/miosis, not an antitumor effect — the sensitivity variant reduces, but does not eliminate, this risk.

## Planned next stages (pending review of Stage 2)

Stage 3 (network-proximity metrics + degree-preserving null model, Approach B) has not started — this is where "is 0.53–0.84 modularity more than chance" and "do target-disjoint drug pairs sit closer in the PPI network than expected" get addressed. Cancer-gene-background underserved-region scanning, pathway enrichment, and DGIdb provenance-aware cross-validation all remain as previously planned and are not implemented yet.
