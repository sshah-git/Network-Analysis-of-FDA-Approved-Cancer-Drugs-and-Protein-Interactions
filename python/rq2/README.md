# RQ2 — Python

**RQ2 (primary):** Among drugs with a ChEMBL-recorded regulator-approved cancer indication and a resolvable human-protein mechanism of action, do drugs that share no direct molecular target nonetheless act on proteins that are close together in the human protein-protein interaction network — and are there cancer-gene-relevant network regions that current approved therapeutics reach rarely or not at all?

**RQ2b (secondary, exploratory):** Do investigational (non-approved) cancer compounds extend target coverage into PPI-network regions that approved drugs do not reach, and if so, where?

R version: [`../../RQ2/`](../../RQ2/). This is **not** a port of that R analysis — see "Why this isn't a port" below for a from-scratch reconstruction of why its results aren't usable as a starting point, matching the discipline RQ1 applied to the original drug-sensitivity framing.

Status: **Stage 1 (revised), Stage 2, Stage 3, Stage 4 (steps 1-6 of the network-proximity scan), and Stage 5 (biological enrichment / pathway analysis) complete, pending review.** See "Planned next stages" below for what's left.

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

## Stage 1 revision — mechanism-indication relevance, target-classification fix, indication provenance, parent-level reclassification

After the initial Stage 1 results were reviewed, three issues were raised and addressed before any Stage 2 work (a fourth, parent-level approval reclassification, was raised and fixed later, after Stage 2 was already running — see §4 below). All four re-ran the full population build; the new/changed outputs are `molecule_indication_provenance.csv`, `molecule_indication_dominance.csv`, and new `mechanism_comment` / `indication_dominance_tier` columns on both single-protein and multi-protein edge tables.

### 1. Cancer-indication relevance of mechanisms

**The problem:** ChEMBL does not link a `drug_mechanism` record to a specific `drug_indication` record. A molecule with a cancer indication and a non-cancer indication has one (or a few) recorded mechanism(s), and nothing in ChEMBL's schema says which indication a given mechanism actually explains. Stage 1 implicitly treated every resolvable mechanism of every P0 molecule as cancer-relevant, which is not always true.

**What was investigated:** `mechanism`'s available fields (`mechanism_comment`, `disease_efficacy`, `direct_interaction`, `molecular_mechanism`) were checked directly against the cached Stage 1 data. `disease_efficacy` is uninformative here — it's `1` for 715/715 approved and 2,095/2,097 investigational rows, so it doesn't discriminate. `mechanism_comment` is free text and sparse (211/715 = 29.5% of approved, 567/2,097 = 27.0% of investigational rows have one), but where present it is often directly diagnostic.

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
| Approved (P1b, 294 molecules) | 87 | 205 | **2** |
| Investigational (P2b, 1,008 molecules) | 542 | 187 | **279 (27.7%)** |

**Numbers as of the parent-level approval reclassification fix below** (`indication_dominance_tier` itself is unaffected by that fix — it's still computed per individual molecule record — but WHICH molecules land in the approved P1b row changed). The approved row's third column used to be **exactly 0, for a structural reason**: under the old, individual-molecule-record P1 classification, P1 was *defined* as that molecule's own `max_phase_for_ind == 4`, the ceiling, so none of ITS OWN non-oncology indications could exceed it. That structural guarantee no longer holds now that P1 is classified at the **parent** level (see "Parent-level approval reclassification" below): a molecule can be P1 because a *sibling* record under the same parent reached phase 4, while `indication_dominance_tier` keeps comparing that molecule's OWN oncology phase against its OWN non-oncology phase. The 2 molecules this affects are exactly that case: **RUXOLITINIB PHOSPHATE** (own oncology max phase 2.0, own non-oncology max phase 4.0, lifted to P1 by its parent RUXOLITINIB's phase-4 record) and **SELUMETINIB SULFATE** (own oncology max phase 3.0, own non-oncology max phase 4.0, lifted by parent SELUMETINIB). Reported here rather than smoothed over — it's a direct, visible consequence of classifying approval at the parent level instead of the molecule-record level, not a bug. The investigational number is the larger, pre-existing result: **27.7% of investigational primary-edge molecules have a non-oncology indication that is more clinically advanced than their cancer trial**, meaning their one or two recorded ChEMBL mechanisms are plausibly explained by that other, more advanced use rather than by the cancer trial. This is a material, reportable limitation for RQ2b specifically, not something to paper over with a stricter threshold.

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

### 4. Parent-level approval reclassification

**The problem:** P1 (approved) / P2 (investigational) was classified per individual ChEMBL molecule record — each record's own `max_phase_for_ind`. ChEMBL frequently tracks a drug's marketed salt form and its free-base/other-salt record(s) under **separate** `drug_indication` histories, even though `parent_molecule_chembl_id` (the same field Stage 2's parent-compound normalization uses, above) says they're the same active compound. That let the same active drug land in **both** populations at once: audited directly and confirmed to affect **10 parent compounds** that had one child molecule record classified P1 and another classified P2 (so the same drug would have appeared in both `approved_primary` and `investigational_primary_full`, which must never happen). Concrete examples found:

| Parent compound | Record classified P1 (own phase) | Record classified P2 (own phase) |
|---|---|---|
| NERATINIB | NERATINIB MALEATE (4.0) | NERATINIB (3.0) |
| RIBOCICLIB | RIBOCICLIB SUCCINATE (4.0) | RIBOCICLIB (3.0) |
| TALAZOPARIB | TALAZOPARIB TOSYLATE (4.0) | TALAZOPARIB (3.0) |
| TRILACICLIB | TRILACICLIB DIHYDROCHLORIDE (4.0) | TRILACICLIB (3.0) |
| ELACESTRANT | ELACESTRANT HYDROCHLORIDE (4.0) | ELACESTRANT (3.0) |
| LAZERTINIB | LAZERTINIB MESYLATE (4.0) | LAZERTINIB (3.0) |
| QUIZARTINIB | QUIZARTINIB DIHYDROCHLORIDE (4.0) | QUIZARTINIB (3.0) |
| RALOXIFENE | RALOXIFENE HYDROCHLORIDE (4.0) | RALOXIFENE (3.0) |
| DACOMITINIB | DACOMITINIB (4.0) | DACOMITINIB ANHYDROUS (3.0) |
| DAUNORUBICIN | DAUNORUBICIN / DAUNORUBICIN HYDROCHLORIDE (4.0) | DAUNORUBICIN CITRATE (2.0) |

In every case, the marketed/registered salt form reached `max_phase_for_ind == 4` for an oncology indication while a differently-salted or free-base record of the same active compound, tracked under its own separate ChEMBL molecule ID, capped at phase 2–3 — ChEMBL's trial-registration data is fragmented across molecule records in exactly the way `parent_molecule_chembl_id` exists to describe, but nothing in Stage 1 was using that field for the approval classification itself (it was already being used for Stage 2's node-identity collapse, which is a different step).

**The fix** (`resolve_molecule_to_parent` + `classify_parent_level_population`, `rq2/build_population.py`): P1/P2 is now classified at the **parent-compound** level, not the individual molecule-record level. A parent compound — and every molecule record that resolves to it, even ones that never themselves reached phase 4 — is P1 if the **maximum** `max_phase_for_ind` across **all** oncology indications of **all** its molecule records reaches 4.0. This necessarily only ever moves molecules P2→P1 (a molecule already P1 under the old, individual scheme had its own phase-4 record, which still counts toward its parent's maximum) — confirmed on the real data: of the 57 P0 molecules (56 parent compounds, including all 10 above) reclassified by this fix, all 57 moved P2→P1 and zero moved the other way.

The original, individual-molecule-record classification is **not discarded** — it's preserved as `molecule_level_population` in `molecule_indication_dominance.csv`, alongside the new `population` (parent-level, final) and `parent_molecule_chembl_id` columns, so a reader can reconstruct the old split for sensitivity analysis. The full list of all 57 reclassified molecules, with each one's own phase, its parent's aggregated phase, and both classifications, is in `results/mapping_audit.json`'s `parent_level_approval_reclassification` section.

**Integrity assertions added** (both raise `AssertionError` rather than silently shipping a violation): `rq2/build_population.py`'s `main()` asserts the final P1/P2 parent-id sets are disjoint and that every molecule sharing a parent gets the same final population; `rq2/stage2_shared_target.py`'s `build_variants()` separately re-asserts, on its own parent-collapsed node sets, that `approved_primary` and `investigational_primary_full` share zero parent compounds. Both checks passed on this run (`mutual_exclusivity_verified: true` in `mapping_audit.json`) — confirmed directly, not just asserted: the two primary populations' parent-id sets have **0** overlap (down from 10 before the fix).

Unit tests: `tests/test_build_population.py` covers `resolve_molecule_to_parent` (including the disagreeing-parent-id failure case) and `classify_parent_level_population` (the NERATINIB-pattern case, a parent where no record reaches phase 4, a molecule with no resolvable parent, a molecule with an indeterminate own phase, and a full-partition check).

All Stage 1 and Stage 2 results below are from the fixed, parent-level classification.

### Terminology correction

"FDA/EMA-approved" (in the RQ2 question and the P1 population-table row) has been replaced with "ChEMBL-recorded regulator-approved" throughout. ChEMBL's `max_phase_for_ind == 4` flag is ChEMBL's own phase curation and does not specify which regulator (FDA, EMA, or another national agency) granted approval — claiming FDA/EMA specifically overstated what the field actually records.

## Data sources

- **ChEMBL (primary)** — queried live via its public REST API (`cancer_network/chembl.py`), CC BY-SA 3.0, no key required. Replaces the original pipeline's hardcoded local SQLite file.
- **DGIdb (secondary cross-reference)** — not yet used in Stage 1; reserved for Stage 3+ validation, with a provenance-independence check against ChEMBL before being treated as confirmatory (see refinement #3 above — ChEMBL is itself one of DGIdb's top aggregated sources).
- **Broad Institute Drug Repurposing Hub (supplementary)** — reserved as a tie-breaker for any approved/investigational disagreement between ChEMBL and DGIdb; not used in Stage 1.
- **BioGRID human PPI network** — `data/biogrid_human_ppi.tsv` (21,459 gene-symbol nodes), unchanged from RQ1/RQ4.
- **Cancer-gene background (NCG published reference tables; COSMIC CGC not yet obtained)** — see Stage 0 below.
- **HGNC complete gene set** — `data/hgnc_complete_set.txt`, CC0, used to resolve gene-symbol identity between the NCG tables and BioGRID (see Stage 4 below).

Not used as a primary source: **CandidateDrug4Cancer** (RQ1/RQ4's dataset). It's a 29-target bioactivity-prediction benchmark, not a general cancer drug-target map, and critically, RQ1/RQ4's existing code does not filter on the active/inactive `label` column — 56% of its rows are *inactive* assay results. Reusing that convention here would build "drug targets protein" edges out of compounds that didn't show activity.

## Stage 0 — cancer-gene reference background

- **COSMIC Cancer Gene Census** (~723 causally-implicated genes): requires free academic registration at `cancer.sanger.ac.uk/cosmic/register` (confirmed directly — the download endpoint 307-redirects to a login flow). **This is a manual, one-time human action item** — a script cannot complete it unattended. Not yet obtained; remains available as an independent sensitivity dataset to add later once downloaded.
- **Network of Cancer Genes (NCG)**: the live database (`network-cancer-genes.org`, and its old host `ncg.kcl.ac.uk`, which 301-redirects there) was unreachable from this environment on every attempt (DNS resolves, TCP connect hangs on both port 80 and 443) — retried twice, weeks apart, same result. **Resolved by using the NCG project's own published paper instead of the live database**: Dressler et al., *Genome Biology* 23, 35 (2022), DOI [10.1186/s13059-022-02607-z](https://doi.org/10.1186/s13059-022-02607-z), publishes its own reference gene sets as supplementary tables, CC BY 4.0 licensed. Obtained, license-verified, and committed to git — see `data/README.md` for the full provenance record (source URLs, checksums, retrieval date, and the row-by-row comparison establishing the 2021 preprint and 2022 published versions are byte-identical).

This is not a live NCG database snapshot (version 7.1's ~3,347-gene ongoing curation) — it's the fixed set of driver genes this paper itself analyzed and published, which is an appropriate and citable cancer-gene reference in its own right, just a specific, dated one rather than "whatever NCG currently lists." COSMIC CGC remains a potential independent sensitivity dataset to add later.

Three gene populations are extracted from it and kept separate throughout (see "Stage 4" below for why, and for how each was mapped onto this project's BioGRID gene-symbol universe):

| Set | Source | Size | Used as |
|---|---|---|---|
| **Primary** | Table S3, canonical cancer drivers | 591 genes | The primary cancer-gene reference |
| **Sensitivity** | Table S5, candidate + canonical drivers (canonical/candidate tag kept per-gene) | 3,177 genes (421 canonical, 2,756 candidate) | A broader sensitivity population — candidate drivers have a categorically weaker evidence base than canonical ones and are never described as equally established |
| **Healthy-comparison** | Table S5, any "healthy driver" (non-malignant clonal expansion) annotation | 95 genes (87 overlapping a cancer-driver set) | A separate comparison group, never classified as a cancer driver |

These are cancer-**driver** gene sets, not a claim that every gene in them is an experimentally validated drug target, and canonical/candidate status is not collapsed into one undifferentiated list — see `python/rq2/stage4_gene_mapping.py`'s module docstring.

## Stage 1 — approved/investigational drug-target population funnels

Run: `.venv/bin/python -m rq2.build_population` (fetches live from ChEMBL, cached under `data/chembl_raw/`; re-run with `force_refresh=True` to bypass the cache).

### Population definitions

| Stage | Definition |
|---|---|
| P0 | Any ChEMBL molecule with an oncology-relevant `drug_indication` row |
| P1 (ChEMBL-recorded regulator-approved) | P0 molecules whose **parent compound** (ChEMBL's own `parent_molecule_chembl_id`) reached `max_phase_for_ind == 4` for ≥1 oncology indication on **any** molecule record sharing that parent, not just the molecule's own record — see "Parent-level approval reclassification" above for why this is parent-level, not per-record. ChEMBL's own phase-4 flag, not independently confirmed against any specific regulator (FDA, EMA, or otherwise) |
| P2 (investigational) | Every other P0 molecule |
| P1a / P2a | P1 / P2 molecules with ≥1 resolvable `drug_mechanism` record |
| **P1b / P2b (primary analysis population)** | P1a / P2a mechanisms whose target is a single human protein (ChEMBL `target_type == "SINGLE PROTEIN"`) with a gene symbol present in BioGRID |
| P1b-multi / P2b-multi (sensitivity population) | P1a / P2a mechanisms whose target is a human multi-protein family/complex — preserved separately, never merged into the primary edge table |

**The oncology filter itself** (`cancer_network.chembl.ONCOLOGY_MESH_TERMS`) is a documented 17-term keyword list over ChEMBL's `drug_indication.mesh_heading` field (Neoplasm, Leukemia, Lymphoma, Sarcoma, Carcinoma, Melanoma, Myeloma, Blastoma, Mesothelioma, Glioma, Teratoma, Thymoma, Chordoma, Carcinoid, Adenoma, Tumor, Tumour), not a full MeSH/EFO ontology traversal. This matters: filtering on "Neoplasm" alone (the obvious first attempt, and what an earlier exploratory pass used) matches only 12,074 rows / 3,302 molecules — checked directly, "Leukemia" alone adds ~2,046 more rows, "Carcinoma" ~3,108 more, almost entirely non-overlapping, because MeSH headings for these cancer types don't contain the literal substring "Neoplasm." The 17-term list closes most of that gap (full result below), but is not claimed to be provably exhaustive — every distinct `mesh_heading` actually matched is recorded in `results/mapping_audit.json` specifically so a still-missed term is visible and fixable, not silently wrong.

### Stage 1 results (from `results/mapping_audit.json`)

**Population sizes:**

| | Approved (P1) | Investigational (P2) |
|---|---|---|
| Distinct molecules | 556 | 3,385 |
| Mechanism-resolvable (…a) | 476 (85.6%) | 1,519 (44.9%) |
| **Primary edges (single-protein, P…b)** | **435 edges / 294 molecules / 141 genes** | **1,372 edges / 1,008 molecules / 485 genes** |
| Sensitivity edges (multi-protein) | 987 edges / 134 molecules / 271 genes | 2,461 edges / 339 molecules / 522 genes |

P0 totaled 3,941 distinct molecules / 22,888 indication rows / 255 distinct `mesh_heading` values matched (full list in the audit file — spot-checked, overwhelmingly legitimate cancer types). P1/P2 here are the parent-level classification (see "Parent-level approval reclassification" above) — 556 is larger than the 499 molecules that would be P1 under the old, individual-molecule-record classification, because 57 molecules across 56 parent compounds are lifted into P1 by a same-parent sibling record that independently reached phase 4.

**Mechanism-type breakdown** (what fraction of resolvable mechanisms are usable single-protein targets, vs. multi-protein, vs. excluded):

- Approved: 437 single-human-protein, 152 multi-protein-human, 93 non-human/other, 33 target records unavailable (of 715 mechanism rows fetched).
- Investigational: 1,375 single-human-protein, 387 multi-protein-human, 228 non-human/other, 107 target records unavailable (of 2,097 mechanism rows fetched).

**Exclusion reasons** (both populations; full counts in the audit file): non-human organism targets, ChEMBL `target_type` values that aren't protein-based (NUCLEIC-ACID, SMALL MOLECULE, MACROMOLECULE, OLIGOSACCHARIDE, LIPID, PROTEIN-PROTEIN INTERACTION, SUBCELLULAR, CELL-LINE, UNKNOWN), and a small number of resolvable single/multi-protein targets whose gene symbol isn't present in BioGRID (5 cases total across both populations).

**BioGRID mapping:** 21,459 gene-symbol nodes checked against; only 5 resolvable target gene symbols across both populations failed to match (essentially complete compatibility, unlike the original pipeline's UniProt-vs-symbol mismatch).

### Known limitations (reported, not adjusted away)

- **Mechanism coverage is much weaker for investigational compounds** (44.9%) than approved ones (85.6%) — expected, consistent with the earlier feasibility check, and a real constraint on how much RQ2b can conclude.
- **A documented set of matched MeSH headings are not themselves malignant neoplasms** — see `heading_category` in "Stage 1 revision" above for the exact per-row breakdown (89 of 22,888 oncology rows across 5 non-malignant categories). Only 10 of 3,941 P0 molecules (0.25%) have no malignant-category heading at all; not corrected in this pass (inclusion thresholds unchanged), reported via `molecule_indication_provenance.csv`/`molecule_indication_dominance.csv` instead.
- **The MeSH keyword list is not proven exhaustive** — see above.
- **A recorded mechanism is not necessarily the mechanism responsible for a molecule's cancer indication** — see "Stage 1 revision" §1 above. 27.7% of investigational primary-edge molecules (P2b) have a non-oncology indication more clinically advanced than their cancer trial, meaning their resolvable ChEMBL mechanism more plausibly belongs to that other use. `indication_dominance_tier` and `mechanism_comment` are carried on every edge row as a documented, imperfect proxy signal (see the Pilocarpine counterexample) — not used to filter anything.
- **124 single-human-protein approved targets ≠ "the" target set of approved cancer drugs.** It's the count after the mechanism-resolvability and BioGRID-mapping funnel specifically — real approved cancer drugs exist whose mechanism isn't captured at all (chemotherapies without a discrete protein target, combination products, antibody-drug conjugates needing special handling) or whose target is multi-protein (kept in the separate sensitivity table, not this count).
- **ChEMBL's `target_type` classification is ChEMBL's own curation**, not independently re-derived — a `SINGLE PROTEIN` target's status rests on ChEMBL's own target-dictionary curation decisions.

## Stage 2 — shared-target drug-drug projection and community detection (Approach A)

Run: `.venv/bin/python -m rq2.stage2_shared_target` (reads Stage 1's edge/dominance CSVs; no network access). Writes `results/stage2_communities_<variant>.csv` and `results/stage2_audit.json`.

**What this measures and what it doesn't.** A drug-drug graph is built where an edge weight is the number of gene targets two drugs share directly. Louvain (`igraph.community_multilevel`) and Leiden (`igraph.community_leiden`, modularity objective) are run on it, each across 5 fixed seeds (`cancer_network.communities`, which seeds `igraph`'s RNG through Python's own `random` module — confirmed directly that without this, repeated calls on an identical graph give different partitions every time). **Community co-membership here is evidence of shared-target overlap only** — not of shared mechanism of action, clinical synergy, therapeutic equivalence, or clinical efficacy. It also says nothing about Approach B's question (whether *different* targets sit close together in the PPI network) — that's Stage 3, not run here. P1 (ChEMBL-recorded regulator-approved) status is likewise not treated as proof that a molecule's recorded mechanism explains its cancer indication — every row in every output CSV carries `indication_dominance_tier` and the molecule's name so this stays visible (see the Pilocarpine discussion in "Stage 1 revision" above — the point generalizes to Stage 2, not just to how edges were built).

### Parent-compound normalization

ChEMBL records distinct salt/hydrate/ester forms of the same active drug as separate `molecule_chembl_id` values — e.g. OSIMERTINIB and OSIMERTINIB MESYLATE, ERLOTINIB and ERLOTINIB HYDROCHLORIDE, or PEMETREXED and its disodium/tromethamine/monohydrate/dipotassium forms (5 separate ChEMBL records for one active compound). Found by inspecting the raw community membership: a "13-drug" antifolate community turned out to contain only 8 distinct active compounds once the 5 Pemetrexed salt forms and 2 Methotrexate forms were recognized as the same drug. Left uncorrected, this inflates a community's apparent drug count and projection density for any drug marketed under multiple salt forms — which, mechanically, is correlated with being a widely-used approved drug, so the distortion is worst exactly where community size looks most informative.

**The fix uses ChEMBL's own data, not a name-matching heuristic** (the user's concern about that was explicit and correct: name similarity is fragile and would risk false-merging distinct-but-related compounds). Every `drug_mechanism` record already carries `parent_molecule_chembl_id` — confirmed directly against this project's own cached data: 100% populated (no missing values) across all 715 approved + 2,097 investigational mechanism rows, and no multi-level chains (no parent ID is itself someone else's child). `cancer_network.chembl`'s fetch functions now propagate this field (plus a `parent_molecule_name` resolved for any parent not itself independently in P0) into every Stage 1 edge row, and Stage 2 (`_collapse_edges_to_parent` in `rq2/stage2_shared_target.py`) replaces each molecule's ID with its parent **after** any dominance-tier filtering (so exclusion still operates at ChEMBL's recorded molecule-record granularity) and **before** building the drug-drug projection.

**Measured impact** (`results/mapping_audit.json`'s `parent_compound_normalization`, and each Stage 2 variant's `parent_compound_collapse` in `stage2_audit.json`):

| Population | Molecule records | Parent compounds | Records collapsed |
|---|---|---|---|
| Approved (P1b) | 294 | 262 | 82 (28%) are a non-identity salt/form |
| Investigational (P2b) | 1,008 | 999 | 65 (6%) are a non-identity salt/form |

Approved drugs are disproportionately affected (28% vs. 6%) — consistent with marketed drugs more often having multiple registered salt forms than compounds still in trials.

**Robustness check, before vs. after the fix**: every previously reported qualitative conclusion still holds. Approved communities remain essentially deterministic (Leiden self-stability ARI/NMI = 1.000 unchanged; Louvain 0.993–1.000, down negligibly from 1.000). The investigational Leiden-more-stable-than-Louvain finding not only survives but is, if anything, clearer (`investigational_primary_full` mean ARI: Leiden 1.000 vs. Louvain 0.942, compared to 0.984 vs. 0.959 pre-fix). The dominance-tier exclusion still measurably reduces both stability and modularity. The named pharmacological communities below are unchanged in identity, just more precisely sized. **The numbers in every table from here on are post-collapse AND post-parent-level-approval-reclassification** (see "Parent-level approval reclassification" above — these are two separate fixes, applied in sequence: Stage 1 now classifies P1/P2 at the parent level before Stage 2 ever runs, and Stage 2 separately collapses parent-compound identity for the drug-drug projection).

### Five population variants, analyzed separately

Per the agreed refinements (approved/investigational never pooled; multi-protein and dominance-tier sensitivity analyses preserved, not silently dropped):

| Variant | Population | Drugs (parent compounds) | Projection edges | Isolates |
|---|---|---|---|---|
| `approved_primary` | P1b (single-protein, approved) | 262 | 733 | 41 |
| `approved_sensitivity_multiprotein` | P1b + P1b-multi | 341 | 1,173 | 42 |
| `investigational_primary_full` | P2b (single-protein), **all** of P2 regardless of dominance tier | 999 | 4,586 | 179 |
| `investigational_sensitivity_excl_dominant_other` | P2b, excluding the 279 molecules whose `indication_dominance_tier == non_oncology_indication_has_higher_phase` | 726 | 3,934 | 130 |
| `investigational_sensitivity_multiprotein` | P2b + P2b-multi, all of P2 | 1,230 | 8,589 | 156 |

`investigational_primary_full` is the primary RQ2b analysis; `investigational_sensitivity_excl_dominant_other` is a sensitivity check run **alongside** it, not a silent replacement — per the explicit instruction not to remove molecules with a less-confident dominance tier without reporting it. Of the 785 P2 molecules with that tier across all of P2, only 279 are actually in the P2b edge population being filtered here (the rest never had a resolvable single-protein mechanism in the first place, so they were never in this analysis to begin with).

Isolates (drugs sharing no target with any other drug in the population) are kept as singleton-community vertices, not dropped: ~13–16% of approved, ~13–18% of investigational.

**Mutual exclusivity of the two primary populations**: `approved_primary` and `investigational_primary_full` are confirmed to share **zero** parent compounds — directly checked on this run's node sets, and separately asserted in code (`rq2/build_population.py`'s `main()` and `rq2/stage2_shared_target.py`'s `build_variants()`, both of which raise `AssertionError` if this is ever violated). This was not true before the parent-level approval reclassification fix above (10 parent compounds violated it).

### Community-detection results

| Variant | Communities (Louvain/Leiden) | Modularity (Louvain/Leiden) | Louvain self-stability (mean ARI / NMI, 5 seeds) | Leiden self-stability (mean ARI / NMI) | Louvain-vs-Leiden agreement (ARI / NMI) |
|---|---|---|---|---|---|
| `approved_primary` | 78 / 78 | 0.833 / 0.833 | 1.000 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 |
| `approved_sensitivity_multiprotein` | 85 / 85 | 0.711 / 0.711 | 1.000 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 |
| `investigational_primary_full` | ~313 / 313 | 0.796 / 0.796 | 0.984 / 0.999 | **1.000 / 1.000** | 0.960 / 0.997 |
| `investigational_sensitivity_excl_dominant_other` | ~216 / 216 | 0.743 / 0.743 | 0.867 / 0.981 | **0.896 / 0.990** | 0.913 / 0.984 |
| `investigational_sensitivity_multiprotein` | ~303 / 303 | 0.549 / 0.549 | 0.997 / 0.999 | 1.000 / 1.000 | 1.000 / 1.000 |

**The approved populations' community structure is essentially deterministic**: with only ~141–271 genes shared across 262–341 drugs, the projection is sparse enough that most components are small, unambiguous cliques (e.g., the EGFR inhibitors always land in the same community, regardless of seed or algorithm). This is a real result, not a failure of the method — it says the approved shared-target structure is simple, not that the analysis is broken.

**The investigational populations show the literature-predicted Louvain-vs-Leiden gap directly**: in both `investigational_primary_full` and the exclusion-sensitivity variant, **Leiden is consistently more self-stable across random seeds than Louvain** (1.000 vs. 0.984 mean ARI; 0.896 vs. 0.867 in the stricter sensitivity variant) — consistent with Traag, Waltman & van Eck (2019)'s finding that Louvain can produce badly-connected communities whose membership is sensitive to tie-breaking, while Leiden's connectivity guarantee makes it more reproducible. This is the first place in RQ2 where that literature motivation shows up as an empirical difference in this project's own data, not just a citation.

**Excluding the dominance-tier-flagged molecules changes the investigational community structure measurably**, not just its size: self-stability drops for both algorithms (Louvain mean ARI 0.984 → 0.867; Leiden 1.000 → 0.896) and modularity drops (0.796 → 0.743). This is reported as a sensitivity finding, not explained away — removing ~28% of the primary population changes which communities are stable, which is itself informative about how much of the apparent community structure depends on molecules whose mechanism-to-indication link is already the most questionable.

### Community-size and within-community shared-target summaries

"~78 communities" alone doesn't say whether that's 78 informative clusters or mostly singletons with a couple of large ones — so every variant now also gets a size-distribution breakdown and, for every community with ≥2 drugs, which gene(s) its members share *within that community* (a target shared by ≥2 drugs in that same community — a gene one member happens to also hit, with no other member sharing it, doesn't count). **This is a within-community shared-target report, not a causal account of why the community-detection algorithm grouped every member together** — modularity optimization groups a drug via its aggregate similarity to the whole community, not necessarily via any single reported gene, and a drug can connect to different members through different targets. Computed on the Leiden seed=0 partition (chosen over Louvain for this summary because of its connectivity guarantee, consistent with why it's the more defensible default throughout this document) via `cancer_network.communities.summarize_communities`, written to `results/stage2_community_summary_<variant>.csv` (full member lists and all within-community shared targets per community) and the top 10 largest per variant in `results/stage2_audit.json`.

**Size distribution (Leiden seed=0 partition, post parent-collapse):**

| Variant | Singleton (1) | Small (2–5) | Medium (6–20) | Large (>20) |
|---|---|---|---|---|
| `approved_primary` | 41 | 24 | 11 | 2 |
| `approved_sensitivity_multiprotein` | 42 | 29 | 11 | 3 |
| `investigational_primary_full` | 179 | 104 | 21 | 9 |
| `investigational_sensitivity_excl_dominant_other` | 130 | 65 | 13 | 8 |
| `investigational_sensitivity_multiprotein` | 156 | 114 | 22 | 11 |

Most communities are small or singleton — the handful of large communities carry most of the biological signal, which is exactly why the per-community shared-target detail matters more than the raw community count.

**The largest communities are immediately, specifically interpretable — not a reconstruction exercise:**

| Variant | Largest community | Size | Within-community shared targets (drugs sharing each) |
|---|---|---|---|
| `approved_primary` | #26 | 31 | KIT(13), FLT3(8), RET(8), ABL1(7), BRAF(5) — multi-target kinase inhibitors (sorafenib, pazopanib, nilotinib, dasatinib, imatinib, sunitinib, quizartinib, ...) |
| `approved_primary` | #3 | 26 | EGFR(15), ERBB2(12), TOP1(4), ERBB4(3) — EGFR/HER2-family inhibitors and antibodies (erlotinib, lapatinib, cetuximab, trastuzumab, osimertinib, neratinib, ...) |
| `approved_primary` | #0 | 14 | AR(13), CYP17A1(2) — androgen-axis drugs (enzalutamide, abiraterone, bicalutamide, darolutamide, apalutamide, testosterone analogs) |
| `investigational_primary_full` | #1 | 90 | MET(25), FLT3(24), KDR(20), KIT(17), AURKA(10) — multi-target kinase inhibitors |
| `investigational_primary_full` | #27 | 62 | EGFR(49), ERBB2(24), ERBB4(4), TOP2A(4), ERBB3(2) — EGFR/HER2-family inhibitors |
| `investigational_sensitivity_excl_dominant_other` | #66 | 36 | PDCD1(19), CD274(8), LAG3(6), CTLA4(4), HAVCR2(3) — immune-checkpoint axis (PD-1/PD-L1/LAG-3/CTLA-4/TIM-3) |

These are exactly the kind of recognizable pharmacological families a reader would expect (kinase inhibitors, HER-family antibodies, androgen-axis drugs, checkpoint inhibitors) — a useful face-validity check that the projection and community detection are doing something sensible, though it is **not** itself evidence for anything beyond "these drugs share these targets," per the caveat above.

### Known limitations (Stage 2)

- **Seeds 0–4 are a convenience sample of five, not an exhaustive stability characterization.** The self-stability numbers above should be read as "stable to at least this degree across these five seeds," not as a proven asymptotic property.
- **Modularity is reported per run here, without a null-model comparison in this section specifically.** Whether 0.53–0.84 modularity is more structure than a random graph with the same degree sequence would show is answered in the "Stage 3" section below, not here.
- **The multi-protein sensitivity variants merge single- and multi-protein edges into one graph for projection purposes only** — a multi-protein mechanism still contributes one edge per resolvable component gene (as in Stage 1), which can connect drugs through a shared protein-family target that isn't a literal single shared protein. This is exactly why it's a separate sensitivity variant and not folded into the primary result.
- **This analysis cannot and does not distinguish "two drugs are in the same community because they share a biologically central target" from "two drugs are in the same community because they share an incidental, non-dominant target"** — `indication_dominance_tier` is carried on every row precisely so this question stays open for a reader to pursue, not resolved by Stage 2 itself.
- **Excluding the 279 `non_oncology_indication_has_higher_phase` molecules does NOT produce a cancer-specific population**, and this must stay explicit in any eventual manuscript, not just in this README. `indication_dominance_tier` only flags molecules whose *overall clinical development* looks more advanced for a non-oncology use — it says nothing about whether the other roughly three-quarters of the investigational population (`oncology_only`, 542 molecules, and `oncology_matches_or_exceeds_max_other_phase`, 187) have a resolved mechanism that is actually responsible for their cancer effect. Pilocarpine (Stage 1 revision, §1) is itself in the non-excluded `oncology_matches_or_exceeds_max_other_phase` tier, and its mechanism is for dry mouth/miosis, not an antitumor effect — the sensitivity variant reduces, but does not eliminate, this risk.
- **Parent-compound collapsing only corrects for ChEMBL's own recorded salt/form hierarchy** — it does not and cannot catch active compounds that ChEMBL registered as entirely separate molecules without a shared parent link (e.g. a prodrug vs. its active metabolite, if ChEMBL doesn't record that relationship), so some residual over-counting of distinct "drugs" may remain.

## Stage 3 — network-proximity metrics and degree-preserving null models (Approach B)

Stage 2 left two questions explicitly open (see its "Known limitations" above): is the observed modularity more than a random graph with the same degree sequence would show, and do target-disjoint drug pairs (invisible to Stage 2's shared-target projection entirely) sit closer together in the real human PPI network than chance predicts? `rq2/stage3_network_proximity.py` answers both, on the exact same 5 parent-collapsed population variants Stage 2 built (via a shared `build_variants()` helper factored out of `stage2_shared_target.py`, so the two stages can't silently drift onto different populations).

**Null model, and why it's network rewiring rather than gene-identity resampling.** Guney, Menche, Vidal & Barabási (2016, *Nat Commun* 7:10331) — the paper this design follows for the proximity metric itself — build their null by replacing each protein in a target set with a random other protein from the same degree bin, keeping the network fixed. That is combinatorially impractical to do per-pair here: with up to ~729,000 target-disjoint pairs in the largest variant, giving each one its own few-hundred-draw reference calibration isn't tractable. Instead, both analyses in this stage rewire the **network itself**, degree-preserving: the modularity null rewires the drug-drug projection graph (reshuffling the real edge-weight multiset onto the new edges, since rewiring clears edge attributes), and the proximity null rewires the full human PPI graph (keeping every drug's real target genes fixed). This is a different, though equally standard and precedented (e.g. Menche et al. 2015 use network rewiring as one of their null variants), framing than Guney's: it tests "is this closer than expected given a random **network** with the same degree sequence," not "...given random **gene sets** with the same degree profile."

### Statistical revision: why the proximity p-values below are no longer a normal approximation

The first pass of this stage (50 proximity draws, a normal-approximation z-score/p-value for every pair) was reviewed and found to have a serious problem, not just an imprecise one: **for drug pairs with small target-gene sets — the majority here — `d_c` collapses to a single shortest-path distance between two specific genes, and that distance can only take a handful of integer values under degree-preserving rewiring.** A direct investigation (300 real rewiring draws of the `approved_primary` target universe, tabulating the exact null frequency of distance for several top-reported pairs) confirmed this concretely: for both pairs checked, the null distance distribution was a near-degenerate 3-point distribution (e.g. P(dist=2)≈0.03–0.05, P(dist=3)≈0.93–0.96, P(dist=4)≈0.003–0.017) — nothing resembling a normal curve. Fitting a mean/SD to 50 draws of a distribution that tight and reading off a normal-CDF tail probability was not a reasonable approximation: the previously-reported p-value for these exact pairs (2.1e-12) was wrong by roughly **10 orders of magnitude** relative to the true one-sided probability (≈0.03–0.05). Separately, two implementation bugs were found by direct code inspection: `igraph.Graph.rewire()` silently ignores any Python-level seed for degree-heterogeneous graphs like this project's real PPI and drug-drug graphs (confirmed by instrumenting random-number-generator call counts: zero calls on these real graphs, full consumption on a uniform-degree graph of the same size) — so the old code's `rng_state = np.random.default_rng(seed)` line was dead, never actually controlling the rewiring; and disconnected gene pairs in a rewired draw (a `+inf` distance) were converted to a null contribution of exactly 0 via `np.nan_to_num(posinf=0.0)` — backwards, since 0 means "identical," not "unreachable."

**The fix is not "run more draws of the same pipeline."** With up to ~729,000 target-disjoint pairs tested in the largest variant, surviving Benjamini-Hochberg FDR correction for even the single most significant pair requires a p-value resolution down to roughly 1e-6 to 1e-8 — brute-force permutation at that resolution would need tens of millions of full-network rewirings, not computationally tractable here. Instead:

1. **A genuinely seeded degree-preserving double-edge-swap** (`_seeded_double_edge_swap`, pure numpy/Python, using `numpy.random.default_rng`) replaces every `igraph.Graph.rewire()` call. Validated directly: preserves the exact degree sequence, keeps the graph simple, is reproducible under a fixed seed, and differs under a different one.
2. **300 real PPI-rewiring draws** (`N_PPI_NULL_DRAWS`, shared across all 5 variants per draw via one `~965`-gene union target universe, rather than 5 separate rewiring passes) build ONE gene-by-gene null distance matrix per draw. Every individual gene-pair distance observed — not just the handful of genes behind any one "top hit" — is pooled into a **degree-bin-stratified empirical reference table** (a gene's bin is `floor(log2(real_degree))`, invariant under rewiring by construction). 300 draws over a ~965-gene universe pools **465,130 gene-pair observations per draw, ~140 million total**, giving even moderately-populated degree bins thousands to tens of thousands of observations each — the investigation behind this design showed this is already enough to sharply resolve the same near-degenerate tail that broke the normal approximation.
3. That pooled empirical distribution is then **resampled** (with replacement) to build a much larger synthetic bootstrap null for each tested drug pair's `d_c`, recombined through the *exact* Guney mean-of-minimums formula — not a shortcut that only works for single-gene pairs. Singleton-vs-singleton pairs (the dominant case) share one 200,000-sample bootstrap per distinct degree-bin combination, compared via `np.searchsorted` in O(log n) per pair — this is what makes testing ~729,000 pairs with a 200,000-sample bootstrap tractable at all. Multi-gene-target pairs (not rare: 20–48% of drugs per variant have 2+ targets) need their own per-pair min-of-distances recombination and get a smaller, separately-reported 20,000-sample bootstrap — a deliberate, cost-justified resolution trade, not an oversight. **Standing limitation, kept prominent rather than left to the bullet list below:** every gene-pair distance drawn into this recombination is resampled *independently* from its degree bin, but two gene pairs that share a gene are *not* independent in any one real rewired network. This bootstrap is an approximation to a fully network-level null for every drug pair, not a replacement for one — see "Known limitations" below for what that approximation buys and costs.
4. The resulting **rank-based empirical p-value** (`p = (1 + #{bootstrap d_c ≤ real d_c}) / (n_bootstrap + 1)`) is what Benjamini-Hochberg FDR is now applied to — replacing the normal-approximation p-value as the significance call. Disconnected gene pairs in the pooled reference are kept as an explicit `+inf` bucket (resampled as "very far," not zero) rather than discarded or zeroed, fixing the second bug above.
5. The achievable **resolution floor** (`1/(n_bootstrap+1)`: ≈5.0e-6 for singleton pairs, ≈5.0e-5 for multi-gene pairs) is reported per pair and per variant; any pair whose bootstrap count-of-as-close-or-closer draws is exactly 0 is flagged `bootstrap_p_at_resolution_floor=True` rather than its p-value being overclaimed as smaller than the method can actually show.
6. The original normal-approximation z-score/p-value is still computed and reported per pair (`exploratory_z_score_normal_approx` / `exploratory_p_value_normal_approx` in the top-pairs CSVs), now with its mean/SD correctly **excluding** (not zero-filling) null draws where a pair's distance was undefined due to a disconnected gene pair — retained per the project's standing instruction not to discard this analysis, but explicitly labeled exploratory and no longer used for any significance claim.

**Checked, not assumed: disconnection never actually occurred in this network.** Across all 300 real rewiring draws of the ~965-gene shared target universe (465,130 gene pairs per draw, ~140 million gene-pair-distance observations total), **zero draws produced even one disconnected gene pair** (`null_reference_build.n_draws_with_any_disconnected_gene_pair: 0` in `stage3_audit.json`) — the real human PPI graph is dense enough (21,459 nodes, ~1.1M edges) that degree-preserving rewiring essentially never disconnects it. The explicit-`+inf`-bucket handling in point 4 above exists so this would be handled correctly if it ever did happen (e.g. in a future, sparser population), not because it was observed to happen here.

**Why 300 shared rewiring draws, not more or fewer.** Each draw costs one seeded rewire of the full PPI graph (~7s) plus one gene-gene BFS over the shared ~965-gene union universe (~6s) — regardless of how many of the 5 variants use it, since the union is built once and sliced per variant. The target wasn't "more draws = better" in the abstract; it was "enough real draws that the *pooled, degree-stratified* reference table is well-populated enough for the bootstrap step (which is what actually buys further p-value resolution, at negligible extra cost) to work" — 300 was chosen because the investigation behind this design confirmed exactly that at this draw count, on this gene universe size. The full null-reference build plus all 5 variants' modularity nulls and bootstrap calibration completed in under two hours — a deliberate, bounded compute budget, not an unconstrained one.

### Rewiring mixing: validated, not assumed

Degree preservation and seed reproducibility (established above) are necessary properties of `_seeded_double_edge_swap`, but neither establishes that a rewired draw is actually well-mixed — a double-edge-swap with too few attempted swaps can preserve the exact degree sequence while still looking suspiciously similar to the original graph. `n_trials` in `_seeded_double_edge_swap` is attempted, not successful, swaps (many attempts are rejected for self-loops, duplicate edges, or non-distinct endpoints), so this was checked directly rather than assumed from the first two properties alone.

**Diagnostics** (`mixing_diagnostics`, `rewiring_similarity`): at the production setting (`n_trials = ecount() ≈ 1.1M`, one "sweep" per edge), a single rewired draw of the real PPI graph accepts **82.0% of attempted swaps**, replaces **76.0% of the original edge set**, and overlaps the original edge set by a **Jaccard of 0.136** — i.e. most of the graph's edges are already different from the original after one sweep.

**Sensitivity check**: does any of this change if `n_trials` is pushed to 2x or 5x ecount()? 30 reduced-scale draws of `approved_sensitivity_multiprotein`'s null reference were built at each of `n_trials` = 1x, 2x, 5x `ecount()` and compared:

| `n_trials` multiplier | Mean swap acceptance | Mean fraction of original edges replaced | Mean edge-set Jaccard vs. original | Raw p<0.05 count (56,457 pairs tested, uncorrected) |
|---|---|---|---|---|
| 1x (production) | 0.820 | 0.760 | 0.136 | 4,025 |
| 2x | 0.819 | 0.887 | 0.060 | 4,223 |
| 5x | 0.819 | 0.914 | 0.045 | 4,309 |

The fraction of edges replaced and the Jaccard overlap both continue to improve with more attempted swaps (as expected — more attempts keep finding a few more edges to change), but with sharply diminishing returns (0.760→0.887→0.914, not a continuing large jump), and the degree-bin null distance distributions themselves (checked on the 5 most-populated bins) differ by at most 1–3 percentage points across this 5x range — e.g. bin (4,8)'s P(dist=3) is 0.116 at 1x vs. 0.109 at 5x. The raw significant-pair count drifts mildly upward (+7% from 1x to 5x) but not sharply, and representative top-ranked pairs' bootstrap p-values were identical (and resolution-floor-saturated) at all three settings. **Conclusion: `n_trials = ecount()` is kept in production** — a 5x increase in attempted swaps (which alone would push the full 300-draw, 5-variant pipeline from under 2 hours to several times that) does not meaningfully change either the null reference or the resulting significance calls, so there is no evidence the current setting is under-mixed in a way that matters here. `null_reference_build.rewiring_mixing_diagnostics` in `stage3_audit.json` now also carries the swap-acceptance rate (averaged over all 300 production draws) and the edge-overlap diagnostics (sampled on the first 5, to report real evidence from the production run itself without paying the full edge-set-comparison cost 300 times).

### Is 300 real draws enough?

The bootstrap step resamples from a reference table pooled across `N_PPI_NULL_DRAWS=300` real rewired networks — but a 200,000-sample bootstrap resolution floor (see "Statistical revision" above) only describes how finely that resampling step can read a tail probability **given** that pooled table; it says nothing about whether a *different* batch of 300 rewiring seeds would have pooled a meaningfully different table. That's a separate question, checked directly: `approved_sensitivity_multiprotein`'s null reference was rebuilt from 4 independent batches of 30 real draws each (reduced scale, since production uses 10x more draws per batch) and compared.

| Batch | Raw p<0.05 count (56,457 pairs tested, uncorrected) |
|---|---|
| 0 | 4,090 |
| 1 | 4,052 |
| 2 | 4,077 |
| 3 | 4,072 |

The degree-bin null distance distributions (checked on the 5 most-populated bins) agreed to within 0.1–0.2 percentage points across all 4 batches, and the raw significant-pair count varied by under 1% batch-to-batch (4,052–4,090) — already tight at just 30 draws per batch, a tenth of production's 300. Since finite-sample noise in a pooled count shrinks roughly with the square root of the draw count, production's 300-draw reference should be noticeably *more* stable than what these 30-draw batches already show to be stable. **Conclusion: the pooled reference is not meaningfully sensitive to which batch of rewiring seeds built it** — 300 real draws is enough for the degree-bin tables this bootstrap depends on, not just "enough that it ran without crashing."

This is a check of source (b) in the module docstring's three-way uncertainty breakdown (bootstrap Monte Carlo resolution vs. finite-real-draw uncertainty vs. within-draw dependence) — see `rq2/stage3_network_proximity.py`'s module docstring for why these three should not be conflated, and in particular why 200,000 bootstrap samples is not equivalent to 200,000 independent rewired networks.

### Modularity: is it more than chance?

| Variant | Leiden modularity (observed) | Null mean (1,000 rewired draws) | z-score (Leiden) | z-score (Louvain) |
|---|---|---|---|---|
| `approved_primary` | 0.833 | 0.382 | 70.9 | 71.1 |
| `approved_sensitivity_multiprotein` | 0.711 | 0.602 | 10.7 | 10.8 |
| `investigational_primary_full` | 0.796 | 0.268 | 203.2 | 212.6 |
| `investigational_sensitivity_excl_dominant_other` | 0.743 | 0.239 | 176.7 | 182.0 |
| `investigational_sensitivity_multiprotein` | 0.549 | 0.366 | 47.6 | 47.7 |

This part of Stage 3 is **not** affected by the statistical revision above — modularity is a sum over many edges per draw, so a normal approximation here is far more defensible than for the per-pair proximity statistic, and the only change from the first pass is the seeding fix (point 1 above), which left the observed z-scores essentially unchanged (as expected: the fix controls reproducibility, not the overall magnitude of the result). **Every variant's modularity is far beyond what a degree-preserving random graph would produce** — this isn't a borderline result in any variant, including the lowest-modularity one (`investigational_sensitivity_multiprotein` at 0.549, still z≈48). The shared-target community structure Stage 2 found is real structure, not an artifact of the degree sequence alone.

### Network proximity: do target-disjoint drug pairs sit closer than chance?

| Variant | Target-disjoint pairs tested | Significant (q<0.05, bootstrap) | Significant (q<0.10, bootstrap) | Pairs at resolution floor | Median bootstrap p-value |
|---|---|---|---|---|---|
| `approved_primary` | 33,458 | 0 (0.00%) | 0 (0.00%) | 13 | 0.997 |
| `approved_sensitivity_multiprotein` | 56,457 | 2,172 (3.85%) | 2,334 (4.13%) | 1,885 | 0.960 |
| `investigational_primary_full` | 493,915 | 0 (0.00%) | 0 (0.00%) | 152 | 0.985 |
| `investigational_sensitivity_excl_dominant_other` | 259,241 | 0 (0.00%) | 0 (0.00%) | 113 | 0.983 |
| `investigational_sensitivity_multiprotein` | 728,959 | 14,071 (1.93%) | 16,654 (2.28%) | 10,502 | 0.962 |

**The correction did not move in one direction — it moved toward whatever the true null actually supports, which is the point.** The three single-protein-dominated variants (`approved_primary`, `investigational_primary_full`, `investigational_sensitivity_excl_dominant_other`) go from the old method's 10/185/75 "significant" pairs to **zero** under the validated bootstrap: these variants are dominated by singleton-target pairs whose null is the tight, near-degenerate discrete distribution described above, and once correctly calibrated, none of their smallest achievable p-values (floor ≈5.0e-6, held by 13, 152, and 113 pairs respectively) survive Benjamini-Hochberg correction across tens to hundreds of thousands of tests. The two multi-protein-sensitivity variants go the **other** way — `approved_sensitivity_multiprotein` from 281 (0.52%) to 2,172 (3.85%), `investigational_sensitivity_multiprotein` from 772 (0.11%) to 14,071 (1.93%) — because multi-gene target sets average several gene-pair distances together (the Guney mean-of-minimums formula), which pushes their null distribution closer to continuous and normal-ish; the old normal approximation was actually too *conservative* for these two variants, not too liberal. Both directions of correction are reported here, not just the one that happened to look more dramatic.

**A second, separate correction was applied after this first pass was already reviewed, and it moved the two multi-protein variants' counts further in the *same* direction again — not a typo, and explained below, not glossed over.** A follow-up review found the first bootstrap implementation had a real bug of its own (see the module docstring's "Fixed in `_bootstrap_pvalues_for_variant`" note): when a multi-gene drug pair's Guney mean-of-minimums formula needed the *same* degree-bin combination more than once (e.g. two of drug A's targets and drug B's one target all landing in the same bin), the old code reused one cached, literal drawn sample for every such term instead of drawing each independently, so `min(dist(gene_a1, gene_b), dist(gene_a2, gene_b))` silently became `min(X, X) = X` — an artifact, not a real minimum. Fixing this raised, not lowered, both multi-protein variants' significant-pair counts (`approved_sensitivity_multiprotein`: 1,739 → 2,172; `investigational_sensitivity_multiprotein`: 9,278 → 14,071) — the opposite of the naive expectation that "fixing an inflation bug should reduce significance." The actual mechanism: genuinely independent draws make the null distribution's *exact minimum achievable value* **harder**, not easier, to hit by chance (it now needs two-or-more independent draws to simultaneously agree on the smallest value, instead of one degenerate draw automatically "agreeing with itself") — so the fixed bootstrap's 20,000 synthetic draws land at the floor-hit outcome (`count_le == 0`, i.e. the real pair beats literally every synthetic draw) *more* often than the buggy version did, not less. This is directly visible in `n_pairs_at_bootstrap_resolution_floor`, which also rose (1,690 → 1,885 and 8,635 → 10,502) — most of the increase in "significant" pairs is pairs newly reaching the floor, not pairs moving from some middling p-value into significance. The lesson generalizes beyond this specific bug: for near-degenerate, discrete, minimum-of-several-terms null distributions like this one, correcting a bias can move a result in either direction, and the only way to know which is to run it and look, not to reason about "more correlated must mean more significant" in the abstract.

Gene-to-PPI mapping coverage was high in every variant (0 genes dropped in 3 of 5 variants; 9/367 and 30/899 dropped in the two multi-protein sensitivity variants — see `n_target_genes_dropped_not_in_ppi` per variant in `stage3_audit.json`), and the real PPI graph had zero disconnected gene pairs among any variant's own target-gene universe at baseline (`n_disconnected_gene_pairs_in_real_ppi: 0` for every variant) — separate from, and consistent with, the null-draw-level disconnection check reported above.

**A concrete, honest look at the top hits** (`results/stage3_proximity_top_pairs_<variant>.csv`, sorted by bootstrap p-value, top 25 per variant) surfaces two limitations worth stating plainly together, since the new method makes both newly visible in the same table. First, **the resolution floor saturates long before the ranking does**: in `investigational_sensitivity_multiprotein`, all top 25 pairs sit at the *exact same* bootstrap p-value (4.9998e-5, the multi-gene floor) and the same q-value (0.0035) — the bootstrap can only say "p < floor" for these pairs, not rank them further relative to each other, which the old normal-approximation method's wildly different z-scores for the same pairs (ranging from -4.69 to +5.89 across this same top-25) gave a false impression of being able to do. Second, **many of these floor-tied "significant" pairs are still not independent findings**: ME-344, NITROGLYCERIN, and BIIB-022 each appear in 5 of this variant's top-25 rows, paired with 5 different partners apiece, because one drug with a small, centrally-located target-gene set can saturate the floor against many partners at once. **The count of "significant pairs" should be read as evidence about a smaller number of underlying gene-pair proximities, not as that many independent discoveries** — a reader drawing a biological conclusion from this table should look at the underlying target genes (in `drug_target_edges_<variant>.csv`) and at `bootstrap_p_at_resolution_floor`, not just the drug-pair count or p-value ranking. **As always, none of this is a claim about shared mechanism of action, synergy, or efficacy** — a small network distance between two drugs' different targets is a topological observation about the PPI graph, not a pharmacological or clinical one, and that stays true regardless of which direction a statistical correction happens to move a count.

### Known limitations (Stage 3)

- **The bootstrap independently resamples each needed gene-pair distance from its degree bin, but distances sharing a gene are correlated in any one real rewired network** — two gene pairs that both involve the same protein are not independent draws in a real rewiring, but are treated as independent resamples here. This is a documented, deliberate approximation (it is what makes testing hundreds of thousands of pairs with a 200,000-sample bootstrap computationally tractable at all), not an oversight — but it means this bootstrap remains an approximation to a fully network-level null for every drug pair, not a replacement for one. Kept first in this list, and called out directly in "Statistical revision" above rather than only here, because it is the one approximation this whole bootstrap design rests on.
- **The proximity bootstrap has a reported, non-zero resolution floor** (≈5.0e-6 for singleton-target pairs, ≈5.0e-5 for multi-gene-target pairs, both far finer than the old 50-draw brute-force floor of ≈0.02, but still a floor) — `n_pairs_at_bootstrap_resolution_floor` per variant and `bootstrap_p_at_resolution_floor` per pair report exactly how often a p-value is a "less than" bound rather than a precise estimate, rather than presenting floor-saturated pairs as more extreme, or more finely ranked relative to each other, than the method can actually show.
- **Degree-bin pooling and the resulting bootstrap assume a gene pair's null distance distribution depends on degree, not identity** — supported by the investigation behind this design (two unrelated gene pairs with matching degrees showed statistically indistinguishable null distributions), but not independently re-verified for every degree bin used across all 5 variants.
- **Modularity null p-values remain normal-approximation p-values** (as before this revision) — defensible here specifically because modularity sums over many edges per draw, unlike the per-pair proximity statistic this revision targeted; see "Modularity: is it more than chance?" above.
- **Network-rewiring null, not gene-identity-resampling null.** As detailed above, this tests a different (related, equally standard) null-model question than Guney et al.'s original formulation. A reader who wants the gene-identity-resampling answer specifically would need a different (and, at this scale, far more computationally expensive) analysis.
- **Proximity "significant" pairs are not independent tests** of distinct biological hypotheses — many share the same underlying one or two target genes, or the same floor-saturated p-value (see the ME-344/NITROGLYCERIN/BIIB-022 example above). FDR correction controls the false discovery rate across the tests actually run, but does not and cannot fix this non-independence; the raw "N significant pairs" count should not be read as "N independent discoveries."
- **This stage still says nothing about shared mechanism of action, clinical synergy, or efficacy** — exactly like Stage 2, a small network distance between two drugs' different targets is a topological observation, not a pharmacological or clinical claim.

## Stage 4 — cancer-gene reference mapping, direct therapeutic coverage, and network proximity

Stage 4's eventual goal is "underserved-region scanning": where in the PPI network do cancer-driver genes sit relative to existing drug targets. This section covers the data-preparation work (sourcing the reference data — Stage 0 above — mapping its gene symbols onto BioGRID, and resolving a gene-identity issue that surfaced in BioGRID's own data), the direct therapeutic coverage count, a descriptive network-proximity pass (steps 1-5 of the scan), and the degree-matched significance test (step 6) that determines whether any of it is closer than chance — see below for why the answer, on this data, is no.

### HGNC-mediated gene-symbol mapping

A literal gene-symbol string match between the NCG tables and BioGRID's `from`/`to` columns is not reliable on its own: HGNC renames gene symbols over time (a gene's old symbol moves to a `prev_symbol` field, and some alternative names are recorded only as `alias_symbol`), and the two datasets' symbols were curated at different times. `python/cancer_network/hgnc.py` resolves every symbol on both sides independently against the official HGNC reference (`data/hgnc_complete_set.txt`, CC0) and joins them on the stable HGNC ID, never on the literal string and never via fuzzy matching — every symbol resolves to exactly one of `direct | alias | previous | alias_and_previous | ambiguous | unresolved`, and an ambiguous symbol (an alias/previous name shared by more than one current gene) is always reported, never auto-resolved to either candidate.

Run: `.venv/bin/python -m rq2.stage4_gene_mapping` — writes `results/stage4_gene_mapping_audit.json`.

**Mapping results** (literal string match vs. after HGNC alias/previous-symbol resolution):

| Set | Genes | Direct match | Alias-resolved | Ambiguous | Unresolved in HGNC | Absent from BioGRID | Mapped (total) |
|---|---|---|---|---|---|---|---|
| Primary | 591 | 585 | 6 | 0 | 0 | 0 | **591 (100%)** |
| Sensitivity | 3,177 | 3,036 | 127 | 0 | 0 | 14 | **3,163 (99.6%)** |
| Healthy-comparison | 95 | 94 | 1 | 0 | 0 | 0 | **95 (100%)** |

Zero ambiguous mappings and zero symbols unresolved in HGNC across all three sets. The 14 sensitivity-set genes genuinely absent from BioGRID (resolved to a valid HGNC ID, but no BioGRID vertex shares it) are `ADIG, AQP12A, C8orf44-SGK3, FRG2B, KRTAP5-5, LYPD8, OR10A7, OR2A42, OR52E8, SPANXN1, TAS2R43, TAS2R46, TMEM210, VCX3B` — mostly olfactory receptors and small testis/skin-specific genes, consistent with BioGRID's interaction-evidence coverage being thinner for genes with little experimental interaction data, not a mapping defect. These are reported, not silently dropped — `stage4_gene_mapping_audit.json`'s `resolved_but_absent_from_biogrid_genes` lists them per set, and nothing downstream should treat a gene's absence from BioGRID as "not a cancer driver."

A true stable-identifier join (via BioGRID's own internal IDs) wasn't used: BioGRID's separate cross-reference file covering all organisms is 271MB zipped / 2.5GB uncompressed, disproportionate to fetch for this. HGNC's own `entrez_id`/`ensembl_gene_id` fields are used as the bridge instead — both NCG's and BioGRID's symbols are resolved independently against HGNC, then joined on the shared HGNC ID.

### BioGRID-side identity collapses: investigated, and a graph-level policy defined

Resolving BioGRID's own ~21,459 gene-symbol vertices against HGNC (not just the NCG genes) surfaces **43 cases where two distinct BioGRID vertex names resolve to the same HGNC ID** — e.g. `RCD1` and `RQCD1` both resolve to HGNC:10445 (current symbol `CNOT9`). BioGRID itself represents one biological gene locus as two separate graph vertices, spelled with two different historical symbols.

**Investigated, not assumed genuine.** For all 43 cases, one of the two BioGRID symbols is HGNC's current approved symbol for that gene, and the other is literally listed in *that same gene's own* `prev_symbol` or `alias_symbol` field in `data/hgnc_complete_set.txt` (confirmed by direct inspection, not inference from the resolver's output alone). This rules out the main failure mode that would make a collapse spurious — a coincidental alias shared between two genuinely different genes — which HGNC's own data would instead flag as `ambiguous` (and which this project's resolver never auto-merges; see `cancer_network/hgnc.py`). All 43 are genuine same-locus duplicates, most likely because BioGRID's interaction records were curated across different time periods using whichever gene symbol was current when each record was added, without the two ever being harmonized into one canonical symbol. On 6 of the 43 (`CNOT9`, `SEM1`, `AFDN-DT`, `CFAP47`, `ZNG1F`, `SEPTIN4`), neither of BioGRID's two raw spellings matches today's current HGNC symbol at all — both of BioGRID's vertices are outdated.

**Why this matters for Stage 4 specifically:** 12 of the 43 collapse groups touch one of the three NCG gene sets (`CNOT9`/`RCD1`/`RQCD1`, `USP6`/`TRE17`, `SLITRK2`/`TMEM257`, `MACF1`/`KIAA0754`, `NEBL`/`C10orf113`, `SYNE3`/`LINC00341`, `A1CF`/`ACF`, `MICAL2`/`MICALCL`, `CFAP47`/`CHDC2`/`CXorf22`, `HNRNPU`/`HNRNPU-AS1`, `KMT2A`/`ALL1`, `ZFHX3`/`C16orf47`). A coverage/gap calculation that measures a gene's network position (shortest-path distance, connectivity) against the *wrong* one of two duplicate vertices — or splits what should be one gene's neighbourhood across both — isn't asking a well-posed question for these genes.

**Policy** (`python/rq2/stage4_graph_identity.py`, run with `.venv/bin/python -m rq2.stage4_graph_identity`, writes `results/stage4_graph_identity_audit.json`): every one of the 43 collapse groups is merged into a single vertex, named after HGNC's current approved symbol (even on the 6 occasions where neither raw BioGRID spelling is that symbol), taking the union of both vertices' edges and then removing the multi-edges/self-loops the merge creates. On the real graph this reduces 21,459 vertices / 1,099,697 edges to 21,416 vertices / 1,099,587 edges (43 vertices merged away, 110 edges collapsed).

**This does not retroactively change Stages 1-3 above, or RQ1/RQ3/RQ4.** The canonicalized graph is a new, additive graph built on request from the unmodified `data/biogrid_human_ppi.tsv` — those earlier, already-reviewed results ran against (and remain reported against) the original, uncanonicalized graph. Only Stage 4's own not-yet-built coverage/gap calculation is intended to consume the canonicalized version.

### Direct therapeutic coverage: how many NCG driver genes are directly targeted?

A narrower, more foundational question than the underserved-region (network-proximity) scan above: of the NCG cancer-driver genes, how many are **directly** targeted by at least one approved drug, and how many by at least one investigational drug — the two populations kept strictly separate, as everywhere else in this analysis. "Directly targeted" means the drug's recorded ChEMBL mechanism target gene and the NCG gene resolve to the *same* HGNC ID (the same identity-resolution approach as the mapping above, so a drug recorded against an old gene alias still correctly counts) — not a network-proximity claim.

Run: `.venv/bin/python -m rq2.stage4_therapeutic_coverage` — writes `results/stage4_therapeutic_coverage_audit.json`.

Four drug-target variants are checked separately and never merged: `primary` (single-protein ChEMBL mechanisms only) and `sensitivity_multiprotein` (multi-protein-complex mechanisms, a weaker "targeting" claim — the drug hits one component of a complex, not necessarily that gene's own protein in isolation), each split by approved/investigational. Per the review that set this up, **both denominators are reported for every gene set, each with its own matching numerator**: `n_genes_directly_targeted / n_genes_total` (full NCG set) and `n_genes_in_biogrid_directly_targeted / n_genes_in_biogrid` (both restricted to the BioGRID-represented subset — never the full-set numerator divided by the restricted denominator, which an earlier version of this code did; see "Known limitations" below for why that specific mismatch mattered even though it happened not to change any number on the current data).

The healthy-driver set is **not** an independent "no cancer-driver annotation" comparison group: of its 95 genes, 87 also carry a primary or sensitivity cancer-driver annotation, and only 8 are healthy-only. Per review, these are reported as two separate gene sets below rather than one combined 95-gene set — `healthy_only` (8 genes) should be read descriptively, not as a statistically robust control, given its size.

**Coverage as a fraction of the full NCG gene-set size:**

| Gene set (n) | Approved, primary | Approved, multiprotein | Investigational, primary | Investigational, multiprotein |
|---|---|---|---|---|
| Primary canonical (591) | 54 (9.1%) | 43 (7.3%) | 81 (13.7%) | 50 (8.5%) |
| Sensitivity — all (3,177) | 70 (2.2%) | 91 (2.9%) | 161 (5.1%) | 141 (4.4%) |
| Sensitivity — canonical only (421) | 48 (11.4%) | 40 (9.5%) | 71 (16.9%) | 44 (10.5%) |
| Sensitivity — candidate only (2,756) | 22 (0.8%) | 51 (1.9%) | 90 (3.3%) | 97 (3.5%) |
| Healthy-only, no cancer-driver annotation (8) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) |
| Healthy-annotated, overlapping a cancer-driver set (87) | 8 (9.2%) | 8 (9.2%) | 15 (17.2%) | 9 (10.3%) |

**Coverage as a fraction of the BioGRID-represented subset only**, both numerator and denominator restricted (identical to the table above except the two sensitivity rows, whose denominator drops by 14/34/14 genes respectively — every row's restricted numerator happens to equal its full-set numerator on the current data, i.e. no directly-targeted gene in any set is BioGRID-absent):

| Gene set (n in BioGRID) | Approved, primary | Approved, multiprotein | Investigational, primary | Investigational, multiprotein |
|---|---|---|---|---|
| Sensitivity — all (3,163) | 70 (2.2%) | 91 (2.9%) | 161 (5.1%) | 141 (4.5%) |
| Sensitivity — candidate only (2,742) | 22 (0.8%) | 51 (1.9%) | 90 (3.3%) | 97 (3.5%) |

(Primary canonical, sensitivity-canonical-only, and both healthy rows are 100% BioGRID-represented, so their restricted fractions are identical to the table above and aren't repeated.)

Honest observations, stated plainly rather than read as a "gap" finding (that's the proximity-based scan still to come):

- **Canonical drivers are covered at a far higher rate than candidate drivers** (investigational: 16.9% vs 3.3%) — consistent with canonical drivers being the longer-established, better-studied oncogenes/tumor suppressors (TP53, EGFR, KRAS-family genes, etc.) that oncology drug development has historically targeted first. This is closer to a selection-effect restatement of what "canonical" already means than a new discovery, and should not be read as evidence that candidate drivers are being overlooked relative to their biological importance — that would need the proximity/gap analysis, not this count.
- **The healthy-overlap genes (87) are covered at a rate similar to canonical drivers** (17.2% vs 16.9% investigational) — unsurprising, since the large majority of this group *is* a cancer-driver set by construction (they carry both a healthy-driver and a cancer-driver annotation); this is not an independent finding about non-cancer genes.
- **The true healthy-only comparison group (8 genes, no cancer-driver annotation at all) has zero directly-targeted genes in every variant checked.** An earlier version of this section reported the combined 95-gene healthy set's coverage (8.4%–15.8%) as if it represented "genes without a cancer-driver annotation" — that conclusion was wrong, since 87 of those 95 genes *do* carry one, and the true 8-gene comparison tells essentially the opposite story. At n=8, though, 0/8 is a descriptive fact about this specific handful of genes (`AUTS2, GCNA, PAPPA2, PAX9, PIGR, PKD1, PPARGC1B, STARD9`), not a statistically robust control — it would take very few exceptions to change the picture, and no inferential claim should be built on it.

Investigational coverage exceeds approved coverage in every gene set and variant — expected given P2's much larger pool of molecules (far more investigational than approved compounds passed the Stage 1 funnel; see the Stage 1 population table), not evidence that investigational drugs cover cancer biology more thoroughly per compound.

### Network proximity to existing drug targets (descriptive — steps 1-5 of the underserved-region scan)

Even when an NCG gene isn't directly targeted, how close does it sit to a gene that is? Run: `.venv/bin/python -m rq2.stage4_target_proximity` — writes `results/stage4_target_proximity_audit.json`. This uses the canonicalized graph from the identity-collapse policy above (not the raw, uncanonicalized graph Stage 1-3 use), and the same four target variants and six gene-set groupings as the coverage analysis, approved and investigational never combined. For every NCG gene, the shortest-path hop distance to its *nearest* directly-targeted gene is computed with one BFS per variant from a virtual "supersource" vertex wired to every target vertex — exact, and O(V+E) regardless of how many targets there are (up to 522 in the multi-protein variants).

**Physical-only as the primary network, all-interaction as a sensitivity check**, per review: a question about physical drug-target proximity should be asked primarily on the physical-interaction-only PPI (`data/biogrid_human_ppi_physical.tsv`), not the all-interaction network that also includes genetic interactions (synthetic lethality and other functional relationships that don't imply physical contact). Both are canonicalized and run through the identical pipeline — `GRAPH_VARIANTS` in `stage4_target_proximity.py` lists `physical_only` first, and every result record carries its own `graph_variant` field. The two graphs are not identical: physical-only canonicalizes to 20,867 vertices / 996,345 edges in **2 connected components**, vs all-interaction's 21,416 vertices / 1,099,587 edges in **1** — some genes have only genetic-interaction BioGRID records and so have no physical-only vertex at all (43 NCG genes are `absent_from_graph` on physical-only, vs 14 on all-interaction).

Per explicit review, two structurally different "can't measure a distance" cases are kept separate, never merged into one "unreachable" bucket: **`absent_from_graph`** (the gene has no vertex in that graph variant at all — there's nothing to measure a distance *from*) and **`unreachable_different_component`** (the gene is a graph vertex, but no path exists to any target — a real topological fact, different from "very far"). On the current data, `unreachable_different_component` is 0 in every combination checked on **both** graph variants — physical-only's second, disconnected component (2 vertices) happens not to contain any NCG gene or any target — not assumed, just what this graph happens to look like.

**Illustrative results, `investigational_primary` variant, physical-only graph** (the largest target set, 483 of 485 target genes placed):

| Gene set (n total, n in graph) | Direct (0) | 1-hop | 2-hop | 3-hop | 4+ hop | Absent from graph |
|---|---|---|---|---|---|---|
| Primary canonical (591, 591) | 81 | 474 | 36 | 0 | 0 | 0 |
| Sensitivity — all (3,177, 3,134) | 160 | 2,350 | 621 | 3 | 0 | 43 |
| Sensitivity — canonical only (421, 421) | 71 | 331 | 19 | 0 | 0 | 0 |
| Sensitivity — candidate only (2,756, 2,713) | 89 | 2,019 | 602 | 3 | 0 | 43 |
| Healthy-only (8, 8) | 0 | 5 | 3 | 0 | 0 | 0 |
| Healthy-overlap (87, 87) | 15 | 67 | 5 | 0 | 0 | 0 |

The all-interaction numbers (previously reported here) are consistently a little more "connected-looking" — e.g. the same cell, `sensitivity_all` direct/1-hop/2-hop/3-hop, reads 161/2,522/479/1 on all-interaction vs 160/2,350/621/3 above on physical-only: slightly more genes land at 2-hop and fewer at 1-hop once genetic-interaction edges are removed, as expected for a sparser network — but the overall shape (median hop distance **1** in every single gene set × variant × graph-variant combination) is the same story on both. Every other variant shows the same pattern on both graphs — direct-bucket counts exactly reproduce the therapeutic-coverage numbers above on both (a useful internal consistency check: two independently-computed paths, HGNC-ID set membership vs. graph distance = 0, agree on every variant and every graph) — full detail in the audit JSON.

**The honest, slightly deflating finding here:** in this PPI graph — physical-only or all-interaction alike — essentially *every* NCG gene — canonical, candidate, or healthy-only — sits within 1-2 hops of *some* directly-targeted gene; three-hop-or-further is a handful of genes at most, and four-hop-or-further never occurs at all. This is a property of the graph's density (tens of thousands of vertices, ~1M edges — a small-world network where most vertex pairs are a few hops apart regardless of which ones you pick), not evidence that drug coverage is somehow already comprehensive. **Raw hop-count closeness is close to uninformative on its own in a graph this dense** — almost any gene would look "close" to almost any sizeable target set by chance alone. This is exactly why step 6 (below) is necessary before this descriptive pass can support any "gap" or "underserved" claim.

### Network proximity: is it closer than chance? (step 6)

Step 6 answers the question the descriptive pass above explicitly couldn't: is an NCG gene's observed hop-distance to the nearest drug target closer than a **degree-matched random target set** would produce, or is "almost everything is 1-2 hops away" just what this graph's density gives you for free? Run: `.venv/bin/python -m rq2.stage4_proximity_significance` — writes `results/stage4_proximity_significance_audit.json`. Reuses the canonicalized graph and gene/target resolution from `stage4_target_proximity.py` (via a shared `build_graph_and_gene_resolution()` helper), and runs both graph variants (physical-only primary, all-interaction sensitivity) × all four target variants × six gene-set groupings — 8 (graph, target) combinations, each tested independently, 1,000 random draws per combination.

**Null model, per explicit review instruction:** for each (graph, target-variant) combination, the real target set's size and its per-vertex degree distribution are preserved exactly. Vertices are grouped into the same log2-floor degree bins Stage 3 uses (`floor(log2(max(degree,1)))`, capped at bin 14), and each random draw samples, without replacement, exactly as many vertices from each bin as the real target set has in that bin — so every draw matches the real set's size and degree-bin profile, not just a uniform sample of equal size. 1,000 such draws are taken per combination (seeded, reproducible: `NULL_SEED = 0`). For every draw, one supersource BFS gives every gene's nearest-random-target distance in one pass — the same efficient trick the descriptive module uses, just run 1,000 times. A gene's empirical p-value is `(1 + count of draws where the random nearest-target distance is ≤ the observed distance) / (n_draws + 1)` — the same formula and resolution floor (`1/1001 ≈ 0.000999`) Stage 3 uses, for consistency. Benjamini-Hochberg FDR correction is applied **within each of the 8 (graph_variant, target_variant) combinations separately**, both at the per-gene-set level and the per-gene level — never pooled across approved/investigational, primary/multi-protein, or physical-only/all-interaction families, since those are different questions, not repeated measures of the same one.

**A methodological correction made before reporting any numbers, not after:** the first production run of this test included every NCG gene with a finite observed distance — including genes whose observed distance is **0**, i.e. genes that are themselves already a direct drug target. Testing "is this gene closer than chance to a target" is ill-posed for such a gene: since it sits exactly on a target vertex, the test degenerates into "how often does a degree-matched random draw happen to re-pick this exact vertex" — a question about sampling a finite vertex pool, not about genuine network proximity. This was caught empirically, not just reasoned about: in that first run, every nominally "significant" (p<0.05, pre-FDR) per-gene result in 6 of the 8 combinations had observed_distance exactly 0, and the 1-3 exceptions in the remaining 2 combinations did not survive FDR correction either. Direct-target genes (76-171 per combination, depending on target variant) are now excluded from the per-gene test population entirely — `compute_significance_for_variant` reports the exclusion count explicitly as `n_genes_excluded_already_direct_target` in the audit JSON's `gene_testing_meta` for every combination, alongside `n_genes_excluded_unreachable` (0 in every combination: every NCG gene placed in either graph has a finite distance to something) and `n_genes_tested`.

**Results: no statistically significant proximity enrichment detected, anywhere, at any level, on either graph variant.** Every one of the 6 gene-set-level tests, in all 8 combinations (48 tests total), came back with p ≥ 0.84 and q = 1.0 after FDR correction — observed median hop-distance (almost always exactly 1) is entirely consistent with what a degree-matched random target set of the same size produces. At the per-gene level, across all 8 combinations, 0 genes reached q<0.05 out of 3,143-3,266 genes tested per combination. The `healthy_only` gene set (n=8, already flagged above as too small to support a robust statistical claim) showed the lowest p-value of any gene set in every one of the 8 combinations (range 0.84-1.00) — numerically closer to significance than the others, but still nowhere near it, and not interpretable as a real signal given the group's size. Taken together with the descriptive finding above, this confirms the earlier suspicion directly: the graph's density alone, not any meaningful enrichment of cancer-driver genes near drug targets, explains why almost everything looked "close."

### Known limitations (Stage 4, so far)

- **The NCG reference is a fixed, dated publication snapshot (2022), not the live, continuously-curated NCG database** — see Stage 0 above for why this substitution was made and what it does and doesn't change about the reference's validity.
- **COSMIC Cancer Gene Census is not yet included** — remains a potential independent sensitivity dataset to add later, pending manual registration.
- **Some sensitivity-set genes have no BioGRID representation at all** (14 on the all-interaction graph; 43 on the physical-only graph, since physical-only drops genes whose only BioGRID records are genetic interactions) and read as `absent_from_graph` in the network-proximity results above, not as "no network position" conflated with "unreachable" — not a gap in *drug coverage*, a gap in *interaction-data coverage* for those specific genes. They can and do still appear in the direct-coverage results, since that check doesn't require BioGRID representation.
- **The identity-collapse investigation covers BioGRID-side duplicates only** — it does not re-examine whether the NCG tables themselves contain any gene-symbol ambiguity beyond what `audit_gene_set_against_biogrid`'s `identity_collapses` field already reports (zero found in the current mapping audit).
- **Network proximity significance testing (step 6, above) relies exclusively on shortest-path hop distance.** Even where a gene tests as no-closer-than-chance (the finding throughout), and even for a gene that *did* sit near a target, hop distance alone doesn't establish that a drug actually influences that gene's function — multi-path proximity measures, pathway co-membership, functional relationships, and directional signalling are explicitly deferred to a later pass, not implemented here.
- **The NCG reference is pan-cancer, not cancer-type-specific.** Appropriate for establishing this framework, but it may conceal differences in therapeutic coverage between individual cancer types — treating all cancer-driver genes as equivalent regardless of cancer type is a simplification to be revisited eventually, not a permanent design choice.
- **Multi-protein "targeting" is a weaker claim than primary-variant targeting** — a drug recorded against a multi-protein complex is counted as targeting every gene in that complex, even though it may bind predominantly to one component. Kept as a separate variant rather than merged into the primary count specifically so this distinction stays visible.
- **Fixed, not just noted: an earlier version of `stage4_therapeutic_coverage.py` computed the BioGRID-represented coverage fraction as the full-set numerator divided by the restricted denominator**, rather than restricting both. On the current data every directly-targeted gene happens to already be BioGRID-represented, so the two numerators were numerically identical and this produced no wrong number here — but it was a reproducibility risk, since a future dataset with a BioGRID-absent, directly-targeted gene could have pushed the reported fraction above 100%. `compute_coverage` now computes both in the same per-gene pass so the restricted numerator is always a subset of its own denominator by construction (see `n_genes_in_biogrid_directly_targeted` in the audit JSON, and the regression test in `tests/test_stage4_therapeutic_coverage.py`).

## Stage 5 — biological enrichment and pathway analysis

Stage 4 established a direct-targeting coverage gap (canonical drivers ~5x better covered than candidate drivers) and found no PPI-proximity explanation for it. Stage 5 asks a different, non-topological question: do NCG cancer-driver genes cluster into particular **biological processes or pathways**, and in particular, do genes **lacking** direct drug coverage look biologically different from genes that have it — tested statistically, not just described? **A significant result here is evidence of shared biological *annotation* among a gene list — never evidence of functional dependency, essentiality, druggability, or therapeutic opportunity for any term or gene.** This discipline is enforced structurally throughout (module docstrings, CSV columns, the audit JSON's own `note` field, and this section), not just stated once.

Run data prep: `.venv/bin/python -m rq2.stage5_annotation_data` — writes `results/stage5_annotation_data_audit.json`. Run enrichment: `.venv/bin/python -m rq2.stage5_pathway_enrichment` — writes 4 enrichment CSVs, 4 gene-pathway-membership CSVs, an annotation-coverage-by-targeting-status CSV, `results/stage5_enrichment_audit.json`, and up to 28 figures under `results/figures/` (one per primary-tier analysis x annotation source, skipped when nothing reaches q<0.05 — 26 of 28 were produced on this run).

### Data sources and methodology

Two independent third-party annotation sources, both downloaded live and cached (gitignored, regenerable — see `data/README.md` for full provenance, license, and version details): **GO** (`go-basic.obo` + `goa_human.gaf.gz`, CC BY 4.0) for Biological Process (primary), Molecular Function and Cellular Component (secondary); **Reactome** (`NCBI2Reactome_All_Levels.txt`, CC0) for pathway membership. Both are resolved onto this project's HGNC gene-identity bridge exactly as BioGRID and ChEMBL symbols are elsewhere in this analysis — never a literal-string join.

- **GO annotation propagation**: GOA's annotations are direct/leaf-level only, so every gene's direct term set is expanded to its full ancestor closure via `is_a` and `relationship: part_of` edges only — `regulates`/`positively_regulates`/`negatively_regulates` edges exist in the file too but are deliberately excluded (a weaker claim than "part of"). Verified directly against the real file before trusting this: of 37,903 non-obsolete terms, zero have an obsolete parent, zero have a cross-namespace parent. Reactome's `_All_Levels` file is pre-propagated by Reactome itself, so no separate closure step is needed there.
- **GAF filtering**: `NOT`-qualified rows (1,501 in the real file) and non-`protein` `DB_Object_Type` rows are excluded; all evidence codes (including IEA/electronic) are included in the primary analysis, with composition reported per namespace as a transparency measure, not a filter.
- **Two backgrounds, never conflated.** *Characterization* analyses ("what processes are genes in set X annotated to?") use all HGNC protein-coding genes (19,302) annotated in that specific source as background. *Contrast* analyses ("do targeted and untargeted genes within population P differ?") use population P itself (targeted | untargeted, excluding genes ambiguous/unresolved in HGNC — `stage4_therapeutic_coverage.compute_coverage`'s own `undetermined_coverage_genes`) — never the genome. Every battery additionally drops genes with zero annotations in that specific source from both foreground and background (reported per battery as `n_excluded_no_annotation_in_source`) before testing.
- **Statistical test**: one-sided hypergeometric ORA (`scipy.stats.hypergeom.sf`), term-size-filtered to 5-500 background-restricted genes per term (below 5 the test has no resolving power; above 500 a term is near-root-generic). The same absolute thresholds are used against every background even though an absolute count means something different against a 591-gene population background than a 19,302-gene genome background — stated here explicitly, not silently normalized away.
- **Two distinct, separately labeled multiple-testing corrections** (never blended): `q_value_within_battery` — BH-FDR within one single (analysis, direction, source) battery, the primary result every claim below is based on — and, for primary-tier batteries only (C1-C5, X1, X2), a supplementary `q_value_primary_family_supplementary` that pools every term p-value from every primary analysis within one annotation source before correcting (since C3/C4/C5 are subsets of C1 and X1/X2's "untargeted" side overlaps C2, these aren't fully independent hypotheses). The stricter supplementary correction modestly reduces, but does not eliminate, every primary-tier source's significant-term count (GO-BP: 3,587 → 3,236; GO-MF: 472 → 441; GO-CC: 277 → 232; Reactome: 1,415 → 1,345 terms at q<0.05, summed across all primary batteries) — both numbers are reported on every primary-tier CSV row, side by side.
- **Small-group flagging, never suppression**: a foreground group under 10 genes still gets a fully computed p/q value but is tagged `inferential_reliability="low_n_descriptive_only"`. On this run, every group in the primary comparison matrix (smallest: `approved_only`, 12 genes) is at or above that threshold, so no row is currently flagged — checked and reported, not assumed.

### The four-category coverage breakdown (refinement #2) and the annotation-density bias check (refinement #3)

Before any ORA battery ran, the 591 canonical genes were split into four mutually exclusive categories (by set logic over Stage 4's own `compute_coverage` targeted/untargeted lists — no new targeting definition):

| Category | Definition | n genes |
|---|---|---|
| `approved_only` | Approved-targeted, not investigational-targeted | 12 |
| `investigational_only` | Investigational-targeted, not approved-targeted | 39 |
| `both` | Targeted by both | 42 |
| `neither` | Targeted by neither | 498 |

(Partitions all 591 exactly — asserted in code, not just assumed.) The large majority of canonical drivers (498/591, 84%) are targeted by neither population directly, consistent with Stage 4's low direct-coverage rates.

**Annotation-density bias check**, run independently of any ORA result: every coverage group here is annotated at a comparable rate to every other (GO-BP 98-100%, GO-MF 99-100%, GO-CC 99-100%, Reactome 81-100% across all four categories and the plain targeted/untargeted splits — full table in `stage5_annotation_coverage_by_targeting_status.csv`). Reactome's coverage is consistently a few points lower for untargeted/`neither` genes (81-82%) than targeted genes (98-100%) — a real, small gap worth keeping in mind when comparing Reactome enrichment results across groups, but not large enough on its own to explain the enrichment differences reported below (which involve hundreds of significant terms, not a handful).

### Primary results (C1-C5, X1-X2)

**Characterizations** (one gene group vs. the genome-wide background, restricted to genes annotated in each source):

| Analysis | n (GO-BP / MF / CC / Reactome) | Significant terms at q<0.05 (GO-BP / MF / CC / Reactome, of terms tested) |
|---|---|---|
| C1 — all 591 canonical genes | 582 / 585 / 584 / 496 | 1,405/7,614 · 178/2,025 · 89/1,163 · 606/2,156 |
| C2 — `neither` (498 genes) | 489 / 492 / 491 / 404 | 752/7,614 · 134/2,025 · 69/1,163 · 344/2,156 |
| C3 — `approved_only` (12 genes) | 12 / 12 / 12 / 12 | 0/7,614 · 1/2,025 · 0/1,163 · 4/2,156 |
| C4 — `investigational_only` (39 genes) | 39 / 39 / 39 / 39 | 461/7,614 · 12/2,025 · 7/1,163 · 141/2,156 |
| C5 — `both` (42 genes) | 42 / 42 / 42 / 41 | 369/7,614 · 41/2,025 · 12/1,163 · 172/2,156 |

C1 alone returns over a thousand significant GO-BP terms against the genome background — expected, not a red flag: 591 literature-curated cancer-driver genes are among the most heavily studied genes in the genome, and large characterization-vs-genome enrichment counts are a known, well-documented property of well-studied gene lists (partly real shared biology, partly an artifact of how much more densely annotated famous genes are — see "Known limitations" below). The top GO-BP terms for C1 are dominated by proliferation/differentiation/signaling processes (hemopoiesis, leukocyte differentiation, cell-surface receptor tyrosine kinase signaling, regulation of cell activation — see `stage5_C1_primary_canonical_all_go_bp.png`), consistent with what "cancer driver" already means biologically, not a new discovery on its own.

**Contrasts** (targeted vs. untargeted within the 591, same background both directions):

| Analysis | Targeted n / Untargeted n | Sig. terms, targeted side (BP/MF/CC/Reactome) | Sig. terms, untargeted side (BP/MF/CC/Reactome) |
|---|---|---|---|
| X1 — approved-targeted vs. rest | 54 / 528-531 | 147 · 43 · 31 · 58 | 0 · 1 · 3 · 0 |
| X2 — investigational-targeted vs. rest | 81 / 501-504 | 453 · 59 · 59 · 90 | 0 · 3 · 7 · 0 |

**The clearest, most consistent primary finding in this stage**: the small, directly-targeted subgroup is strongly enriched for specific processes in every source (X1's approved-targeted genes are dominated by kinase/receptor-signaling terms — cell-surface receptor tyrosine kinase signaling pathway, MAPK cascade regulation, protein phosphorylation — see `stage5_X1_primary_canonical_approved_primary_go_bp.png`), while the much larger untargeted majority shows almost no enriched terms in any source (0-7 terms, vs. hundreds on the targeted side). Read descriptively: existing cancer drugs concentrate on a narrow, already-druggable signaling-pathway niche (kinases, receptor signaling) within the canonical driver set, and the remaining ~90% of canonical drivers don't share any single alternative process strongly enough to register as enriched against this background — they are heterogeneous, not concentrated in one identifiable "other" biology. This does **not** mean the untargeted majority lacks interesting biology; it means no *single* GO/Reactome term captures a common theme across that large, heterogeneous group the way a handful of signaling terms capture the targeted minority.

### Secondary / sensitivity results (X3-X10) — does the primary finding hold up?

The same targeted-enriched / untargeted-not-enriched asymmetry from X1/X2 repeats, consistently, across every one of the 8 secondary contrasts (`sensitivity_all`, `sensitivity_canonical_only`, `sensitivity_candidate_only` populations, and the two multi-protein target variants on the primary 591) — summed across all 4 annotation sources:

| Analysis | Targeted side: sig./tested | Untargeted side: sig./tested |
|---|---|---|
| X3 — sensitivity_all, approved | 510 / 6,626 | 0 / 6,626 |
| X4 — sensitivity_all, investigational | 1,481 / 6,626 | 0 / 6,626 |
| X5 — sensitivity_canonical_only, approved | 199 / 2,731 | 5 / 2,731 |
| X6 — sensitivity_canonical_only, investigational | 452 / 2,731 | 9 / 2,731 |
| X7 — sensitivity_candidate_only, approved | 164 / 5,615 | 0 / 5,615 |
| X8 — sensitivity_candidate_only, investigational | 740 / 5,615 | 0 / 5,615 |
| X9 — primary_canonical, approved multiprotein | 289 / 3,236 | 3 / 3,236 |
| X10 — primary_canonical, investigational multiprotein | 487 / 3,236 | 7 / 3,236 |

This is a genuine consistency check, not a restatement: it holds across three different gene populations of very different sizes (421 to 3,177 genes) and across both single-protein and multi-protein target variants, so the targeted/untargeted annotation asymmetry from X1/X2 is not an artifact of the specific 591-gene canonical population or the single-protein target definition.

### Known limitations (Stage 5)

- **A significant ORA result is evidence of shared biological annotation, nothing more.** It is not evidence of functional dependency, essentiality, druggability, or therapeutic opportunity for any gene or term — stated here, in every module docstring, and in every audit JSON's `note` field, deliberately repeated rather than stated once and assumed remembered.
- **A nonsignificant result is not evidence a process is absent.** Small foreground groups, sparse term annotation, or a term simply not passing the min/max size filter can all produce a nonsignificant result for a process that is still biologically present in a gene list.
- **Large characterization-vs-genome enrichment counts partly reflect annotation/publication density, not purely biology** — famous, heavily studied genes (which cancer drivers disproportionately are) accumulate more GO/Reactome annotations over time regardless of whether a process is truly more central to their function than to a less-studied gene's. The annotation-density bias check above addresses this for the targeting-status comparison specifically, but does not fully rule it out for C1 vs. the genome background.
- **The same absolute term-size thresholds (5-500 background-restricted genes) are applied against backgrounds that differ by over 30x in size** (591-gene population backgrounds vs. the 19,302-gene genome background) — an absolute gene count means something different in each case; this is a documented, deliberate simplification, not normalized away.
- **GO evidence codes are not filtered** — IEA (electronic, unreviewed) annotations are included alongside curated/experimental ones in the primary analysis, matching most enrichment tools' defaults; this trades a potentially noisier primary signal for one less sensitive-variant axis.
- **Reactome coverage is a few points lower for untargeted/`neither` genes than targeted genes** (81-82% vs. 98-100%) — the annotation-density bias check's one real, if modest, finding; worth keeping in mind specifically for Reactome-based contrast comparisons.
- **Overlapping and nested GO/Reactome terms are not collapsed or deduplicated** — a gene list enriched for a specific process will typically also show its more general ancestor terms (and vice versa via propagation) as independently "significant," which can make a single biological signal look like many independent hits in the raw significant-term counts above; the gene-pathway-membership CSVs let a reader check which terms share the same underlying genes.
- **This is a pan-cancer, canonical/candidate/multi-protein-variant analysis, not cancer-type-specific** — the same scope limitation already noted for Stage 4.

## Results summary: what these analyses establish, and what they don't

**RQ2 (primary): do drugs sharing no direct target nonetheless act on proteins close together in the PPI network?** Not established, for either the drugs-to-drugs question (Stage 3) or the genes-to-targets question (Stage 4) as tested here. Stage 3 tested ~33,000-729,000 target-disjoint drug pairs per population variant under a validated degree-preserving bootstrap: in the three single-protein-dominated variants (`approved_primary`, `investigational_primary_full`, `investigational_sensitivity_excl_dominant_other`) — the populations closest to "real drugs, real single-protein targets" — **zero pairs** reach q<0.05. Only the two weaker multi-protein sensitivity variants show a nonzero but still small fraction of significant pairs (3.85%, 1.93%), and even there the large majority of pairs show no detectable signal. Stage 4 asked the same kind of question the other direction (genes relative to targets, not drugs relative to drugs) and, once a degree-matched null replaced raw hop-distance, found the same answer: **no statistically significant proximity enrichment in any of the 48 gene-set tests or across ~25,600 per-gene tests.** Two independent analyses, two different graph constructions, the same negative finding.

**Is there a cancer-gene-relevant network region current therapeutics reach rarely or not at all?** Direct coverage (Stage 4) is genuinely informative here and is the part of this analysis that *does* support a concrete, gene-set-level claim: only 9.1%/13.7% of canonical cancer drivers are directly targeted by approved/investigational drugs respectively, dropping to 0.8%/3.3% for candidate (weaker-evidence) drivers — canonical drivers are covered at roughly 5x the rate of candidate drivers. **But this is a direct-targeting gap, not a network-proximity gap** — the proximity analyses (Stage 3 and Stage 4 step 6) found no evidence that undertargeted genes sit in a network region that's topologically distant from existing targets; if anything, the opposite: almost every gene, targeted or not, sits within 1-2 hops of some target, and that closeness is exactly what a degree-matched random set would also show. So the honest claim this body of work supports is narrower than "there are underserved network regions": **coverage is uneven by evidence tier, but PPI-network proximity (shortest-path distance, in either the drug-drug or gene-target framing) does not explain that unevenness or locate it spatially in the graph.** A real "gap" claim, if one exists, likely depends on the measures explicitly deferred above (pathway co-membership, functional relationships, directional signalling) rather than on adjacency/shortest-path in a single dense PPI graph.

**RQ2b (secondary): does investigational coverage extend beyond approved coverage?** Investigational drugs show higher raw direct-coverage counts and rates than approved drugs in every gene set and variant (Stage 4), and a larger, denser shared-target community structure (Stage 2) — but neither is evidence of *extending into new network regions*, since (a) the investigational population is simply much larger (999 vs. 262-341 parent compounds in the primary populations), so higher raw coverage is expected on population-size grounds alone, and (b) the proximity-based analyses that could have shown "different location in the network," not just "more of it," came back null in both Stage 3 and Stage 4. Separately, 27.7% of investigational primary-edge molecules carry a non-oncology indication more clinically advanced than their cancer trial (Stage 1 revision) — a real, unresolved evidentiary discount on how much of "investigational coverage" reflects a genuine antitumor mechanism at all.

**Stage 5 adds a pathway-co-membership angle Stage 4 explicitly deferred**: directly-targeted canonical genes (both approved and investigational) are strongly enriched for specific, identifiable signaling processes (kinase/receptor signaling, MAPK cascade) against the rest of the canonical population, in every annotation source, and this asymmetry is consistent across 8 independent secondary contrasts spanning three gene populations and both target-variant definitions. The much larger untargeted majority shows almost no enriched terms by comparison — not because it lacks biology, but because no single GO/Reactome term captures a common theme across that large, heterogeneous group the way a handful of signaling terms capture the targeted minority. **This is a biological-annotation finding, not a therapeutic-opportunity one**: it describes what existing drugs' targets are already annotated to, not what the untargeted majority's own unifying biology is (there may not be one single unifying process) or whether any specific untargeted gene or process would make a good drug target.

**What every stage explicitly does not claim, and never has:** none of Stage 2, 3, 4, or 5 establishes shared mechanism of action, clinical synergy, therapeutic equivalence, clinical efficacy, functional dependency, essentiality, druggability, or therapeutic opportunity — a shared target, a close network distance, a non-significant proximity test, or a significant pathway-enrichment result are all descriptive/topological/annotation observations, not pharmacological or clinical ones. Stage 2's community structure is real (modularity z-scores of 10.7-212.6 against a degree-preserving null — among the most decisively non-random findings in this whole analysis) but is evidence of shared-target overlap only. The pan-cancer framing (not yet cancer-type-specific), the absence of COSMIC CGC as an independent sensitivity set, and the lack of DGIdb provenance-independent cross-validation are all scope limitations on every claim above, not just a to-do list — see "Planned next stages" below for what would close each of them.

## Planned next stages

Stage 4's network-proximity significance test (step 6) and Stage 5's biological enrichment analysis are now implemented — see above. Still not implemented: multi-path proximity measures, functional relationships, and directional signalling as an alternative to pure shortest-path distance; cancer-type-specific (rather than pan-cancer) therapeutic-coverage, proximity, and enrichment analysis; deduplication/collapsing of overlapping and nested GO/Reactome terms in the enrichment results (Stage 5's own noted limitation); and DGIdb provenance-aware cross-validation.
