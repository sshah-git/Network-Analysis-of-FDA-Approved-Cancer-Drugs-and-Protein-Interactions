"""RQ2 Stage 1: build the approved/investigational drug-target population funnels.

Scope, per the approved RQ2 plan (see rq2/README.md): this script ONLY
builds and audits the drug-target edge tables. It does not touch network
proximity or community detection - that is explicitly deferred until these
Stage 1 results are reviewed.

Population definitions (see rq2/README.md for the full reasoning):

  P0  - every ChEMBL molecule with an oncology-relevant drug_indication row
        (cancer_network.chembl.ONCOLOGY_MESH_TERMS - a documented keyword
        list, not a full ontology traversal; see that module's docstring).
  P1  - P0 molecules whose PARENT compound (ChEMBL's own
        parent_molecule_chembl_id, read off each molecule's own
        drug_mechanism rows - see resolve_molecule_to_parent) reached
        max_phase_for_ind == 4 for at least one oncology indication on ANY
        molecule record sharing that parent, not just the molecule's own
        record. PRIMARY population.
  P2  - every other P0 molecule (investigational). SECONDARY/exploratory
        population - analyzed separately, never pooled with P1 (see
        rq2/README.md refinement #1 in the approved plan for why).

  P1/P2 are classified at the PARENT-compound level, not the individual
  ChEMBL molecule-record level - see classify_parent_level_population's
  docstring and rq2/README.md's "Parent-level approval reclassification"
  section for why: ChEMBL tracks max_phase_for_ind per exact registered
  molecule record, and a drug's marketed salt form and its free-base/other
  -salt records are frequently tracked under separate drug_indication
  histories, which let the same active drug land in BOTH P1 and P2
  depending on which salt form a given oncology trial happened to be
  registered under (confirmed to affect 10 parent compounds pre-fix).
  build_molecule_populations below (the original, individual
  molecule-record classification) is still computed and preserved in every
  output table as molecule_level_population, for sensitivity analysis -
  never silently dropped.
  P1a/P2a - P1/P2 molecules with >=1 resolvable drug_mechanism record.
  P1b/P2b - P1a/P2a mechanisms whose target is a single human protein
        (ChEMBL target_type == "SINGLE PROTEIN") with a gene symbol present
        in the BioGRID human PPI network. PRIMARY analysis population.
  P1b-multi/P2b-multi - P1a/P2a mechanisms whose target is a human
        multi-protein family/complex (PROTEIN FAMILY, PROTEIN COMPLEX,
        PROTEIN COMPLEX GROUP, CHIMERIC PROTEIN) - preserved separately for
        sensitivity analysis, never merged into the primary single-protein
        edge table (one such mechanism maps to several genes at once, which
        would silently inflate per-gene drug counts if treated as
        equivalent to a direct single-protein hit).

Run: `.venv/bin/python -m rq2.build_population`
Writes rq2/results/mapping_audit.json and the drug_target_edges_*.csv files.
"""
from __future__ import annotations

import json
from collections import Counter, defaultdict
from pathlib import Path

from cancer_network import chembl
from cancer_network.ppi import load_human_ppi

RESULTS_DIR = Path(__file__).parent / "results"


def _max_phase(rows: list[dict]) -> float | None:
    phases = []
    for r in rows:
        raw = r.get("max_phase_for_ind")
        if raw is None or raw == "":
            continue
        try:
            phases.append(float(raw))
        except (TypeError, ValueError):
            continue
    return max(phases) if phases else None


def build_molecule_populations(indication_rows: list[dict]) -> tuple[dict[str, list[dict]], dict, dict]:
    """Group drug_indication rows by molecule; split into P1 (approved) / P2 (investigational)
    using EACH MOLECULE'S OWN max_phase_for_ind only.

    This is the original, individual-molecule-record classification - kept
    (not replaced) because it is preserved as molecule_level_population for
    sensitivity analysis. The population actually used to route molecules
    into the approved/investigational edge tables is the PARENT-level
    classification from classify_parent_level_population below, which fixes
    the cross-population parent-compound overlap this molecule-level split
    produces (see this module's docstring).

    Returns (rows_by_molecule, p1_ids_to_phase, p2_ids_to_phase). A molecule
    with no determinable phase at all (every row missing max_phase_for_ind)
    is treated as P2 (investigational) with phase=None, flagged in the audit
    rather than silently dropped.
    """
    rows_by_molecule: dict[str, list[dict]] = {}
    for row in indication_rows:
        rows_by_molecule.setdefault(row["molecule_chembl_id"], []).append(row)

    p1: dict[str, float] = {}
    p2: dict[str, float | None] = {}
    for mol_id, rows in rows_by_molecule.items():
        phase = _max_phase(rows)
        if phase == 4.0:
            p1[mol_id] = phase
        else:
            p2[mol_id] = phase
    return rows_by_molecule, p1, p2


def resolve_molecule_to_parent(mechanisms: list[dict]) -> dict[str, str]:
    """Map molecule_chembl_id -> its ChEMBL parent_molecule_chembl_id, read off
    each molecule's own drug_mechanism rows (the only place this project
    fetches that field - see cancer_network.chembl's module docstring). A
    molecule with no mechanism row, or whose mechanism rows don't carry a
    parent id, is simply absent from the returned dict - callers should
    treat a missing entry as "parent unknown, treat as its own isolated
    parent" (see classify_parent_level_population).

    Fails loudly if a molecule's own mechanism rows disagree on parent id -
    that would mean ChEMBL's molecule-hierarchy field is not the stable,
    single-valued property the whole parent-collapse approach (here and in
    rq2/stage2_shared_target.py) assumes it is.
    """
    mol_to_parent: dict[str, str] = {}
    for mech in mechanisms:
        mol_id = mech["molecule_chembl_id"]
        parent_id = mech.get("parent_molecule_chembl_id")
        if not parent_id:
            continue
        if mol_id in mol_to_parent and mol_to_parent[mol_id] != parent_id:
            raise AssertionError(
                f"{mol_id} has disagreeing parent_molecule_chembl_id values across its own "
                f"mechanism rows: {mol_to_parent[mol_id]!r} vs {parent_id!r}"
            )
        mol_to_parent[mol_id] = parent_id
    return mol_to_parent


def classify_parent_level_population(
    molecule_oncology_phase: dict[str, float | None],
    mol_to_parent: dict[str, str],
) -> tuple[dict[str, str], dict[str, float]]:
    """Reclassify every molecule's approved/investigational population at the
    PARENT-compound level rather than the individual ChEMBL molecule-record
    level (see this module's docstring for why this fix was needed - audited
    and confirmed to affect 10 parent compounds under the old, molecule-level
    split, each with one child record classified P1 and another P2).

    A parent compound - and every molecule record that resolves to it, even
    ones that never themselves reached phase 4 - is classified P1 (approved)
    if the MAXIMUM max_phase_for_ind across ALL oncology indications of ALL
    its molecule records reaches 4.0. Molecules with no resolvable parent
    (resolve_molecule_to_parent has no entry for them) are their own,
    single-member "parent" for this purpose.

    Returns (final_population, parent_oncology_phase): final_population maps
    every molecule id in molecule_oncology_phase to "P1"/"P2";
    parent_oncology_phase maps each resolved parent id to its aggregated max
    phase (molecules with no determinable phase anywhere under that parent
    are omitted from parent_oncology_phase, not defaulted to 0).
    """

    def resolve_parent(mol_id: str) -> str:
        return mol_to_parent.get(mol_id, mol_id)

    parent_oncology_phase: dict[str, float] = {}
    for mol_id, phase in molecule_oncology_phase.items():
        if phase is None:
            continue
        parent_id = resolve_parent(mol_id)
        if phase > parent_oncology_phase.get(parent_id, -1.0):
            parent_oncology_phase[parent_id] = phase

    p1_parent_ids = {parent_id for parent_id, phase in parent_oncology_phase.items() if phase == 4.0}

    final_population = {
        mol_id: ("P1" if resolve_parent(mol_id) in p1_parent_ids else "P2")
        for mol_id in molecule_oncology_phase
    }
    return final_population, parent_oncology_phase


def _indication_history_complete(oncology_rows: list[dict], full_rows: list[dict] | None) -> bool:
    """True only if a molecule's full (non-oncology-filtered) drug_indication
    fetch actually succeeded and contains every oncology indication row we
    already know exists for it (from the oncology-specific fetch). If the
    full fetch is missing entirely, or doesn't even contain rows we
    independently confirmed exist, treat the full history as unreliable for
    that molecule rather than silently computing a dominance tier from a
    fetch that may have failed or been truncated.
    """
    if full_rows is None:
        return False
    oncology_ids = {r["drugind_id"] for r in oncology_rows}
    full_ids = {r["drugind_id"] for r in full_rows}
    return oncology_ids.issubset(full_ids)


def classify_indication_dominance(oncology_rows: list[dict], all_rows: list[dict]) -> dict:
    """A molecule-level proxy signal for whether its cancer indication is the
    dominant recorded use of the compound, or one minor indication among
    several (see rq2/README.md's "Cancer-indication relevance of mechanisms"
    section for the full rationale and its documented limits).

    ChEMBL does not link a drug_mechanism record to a specific indication, so
    this cannot determine whether any *particular* mechanism is the one
    responsible for the cancer effect - only whether the molecule's oncology
    indication is at least as clinically advanced as anything else it's
    recorded for. A molecule can still land in "oncology_matches_or_exceeds_
    max_other_phase" and have a mechanism that is clearly for a different use
    (see the Pilocarpine counterexample in the README) - this tier is a
    coarse, documented heuristic signal, not a validated classifier.

    tier is one of:
      - "oncology_only": no non-oncology drug_indication row recorded at all.
      - "oncology_matches_or_exceeds_max_other_phase": has other indications,
        but none at a strictly higher max_phase_for_ind than the oncology one.
      - "non_oncology_indication_has_higher_phase": at least one non-oncology
        indication is more clinically advanced than the oncology one - the
        molecule's single/few ChEMBL mechanism record(s) more plausibly
        belong to that other, more-advanced use.
    """
    oncology_ids = {r["drugind_id"] for r in oncology_rows}
    non_oncology_rows = [r for r in all_rows if r["drugind_id"] not in oncology_ids]
    oncology_phase = _max_phase(oncology_rows)
    non_oncology_phase = _max_phase(non_oncology_rows) if non_oncology_rows else None

    if not non_oncology_rows:
        tier = "oncology_only"
    elif non_oncology_phase is not None and (oncology_phase is None or non_oncology_phase > oncology_phase):
        tier = "non_oncology_indication_has_higher_phase"
    else:
        tier = "oncology_matches_or_exceeds_max_other_phase"

    return {
        "tier": tier,
        "n_non_oncology_indications": len(non_oncology_rows),
        "oncology_max_phase": oncology_phase,
        "non_oncology_max_phase": non_oncology_phase,
    }


def build_mechanism_derived_tables(
    molecule_ids: list[str],
    molecule_names: dict[str, str | None],
    target_classifications: dict[str, dict],
    mechanisms: list[dict],
    biogrid_nodes: set[str],
    indication_dominance: dict[str, str],
) -> dict:
    """For one population (P1 or P2): split mechanisms into single-protein / multi-protein /
    excluded, and tally everything the audit needs.
    """
    single_protein_edges = []
    multi_protein_edges = []
    excluded = []
    mechanism_type_counts: Counter[str] = Counter()
    exclusion_reason_counts: Counter[str] = Counter()
    molecules_with_mechanism = set()
    molecules_with_single_protein_hit = set()
    molecules_with_only_multi_or_excluded = set()
    molecule_id_set = set(molecule_ids)

    for mech in mechanisms:
        mol_id = mech["molecule_chembl_id"]
        if mol_id not in molecule_id_set:
            continue
        molecules_with_mechanism.add(mol_id)
        target_id = mech.get("target_chembl_id")
        cls = target_classifications.get(target_id)
        if cls is None:
            mechanism_type_counts["target_record_unavailable"] += 1
            excluded.append(
                {
                    "molecule_chembl_id": mol_id,
                    "target_chembl_id": target_id,
                    "exclusion_reason": "target_record_unavailable",
                }
            )
            continue

        category = cls["category"]
        mechanism_type_counts[category] += 1

        if category == "single_human_protein":
            gene_symbol = cls["gene_symbols"][0]
            in_biogrid = gene_symbol in biogrid_nodes
            if in_biogrid:
                molecules_with_single_protein_hit.add(mol_id)
                single_protein_edges.append(
                    {
                        "molecule_chembl_id": mol_id,
                        "molecule_name": molecule_names.get(mol_id),
                        "gene_symbol": gene_symbol,
                        "target_chembl_id": target_id,
                        "action_type": mech.get("action_type"),
                        "mechanism_of_action": mech.get("mechanism_of_action"),
                        "mechanism_comment": mech.get("mechanism_comment"),
                        "indication_dominance_tier": indication_dominance.get(mol_id),
                        "parent_molecule_chembl_id": mech.get("parent_molecule_chembl_id"),
                        "parent_molecule_name": molecule_names.get(mech.get("parent_molecule_chembl_id")),
                    }
                )
            else:
                exclusion_reason_counts["single_protein_not_in_biogrid"] += 1
                excluded.append(
                    {
                        "molecule_chembl_id": mol_id,
                        "target_chembl_id": target_id,
                        "gene_symbol": gene_symbol,
                        "exclusion_reason": "single_protein_not_in_biogrid",
                    }
                )
        elif category == "multi_protein_human":
            symbols_in_biogrid = [s for s in cls["gene_symbols"] if s in biogrid_nodes]
            for gene_symbol in cls["gene_symbols"]:
                multi_protein_edges.append(
                    {
                        "molecule_chembl_id": mol_id,
                        "molecule_name": molecule_names.get(mol_id),
                        "gene_symbol": gene_symbol,
                        "target_chembl_id": target_id,
                        "action_type": mech.get("action_type"),
                        "mechanism_of_action": mech.get("mechanism_of_action"),
                        "n_components_in_mechanism": len(cls["gene_symbols"]),
                        "gene_symbol_in_biogrid": gene_symbol in biogrid_nodes,
                        "mechanism_comment": mech.get("mechanism_comment"),
                        "indication_dominance_tier": indication_dominance.get(mol_id),
                        "parent_molecule_chembl_id": mech.get("parent_molecule_chembl_id"),
                        "parent_molecule_name": molecule_names.get(mech.get("parent_molecule_chembl_id")),
                    }
                )
            if not symbols_in_biogrid:
                exclusion_reason_counts["multi_protein_no_component_in_biogrid"] += 1
        else:
            reason = cls.get("exclusion_reason", "non_human_or_other")
            exclusion_reason_counts[reason] += 1
            excluded.append(
                {
                    "molecule_chembl_id": mol_id,
                    "target_chembl_id": target_id,
                    "exclusion_reason": reason,
                }
            )

    for mol_id in molecules_with_mechanism:
        if mol_id not in molecules_with_single_protein_hit:
            molecules_with_only_multi_or_excluded.add(mol_id)

    primary_edge_dominance_tier_counts = Counter(
        indication_dominance.get(mol_id) for mol_id in molecules_with_single_protein_hit
    )

    return {
        "single_protein_edges": single_protein_edges,
        "multi_protein_edges": multi_protein_edges,
        "excluded": excluded,
        "mechanism_type_counts": dict(mechanism_type_counts),
        "exclusion_reason_counts": dict(exclusion_reason_counts),
        "n_molecules_with_mechanism": len(molecules_with_mechanism),
        "n_molecules_with_single_protein_hit": len(molecules_with_single_protein_hit),
        "n_molecules_with_only_multi_or_excluded": len(molecules_with_only_multi_or_excluded),
        "primary_edge_dominance_tier_counts": dict(primary_edge_dominance_tier_counts),
    }


def _write_csv(rows: list[dict], path: Path, fieldnames: list[str]) -> None:
    import csv

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main(force_refresh: bool = False) -> None:
    print("Loading BioGRID human PPI node set...")
    ppi = load_human_ppi()
    biogrid_nodes = set(ppi["from"]) | set(ppi["to"])
    print(f"  {len(biogrid_nodes)} distinct gene-symbol nodes")

    print("Fetching oncology drug_indication rows from ChEMBL (cached under data/chembl_raw/)...")
    indication_rows = chembl.fetch_oncology_drug_indications(force_refresh=force_refresh)
    distinct_mesh_headings = sorted({r["mesh_heading"] for r in indication_rows})
    print(f"  {len(indication_rows)} rows, {len(distinct_mesh_headings)} distinct mesh headings matched")

    # Molecule-level split (each molecule's OWN max_phase_for_ind only) -
    # kept as molecule_level_phases, preserved in every output table as
    # molecule_level_population for sensitivity analysis. It is NOT what
    # routes molecules into the approved/investigational edge tables below -
    # see this module's docstring and classify_parent_level_population.
    rows_by_molecule, molecule_level_p1_phases, molecule_level_p2_phases = build_molecule_populations(indication_rows)
    molecule_level_population = {
        mol_id: ("P1" if mol_id in molecule_level_p1_phases else "P2") for mol_id in rows_by_molecule
    }
    p0_ids = sorted(rows_by_molecule)
    molecule_oncology_phase = {mol_id: _max_phase(rows) for mol_id, rows in rows_by_molecule.items()}
    n_p2_unknown_phase_molecule_level = sum(1 for v in molecule_level_p2_phases.values() if v is None)
    print(f"  P0 (distinct molecules): {len(p0_ids)}")
    print(f"  Molecule-level P1 (own max_phase_for_ind==4): {len(molecule_level_p1_phases)}")
    print(f"  Molecule-level P2: {len(molecule_level_p2_phases)} ({n_p2_unknown_phase_molecule_level} with no determinable own phase)")
    assert len(molecule_level_p1_phases) + len(molecule_level_p2_phases) == len(p0_ids), (
        "molecule-level P1/P2 split must partition P0 exactly"
    )

    print("Fetching molecule names...")
    molecule_names = chembl.fetch_molecule_names(p0_ids, cache_name="molecule_names.json", force_refresh=force_refresh)

    print("Fetching FULL (non-oncology-filtered) drug_indication rows for P0 molecules...")
    all_indication_rows = chembl.fetch_all_drug_indications_for_molecules(
        p0_ids, cache_name="drug_indication_full_p0.json", force_refresh=force_refresh
    )
    all_rows_by_molecule: dict[str, list[dict]] = {}
    for row in all_indication_rows:
        all_rows_by_molecule.setdefault(row["molecule_chembl_id"], []).append(row)
    print(f"  {len(all_indication_rows)} total indication rows across {len(all_rows_by_molecule)} molecules")

    indication_dominance: dict[str, dict] = {}
    n_incomplete_history = 0
    incomplete_history_examples: list[str] = []
    for mol_id, oncology_rows in rows_by_molecule.items():
        full_rows = all_rows_by_molecule.get(mol_id)
        if not _indication_history_complete(oncology_rows, full_rows):
            # The full (non-oncology-filtered) drug_indication fetch is missing
            # this molecule entirely, or doesn't even contain the oncology rows
            # we already know exist for it from the oncology-specific fetch -
            # a sign the full fetch failed or was incomplete for this molecule.
            # Do NOT silently fall back to treating it as "oncology_only" (that
            # would overstate confidence): tier it explicitly instead.
            n_incomplete_history += 1
            if len(incomplete_history_examples) < 10:
                incomplete_history_examples.append(mol_id)
            indication_dominance[mol_id] = {
                "tier": "indication_history_incomplete",
                "n_non_oncology_indications": None,
                "oncology_max_phase": _max_phase(oncology_rows),
                "non_oncology_max_phase": None,
            }
            continue
        indication_dominance[mol_id] = classify_indication_dominance(oncology_rows, full_rows)
    dominance_tier_by_mol = {mol_id: info["tier"] for mol_id, info in indication_dominance.items()}
    dominance_tier_counts = Counter(info["tier"] for info in indication_dominance.values())
    print(f"  Indication-dominance tiers (P0): {dict(dominance_tier_counts)}")
    if n_incomplete_history:
        print(f"  WARNING: {n_incomplete_history} molecules had an incomplete full-indication-history fetch "
              f"(examples: {incomplete_history_examples}) - tiered as indication_history_incomplete, not "
              f"defaulted to oncology_only.")
    assert set(indication_dominance.keys()) == set(rows_by_molecule.keys()), (
        "every P0 molecule must have a dominance record (even if indication_history_incomplete)"
    )

    # Parent-level approval reclassification (see this module's docstring
    # and classify_parent_level_population's docstring). Needs each
    # molecule's parent id, which this project only has via drug_mechanism
    # rows - so fetch mechanisms for ALL of P0 in one combined call (replaces
    # the old separate P1-only/P2-only mechanism fetches, which assumed the
    # molecule-level split was already the final population split).
    print("Fetching drug_mechanism rows for all of P0 (needed to resolve parent-compound ids)...")
    all_mechanisms = chembl.fetch_mechanisms_for_molecules(p0_ids, cache_name="mechanisms_all_p0.json", force_refresh=force_refresh)
    print(f"  {len(all_mechanisms)} mechanism rows")

    mol_to_parent = resolve_molecule_to_parent(all_mechanisms)
    final_population, parent_oncology_phase = classify_parent_level_population(molecule_oncology_phase, mol_to_parent)

    def _resolve_parent(mol_id: str) -> str:
        return mol_to_parent.get(mol_id, mol_id)

    p1_ids = sorted(mol_id for mol_id in p0_ids if final_population[mol_id] == "P1")
    p2_ids = sorted(mol_id for mol_id in p0_ids if final_population[mol_id] == "P2")
    print(f"  Parent-level P1 (approved): {len(p1_ids)}")
    print(f"  Parent-level P2 (investigational): {len(p2_ids)}")
    assert len(p1_ids) + len(p2_ids) == len(p0_ids), "parent-level P1/P2 split must partition P0 exactly"

    # Integrity assertions (per explicit requirement): the parent-level P1
    # and P2 populations must be mutually exclusive at the PARENT-compound
    # level - no parent compound may have some molecule records in P1 and
    # others in P2. This should hold by construction (classify_parent_level_
    # population assigns every molecule under a parent the same population),
    # but is asserted explicitly here, on the real fetched data, rather than
    # only trusted from the implementation.
    p1_parent_ids = {_resolve_parent(mol_id) for mol_id in p1_ids}
    p2_parent_ids = {_resolve_parent(mol_id) for mol_id in p2_ids}
    assert p1_parent_ids.isdisjoint(p2_parent_ids), (
        f"approved and investigational parent populations are not mutually exclusive: "
        f"{sorted(p1_parent_ids & p2_parent_ids)}"
    )
    parent_to_members: dict[str, list[str]] = defaultdict(list)
    for mol_id in p0_ids:
        parent_to_members[_resolve_parent(mol_id)].append(mol_id)
    for parent_id, members in parent_to_members.items():
        pops = {final_population[m] for m in members}
        assert len(pops) == 1, (
            f"parent compound {parent_id} has members split across populations: "
            f"{[(m, final_population[m]) for m in members]}"
        )

    # Reclassification record: which molecules' population actually flipped
    # relative to the original molecule-level split, and why (their parent's
    # aggregated oncology max phase) - this is the audit trail for "review
    # how the original ChEMBL molecule records and cancer-indication phases
    # led to different classifications".
    reclassified_molecules = [
        {
            "molecule_chembl_id": mol_id,
            "molecule_name": molecule_names.get(mol_id),
            "parent_molecule_chembl_id": _resolve_parent(mol_id),
            "molecule_own_oncology_max_phase": molecule_oncology_phase.get(mol_id),
            "molecule_level_population": molecule_level_population[mol_id],
            "parent_level_population": final_population[mol_id],
            "parent_oncology_max_phase": parent_oncology_phase.get(_resolve_parent(mol_id)),
        }
        for mol_id in p0_ids
        if molecule_level_population[mol_id] != final_population[mol_id]
    ]
    affected_parent_ids = sorted({r["parent_molecule_chembl_id"] for r in reclassified_molecules})
    print(f"  {len(reclassified_molecules)} molecule(s) across {len(affected_parent_ids)} parent compound(s) "
          f"were reclassified by the parent-level fix (see mapping_audit.json's "
          f"parent_level_approval_reclassification section)")

    provenance_rows = []
    heading_category_counts: Counter[str] = Counter()
    for mol_id, oncology_rows in rows_by_molecule.items():
        population = final_population[mol_id]
        for row in oncology_rows:
            heading_category = chembl.classify_mesh_heading(row.get("mesh_heading"))
            heading_category_counts[heading_category] += 1
            provenance_rows.append(
                {
                    "molecule_chembl_id": mol_id,
                    "molecule_name": molecule_names.get(mol_id),
                    "population": population,
                    "drugind_id": row.get("drugind_id"),
                    "mesh_heading": row.get("mesh_heading"),
                    "efo_term": row.get("efo_term"),
                    "max_phase_for_ind": row.get("max_phase_for_ind"),
                    "heading_category": heading_category,
                }
            )

    molecule_dominance_rows = []
    for mol_id, info in indication_dominance.items():
        population = final_population[mol_id]
        mol_heading_categories = {
            chembl.classify_mesh_heading(r.get("mesh_heading")) for r in rows_by_molecule[mol_id]
        }
        molecule_dominance_rows.append(
            {
                "molecule_chembl_id": mol_id,
                "molecule_name": molecule_names.get(mol_id),
                "population": population,
                "molecule_level_population": molecule_level_population[mol_id],
                "parent_molecule_chembl_id": _resolve_parent(mol_id),
                "n_oncology_indications": len(rows_by_molecule[mol_id]),
                "n_non_oncology_indications": info["n_non_oncology_indications"],
                "oncology_max_phase": info["oncology_max_phase"],
                "non_oncology_max_phase": info["non_oncology_max_phase"],
                "indication_dominance_tier": info["tier"],
                "any_malignant_oncology_heading": "malignant_neoplasm_or_cancer_related" in mol_heading_categories,
            }
        )

    # Provenance integrity checks (per reviewer requirement): every P0
    # molecule must have at least one indication-provenance row and exactly
    # one dominance record. Fail loudly here rather than silently shipping
    # an incomplete audit.
    assert {r["molecule_chembl_id"] for r in provenance_rows} == set(rows_by_molecule.keys()), (
        "every P0 molecule must have >=1 indication-provenance row"
    )
    assert {r["molecule_chembl_id"] for r in molecule_dominance_rows} == set(rows_by_molecule.keys()), (
        "every P0 molecule must have exactly one dominance record"
    )

    # Split the already-fetched all_mechanisms (fetched above to resolve
    # parent ids) by the FINAL parent-level population, rather than issuing
    # separate P1-only/P2-only fetches against a population split that may
    # have since changed a molecule's side.
    p1_id_set, p2_id_set = set(p1_ids), set(p2_ids)
    p1_mechanisms = [m for m in all_mechanisms if m["molecule_chembl_id"] in p1_id_set]
    p2_mechanisms = [m for m in all_mechanisms if m["molecule_chembl_id"] in p2_id_set]
    print(f"  {len(p1_mechanisms)} mechanism rows for approved, {len(p2_mechanisms)} for investigational")

    all_target_ids = sorted({m["target_chembl_id"] for m in p1_mechanisms + p2_mechanisms if m.get("target_chembl_id")})
    print(f"Fetching {len(all_target_ids)} distinct target records...")
    target_records = chembl.fetch_targets_for_ids(all_target_ids, cache_name="targets.json", force_refresh=force_refresh)
    target_classifications = {t["target_chembl_id"]: chembl.classify_target(t) for t in target_records}

    # ChEMBL's own parent_molecule_chembl_id (on every mechanism row, see
    # cancer_network.chembl's module docstring note on molecule-record
    # duplication) can point to a parent that was never independently in P0
    # (e.g. only a salt form had a cancer trial) - fetch names for any such
    # parent IDs too, so Stage 2's parent-collapsed view always has a name.
    all_parent_ids = sorted(
        {
            m["parent_molecule_chembl_id"]
            for m in p1_mechanisms + p2_mechanisms
            if m.get("parent_molecule_chembl_id")
        }
        - set(molecule_names)
    )
    if all_parent_ids:
        print(f"Fetching names for {len(all_parent_ids)} parent-compound IDs not already in P0...")
        parent_only_names = chembl.fetch_molecule_names(
            all_parent_ids, cache_name="molecule_names_parents.json", force_refresh=force_refresh
        )
        molecule_names.update(parent_only_names)

    print("Classifying mechanisms and building edge tables (approved)...")
    approved = build_mechanism_derived_tables(
        p1_ids, molecule_names, target_classifications, p1_mechanisms, biogrid_nodes, dominance_tier_by_mol
    )

    print("Classifying mechanisms and building edge tables (investigational)...")
    investigational = build_mechanism_derived_tables(
        p2_ids, molecule_names, target_classifications, p2_mechanisms, biogrid_nodes, dominance_tier_by_mol
    )

    # Edge integrity checks (per reviewer requirement): every primary/
    # sensitivity edge must map to a dominance record and carry a non-null
    # tier - a missing mapping here would mean a drug entered an edge table
    # without ever going through the dominance classification above.
    for population_edges in (
        approved["single_protein_edges"],
        approved["multi_protein_edges"],
        investigational["single_protein_edges"],
        investigational["multi_protein_edges"],
    ):
        for edge in population_edges:
            mol_id = edge["molecule_chembl_id"]
            assert mol_id in dominance_tier_by_mol, f"edge for {mol_id} has no dominance record"
            assert edge["indication_dominance_tier"] is not None, f"edge for {mol_id} has a null dominance tier"

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    single_protein_fields = [
        "molecule_chembl_id", "molecule_name", "gene_symbol", "target_chembl_id", "action_type",
        "mechanism_of_action", "mechanism_comment", "indication_dominance_tier",
        "parent_molecule_chembl_id", "parent_molecule_name",
    ]
    multi_protein_fields = [
        "molecule_chembl_id", "molecule_name", "gene_symbol", "target_chembl_id",
        "action_type", "mechanism_of_action", "n_components_in_mechanism", "gene_symbol_in_biogrid",
        "mechanism_comment", "indication_dominance_tier", "parent_molecule_chembl_id", "parent_molecule_name",
    ]
    _write_csv(approved["single_protein_edges"], RESULTS_DIR / "drug_target_edges_approved.csv", single_protein_fields)
    _write_csv(
        approved["multi_protein_edges"], RESULTS_DIR / "drug_target_edges_approved_multiprotein.csv", multi_protein_fields
    )
    _write_csv(
        approved["excluded"],
        RESULTS_DIR / "excluded_mechanisms_approved.csv",
        ["molecule_chembl_id", "target_chembl_id", "gene_symbol", "exclusion_reason"],
    )
    _write_csv(
        investigational["single_protein_edges"], RESULTS_DIR / "drug_target_edges_investigational.csv", single_protein_fields
    )
    _write_csv(
        investigational["multi_protein_edges"],
        RESULTS_DIR / "drug_target_edges_investigational_multiprotein.csv",
        multi_protein_fields,
    )
    _write_csv(
        investigational["excluded"],
        RESULTS_DIR / "excluded_mechanisms_investigational.csv",
        ["molecule_chembl_id", "target_chembl_id", "gene_symbol", "exclusion_reason"],
    )
    _write_csv(
        provenance_rows,
        RESULTS_DIR / "molecule_indication_provenance.csv",
        [
            "molecule_chembl_id", "molecule_name", "population", "drugind_id", "mesh_heading",
            "efo_term", "max_phase_for_ind", "heading_category",
        ],
    )
    _write_csv(
        molecule_dominance_rows,
        RESULTS_DIR / "molecule_indication_dominance.csv",
        [
            "molecule_chembl_id", "molecule_name", "population", "molecule_level_population",
            "parent_molecule_chembl_id", "n_oncology_indications",
            "n_non_oncology_indications", "oncology_max_phase", "non_oncology_max_phase",
            "indication_dominance_tier", "any_malignant_oncology_heading",
        ],
    )

    target_type_counts = Counter(t.get("target_type") for t in target_records)
    target_category_counts = Counter(c["category"] for c in target_classifications.values())

    def _parent_collapse_stats(edges: list[dict]) -> dict:
        """How many distinct molecule_chembl_id records in this edge table
        actually represent the same parent active compound (different salts,
        hydrates, esters) - ChEMBL's own parent_molecule_chembl_id field, not
        a name heuristic. See rq2/README.md's "Parent-compound
        normalization" section."""
        mol_to_parent = {e["molecule_chembl_id"]: e.get("parent_molecule_chembl_id") for e in edges}
        n_different = sum(1 for mol_id, parent in mol_to_parent.items() if parent and parent != mol_id)
        return {
            "n_distinct_molecule_records": len(mol_to_parent),
            "n_distinct_parent_compounds": len({p or m for m, p in mol_to_parent.items()}),
            "n_molecule_records_that_are_a_non_identity_salt_or_form": n_different,
        }

    def _distinct_genes(edges: list[dict]) -> int:
        return len({e["gene_symbol"] for e in edges})

    audit = {
        "oncology_mesh_terms_used": chembl.ONCOLOGY_MESH_TERMS,
        "distinct_mesh_headings_matched": distinct_mesh_headings,
        "note_on_mesh_filter": (
            "A documented keyword list over ChEMBL's flat mesh_heading string field, "
            "not a full MeSH/EFO ontology traversal - see cancer_network/chembl.py's "
            "module docstring for why, and for the empirical gap this closes relative "
            "to filtering on 'Neoplasm' alone. Not claimed to be provably exhaustive."
        ),
        "P0_distinct_molecules": len(rows_by_molecule),
        "P0_distinct_indication_rows": len(indication_rows),
        "P1_approved_distinct_molecules": len(p1_ids),
        "P2_investigational_distinct_molecules": len(p2_ids),
        "P2_investigational_with_no_determinable_own_phase": sum(
            1 for mol_id in p2_ids if molecule_oncology_phase.get(mol_id) is None
        ),
        "heading_category_counts": dict(heading_category_counts),
        "heading_category_note": (
            "Per-row classification of each P0 molecule's oncology-matched drug_indication "
            "rows via cancer_network.chembl.classify_mesh_heading, built by manually reviewing "
            "every distinct matched mesh_heading (not a keyword heuristic). Non-malignant "
            "categories (benign/low-malignant-potential neoplasm, precancerous/precursor "
            "condition, cancer-treatment-or-disease complication, non-disease methodology term) "
            "are reported here, not excluded - inclusion thresholds were left unchanged "
            "(see rq2/README.md). See molecule_indication_provenance.csv for the per-molecule, "
            "per-indication-row detail."
        ),
        "indication_dominance_tier_counts_P0": dict(dominance_tier_counts),
        "n_molecules_with_incomplete_indication_history": n_incomplete_history,
        "incomplete_indication_history_examples": incomplete_history_examples,
        "incomplete_indication_history_note": (
            "Molecules whose full (non-oncology-filtered) drug_indication fetch either failed "
            "entirely or didn't even contain the oncology rows independently confirmed to exist "
            "for them - a sign the full fetch was incomplete. These get tier="
            "'indication_history_incomplete', never silently defaulted to 'oncology_only' "
            "(which would overstate confidence in the dominance signal)."
        ),
        "indication_dominance_note": (
            "A molecule-level proxy signal (see classify_indication_dominance's docstring in "
            "build_population.py) for whether the molecule's cancer indication is its dominant "
            "recorded use, based on comparing max_phase_for_ind across oncology vs. non-oncology "
            "drug_indication rows. NOT a validated classifier of 'is this mechanism "
            "cancer-relevant' - ChEMBL does not link mechanism records to specific indications, "
            "so this is the closest available proxy, and it is imperfect (see the Pilocarpine "
            "counterexample in rq2/README.md, where oncology and non-oncology phases tie, but "
            "the recorded mechanism_comment makes clear the mechanism is for the non-oncology "
            "use). Preserved for every record, not used to drop anything - see "
            "molecule_indication_dominance.csv for the full per-molecule table and each edge "
            "table's indication_dominance_tier / mechanism_comment columns for the underlying "
            "evidence."
        ),
        "population_split_note": (
            "P1 (approved) = molecule's PARENT compound (ChEMBL's own "
            "parent_molecule_chembl_id) reached max_phase_for_ind==4 for >=1 oncology "
            "indication on ANY molecule record sharing that parent, not just the molecule's "
            "own record. P2 (investigational) = every other P0 molecule. Classified at the "
            "parent-compound level, not the individual molecule-record level, specifically "
            "to fix a cross-population parent-compound overlap the individual-record split "
            "produced - see parent_level_approval_reclassification below and "
            "rq2/README.md's 'Parent-level approval reclassification' section. P1 and P2 "
            "partition P0 exactly and are analyzed separately throughout RQ2, never pooled."
        ),
        "parent_level_approval_reclassification": {
            "note": (
                "P1/P2 used to be classified per individual ChEMBL molecule record (each "
                "record's OWN max_phase_for_ind). That let the same active drug land in BOTH "
                "P1 and P2 when its marketed salt form and its free-base/other-salt record(s) "
                "had separate drug_indication histories recorded under different "
                "molecule_chembl_id values (e.g. NERATINIB's free-base record caps at phase 3 "
                "while NERATINIB MALEATE, the marketed salt sharing the same parent compound, "
                "reaches phase 4) - confirmed to affect 10 parent compounds before this fix "
                "(see reclassified_molecules below for all of them). Fixed by classifying P1/P2 "
                "at the PARENT-compound level: a parent (and every molecule record that "
                "resolves to it) is P1 if the MAXIMUM max_phase_for_ind across ALL oncology "
                "indications of ALL its molecule records reaches 4.0. The original, "
                "individual-molecule-record classification is preserved as "
                "molecule_level_population in molecule_indication_dominance.csv for sensitivity "
                "analysis, never dropped."
            ),
            "n_molecules_reclassified": len(reclassified_molecules),
            "n_parent_compounds_affected": len(affected_parent_ids),
            "n_reclassified_P2_to_P1": sum(
                1 for r in reclassified_molecules if r["parent_level_population"] == "P1"
            ),
            "n_reclassified_P1_to_P2": sum(
                1 for r in reclassified_molecules if r["parent_level_population"] == "P2"
            ),
            "mutual_exclusivity_verified": p1_parent_ids.isdisjoint(p2_parent_ids),
            "reclassified_molecules": reclassified_molecules,
        },
        "approved": {
            "P1_distinct_molecules": len(p1_ids),
            "n_mechanism_rows_fetched": len(p1_mechanisms),
            "P1a_molecules_with_resolvable_mechanism": approved["n_molecules_with_mechanism"],
            "P1a_coverage_fraction": approved["n_molecules_with_mechanism"] / len(p1_ids) if p1_ids else None,
            "mechanism_type_counts": approved["mechanism_type_counts"],
            "exclusion_reason_counts": approved["exclusion_reason_counts"],
            "P1b_molecules_with_single_human_protein_hit": approved["n_molecules_with_single_protein_hit"],
            "molecules_with_only_multiprotein_or_excluded_mechanisms": approved["n_molecules_with_only_multi_or_excluded"],
            "primary_edge_table": {
                "n_edges": len(approved["single_protein_edges"]),
                "n_distinct_molecules": len({e["molecule_chembl_id"] for e in approved["single_protein_edges"]}),
                "n_distinct_gene_symbols": _distinct_genes(approved["single_protein_edges"]),
                "indication_dominance_tier_counts": approved["primary_edge_dominance_tier_counts"],
            },
            "multiprotein_sensitivity_table": {
                "n_edges": len(approved["multi_protein_edges"]),
                "n_distinct_molecules": len({e["molecule_chembl_id"] for e in approved["multi_protein_edges"]}),
                "n_distinct_gene_symbols": _distinct_genes(approved["multi_protein_edges"]),
            },
        },
        "investigational": {
            "P2_distinct_molecules": len(p2_ids),
            "n_mechanism_rows_fetched": len(p2_mechanisms),
            "P2a_molecules_with_resolvable_mechanism": investigational["n_molecules_with_mechanism"],
            "P2a_coverage_fraction": investigational["n_molecules_with_mechanism"] / len(p2_ids) if p2_ids else None,
            "mechanism_type_counts": investigational["mechanism_type_counts"],
            "exclusion_reason_counts": investigational["exclusion_reason_counts"],
            "P2b_molecules_with_single_human_protein_hit": investigational["n_molecules_with_single_protein_hit"],
            "molecules_with_only_multiprotein_or_excluded_mechanisms": investigational["n_molecules_with_only_multi_or_excluded"],
            "primary_edge_table": {
                "n_edges": len(investigational["single_protein_edges"]),
                "n_distinct_molecules": len({e["molecule_chembl_id"] for e in investigational["single_protein_edges"]}),
                "n_distinct_gene_symbols": _distinct_genes(investigational["single_protein_edges"]),
                "indication_dominance_tier_counts": investigational["primary_edge_dominance_tier_counts"],
            },
            "multiprotein_sensitivity_table": {
                "n_edges": len(investigational["multi_protein_edges"]),
                "n_distinct_molecules": len({e["molecule_chembl_id"] for e in investigational["multi_protein_edges"]}),
                "n_distinct_gene_symbols": _distinct_genes(investigational["multi_protein_edges"]),
            },
        },
        "target_level_stats": {
            "n_distinct_target_records_fetched": len(target_records),
            "chembl_target_type_counts": dict(target_type_counts),
            "classification_category_counts": dict(target_category_counts),
        },
        "biogrid_mapping": {
            "n_biogrid_gene_symbol_nodes": len(biogrid_nodes),
        },
        "parent_compound_normalization": {
            "approved_P1b": _parent_collapse_stats(approved["single_protein_edges"]),
            "investigational_P2b": _parent_collapse_stats(investigational["single_protein_edges"]),
            "note": (
                "ChEMBL records distinct salt/hydrate/ester forms of the same active compound "
                "as separate molecule_chembl_id values (e.g. OSIMERTINIB vs. OSIMERTINIB "
                "MESYLATE, PEMETREXED vs. its disodium/tromethamine/monohydrate/dipotassium "
                "forms). Every edge row carries parent_molecule_chembl_id/parent_molecule_name "
                "(from ChEMBL's own molecule-hierarchy field on each mechanism record, confirmed "
                "100% populated with no multi-level chains in this dataset) so downstream "
                "analyses CAN collapse to one active-compound identity - Stage 1 itself does "
                "NOT collapse anything, to keep this table at ChEMBL's own recorded granularity; "
                "see rq2/README.md for where and why Stage 2 applies this collapse before its "
                "shared-target projection."
            ),
        },
        "classify_target_fix_note": (
            "classify_target's multi-protein branch previously fell back to ALL protein "
            "components (for symbol in human_protein_components or protein_components) when "
            "a complex/family target had zero human protein components, letting non-human "
            "complexes be misclassified as multi_protein_human. Fixed: that fallback is "
            "removed: zero human protein components now classifies as non_human_or_other "
            "with exclusion_reason='multi_protein_no_human_component'. This mapping_audit.json "
            "and all edge tables are from the corrected code - see rq2/README.md for the "
            "before/after counts and a regression test in tests/test_chembl.py."
        ),
        "illustrative_mechanism_indication_mismatches": [
            {
                "molecule_chembl_id": "CHEMBL1133",
                "molecule_name": "OXYBUTYNIN CHLORIDE",
                "oncology_indication": "Prostatic Neoplasms (phase 2.0)",
                "higher_phase_non_oncology_indications": "Urinary Bladder, Overactive (4.0); Urinary Incontinence, Urge (4.0)",
                "mechanism_of_action": "Muscarinic acetylcholine receptor M3/M2 antagonist",
                "mechanism_comment": "Indicated for overactive bladder, M3/M2 likely responsible",
            },
            {
                "molecule_chembl_id": "CHEMBL1231",
                "molecule_name": "OXYBUTYNIN",
                "oncology_indication": "Breast Neoplasms (phase 3.0)",
                "higher_phase_non_oncology_indications": "Urinary Incontinence (4.0); Urinary Bladder, Overactive (4.0); Polyuria (4.0)",
                "mechanism_of_action": "Muscarinic acetylcholine receptor M3/M2 antagonist",
                "mechanism_comment": "Indicated for overactive bladder, M3/M2 likely responsible",
            },
            {
                "molecule_chembl_id": "CHEMBL126",
                "molecule_name": "LINEZOLID",
                "oncology_indication": "Hematologic Neoplasms (phase 2.0)",
                "higher_phase_non_oncology_indications": "Infections, Pneumonia, Bacteremia, Osteomyelitis, Bacterial Infections (all 4.0)",
                "mechanism_of_action": "Bacterial 70S ribosome inhibitor",
                "mechanism_comment": "Indicated for Staphylococcus aureus, Streptococcus pneumoniae, Streptococcus pyogenes, Streptococcus agalactiae, Enterococcus faecium",
            },
            {
                "molecule_chembl_id": "CHEMBL1569",
                "molecule_name": "AMANTADINE HYDROCHLORIDE",
                "oncology_indication": "Neoplasms (phase 2.0)",
                "higher_phase_non_oncology_indications": "Parkinson Disease, Influenza (both 4.0)",
                "mechanism_of_action": "Glutamate [NMDA] receptor antagonist",
                "mechanism_comment": "Indicated for Parkinson's disease",
            },
            {
                "molecule_chembl_id": "CHEMBL3545181",
                "molecule_name": "TIOTROPIUM BROMIDE",
                "oncology_indication": "Neoplasms (phase 2.0)",
                "higher_phase_non_oncology_indications": "Pulmonary Disease Chronic Obstructive, Asthma, Emphysema (all 4.0)",
                "mechanism_of_action": "Muscarinic acetylcholine receptor M3 antagonist",
                "mechanism_comment": "Indicated for COPD, M3 likely responsible",
            },
            {
                "molecule_chembl_id": "CHEMBL517712",
                "molecule_name": "ATROPINE",
                "oncology_indication": "Breast Neoplasms (phase 2.0)",
                "higher_phase_non_oncology_indications": "Mydriasis, Digestive System Diseases, Poisoning (all 4.0)",
                "mechanism_of_action": "Muscarinic acetylcholine receptor M3/M2 antagonist",
                "mechanism_comment": "Indicated for mydriasis/bradycardia (M3 in iris, M2 in heart)",
            },
            {
                "molecule_chembl_id": "CHEMBL1200330",
                "molecule_name": "PILOCARPINE HYDROCHLORIDE",
                "oncology_indication": "Head and Neck Neoplasms (phase 3.0)",
                "higher_phase_non_oncology_indications": "none at a strictly higher phase - ties at phase 3.0 with Presbyopia",
                "mechanism_of_action": "Muscarinic acetylcholine receptor M3/M1 agonist",
                "mechanism_comment": "Indicated for miosis (M3, main form in iris) / dry mouth (M1)",
                "note": (
                    "Counterexample showing indication_dominance_tier's limits: this molecule "
                    "lands in 'oncology_matches_or_exceeds_max_other_phase' (the phases tie), "
                    "yet mechanism_comment makes clear the recorded mechanism is for miosis/dry "
                    "mouth, not an antitumor effect - the head-and-neck-cancer indication is "
                    "almost certainly radiation-induced xerostomia (supportive care), not a "
                    "cytotoxic/antitumor use of the drug itself."
                ),
            },
        ],
        "illustrative_mismatches_note": (
            "Found by manually inspecting the subset (~29% of approved, ~27% of investigational) "
            "of drug_mechanism rows with a non-null mechanism_comment, searching for explicit "
            "'indicated for <non-oncology context>' language. This is NOT an exhaustive "
            "automated sweep - it demonstrates the refinement #1 risk (a molecule's recorded "
            "mechanism is not necessarily the mechanism responsible for its cancer indication) "
            "is real and present in this dataset, not hypothetical. No rows were dropped because "
            "of this - every edge carries its mechanism_comment and indication_dominance_tier "
            "so a reader can apply their own relevance judgment."
        ),
    }

    audit_path = RESULTS_DIR / "mapping_audit.json"
    audit_path.write_text(json.dumps(audit, indent=2))
    print(f"\nWrote {audit_path} and the drug_target_edges_*.csv / excluded_mechanisms_*.csv files to {RESULTS_DIR}")


if __name__ == "__main__":
    main()
