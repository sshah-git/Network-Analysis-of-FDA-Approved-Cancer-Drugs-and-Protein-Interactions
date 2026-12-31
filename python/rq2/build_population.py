"""RQ2 Stage 1: build the approved/investigational drug-target population funnels.

Scope, per the approved RQ2 plan (see rq2/README.md): this script ONLY
builds and audits the drug-target edge tables. It does not touch network
proximity or community detection - that is explicitly deferred until these
Stage 1 results are reviewed.

Population definitions (see rq2/README.md for the full reasoning):

  P0  - every ChEMBL molecule with an oncology-relevant drug_indication row
        (cancer_network.chembl.ONCOLOGY_MESH_TERMS - a documented keyword
        list, not a full ontology traversal; see that module's docstring).
  P1  - P0 molecules that reached max_phase_for_ind == 4 (approved) for at
        least one oncology indication. PRIMARY population.
  P2  - P0 molecules that never reached phase 4 for an oncology indication
        (investigational). SECONDARY/exploratory population - analyzed
        separately, never pooled with P1 (see rq2/README.md refinement #1
        in the approved plan for why).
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
from collections import Counter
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
    """Group drug_indication rows by molecule; split into P1 (approved) / P2 (investigational).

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


def build_mechanism_derived_tables(
    molecule_ids: list[str],
    molecule_names: dict[str, str | None],
    target_classifications: dict[str, dict],
    mechanisms: list[dict],
    biogrid_nodes: set[str],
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

    return {
        "single_protein_edges": single_protein_edges,
        "multi_protein_edges": multi_protein_edges,
        "excluded": excluded,
        "mechanism_type_counts": dict(mechanism_type_counts),
        "exclusion_reason_counts": dict(exclusion_reason_counts),
        "n_molecules_with_mechanism": len(molecules_with_mechanism),
        "n_molecules_with_single_protein_hit": len(molecules_with_single_protein_hit),
        "n_molecules_with_only_multi_or_excluded": len(molecules_with_only_multi_or_excluded),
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

    rows_by_molecule, p1_phases, p2_phases = build_molecule_populations(indication_rows)
    p1_ids = sorted(p1_phases)
    p2_ids = sorted(p2_phases)
    n_p2_unknown_phase = sum(1 for v in p2_phases.values() if v is None)
    print(f"  P0 (distinct molecules): {len(rows_by_molecule)}")
    print(f"  P1 (approved, max_phase_for_ind==4): {len(p1_ids)}")
    print(f"  P2 (investigational, never reached phase 4): {len(p2_ids)} ({n_p2_unknown_phase} with no determinable phase)")
    assert len(p1_ids) + len(p2_ids) == len(rows_by_molecule), "P1/P2 split must partition P0 exactly"

    print("Fetching molecule names...")
    molecule_names = chembl.fetch_molecule_names(p1_ids + p2_ids, cache_name="molecule_names.json", force_refresh=force_refresh)

    print("Fetching drug_mechanism rows for P1 (approved)...")
    p1_mechanisms = chembl.fetch_mechanisms_for_molecules(p1_ids, cache_name="mechanisms_approved.json", force_refresh=force_refresh)
    print(f"  {len(p1_mechanisms)} mechanism rows")

    print("Fetching drug_mechanism rows for P2 (investigational)...")
    p2_mechanisms = chembl.fetch_mechanisms_for_molecules(p2_ids, cache_name="mechanisms_investigational.json", force_refresh=force_refresh)
    print(f"  {len(p2_mechanisms)} mechanism rows")

    all_target_ids = sorted({m["target_chembl_id"] for m in p1_mechanisms + p2_mechanisms if m.get("target_chembl_id")})
    print(f"Fetching {len(all_target_ids)} distinct target records...")
    target_records = chembl.fetch_targets_for_ids(all_target_ids, cache_name="targets.json", force_refresh=force_refresh)
    target_classifications = {t["target_chembl_id"]: chembl.classify_target(t) for t in target_records}

    print("Classifying mechanisms and building edge tables (approved)...")
    approved = build_mechanism_derived_tables(p1_ids, molecule_names, target_classifications, p1_mechanisms, biogrid_nodes)

    print("Classifying mechanisms and building edge tables (investigational)...")
    investigational = build_mechanism_derived_tables(p2_ids, molecule_names, target_classifications, p2_mechanisms, biogrid_nodes)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    _write_csv(
        approved["single_protein_edges"],
        RESULTS_DIR / "drug_target_edges_approved.csv",
        ["molecule_chembl_id", "molecule_name", "gene_symbol", "target_chembl_id", "action_type", "mechanism_of_action"],
    )
    _write_csv(
        approved["multi_protein_edges"],
        RESULTS_DIR / "drug_target_edges_approved_multiprotein.csv",
        [
            "molecule_chembl_id", "molecule_name", "gene_symbol", "target_chembl_id",
            "action_type", "mechanism_of_action", "n_components_in_mechanism", "gene_symbol_in_biogrid",
        ],
    )
    _write_csv(
        approved["excluded"],
        RESULTS_DIR / "excluded_mechanisms_approved.csv",
        ["molecule_chembl_id", "target_chembl_id", "gene_symbol", "exclusion_reason"],
    )
    _write_csv(
        investigational["single_protein_edges"],
        RESULTS_DIR / "drug_target_edges_investigational.csv",
        ["molecule_chembl_id", "molecule_name", "gene_symbol", "target_chembl_id", "action_type", "mechanism_of_action"],
    )
    _write_csv(
        investigational["multi_protein_edges"],
        RESULTS_DIR / "drug_target_edges_investigational_multiprotein.csv",
        [
            "molecule_chembl_id", "molecule_name", "gene_symbol", "target_chembl_id",
            "action_type", "mechanism_of_action", "n_components_in_mechanism", "gene_symbol_in_biogrid",
        ],
    )
    _write_csv(
        investigational["excluded"],
        RESULTS_DIR / "excluded_mechanisms_investigational.csv",
        ["molecule_chembl_id", "target_chembl_id", "gene_symbol", "exclusion_reason"],
    )

    target_type_counts = Counter(t.get("target_type") for t in target_records)
    target_category_counts = Counter(c["category"] for c in target_classifications.values())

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
        "P2_investigational_with_no_determinable_phase": n_p2_unknown_phase,
        "population_split_note": (
            "P1 (approved) = reached max_phase_for_ind==4 for >=1 oncology indication. "
            "P2 (investigational) = every other P0 molecule, including those with no "
            "determinable phase (flagged, not dropped). P1 and P2 partition P0 exactly "
            "and are analyzed separately throughout RQ2, never pooled - see rq2/README.md."
        ),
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
    }

    audit_path = RESULTS_DIR / "mapping_audit.json"
    audit_path.write_text(json.dumps(audit, indent=2))
    print(f"\nWrote {audit_path} and the drug_target_edges_*.csv / excluded_mechanisms_*.csv files to {RESULTS_DIR}")


if __name__ == "__main__":
    main()
