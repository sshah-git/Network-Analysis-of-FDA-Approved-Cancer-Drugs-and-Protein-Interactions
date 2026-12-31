"""RQ2 Stage 2: shared-target drug-drug projection and community detection
("Approach A" in the approved RQ2 plan).

Scope: this builds a drug-drug graph where edge weight = number of directly
shared gene targets, then runs Louvain and Leiden community detection on it.
It does NOT touch network proximity (Approach B / Stage 3) at all - these
are two different, complementary questions (see rq2/README.md):
Approach A asks "do these drugs hit the exact same protein(s)", Approach B
asks "are these drugs' *different* targets close together in the PPI
network". Community co-membership here is evidence of shared-target overlap
only - NOT of shared mechanism of action, clinical synergy, therapeutic
equivalence, or clinical efficacy (two drugs can land in the same community
by sharing one minor target out of several, or be in different communities
while acting on proteins that sit right next to each other in the PPI
network - that's Approach B's question, not this one's).

Before projection, every variant collapses ChEMBL molecule records to their
PARENT active compound (cancer_network.chembl's own parent_molecule_chembl_id
field - e.g. OSIMERTINIB and OSIMERTINIB MESYLATE, or PEMETREXED and its
four salt/hydrate forms, collapse to one node) - see
rq2/README.md's "Parent-compound normalization" section for why: without
this, the same active drug recorded under multiple ChEMBL molecule IDs
inflates both a community's apparent drug count and its projection density.
This is applied AFTER any dominance-tier filtering (so exclusion still
operates at ChEMBL's recorded molecule-record granularity) and BEFORE the
drug-drug projection itself.

Five population variants are analyzed separately, per the agreed refinements
(never pooling approved/investigational; preserving multi-protein and
dominance-tier sensitivity analyses rather than silently dropping anything):

  1. approved_primary                        - P1b (single-protein), approved
  2. approved_sensitivity_multiprotein        - P1b + P1b-multi, approved
  3. investigational_primary_full             - P2b (single-protein), ALL of P2,
                                                 regardless of indication_dominance_tier
  4. investigational_sensitivity_excl_dominant_other
                                               - P2b, EXCLUDING molecules whose
                                                 indication_dominance_tier is
                                                 "non_oncology_indication_has_higher_phase"
                                                 (a more advanced non-oncology use
                                                 exists - their resolvable mechanism
                                                 more plausibly belongs elsewhere)
  5. investigational_sensitivity_multiprotein - P2b + P2b-multi, ALL of P2

(3) is the primary investigational analysis; (4) is a sensitivity check, not
a silent replacement - both are run and reported, per the explicit
instruction not to quietly remove molecules with a less-confident dominance
tier. Every drug in every variant keeps its mechanism_comment and
indication_dominance_tier in the output community-assignment table, per the
instruction not to treat P1/P4-approved status as proof that the recorded
mechanism explains the cancer indication (see rq2/README.md's Pilocarpine
discussion - the "approved" primary variant is no exception to this caution).

Run: `.venv/bin/python -m rq2.stage2_shared_target`
Writes rq2/results/stage2_communities_<variant>.csv and
rq2/results/stage2_audit.json.
"""
from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

from cancer_network.communities import (
    build_drug_gene_pairs,
    detect_leiden,
    detect_louvain,
    isolate_count,
    project_drug_drug_graph,
    summarize_communities,
)

RESULTS_DIR = Path(__file__).parent / "results"
SEEDS = [0, 1, 2, 3, 4]
EXCLUDED_DOMINANCE_TIER = "non_oncology_indication_has_higher_phase"


def _read_csv(path: Path) -> list[dict]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def _write_csv(rows: list[dict], path: Path, fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _collapse_edges_to_parent(rows: list[dict]) -> tuple[list[dict], dict[str, str]]:
    """Replace molecule_chembl_id with parent_molecule_chembl_id on every
    edge row (ChEMBL's own molecule-hierarchy field). Returns
    (collapsed_rows, id_to_name) - id_to_name prefers each row's recorded
    parent_molecule_name so a parent that was never itself independently in
    P0 still gets a usable display name."""
    collapsed = []
    id_to_name: dict[str, str] = {}
    for r in rows:
        parent_id = r.get("parent_molecule_chembl_id") or r["molecule_chembl_id"]
        parent_name = r.get("parent_molecule_name") or r.get("molecule_name")
        if parent_name:
            id_to_name.setdefault(parent_id, parent_name)
        new_row = dict(r)
        new_row["molecule_chembl_id"] = parent_id
        collapsed.append(new_row)
    return collapsed, id_to_name


def _collapse_dominance_by_parent(rows: list[dict], dominance_by_mol: dict[str, str]) -> dict[str, str]:
    """Per-parent indication_dominance_tier, built from the ORIGINAL
    (pre-collapse) molecule records' own tiers. If the salts/forms collapsing
    into one parent disagree on tier, report all distinct values joined by
    '; ' rather than silently picking one - disagreement here is itself
    worth seeing, not something to resolve quietly."""
    tiers_by_parent: dict[str, set[str]] = defaultdict(set)
    for r in rows:
        parent_id = r.get("parent_molecule_chembl_id") or r["molecule_chembl_id"]
        tier = dominance_by_mol.get(r["molecule_chembl_id"])
        if tier:
            tiers_by_parent[parent_id].add(tier)
    return {
        parent_id: (tiers.pop() if len(tiers) == 1 else "; ".join(sorted(tiers)))
        for parent_id, tiers in tiers_by_parent.items()
    }


def _pairwise_agreement(memberships: list[list[int]]) -> dict:
    """Average pairwise ARI/NMI across repeated runs on the SAME graph (same
    vertex order) - a stability check, not a biological claim."""
    aris, nmis = [], []
    for i in range(len(memberships)):
        for j in range(i + 1, len(memberships)):
            aris.append(adjusted_rand_score(memberships[i], memberships[j]))
            nmis.append(normalized_mutual_info_score(memberships[i], memberships[j]))
    return {
        "mean_ari": sum(aris) / len(aris) if aris else None,
        "min_ari": min(aris) if aris else None,
        "mean_nmi": sum(nmis) / len(nmis) if nmis else None,
        "min_nmi": min(nmis) if nmis else None,
        "n_pairs": len(aris),
    }


def analyze_population(
    variant_name: str,
    drug_gene_pairs: list[tuple[str, str]],
    dominance_by_mol: dict[str, str],
    molecule_names: dict[str, str | None],
) -> dict:
    g = project_drug_drug_graph(drug_gene_pairs)
    names = g.vs["name"]
    weights = g.es["weight"] if g.ecount() else []

    louvain_runs = [detect_louvain(g, seed) for seed in SEEDS]
    leiden_runs = [detect_leiden(g, seed) for seed in SEEDS]
    louvain_memberships = [list(c.membership) for c in louvain_runs]
    leiden_memberships = [list(c.membership) for c in leiden_runs]

    louvain_modularity = [g.modularity(m, weights=weights) for m in louvain_memberships]
    leiden_modularity = [g.modularity(m, weights=weights) for m in leiden_memberships]

    rows = []
    for idx, drug_id in enumerate(names):
        rows.append(
            {
                "molecule_chembl_id": drug_id,
                "molecule_name": molecule_names.get(drug_id),
                "degree_in_projection": g.degree(idx),
                "louvain_community_seed0": louvain_memberships[0][idx],
                "leiden_community_seed0": leiden_memberships[0][idx],
                "indication_dominance_tier": dominance_by_mol.get(drug_id),
            }
        )
    _write_csv(
        rows,
        RESULTS_DIR / f"stage2_communities_{variant_name}.csv",
        [
            "molecule_chembl_id", "molecule_name", "degree_in_projection",
            "louvain_community_seed0", "leiden_community_seed0", "indication_dominance_tier",
        ],
    )

    # Community-size and within-community-shared-target summary, computed on
    # the Leiden seed=0 partition - Leiden is used here (rather than Louvain,
    # or some combination) because it's the one with igraph's own
    # well-connectedness guarantee, consistent with why it's cited as the
    # more defensible default throughout rq2/README.md. A shared target is
    # reported per the within-community definition in
    # cancer_network.communities.summarize_communities's docstring - it is
    # NOT claimed as the complete explanation for why every member landed in
    # this community.
    summary = summarize_communities(g, leiden_memberships[0], drug_gene_pairs, molecule_names)
    summary_rows = []
    for c in summary["communities_size_2_or_more"]:
        targets = c["within_community_shared_targets"]
        summary_rows.append(
            {
                "community_id": c["community_id"],
                "size": c["size"],
                "top_shared_target": targets[0]["gene_symbol"] if targets else None,
                "top_shared_target_n_drugs": targets[0]["n_drugs_sharing_it"] if targets else None,
                "all_within_community_shared_targets": "; ".join(
                    f'{a["gene_symbol"]}:{a["n_drugs_sharing_it"]}' for a in targets
                ),
                "member_molecule_ids": "; ".join(c["members"]),
                "member_molecule_names": "; ".join(n or "" for n in c["member_names"]),
            }
        )
    _write_csv(
        summary_rows,
        RESULTS_DIR / f"stage2_community_summary_{variant_name}.csv",
        [
            "community_id", "size", "top_shared_target", "top_shared_target_n_drugs",
            "all_within_community_shared_targets", "member_molecule_ids", "member_molecule_names",
        ],
    )

    return {
        "n_drugs": g.vcount(),
        "n_projection_edges": g.ecount(),
        "n_isolates": isolate_count(g),
        "louvain_n_communities_per_seed": [len(set(m)) for m in louvain_memberships],
        "leiden_n_communities_per_seed": [len(set(m)) for m in leiden_memberships],
        "louvain_modularity_per_seed": louvain_modularity,
        "leiden_modularity_per_seed": leiden_modularity,
        "leiden_seed0_community_size_distribution": summary["size_distribution"],
        "leiden_seed0_largest_communities": [
            {
                "community_id": c["community_id"],
                "size": c["size"],
                "within_community_shared_targets": c["within_community_shared_targets"][:5],
            }
            for c in summary["communities_size_2_or_more"][:10]
        ],
        "louvain_stability_across_seeds": _pairwise_agreement(louvain_memberships),
        "leiden_stability_across_seeds": _pairwise_agreement(leiden_memberships),
        "louvain_vs_leiden_agreement_seed0": {
            "ari": adjusted_rand_score(louvain_memberships[0], leiden_memberships[0]),
            "nmi": normalized_mutual_info_score(louvain_memberships[0], leiden_memberships[0]),
        },
    }


def build_variants() -> tuple[
    dict[str, list[tuple[str, str]]], dict[str, dict[str, str]], dict[str, str | None], dict[str, dict],
    int, int,
]:
    """Load Stage 1's edge tables and build the 5 parent-collapsed population
    variants described in the module docstring. Returns (variants,
    dominance_by_parent_per_variant, molecule_names, parent_collapse_stats).

    Factored out of main() so Stage 3 (rq2.stage3_network_proximity) can
    analyze the exact same populations/graphs Stage 2 does, rather than
    re-deriving them independently and risking the two stages silently
    drifting apart."""
    approved_single = _read_csv(RESULTS_DIR / "drug_target_edges_approved.csv")
    approved_multi = _read_csv(RESULTS_DIR / "drug_target_edges_approved_multiprotein.csv")
    investigational_single = _read_csv(RESULTS_DIR / "drug_target_edges_investigational.csv")
    investigational_multi = _read_csv(RESULTS_DIR / "drug_target_edges_investigational_multiprotein.csv")
    dominance_rows = _read_csv(RESULTS_DIR / "molecule_indication_dominance.csv")

    dominance_by_mol = {r["molecule_chembl_id"]: r["indication_dominance_tier"] for r in dominance_rows}
    molecule_names: dict[str, str | None] = {}
    for rows in (approved_single, approved_multi, investigational_single, investigational_multi):
        for r in rows:
            molecule_names.setdefault(r["molecule_chembl_id"], r.get("molecule_name"))

    excluded_mols = {
        mol_id for mol_id, tier in dominance_by_mol.items() if tier == EXCLUDED_DOMINANCE_TIER
    }
    investigational_p2b_mols = {r["molecule_chembl_id"] for r in investigational_single}
    excluded_from_p2b = excluded_mols & investigational_p2b_mols
    print(f"Investigational molecules with tier={EXCLUDED_DOMINANCE_TIER} in all of P2: {len(excluded_mols)}; "
          f"of those, {len(excluded_from_p2b)} are actually in the P2b single-protein primary edge population "
          f"and therefore excluded from the sensitivity variant below.")

    variant_rows = {
        "approved_primary": approved_single,
        "approved_sensitivity_multiprotein": approved_single + approved_multi,
        "investigational_primary_full": investigational_single,
        "investigational_sensitivity_excl_dominant_other": [
            r for r in investigational_single if r["molecule_chembl_id"] not in excluded_mols
        ],
        "investigational_sensitivity_multiprotein": investigational_single + investigational_multi,
    }

    # Collapse every variant to parent-compound identity (see module
    # docstring and rq2/README.md's "Parent-compound normalization" section)
    # AFTER any dominance-tier filtering above, so exclusion still operates
    # at ChEMBL's recorded molecule-record granularity.
    variants: dict[str, list[tuple[str, str]]] = {}
    dominance_by_parent_per_variant: dict[str, dict[str, str]] = {}
    parent_collapse_stats: dict[str, dict] = {}
    for variant_name, rows in variant_rows.items():
        n_records_before = len({r["molecule_chembl_id"] for r in rows})
        collapsed_rows, parent_names = _collapse_edges_to_parent(rows)
        for parent_id, name in parent_names.items():
            molecule_names.setdefault(parent_id, name)
        n_parents_after = len({r["molecule_chembl_id"] for r in collapsed_rows})
        parent_collapse_stats[variant_name] = {
            "n_distinct_molecule_records_before_collapse": n_records_before,
            "n_distinct_parent_compounds_after_collapse": n_parents_after,
        }
        variants[variant_name] = build_drug_gene_pairs(collapsed_rows)
        dominance_by_parent_per_variant[variant_name] = _collapse_dominance_by_parent(rows, dominance_by_mol)
        print(f"  {variant_name}: {n_records_before} molecule records -> {n_parents_after} parent compounds")

    # Integrity assertion (defense in depth on top of Stage 1's own check in
    # rq2.build_population.main): the approved and investigational PRIMARY
    # populations must never share a parent compound. This used to fail for
    # 10 parent compounds before Stage 1's parent-level approval
    # reclassification fix (see rq2/README.md's "Parent-level approval
    # reclassification" section) - asserted here too, on Stage 2's own
    # parent-collapsed node sets, rather than only trusted from Stage 1.
    approved_parents = {parent_id for parent_id, _ in variants["approved_primary"]}
    investigational_parents = {parent_id for parent_id, _ in variants["investigational_primary_full"]}
    overlap = approved_parents & investigational_parents
    assert not overlap, (
        f"approved_primary and investigational_primary_full share parent compound(s): {sorted(overlap)}"
    )

    return (
        variants, dominance_by_parent_per_variant, molecule_names, parent_collapse_stats,
        len(excluded_mols), len(excluded_from_p2b),
    )


def main() -> None:
    (
        variants, dominance_by_parent_per_variant, molecule_names, parent_collapse_stats,
        n_excluded_mols, n_excluded_from_p2b,
    ) = build_variants()

    audit: dict = {
        "caveat": (
            "Community co-membership in these results reflects shared-target overlap ONLY. "
            "It is NOT evidence of shared mechanism of action, clinical synergy, therapeutic "
            "equivalence, or clinical efficacy - two drugs can co-occur in a community by "
            "sharing one minor target among several, while two drugs with zero shared targets "
            "whose proteins sit adjacent in the PPI network (Approach B / Stage 3, not run "
            "here) are not distinguished from truly unrelated drugs by this analysis at all. "
            "P1 (approved)/phase-4 status is also NOT treated as proof that a molecule's "
            "recorded mechanism explains its cancer indication - every row below carries its "
            "indication_dominance_tier so this is visible, not assumed away (see "
            "rq2/README.md's Pilocarpine discussion)."
        ),
        "excluded_dominance_tier_for_sensitivity_variant": EXCLUDED_DOMINANCE_TIER,
        "n_investigational_molecules_with_tier_in_all_of_P2": n_excluded_mols,
        "n_investigational_molecules_excluded_from_P2b_sensitivity_variant": n_excluded_from_p2b,
        "seeds_used": SEEDS,
        "parent_compound_collapse_note": (
            "Every variant is collapsed to parent-compound identity (ChEMBL's own "
            "parent_molecule_chembl_id) before projection - e.g. OSIMERTINIB and OSIMERTINIB "
            "MESYLATE, or PEMETREXED and its salt/hydrate forms, become one node. See "
            "rq2/README.md's 'Parent-compound normalization' section."
        ),
        "approved_investigational_primary_mutual_exclusivity_note": (
            "approved_primary and investigational_primary_full are asserted (in build_variants, "
            "which raises if this ever fails) to share zero parent compounds - see "
            "rq2/build_population.py's parent-level approval reclassification "
            "(rq2/README.md's 'Parent-level approval reclassification' section), which fixed 10 "
            "parent compounds that used to violate this before P1/P2 was classified at the "
            "parent-compound level."
        ),
        "variants": {},
    }

    for variant_name, pairs in variants.items():
        print(f"Analyzing {variant_name} ({len(pairs)} drug-gene pairs)...")
        result = analyze_population(variant_name, pairs, dominance_by_parent_per_variant[variant_name], molecule_names)
        result["parent_compound_collapse"] = parent_collapse_stats[variant_name]
        audit["variants"][variant_name] = result

    audit_path = RESULTS_DIR / "stage2_audit.json"
    audit_path.write_text(json.dumps(audit, indent=2))
    print(f"\nWrote {audit_path} and stage2_communities_<variant>.csv files to {RESULTS_DIR}")


if __name__ == "__main__":
    main()
