"""Tests for cancer_network.communities' shared-target projection.

Run with: .venv/bin/python -m pytest tests/test_communities.py -v
"""
from __future__ import annotations

from cancer_network.communities import (
    build_drug_gene_pairs,
    detect_leiden,
    detect_louvain,
    isolate_count,
    project_drug_drug_graph,
    summarize_communities,
)


def test_project_drug_drug_graph_weights_by_shared_target_count():
    """Two drugs sharing 2 genes get edge weight 2; a drug with a unique
    target gets no edge to anyone."""
    pairs = [
        ("DRUG_A", "GENE1"),
        ("DRUG_A", "GENE2"),
        ("DRUG_B", "GENE1"),
        ("DRUG_B", "GENE2"),
        ("DRUG_C", "GENE3"),  # unique target - isolate
    ]
    g = project_drug_drug_graph(pairs)
    assert set(g.vs["name"]) == {"DRUG_A", "DRUG_B", "DRUG_C"}
    a, b = g.vs.find(name="DRUG_A").index, g.vs.find(name="DRUG_B").index
    eid = g.get_eid(a, b)
    assert g.es[eid]["weight"] == 2
    assert isolate_count(g) == 1


def test_build_drug_gene_pairs_deduplicates_across_row_lists():
    rows_a = [{"molecule_chembl_id": "M1", "gene_symbol": "G1"}]
    rows_b = [{"molecule_chembl_id": "M1", "gene_symbol": "G1"}, {"molecule_chembl_id": "M2", "gene_symbol": "G2"}]
    pairs = build_drug_gene_pairs(rows_a + rows_b)
    assert pairs == [("M1", "G1"), ("M2", "G2")]


def test_fully_disjoint_population_is_all_isolates():
    pairs = [("DRUG_A", "GENE1"), ("DRUG_B", "GENE2"), ("DRUG_C", "GENE3")]
    g = project_drug_drug_graph(pairs)
    assert g.ecount() == 0
    assert isolate_count(g) == 3


def _two_clique_graph():
    """Two 4-drug cliques (sharing a within-clique target), connected by one
    weak cross-clique edge - an unambiguous 2-community structure to check
    that community detection actually recovers, not just "runs"."""
    pairs = []
    for drug in ["A1", "A2", "A3", "A4"]:
        pairs.append((drug, "CLIQUE_A_GENE"))
    for drug in ["B1", "B2", "B3", "B4"]:
        pairs.append((drug, "CLIQUE_B_GENE"))
    pairs.append(("A1", "BRIDGE_GENE"))
    pairs.append(("B1", "BRIDGE_GENE"))
    return project_drug_drug_graph(pairs)


def test_leiden_is_reproducible_given_the_same_seed():
    g = _two_clique_graph()
    m1 = detect_leiden(g, seed=42).membership
    m2 = detect_leiden(g, seed=42).membership
    assert list(m1) == list(m2)


def test_louvain_is_reproducible_given_the_same_seed():
    g = _two_clique_graph()
    m1 = detect_louvain(g, seed=42).membership
    m2 = detect_louvain(g, seed=42).membership
    assert list(m1) == list(m2)


def test_community_detection_recovers_known_two_clique_structure():
    g = _two_clique_graph()
    leiden_membership = detect_leiden(g, seed=0).membership
    names = g.vs["name"]
    comm_of = dict(zip(names, leiden_membership))
    assert comm_of["A1"] == comm_of["A2"] == comm_of["A3"] == comm_of["A4"]
    assert comm_of["B1"] == comm_of["B2"] == comm_of["B3"] == comm_of["B4"]
    assert comm_of["A1"] != comm_of["B1"]


def test_summarize_communities_reports_size_distribution_and_shared_targets():
    g = _two_clique_graph()
    membership = detect_leiden(g, seed=0).membership
    pairs = [
        ("A1", "CLIQUE_A_GENE"), ("A2", "CLIQUE_A_GENE"), ("A3", "CLIQUE_A_GENE"), ("A4", "CLIQUE_A_GENE"),
        ("B1", "CLIQUE_B_GENE"), ("B2", "CLIQUE_B_GENE"), ("B3", "CLIQUE_B_GENE"), ("B4", "CLIQUE_B_GENE"),
        ("A1", "BRIDGE_GENE"), ("B1", "BRIDGE_GENE"),
    ]
    molecule_names = {d: d.lower() for d in ["A1", "A2", "A3", "A4", "B1", "B2", "B3", "B4"]}
    summary = summarize_communities(g, membership, pairs, molecule_names)

    assert summary["size_distribution"]["small_2_to_5"] >= 1
    # the two 4-drug cliques should each surface CLIQUE_A_GENE/CLIQUE_B_GENE
    # as a within-community shared target for all 4 of their members -
    # BRIDGE_GENE must NOT count for either community (only 1 drug per
    # community uses it, so it isn't shared WITHIN either community)
    shared_target_sets = [
        {a["gene_symbol"] for a in c["within_community_shared_targets"]}
        for c in summary["communities_size_2_or_more"]
    ]
    assert any("CLIQUE_A_GENE" in s for s in shared_target_sets)
    assert any("CLIQUE_B_GENE" in s for s in shared_target_sets)
    assert not any("BRIDGE_GENE" in s for s in shared_target_sets)
