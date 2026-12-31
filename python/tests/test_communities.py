"""Tests for cancer_network.communities' shared-target projection.

Run with: .venv/bin/python -m pytest tests/test_communities.py -v
"""
from __future__ import annotations

from cancer_network.communities import build_drug_gene_pairs, isolate_count, project_drug_drug_graph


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
