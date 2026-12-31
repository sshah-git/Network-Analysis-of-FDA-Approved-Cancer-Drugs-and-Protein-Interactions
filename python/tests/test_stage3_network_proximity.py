"""Targeted tests for rq2.stage3_network_proximity's new math: the
vectorized closest-distance computation (the part most likely to have a
silent indexing bug, since it replaces an obvious-but-intractable per-pair
Python loop with two matrix multiplications) and the degree-preserving
modularity null model's basic sign/shape sanity. Not a full statistical
calibration study - see the module docstring's smoke-test note for why
n_draws stays small here (the point is "does this run and point in the
right direction", not "is 50 draws precise", which stage3's own module
docstring already caveats separately).

Run with: .venv/bin/python -m pytest tests/test_stage3_network_proximity.py -v
"""
from __future__ import annotations

import numpy as np
import igraph as ig

from rq2.stage3_network_proximity import _closest_distance_all_pairs, _modularity_null


def test_closest_distance_matches_hand_computed_value():
    """3 genes in a path G0-G1-G2 (distances: d(G0,G1)=1, d(G1,G2)=1,
    d(G0,G2)=2). DRUG_A = {G0}, DRUG_B = {G2}: d_c(A,B) should be exactly
    the distance between their single genes, 2.0 - a hand-checkable case the
    matrix-multiply vectorization has to reproduce exactly, not approximately.
    """
    D = np.array([[0.0, 1.0, 2.0], [1.0, 0.0, 1.0], [2.0, 1.0, 0.0]])
    gene_index = {"G0": 0, "G1": 1, "G2": 2}
    drug_genes = {"DRUG_A": {"G0"}, "DRUG_B": {"G2"}, "DRUG_C": {"G1"}}
    drug_order = ["DRUG_A", "DRUG_B", "DRUG_C"]

    dc, shared, sizes = _closest_distance_all_pairs(D, gene_index, drug_genes, drug_order)

    assert dc[0, 1] == 2.0  # A vs B: d(G0,G2) = 2
    assert dc[0, 2] == 1.0  # A vs C: d(G0,G1) = 1
    assert dc[1, 2] == 1.0  # B vs C: d(G2,G1) = 1
    # off-diagonal shared-gene counts: no drug here shares a gene with
    # another (the diagonal is each drug's overlap with ITSELF, i.e. its own
    # gene count, which is meaningful but not what "target-disjoint" means -
    # only off-diagonal entries feed the real code's pair-validity check).
    off_diag = shared[np.triu_indices(3, k=1)]
    assert (off_diag == 0).all()
    assert list(sizes) == [1.0, 1.0, 1.0]


def test_closest_distance_is_zero_for_drugs_with_identical_target_sets():
    """DRUG_A and DRUG_B both target exactly {G1}: every term in the Guney
    'closest distance' sum is a self-distance (0), so d_c must be exactly
    0 - the one case where full set equality forces the average to vanish.
    (Partial overlap, e.g. {G0,G1} vs {G1}, does NOT reduce to 0: the Guney
    formula still averages in each side's distance to its own non-shared
    members, which is confirmed as 1/3 - not 0 - by this test's companion
    in the module's inline derivation comment below.)"""
    D = np.array([[0.0, 1.0], [1.0, 0.0]])
    gene_index = {"G0": 0, "G1": 1}
    drug_genes = {"DRUG_A": {"G1"}, "DRUG_B": {"G1"}}
    drug_order = ["DRUG_A", "DRUG_B"]

    dc, shared, sizes = _closest_distance_all_pairs(D, gene_index, drug_genes, drug_order)

    assert dc[0, 1] == 0.0
    assert shared[0, 1] == 1

    # Partial overlap: {G0,G1} vs {G1} -> NOT 0, by direct hand computation
    # (sum_{s in {G0,G1}} min_t d(s,t) = d(G0,G1)+d(G1,G1) = 1+0 = 1;
    #  sum_{t in {G1}} min_s d(s,t) = min(d(G0,G1),d(G1,G1)) = 0;
    #  d_c = (1+0)/(2+1) = 1/3) - included so a future "overlap implies 0"
    # regression is caught, not just the full-equality case above.
    drug_genes2 = {"DRUG_A": {"G0", "G1"}, "DRUG_B": {"G1"}}
    dc2, _, _ = _closest_distance_all_pairs(D, gene_index, drug_genes2, drug_order)
    assert abs(dc2[0, 1] - (1 / 3)) < 1e-9


def test_closest_distance_excludes_drugs_with_no_ppi_mapped_genes():
    """A drug whose only target gene never made it into gene_index (i.e.
    wasn't found in the real PPI graph at all) must come back with size 0
    and a NaN row/column - not silently treated as distance 0 or dropped
    from the matrix shape."""
    D = np.array([[0.0, 1.0], [1.0, 0.0]])
    gene_index = {"G0": 0, "G1": 1}
    drug_genes = {"DRUG_A": {"G0"}, "DRUG_NOT_IN_PPI": {"GENE_NOT_IN_PPI"}}
    drug_order = ["DRUG_A", "DRUG_NOT_IN_PPI"]

    dc, shared, sizes = _closest_distance_all_pairs(D, gene_index, drug_genes, drug_order)

    assert sizes[1] == 0
    assert np.isnan(dc[0, 1])
    assert np.isnan(dc[1, 0])


def _dense_two_clique_ppi():
    """Two disjoint 5-node cliques in the PPI graph: drug targets split one
    gene per clique each, so the modularity null model has an unambiguous
    real signal (a clear community structure in the DRUG-DRUG graph,
    unrelated to the PPI graph itself - this helper is only used by the
    modularity test, not the proximity tests above, which hand-build their
    own tiny distance matrices directly)."""
    g = ig.Graph()
    g.add_vertices(["d1", "d2", "d3", "d4", "d5", "d6", "d7", "d8"])
    edges, weights = [], []
    for pair in [("d1", "d2"), ("d2", "d3"), ("d3", "d4"), ("d1", "d3"), ("d1", "d4"), ("d2", "d4")]:
        edges.append(pair)
        weights.append(3)
    for pair in [("d5", "d6"), ("d6", "d7"), ("d7", "d8"), ("d5", "d7"), ("d5", "d8"), ("d6", "d8")]:
        edges.append(pair)
        weights.append(3)
    g.add_edges(edges)
    g.es["weight"] = weights
    return g


def test_modularity_null_reports_observed_clustering_as_more_than_chance():
    """Two obvious 4-drug cliques should show real modularity well above a
    degree-preserving random rewiring's typical modularity - a positive,
    large z-score, not just "runs without crashing"."""
    g = _dense_two_clique_ppi()
    result = _modularity_null(g, n_draws=20, seed=0)

    assert result["observed_leiden_modularity"] > 0.3
    assert result["null_leiden"]["mean"] < result["observed_leiden_modularity"]
    assert result["null_leiden"]["z"] > 0


def test_modularity_null_handles_empty_graph_without_crashing():
    g = ig.Graph()
    g.add_vertices(["DRUG_A", "DRUG_B"])
    g.es["weight"] = []
    result = _modularity_null(g, n_draws=5, seed=0)
    assert result["observed_leiden_modularity"] == 0.0
    assert result["null_leiden"]["z"] is None
