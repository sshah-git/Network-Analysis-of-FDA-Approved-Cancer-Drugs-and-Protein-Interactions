"""Targeted tests for rq2.stage3_network_proximity's math: the vectorized
closest-distance computation (the part most likely to have a silent
indexing bug, since it replaces an obvious-but-intractable per-pair Python
loop with two matrix multiplications), the degree-preserving modularity
null model's basic sign/shape sanity, the custom seeded double-edge-swap
rewiring (replacing igraph.Graph.rewire(), which was found to silently
ignore any configured seed for this project's real graphs - see the module
docstring), and the degree-bin pooled bootstrap p-value calibration that
replaced the normal-approximation significance call. Not a full statistical
calibration study by itself - the investigation behind this design (the
null-distance discreteness finding, the degree-bin-pooling resolution
check) is documented in rq2/README.md, not reproduced as a test; these
tests check the MECHANICS (degree sequence preserved, reproducible under a
seed, hand-checkable p-value arithmetic), not a live statistical claim.

Run with: .venv/bin/python -m pytest tests/test_stage3_network_proximity.py -v
"""
from __future__ import annotations

from collections import Counter

import numpy as np
import igraph as ig

from rq2.stage3_network_proximity import (
    _bootstrap_distribution_for_bin_pair,
    _bootstrap_pvalues_for_variant,
    _closest_distance_all_pairs,
    _degree_bin,
    _modularity_null,
    _seeded_double_edge_swap,
    _stable_seed,
)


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


def _hub_and_regular_graph(n=200, seed=0):
    """A graph with a clear degree-heterogeneous (hub-containing) structure
    - this is specifically the kind of graph where igraph's own
    Graph.rewire() was found to silently bypass any configured seed (see
    module docstring); the custom replacement is tested directly against
    it, not just against a toy uniform-degree graph."""
    return ig.Graph.Barabasi(n=n, m=3, directed=False)


def test_seeded_double_edge_swap_preserves_degree_sequence_and_simplicity():
    g = _hub_and_regular_graph()
    rng = np.random.default_rng(42)
    g2 = _seeded_double_edge_swap(g, n_trials=g.ecount(), rng=rng)

    assert sorted(g.degree()) == sorted(g2.degree())
    assert g2.is_simple()
    assert g2.ecount() == g.ecount()


def test_seeded_double_edge_swap_is_reproducible_and_seed_sensitive():
    g = _hub_and_regular_graph()

    g_a = _seeded_double_edge_swap(g, n_trials=g.ecount(), rng=np.random.default_rng(1))
    g_b = _seeded_double_edge_swap(g, n_trials=g.ecount(), rng=np.random.default_rng(1))
    g_c = _seeded_double_edge_swap(g, n_trials=g.ecount(), rng=np.random.default_rng(2))

    edges_a = sorted(tuple(sorted(e)) for e in g_a.get_edgelist())
    edges_b = sorted(tuple(sorted(e)) for e in g_b.get_edgelist())
    edges_c = sorted(tuple(sorted(e)) for e in g_c.get_edgelist())

    assert edges_a == edges_b  # same seed -> identical rewired graph
    assert edges_a != edges_c  # different seed -> different rewired graph


def test_degree_bin_is_monotone_and_floors_at_zero():
    assert _degree_bin(0) == 0
    assert _degree_bin(1) == 0
    assert _degree_bin(2) == 1
    assert _degree_bin(3) == 1
    assert _degree_bin(4) == 2
    assert _degree_bin(1000) > _degree_bin(10)


def test_stable_seed_is_deterministic_across_calls_and_varies_with_input():
    """_stable_seed exists specifically because plain Python hash() on a
    tuple containing a string is NOT reproducible across process runs
    unless PYTHONHASHSEED is fixed - this checks it behaves like a real
    deterministic seed function instead."""
    a1 = _stable_seed(0, 5, "leiden")
    a2 = _stable_seed(0, 5, "leiden")
    b = _stable_seed(0, 5, "louvain")
    assert a1 == a2
    assert a1 != b
    assert isinstance(a1, int)


def test_bootstrap_distribution_for_bin_pair_matches_pooled_empirical_frequencies():
    """A pooled bin with a known, hand-specified frequency table (80% mass
    at distance 2, 20% at distance 3) should resample close to those
    proportions with enough draws - a direct check that resampling respects
    the pooled empirical distribution, not a placeholder shape, and that
    the disconnected sentinel (-1) becomes np.inf, not 0 or NaN (the exact
    bug this revision fixes relative to the old nan_to_num(posinf=0.0)
    code)."""
    pooled = {(0, 0): Counter({2: 800, 3: 200, -1: 50})}
    rng = np.random.default_rng(0)
    sample = _bootstrap_distribution_for_bin_pair(pooled, 0, 0, n_samples=100_000, rng=rng)

    assert sample.size == 100_000
    frac_inf = np.isinf(sample).mean()
    frac_2 = (sample == 2).mean()
    frac_3 = (sample == 3).mean()
    total = 800 + 200 + 50
    assert abs(frac_inf - 50 / total) < 0.01
    assert abs(frac_2 - 800 / total) < 0.01
    assert abs(frac_3 - 200 / total) < 0.01


def test_bootstrap_pvalues_singleton_pair_matches_analytic_tail_probability():
    """DRUG_A targets G0, DRUG_B targets G1, both genes in the same degree
    bin. The pooled null for that bin is hand-specified: P(dist=1)=0.1,
    P(dist=2)=0.6, P(dist=3)=0.3. With a real observed distance of 1 (the
    smallest support value), the one-sided empirical p-value
    (P(null <= real)) should converge to 0.1 - a hand-checkable number the
    searchsorted-based grouped bootstrap has to reproduce, not just "some
    number between 0 and 1"."""
    drug_genes = {"DRUG_A": {"G0"}, "DRUG_B": {"G1"}}
    drug_order = ["DRUG_A", "DRUG_B"]
    dc_real = np.array([[np.nan, 1.0], [1.0, np.nan]])
    sizes = np.array([1.0, 1.0])
    gene_bin_lookup = {"G0": 0, "G1": 0}
    pooled_bin_freq = {(0, 0): Counter({1: 1000, 2: 6000, 3: 3000})}
    pairs_i, pairs_j = np.array([0]), np.array([1])

    p_values, at_floor, resolution_floor = _bootstrap_pvalues_for_variant(
        drug_genes, drug_order, dc_real, sizes, gene_bin_lookup, pooled_bin_freq,
        pairs_i, pairs_j, n_bootstrap=200_000, n_bootstrap_multi_gene=20_000, seed=0,
    )

    assert not at_floor[0]
    assert abs(p_values[0] - 0.1) < 0.01
    assert resolution_floor[0] == 1.0 / 200_001


def test_bootstrap_pvalues_multi_gene_pair_runs_and_produces_a_valid_pvalue():
    """DRUG_A targets {G0, G1}, DRUG_B targets {G2} - exercises the
    multi-gene fallback path (shared bin-sample cache + per-pair
    min-of-distances recombination), not just the singleton fast path.
    Only checks the result is a well-formed probability in (0, 1] at the
    multi-gene resolution floor, consistent with this module's existing
    "runs and points the right direction" standard for compute-heavy
    pieces (see module docstring)."""
    drug_genes = {"DRUG_A": {"G0", "G1"}, "DRUG_B": {"G2"}}
    drug_order = ["DRUG_A", "DRUG_B"]
    dc_real = np.array([[np.nan, 1.5], [1.5, np.nan]])
    sizes = np.array([2.0, 1.0])
    gene_bin_lookup = {"G0": 0, "G1": 0, "G2": 0}
    pooled_bin_freq = {(0, 0): Counter({1: 100, 2: 700, 3: 200})}
    pairs_i, pairs_j = np.array([0]), np.array([1])

    p_values, at_floor, resolution_floor = _bootstrap_pvalues_for_variant(
        drug_genes, drug_order, dc_real, sizes, gene_bin_lookup, pooled_bin_freq,
        pairs_i, pairs_j, n_bootstrap=20_000, n_bootstrap_multi_gene=5_000, seed=0,
    )

    assert 0 < p_values[0] <= 1.0
    assert resolution_floor[0] == 1.0 / 5_001
