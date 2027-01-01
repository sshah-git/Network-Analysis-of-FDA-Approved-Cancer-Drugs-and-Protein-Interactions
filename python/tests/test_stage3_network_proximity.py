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
    _bin_slot_table,
    _bootstrap_dc_for_multi_gene_pair,
    _bootstrap_distribution_for_bin_pair,
    _bootstrap_pvalues_for_variant,
    _closest_distance_all_pairs,
    _degree_bin,
    _draw_fresh_sample,
    _json_safe,
    _modularity_null,
    _seeded_double_edge_swap,
    _stable_seed,
    mixing_diagnostics,
    rewiring_similarity,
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


def test_draw_fresh_sample_gives_independent_draws_from_the_same_table():
    """Two consecutive _draw_fresh_sample calls against the SAME slot
    table, advancing the SAME rng, must not return identical arrays - the
    direct, lowest-level regression test for the dependence bug this
    revision fixes (an earlier implementation cached and returned the
    exact same drawn array for every call against a given bin)."""
    table = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0])
    rng = np.random.default_rng(0)
    sample_1 = _draw_fresh_sample(table, 500, rng)
    sample_2 = _draw_fresh_sample(table, 500, rng)
    assert not np.array_equal(sample_1, sample_2)


def test_bin_slot_table_is_deterministic_and_encodes_disconnected_as_inf():
    pooled = {(0, 0): Counter({2: 3, 3: 1, -1: 1})}
    table_a = _bin_slot_table(pooled, 0, 0)
    table_b = _bin_slot_table(pooled, 0, 0)
    assert sorted(table_a.tolist(), key=lambda x: (x == np.inf, x)) == sorted(
        table_b.tolist(), key=lambda x: (x == np.inf, x)
    )
    assert table_a.size == 5
    assert np.isinf(table_a).sum() == 1
    assert (table_a == 2).sum() == 3
    assert (table_a == 3).sum() == 1


def test_bootstrap_dc_for_multi_gene_pair_matches_exact_arithmetic_with_repeated_and_distinct_bins():
    """DRUG_A targets {Ga1, Ga2, Ga3}, DRUG_B targets {Gb1, Gb2}. Ga1 and Ga2
    share a degree bin with BOTH Gb1 and Gb2 (bin pair (0,2) used by FOUR
    distinct gene-pair terms - the "repeated degree-bin combination" case),
    while Ga3 sits in a different bin (5) paired with both B genes via bin
    pair (2,5) - a DISTINCT combination. Every bin's pooled distribution is
    a single-point (deterministic) Counter, so the exact Guney mean-of-
    minimums result is hand-computable with no sampling tolerance needed:

    min_a[Ga1] = min(3,3) = 3; min_a[Ga2] = min(3,3) = 3; min_a[Ga3] = min(10,10) = 10
    min_b[Gb1] = min(3,3,10) = 3; min_b[Gb2] = min(3,3,10) = 3
    d_c = (3+3+10 + 3+3) / (3+2) = 22/5 = 4.4
    """
    gene_bin_lookup = {"Ga1": 0, "Ga2": 0, "Ga3": 5, "Gb1": 2, "Gb2": 2}
    pooled_bin_freq = {
        (0, 2): Counter({3: 1}),
        (2, 5): Counter({10: 1}),
    }
    slot_cache: dict[tuple[int, int], np.ndarray | None] = {}

    def slot_table_for_bin(lo, hi):
        if (lo, hi) not in slot_cache:
            slot_cache[(lo, hi)] = _bin_slot_table(pooled_bin_freq, lo, hi)
        return slot_cache[(lo, hi)]

    rng = np.random.default_rng(0)
    boot_dc = _bootstrap_dc_for_multi_gene_pair(
        ["Ga1", "Ga2", "Ga3"], ["Gb1", "Gb2"], gene_bin_lookup, slot_table_for_bin, 100, rng
    )

    assert boot_dc.shape == (100,)
    assert np.allclose(boot_dc, 4.4)


def test_bootstrap_dc_for_multi_gene_pair_terms_are_independent_not_reused():
    """DRUG_A targets {G0, G1}, DRUG_B targets {G2}; G0, G1, and G2 are all
    in the SAME degree bin, whose pooled distribution is 50/50 between
    distance 1 and distance 2. Because |B|=1, min_a[G0] and min_a[G1] are
    exactly the (G0,G2) and (G1,G2) draws, and min_b[G2] = min of those two
    draws - so d_c = (dist(G0,G2) + dist(G1,G2) + min(dist(G0,G2),
    dist(G1,G2))) / 3, which takes value 1.0 (both draws=1, p=1/4),
    2.0 (both draws=2, p=1/4), or 4/3 (draws differ, p=1/2) IF AND ONLY IF
    the two terms are drawn independently. If a prior buggy implementation
    instead reused one cached draw for both terms (as if dist(G0,G2) and
    dist(G1,G2) were forced equal), d_c could ONLY ever be 1.0 or 2.0 - the
    4/3 outcome would never appear. This test fails under that bug and
    passes under the fix.
    """
    gene_bin_lookup = {"G0": 0, "G1": 0, "G2": 0}
    pooled_bin_freq = {(0, 0): Counter({1: 1, 2: 1})}
    slot_cache: dict[tuple[int, int], np.ndarray | None] = {}

    def slot_table_for_bin(lo, hi):
        if (lo, hi) not in slot_cache:
            slot_cache[(lo, hi)] = _bin_slot_table(pooled_bin_freq, lo, hi)
        return slot_cache[(lo, hi)]

    rng = np.random.default_rng(0)
    n = 400_000
    boot_dc = _bootstrap_dc_for_multi_gene_pair(["G0", "G1"], ["G2"], gene_bin_lookup, slot_table_for_bin, n, rng)

    frac_1 = np.isclose(boot_dc, 1.0).mean()
    frac_4_3 = np.isclose(boot_dc, 4 / 3).mean()
    frac_2 = np.isclose(boot_dc, 2.0).mean()

    assert abs(frac_1 - 0.25) < 0.02
    assert abs(frac_4_3 - 0.50) < 0.02  # this is exactly 0 under the reuse bug
    assert abs(frac_2 - 0.25) < 0.02
    assert np.isclose(frac_1 + frac_4_3 + frac_2, 1.0)


def test_json_safe_converts_non_finite_floats_to_none_and_preserves_structure():
    audit = {
        "a": float("inf"),
        "b": float("-inf"),
        "c": float("nan"),
        "d": 1.5,
        "e": None,
        "nested": {"x": [1.0, float("inf"), {"y": float("nan")}]},
        "s": "text",
        "n": 3,
    }
    safe = _json_safe(audit)
    assert safe["a"] is None
    assert safe["b"] is None
    assert safe["c"] is None
    assert safe["d"] == 1.5
    assert safe["e"] is None
    assert safe["nested"]["x"] == [1.0, None, {"y": None}]
    assert safe["s"] == "text"
    assert safe["n"] == 3

    import json
    json.dumps(safe)  # must not raise and must not embed bare Infinity/NaN tokens
    assert "Infinity" not in json.dumps(safe)
    assert "NaN" not in json.dumps(safe)


def test_mixing_diagnostics_reports_swap_counts_and_edge_overlap():
    g = ig.Graph.Ring(10)
    rng = np.random.default_rng(1)
    g2 = _seeded_double_edge_swap(g, g.ecount() * 5, rng)
    diag = mixing_diagnostics(g, g2)
    assert diag["n_swap_attempts"] == g.ecount() * 5
    assert 0 <= diag["swap_acceptance_rate"] <= 1
    assert diag["n_original_edges"] == g.ecount()
    assert 0 <= diag["n_edges_retained"] <= g.ecount()
    assert 0 <= diag["fraction_of_original_edges_replaced"] <= 1
    assert 0 <= diag["edge_set_jaccard_overlap"] <= 1


def test_rewiring_similarity_is_one_for_identical_graphs_and_in_range_for_independent_draws():
    g = ig.Graph.Ring(12)
    assert rewiring_similarity(g, g) == 1.0

    rng_a = np.random.default_rng(10)
    rng_b = np.random.default_rng(20)
    g_a = _seeded_double_edge_swap(g, g.ecount() * 5, rng_a)
    g_b = _seeded_double_edge_swap(g, g.ecount() * 5, rng_b)
    sim = rewiring_similarity(g_a, g_b)
    assert 0.0 <= sim <= 1.0
