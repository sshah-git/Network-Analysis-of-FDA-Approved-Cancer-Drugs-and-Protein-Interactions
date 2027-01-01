from __future__ import annotations

import igraph as ig
import pytest

from rq2.stage4_proximity_significance import (
    _apply_bh_fdr,
    _degree_bin,
    build_degree_bin_index,
    compute_significance_for_variant,
    sample_degree_matched_target_set,
    target_set_bin_counts,
)
from rq2.stage4_target_proximity import GeneGraphResolution


def _graph(vertex_names: list[str], edges: list[tuple[str, str]]) -> ig.Graph:
    g = ig.Graph()
    g.add_vertices(vertex_names)
    g.add_edges(edges)
    return g


def test_degree_bin_is_log2_floor_capped_at_14():
    assert _degree_bin(1) == 0
    assert _degree_bin(2) == 1
    assert _degree_bin(3) == 1
    assert _degree_bin(4) == 2
    assert _degree_bin(0) == 0  # treated as degree 1 (max(degree, 1))
    assert _degree_bin(2**20) == 14  # capped


def test_build_degree_bin_index_groups_by_degree():
    # Star: H connects to L1, L2, L3 (H degree 3, leaves degree 1).
    g = _graph(["H", "L1", "L2", "L3"], [("H", "L1"), ("H", "L2"), ("H", "L3")])
    index = build_degree_bin_index(g)
    assert set(index[0]) == {"L1", "L2", "L3"}  # degree 1 -> bin 0
    assert index[1] == ["H"]  # degree 3 -> bin 1


def test_target_set_bin_counts_counts_per_bin():
    degree_by_vertex = {"A": 1, "B": 1, "C": 3}
    counts = target_set_bin_counts({"A", "C"}, degree_by_vertex)
    assert counts == {0: 1, 1: 1}


def test_sample_degree_matched_target_set_preserves_size_and_bin_profile():
    bin_index = {0: ["A", "B", "C", "D"], 1: ["H"]}
    import numpy as np
    rng = np.random.default_rng(0)
    sampled = sample_degree_matched_target_set({0: 2, 1: 1}, bin_index, rng)
    assert len(sampled) == 3
    assert "H" in sampled  # the only bin-1 vertex, must always be chosen
    assert len(sampled & {"A", "B", "C", "D"}) == 2


def test_sample_degree_matched_target_set_raises_on_bin_shortfall():
    bin_index = {0: ["A"]}
    import numpy as np
    rng = np.random.default_rng(0)
    with pytest.raises(ValueError):
        sample_degree_matched_target_set({0: 2}, bin_index, rng)  # need 2, pool has 1


def test_compute_significance_excludes_genes_that_are_already_direct_targets():
    # Star graph where H's degree bin has only H in it (the real target),
    # so every degree-matched random draw is forced to pick H again -
    # the null distribution is then identical to the observed distances on
    # every single draw, giving a fully deterministic, checkable p-value.
    # GENE_H sits directly on the target vertex (observed_distance 0): testing
    # "closer than chance" for it would just ask how often a random draw
    # re-picks H itself, a trivial question - it must be excluded, not tested.
    g = _graph(["H", "L1", "L2", "L3"], [("H", "L1"), ("H", "L2"), ("H", "L3")])
    gene_resolution = {
        "GENE_H": GeneGraphResolution("in_graph", "H"),
        "GENE_L1": GeneGraphResolution("in_graph", "L1"),
        "GENE_L2": GeneGraphResolution("in_graph", "L2"),
    }
    gene_sets = {"test_set": {"GENE_H", "GENE_L1", "GENE_L2"}}

    gene_results, gene_set_results, meta = compute_significance_for_variant(
        g, gene_resolution, gene_sets, target_vertices={"H"}, n_draws=20, seed=0
    )

    assert "GENE_H" not in gene_results
    assert meta["n_genes_excluded_already_direct_target"] == 1
    assert meta["n_genes_tested"] == 2

    # Every draw's random target is H itself, so every remaining gene's null
    # distance always equals its true observed distance - "at least as
    # close" is true on every single draw, giving p = (1+20)/(20+1) = 1.0.
    assert gene_results["GENE_L1"].observed_distance == 1
    assert gene_results["GENE_L1"].p_value == 1.0
    assert gene_set_results["test_set"].p_value == 1.0
    # GENE_H is excluded from the gene-set median too, leaving only L1/L2.
    assert gene_set_results["test_set"].n_genes_with_observed_distance == 2


def test_compute_significance_excludes_genes_with_no_observed_distance():
    g = _graph(["H", "L1", "L2"], [("H", "L1"), ("H", "L2")])
    gene_resolution = {
        "GENE_L1": GeneGraphResolution("in_graph", "L1"),
        "GENE_GHOST": GeneGraphResolution("absent_from_graph", None),
    }
    gene_sets = {"test_set": {"GENE_L1", "GENE_GHOST"}}

    gene_results, gene_set_results, meta = compute_significance_for_variant(
        g, gene_resolution, gene_sets, target_vertices={"H"}, n_draws=10, seed=0
    )
    assert "GENE_GHOST" not in gene_results
    assert gene_set_results["test_set"].n_genes_with_observed_distance == 1
    assert meta["n_genes_tested"] == 1


def test_apply_bh_fdr_fills_every_q_value_and_matches_p_for_a_single_test():
    from rq2.stage4_proximity_significance import GeneSignificanceResult
    results = {"GENE_A": GeneSignificanceResult(
        gene="GENE_A", observed_distance=1, n_draws=10, n_null_unreachable=0,
        p_value=0.3, q_value_bh_fdr=None,
    )}
    _apply_bh_fdr(results)
    assert results["GENE_A"].q_value_bh_fdr == pytest.approx(0.3)


def test_apply_bh_fdr_on_empty_results_does_not_crash():
    _apply_bh_fdr({})
