from __future__ import annotations

import igraph as ig

from cancer_network.hgnc import HgncTables
from rq2.stage4_target_proximity import (
    GeneGraphResolution,
    build_canonical_vertex_index,
    classify_hop_distance,
    compute_proximity,
    nearest_target_distance_by_vertex,
    resolve_genes_to_graph_vertices,
    resolve_target_symbols_to_graph_vertices,
)


def _tables(**overrides) -> HgncTables:
    base = dict(
        symbol_to_id={},
        id_to_symbol={},
        alias_to_ids={},
        prev_to_ids={},
        id_to_entrez={},
        id_to_ensembl={},
        n_approved_genes=0,
    )
    base.update(overrides)
    return HgncTables(**base)


def _graph(vertex_names: list[str], edges: list[tuple[str, str]]) -> ig.Graph:
    g = ig.Graph()
    g.add_vertices(vertex_names)
    g.add_edges(edges)
    return g


def test_classify_hop_distance_buckets():
    assert classify_hop_distance(0) == "direct"
    assert classify_hop_distance(1) == "one_hop"
    assert classify_hop_distance(2) == "two_hop"
    assert classify_hop_distance(3) == "three_hop"
    assert classify_hop_distance(4) == "four_plus_hop"
    assert classify_hop_distance(9) == "four_plus_hop"
    assert classify_hop_distance(None) == "unreachable_different_component"


def test_nearest_target_distance_by_vertex_on_a_chain():
    # A - B - C - D - E, target is A: B is 1 hop, C is 2, D is 3, E is 4.
    g = _graph(["A", "B", "C", "D", "E"], [("A", "B"), ("B", "C"), ("C", "D"), ("D", "E")])
    dist = nearest_target_distance_by_vertex(g, {"A"})
    assert dist == {"A": 0, "B": 1, "C": 2, "D": 3, "E": 4}


def test_nearest_target_distance_by_vertex_takes_the_minimum_over_multiple_targets():
    # A - B - C - D - E, targets are A and E: C is equidistant (2) from both.
    g = _graph(["A", "B", "C", "D", "E"], [("A", "B"), ("B", "C"), ("C", "D"), ("D", "E")])
    dist = nearest_target_distance_by_vertex(g, {"A", "E"})
    assert dist == {"A": 0, "B": 1, "C": 2, "D": 1, "E": 0}


def test_nearest_target_distance_by_vertex_reports_none_for_different_component():
    # Two disconnected components: {A, B} and {C, D}. Target is A.
    g = _graph(["A", "B", "C", "D"], [("A", "B"), ("C", "D")])
    dist = nearest_target_distance_by_vertex(g, {"A"})
    assert dist["A"] == 0
    assert dist["B"] == 1
    assert dist["C"] is None
    assert dist["D"] is None


def test_build_canonical_vertex_index_maps_hgnc_id_to_its_one_vertex():
    t = _tables(symbol_to_id={"TP53": "HGNC:1"}, id_to_symbol={"HGNC:1": "TP53"})
    g = _graph(["TP53", "EGFR"], [])
    index = build_canonical_vertex_index(g, t)
    assert index == {"HGNC:1": "TP53"}


def test_resolve_genes_to_graph_vertices_classifies_each_status():
    t = _tables(
        symbol_to_id={"KMT2A": "HGNC:1"},
        id_to_symbol={"HGNC:1": "KMT2A", "HGNC:2": "GHOST"},
        alias_to_ids={"Q": frozenset({"HGNC:1", "HGNC:2"})},
    )
    canonical_vertex_by_hgnc_id = {"HGNC:1": "KMT2A"}  # HGNC:2 has no graph vertex
    resolution = resolve_genes_to_graph_vertices(
        {"KMT2A", "GHOST_SYMBOL_NOT_IN_HGNC", "Q"}, t, canonical_vertex_by_hgnc_id
    )
    assert resolution["KMT2A"] == GeneGraphResolution("in_graph", "KMT2A")
    assert resolution["GHOST_SYMBOL_NOT_IN_HGNC"] == GeneGraphResolution("undetermined_identity", None)
    assert resolution["Q"] == GeneGraphResolution("undetermined_identity", None)


def test_resolve_genes_to_graph_vertices_reports_absent_from_graph_distinct_from_undetermined():
    t = _tables(symbol_to_id={"GHOST": "HGNC:2"}, id_to_symbol={"HGNC:2": "GHOST"})
    canonical_vertex_by_hgnc_id: dict[str, str] = {}  # GHOST's HGNC ID has no graph vertex
    resolution = resolve_genes_to_graph_vertices({"GHOST"}, t, canonical_vertex_by_hgnc_id)
    assert resolution["GHOST"] == GeneGraphResolution("absent_from_graph", None)


def test_resolve_target_symbols_to_graph_vertices_resolves_via_alias():
    t = _tables(
        symbol_to_id={"KMT2A": "HGNC:7132"},
        id_to_symbol={"HGNC:7132": "KMT2A"},
        alias_to_ids={"ALL1": frozenset({"HGNC:7132"})},
    )
    canonical_vertex_by_hgnc_id = {"HGNC:7132": "KMT2A"}
    vertices = resolve_target_symbols_to_graph_vertices({"ALL1"}, t, canonical_vertex_by_hgnc_id)
    assert vertices == {"KMT2A"}


def test_compute_proximity_full_pipeline_buckets_every_gene_correctly():
    # Graph: TARGET - B - C - D, plus GHOST (absent) and Q (undetermined).
    t = _tables(
        symbol_to_id={"TARGET": "HGNC:1", "B": "HGNC:2", "C": "HGNC:3", "D": "HGNC:4"},
        id_to_symbol={"HGNC:1": "TARGET", "HGNC:2": "B", "HGNC:3": "C", "HGNC:4": "D"},
    )
    g = _graph(["TARGET", "B", "C", "D"], [("TARGET", "B"), ("B", "C"), ("C", "D")])
    canonical_vertex_by_hgnc_id = build_canonical_vertex_index(g, t)
    gene_set = {"TARGET", "B", "C", "D", "GHOST", "Q"}

    # GHOST resolves in HGNC but has no graph vertex; Q is ambiguous.
    gene_resolution = resolve_genes_to_graph_vertices(gene_set, t, canonical_vertex_by_hgnc_id)
    gene_resolution["GHOST"] = GeneGraphResolution("absent_from_graph", None)
    gene_resolution["Q"] = GeneGraphResolution("undetermined_identity", None)

    vertex_distance = nearest_target_distance_by_vertex(g, {"TARGET"})
    result = compute_proximity("test_set", gene_set, gene_resolution, "g", "v", 1, 1, vertex_distance)

    assert result.hop_bucket_counts["direct"] == 1  # TARGET itself
    assert result.hop_bucket_counts["one_hop"] == 1  # B
    assert result.hop_bucket_counts["two_hop"] == 1  # C
    assert result.hop_bucket_counts["three_hop"] == 1  # D
    assert result.hop_bucket_counts["four_plus_hop"] == 0
    assert result.hop_bucket_counts["unreachable_different_component"] == 0
    assert result.hop_bucket_counts["absent_from_graph"] == 1  # GHOST
    assert result.hop_bucket_counts["undetermined_identity"] == 1  # Q
    assert result.gene_distances["TARGET"] == 0
    assert result.gene_distances["GHOST"] is None
    assert result.gene_distances["Q"] is None
    assert result.gene_status["GHOST"] == "absent_from_graph"
    assert result.gene_status["Q"] == "undetermined_identity"
    assert result.median_hop_distance == 1.5  # median of [0, 1, 2, 3]
    assert result.graph_variant == "g"
    assert result.target_variant == "v"


def test_compute_proximity_median_is_none_when_no_gene_has_a_finite_distance():
    t = _tables()
    gene_resolution = {"X": GeneGraphResolution("absent_from_graph", None)}
    result = compute_proximity("test_set", {"X"}, gene_resolution, "g", "v", 0, 0, {})
    assert result.median_hop_distance is None
