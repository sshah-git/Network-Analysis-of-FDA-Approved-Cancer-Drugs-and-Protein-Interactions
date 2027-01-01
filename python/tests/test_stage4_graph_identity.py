from __future__ import annotations

import igraph as ig

from cancer_network.hgnc import HgncTables
from rq2.stage4_graph_identity import build_canonicalized_graph, describe_identity_collapses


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


def test_describe_identity_collapses_reports_current_approved_symbol_as_canonical():
    t = _tables(
        symbol_to_id={"RQCD1": "HGNC:10445"},
        id_to_symbol={"HGNC:10445": "CNOT9"},
        alias_to_ids={"RCD1": frozenset({"HGNC:10445"})},
    )
    records = describe_identity_collapses({"RCD1", "RQCD1"}, t)
    assert len(records) == 1
    r = records[0]
    assert r.hgnc_id == "HGNC:10445"
    assert r.biogrid_symbols == ["RCD1", "RQCD1"]
    assert r.canonical_symbol == "CNOT9"
    assert r.canonical_symbol_already_in_biogrid is False


def test_describe_identity_collapses_ignores_singleton_hgnc_ids():
    t = _tables(symbol_to_id={"TP53": "HGNC:1"}, id_to_symbol={"HGNC:1": "TP53"})
    records = describe_identity_collapses({"TP53"}, t)
    assert records == []


def test_canonicalized_graph_merges_two_vertices_into_one_named_by_current_symbol():
    t = _tables(
        symbol_to_id={"RQCD1": "HGNC:10445"},
        id_to_symbol={"HGNC:10445": "CNOT9"},
        alias_to_ids={"RCD1": frozenset({"HGNC:10445"})},
    )
    g = _graph(["RCD1", "RQCD1", "X"], [("RCD1", "X")])
    g2, rename_map = build_canonicalized_graph(g, t)

    assert g2.vcount() == 2  # CNOT9, X
    assert set(g2.vs["name"]) == {"CNOT9", "X"}
    assert rename_map == {"RCD1": "CNOT9", "RQCD1": "CNOT9"}


def test_canonicalized_graph_preserves_edges_from_both_merged_vertices():
    t = _tables(
        symbol_to_id={"RQCD1": "HGNC:10445"},
        id_to_symbol={"HGNC:10445": "CNOT9"},
        alias_to_ids={"RCD1": frozenset({"HGNC:10445"})},
    )
    # RCD1 and RQCD1 each have a distinct neighbour - the merged vertex
    # should be connected to both, not just one of them.
    g = _graph(["RCD1", "RQCD1", "X", "Y"], [("RCD1", "X"), ("RQCD1", "Y")])
    g2, _ = build_canonicalized_graph(g, t)

    assert g2.vcount() == 3
    neighbor_names = {g2.vs[i]["name"] for i in g2.neighbors("CNOT9")}
    assert neighbor_names == {"X", "Y"}


def test_canonicalized_graph_collapses_multi_edge_created_by_merge():
    t = _tables(
        symbol_to_id={"RQCD1": "HGNC:10445"},
        id_to_symbol={"HGNC:10445": "CNOT9"},
        alias_to_ids={"RCD1": frozenset({"HGNC:10445"})},
    )
    # Both RCD1 and RQCD1 already interact with the same third gene X -
    # after the merge this must become one edge, not two parallel edges.
    g = _graph(["RCD1", "RQCD1", "X"], [("RCD1", "X"), ("RQCD1", "X")])
    g2, _ = build_canonicalized_graph(g, t)

    assert g2.vcount() == 2
    assert g2.ecount() == 1


def test_canonicalized_graph_drops_self_loop_when_merged_vertices_were_directly_connected():
    t = _tables(
        symbol_to_id={"RQCD1": "HGNC:10445"},
        id_to_symbol={"HGNC:10445": "CNOT9"},
        alias_to_ids={"RCD1": frozenset({"HGNC:10445"})},
    )
    # RCD1-RQCD1 is an edge between what turn out to be the same true gene -
    # contracting them must not leave a self-loop on the merged vertex.
    g = _graph(["RCD1", "RQCD1"], [("RCD1", "RQCD1")])
    g2, _ = build_canonicalized_graph(g, t)

    assert g2.vcount() == 1
    assert g2.ecount() == 0


def test_canonicalized_graph_leaves_unrelated_vertices_untouched():
    t = _tables(
        symbol_to_id={"RQCD1": "HGNC:10445"},
        id_to_symbol={"HGNC:10445": "CNOT9"},
        alias_to_ids={"RCD1": frozenset({"HGNC:10445"})},
    )
    g = _graph(["RCD1", "RQCD1", "A", "B"], [("A", "B")])
    g2, rename_map = build_canonicalized_graph(g, t)

    assert "A" not in rename_map and "B" not in rename_map
    assert set(g2.vs["name"]) == {"CNOT9", "A", "B"}
    assert g2.ecount() == 1


def test_canonicalized_graph_uses_current_symbol_even_when_absent_from_biogrid():
    # Neither raw BioGRID spelling ("C17orf47", "SEPT4") is today's current
    # approved symbol ("SEPTIN4") - the canonical name must still be the
    # current symbol, not an arbitrary pick between the two old ones.
    t = _tables(
        id_to_symbol={"HGNC:9165": "SEPTIN4"},
        prev_to_ids={
            "C17orf47": frozenset({"HGNC:9165"}),
            "SEPT4": frozenset({"HGNC:9165"}),
        },
    )
    g = _graph(["C17orf47", "SEPT4"], [])
    g2, rename_map = build_canonicalized_graph(g, t)

    assert set(g2.vs["name"]) == {"SEPTIN4"}
    assert rename_map == {"C17orf47": "SEPTIN4", "SEPT4": "SEPTIN4"}
