from __future__ import annotations

from cancer_network.hgnc import HgncTables, resolve_symbol, resolve_symbols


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


def test_direct_match_when_symbol_is_currently_approved():
    t = _tables(symbol_to_id={"AFDN": "HGNC:7137"}, id_to_symbol={"HGNC:7137": "AFDN"})
    r = resolve_symbol("AFDN", t)
    assert r.match_type == "direct"
    assert r.hgnc_id == "HGNC:7137"
    assert r.approved_symbol == "AFDN"


def test_previous_symbol_resolves_to_current_approved_gene():
    t = _tables(
        symbol_to_id={"AFDN": "HGNC:7137"},
        id_to_symbol={"HGNC:7137": "AFDN"},
        prev_to_ids={"MLLT4": frozenset({"HGNC:7137"})},
    )
    r = resolve_symbol("MLLT4", t)
    assert r.match_type == "previous"
    assert r.hgnc_id == "HGNC:7137"
    assert r.approved_symbol == "AFDN"


def test_alias_symbol_resolves_to_current_approved_gene():
    t = _tables(
        symbol_to_id={"A1BG-AS1": "HGNC:37133"},
        id_to_symbol={"HGNC:37133": "A1BG-AS1"},
        alias_to_ids={"FLJ23569": frozenset({"HGNC:37133"})},
    )
    r = resolve_symbol("FLJ23569", t)
    assert r.match_type == "alias"
    assert r.hgnc_id == "HGNC:37133"


def test_symbol_that_is_both_alias_and_previous_for_the_same_gene_is_not_ambiguous():
    t = _tables(
        symbol_to_id={"X": "HGNC:1"},
        id_to_symbol={"HGNC:1": "X"},
        alias_to_ids={"Q": frozenset({"HGNC:1"})},
        prev_to_ids={"Q": frozenset({"HGNC:1"})},
    )
    r = resolve_symbol("Q", t)
    assert r.match_type == "alias_and_previous"
    assert r.hgnc_id == "HGNC:1"


def test_ambiguous_when_alias_points_to_two_distinct_genes():
    t = _tables(
        symbol_to_id={"X": "HGNC:1", "Y": "HGNC:2"},
        id_to_symbol={"HGNC:1": "X", "HGNC:2": "Y"},
        alias_to_ids={"Q": frozenset({"HGNC:1", "HGNC:2"})},
    )
    r = resolve_symbol("Q", t)
    assert r.match_type == "ambiguous"
    assert r.hgnc_id is None
    assert r.candidate_hgnc_ids == frozenset({"HGNC:1", "HGNC:2"})


def test_ambiguous_when_alias_and_previous_point_to_different_genes():
    t = _tables(
        symbol_to_id={"X": "HGNC:1", "Y": "HGNC:2"},
        id_to_symbol={"HGNC:1": "X", "HGNC:2": "Y"},
        alias_to_ids={"Q": frozenset({"HGNC:1"})},
        prev_to_ids={"Q": frozenset({"HGNC:2"})},
    )
    r = resolve_symbol("Q", t)
    assert r.match_type == "ambiguous"
    assert r.candidate_hgnc_ids == frozenset({"HGNC:1", "HGNC:2"})


def test_unresolved_when_symbol_is_nowhere_in_hgnc():
    t = _tables(symbol_to_id={"X": "HGNC:1"}, id_to_symbol={"HGNC:1": "X"})
    r = resolve_symbol("TOTALLY_MADE_UP_SYMBOL", t)
    assert r.match_type == "unresolved"
    assert r.hgnc_id is None
    assert r.candidate_hgnc_ids == frozenset()


def test_approved_symbol_wins_even_if_it_also_appears_as_someone_elses_alias():
    # An approved symbol is never ambiguous, even in the (data-quality-bug)
    # case where it also shows up in another gene's alias list - "direct"
    # always takes priority and never falls through to the alias/previous
    # pooling that would otherwise flag this as ambiguous.
    t = _tables(
        symbol_to_id={"X": "HGNC:1", "Y": "HGNC:2"},
        id_to_symbol={"HGNC:1": "X", "HGNC:2": "Y"},
        alias_to_ids={"X": frozenset({"HGNC:2"})},
    )
    r = resolve_symbol("X", t)
    assert r.match_type == "direct"
    assert r.hgnc_id == "HGNC:1"


def test_resolve_symbols_is_keyed_by_original_input_and_deduplicates():
    t = _tables(symbol_to_id={"X": "HGNC:1"}, id_to_symbol={"HGNC:1": "X"})
    out = resolve_symbols(["X", "X", "NOPE"], t)
    assert set(out.keys()) == {"X", "NOPE"}
    assert out["X"].match_type == "direct"
    assert out["NOPE"].match_type == "unresolved"


def test_real_hgnc_file_resolves_known_renamed_genes():
    """Integration check against the actual committed HGNC reference file -
    confirms a handful of real, manually-verified renames resolve as
    expected (this is what originally surfaced the BioGRID-symbol-is-stale
    finding in rq2's Stage 4 mapping audit)."""
    from cancer_network.hgnc import load_hgnc_tables

    t = load_hgnc_tables()
    assert t.n_approved_genes > 40_000

    r = resolve_symbol("MLLT4", t)  # old symbol; AFDN is current
    assert r.match_type == "previous"
    assert r.approved_symbol == "AFDN"

    r = resolve_symbol("AFDN", t)
    assert r.match_type == "direct"

    r = resolve_symbol("SEPT9", t)  # old symbol; SEPTIN9 is current
    assert r.match_type == "previous"
    assert r.approved_symbol == "SEPTIN9"
