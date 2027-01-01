from __future__ import annotations

from cancer_network.hgnc import HgncTables
from rq2.stage4_gene_mapping import (
    NCG_TABLE_S3_PATH,
    NCG_TABLE_S5_PATH,
    audit_gene_set_against_biogrid,
    build_biogrid_hgnc_index,
    derive_healthy_comparison_set,
    derive_sensitivity_set,
    load_ncg_primary_canonical,
    load_ncg_table_s5,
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


def test_audit_counts_a_literal_string_match_as_direct():
    t = _tables(symbol_to_id={"TP53": "HGNC:1"}, id_to_symbol={"HGNC:1": "TP53"})
    biogrid_symbols = {"TP53"}
    index = build_biogrid_hgnc_index(biogrid_symbols, t)
    audit = audit_gene_set_against_biogrid("test", {"TP53"}, t, index, biogrid_symbols)
    assert audit.n_direct == 1
    assert audit.n_alias_resolved == 0
    assert audit.n_mapped_to_biogrid_total == 1


def test_audit_counts_a_renamed_gene_as_alias_resolved_not_direct():
    # NCG uses the current symbol "AFDN"; BioGRID still uses the old "MLLT4".
    t = _tables(
        symbol_to_id={"AFDN": "HGNC:7137"},
        id_to_symbol={"HGNC:7137": "AFDN"},
        prev_to_ids={"MLLT4": frozenset({"HGNC:7137"})},
    )
    biogrid_symbols = {"MLLT4"}
    index = build_biogrid_hgnc_index(biogrid_symbols, t)
    audit = audit_gene_set_against_biogrid("test", {"AFDN"}, t, index, biogrid_symbols)
    assert audit.n_direct == 0
    assert audit.n_alias_resolved == 1
    assert audit.alias_resolved_detail["AFDN"] == "MLLT4"
    assert audit.n_mapped_to_biogrid_total == 1


def test_audit_reports_ambiguous_genes_separately_and_does_not_count_them_as_mapped():
    t = _tables(
        symbol_to_id={"X": "HGNC:1", "Y": "HGNC:2"},
        id_to_symbol={"HGNC:1": "X", "HGNC:2": "Y"},
        alias_to_ids={"Q": frozenset({"HGNC:1", "HGNC:2"})},
    )
    biogrid_symbols = {"X", "Y"}
    index = build_biogrid_hgnc_index(biogrid_symbols, t)
    audit = audit_gene_set_against_biogrid("test", {"Q"}, t, index, biogrid_symbols)
    assert audit.ambiguous_genes == ["Q"]
    assert audit.n_mapped_to_biogrid_total == 0
    assert audit.n_direct == 0 and audit.n_alias_resolved == 0


def test_audit_reports_genes_missing_from_hgnc_entirely_as_unresolved_not_silently_dropped():
    t = _tables(symbol_to_id={"X": "HGNC:1"}, id_to_symbol={"HGNC:1": "X"})
    biogrid_symbols = {"X"}
    index = build_biogrid_hgnc_index(biogrid_symbols, t)
    audit = audit_gene_set_against_biogrid("test", {"X", "NOT_A_REAL_SYMBOL"}, t, index, biogrid_symbols)
    assert audit.n_genes == 2
    assert audit.unresolved_in_hgnc_genes == ["NOT_A_REAL_SYMBOL"]
    # every input gene is accounted for in exactly one bucket
    total_accounted = (
        audit.n_direct
        + audit.n_alias_resolved
        + audit.n_ambiguous
        + audit.n_unresolved_in_hgnc
        + audit.n_resolved_but_absent_from_biogrid
    )
    assert total_accounted == audit.n_genes


def test_audit_reports_a_resolved_gene_absent_from_biogrid_as_its_own_category():
    t = _tables(symbol_to_id={"GHOST": "HGNC:9"}, id_to_symbol={"HGNC:9": "GHOST"})
    biogrid_symbols: set[str] = set()
    index = build_biogrid_hgnc_index(biogrid_symbols, t)
    audit = audit_gene_set_against_biogrid("test", {"GHOST"}, t, index, biogrid_symbols)
    assert audit.resolved_but_absent_from_biogrid_genes == ["GHOST"]
    assert audit.n_mapped_to_biogrid_total == 0


def test_audit_detects_identity_collapse_when_two_input_genes_resolve_to_the_same_hgnc_id():
    # Two different raw strings in the input set both resolve (one direct,
    # one via a previous-symbol) to the SAME current gene - a real risk the
    # alias-resolution step could silently introduce without reporting it.
    t = _tables(
        symbol_to_id={"AFDN": "HGNC:7137"},
        id_to_symbol={"HGNC:7137": "AFDN"},
        prev_to_ids={"MLLT4": frozenset({"HGNC:7137"})},
    )
    biogrid_symbols = {"AFDN"}
    index = build_biogrid_hgnc_index(biogrid_symbols, t)
    audit = audit_gene_set_against_biogrid("test", {"AFDN", "MLLT4"}, t, index, biogrid_symbols)
    assert audit.identity_collapses == {"HGNC:7137": ["AFDN", "MLLT4"]}


def test_load_ncg_primary_canonical_matches_known_published_counts():
    primary = load_ncg_primary_canonical(NCG_TABLE_S3_PATH)
    assert len(primary) == 591
    assert all(v["n_literature_sources"] >= 1 for v in primary.values())


def test_ncg_table_s5_derived_sets_match_known_published_counts():
    s5 = load_ncg_table_s5(NCG_TABLE_S5_PATH)
    assert len(s5) == 3185

    sensitivity = derive_sensitivity_set(s5)
    assert len(sensitivity) == 3177
    assert sum(1 for v in sensitivity.values() if v == "canonical") == 421
    assert sum(1 for v in sensitivity.values() if v == "candidate") == 2756

    healthy = derive_healthy_comparison_set(s5)
    assert len(healthy) == 95
