from __future__ import annotations

from cancer_network.hgnc import HgncTables
from rq2.stage4_gene_mapping import build_biogrid_hgnc_index
from rq2.stage4_therapeutic_coverage import compute_coverage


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


def test_gene_directly_targeted_by_literal_string_match():
    t = _tables(symbol_to_id={"TP53": "HGNC:1"}, id_to_symbol={"HGNC:1": "TP53"})
    biogrid_symbols = {"TP53"}
    biogrid_hgnc_index = build_biogrid_hgnc_index(biogrid_symbols, t)
    target_index = build_biogrid_hgnc_index({"TP53"}, t)
    result = compute_coverage("test_set", {"TP53"}, biogrid_symbols, biogrid_hgnc_index,
                               "v", target_index, t)
    assert result.targeted_genes == ["TP53"]
    assert result.untargeted_genes == []
    assert result.coverage_fraction_of_total == 1.0
    assert result.coverage_fraction_of_biogrid_represented == 1.0


def test_gene_directly_targeted_via_hgnc_alias_not_literal_string():
    # NCG records the gene as "KMT2A" (current symbol); the drug-target edge
    # table recorded the target gene as "ALL1" (an old alias) - these must
    # still count as the same gene being targeted.
    t = _tables(
        symbol_to_id={"KMT2A": "HGNC:7132"},
        id_to_symbol={"HGNC:7132": "KMT2A"},
        alias_to_ids={"ALL1": frozenset({"HGNC:7132"})},
    )
    biogrid_symbols = {"KMT2A"}
    biogrid_hgnc_index = build_biogrid_hgnc_index(biogrid_symbols, t)
    target_index = build_biogrid_hgnc_index({"ALL1"}, t)
    result = compute_coverage("test_set", {"KMT2A"}, biogrid_symbols, biogrid_hgnc_index,
                               "v", target_index, t)
    assert result.targeted_genes == ["KMT2A"]


def test_gene_not_targeted_when_no_drug_hits_its_hgnc_id():
    t = _tables(
        symbol_to_id={"TP53": "HGNC:1", "EGFR": "HGNC:2"},
        id_to_symbol={"HGNC:1": "TP53", "HGNC:2": "EGFR"},
    )
    biogrid_symbols = {"TP53", "EGFR"}
    biogrid_hgnc_index = build_biogrid_hgnc_index(biogrid_symbols, t)
    target_index = build_biogrid_hgnc_index({"EGFR"}, t)
    result = compute_coverage("test_set", {"TP53"}, biogrid_symbols, biogrid_hgnc_index,
                               "v", target_index, t)
    assert result.untargeted_genes == ["TP53"]
    assert result.targeted_genes == []
    assert result.coverage_fraction_of_total == 0.0


def test_ambiguous_gene_is_undetermined_not_silently_untargeted():
    t = _tables(
        symbol_to_id={"X": "HGNC:1", "Y": "HGNC:2"},
        id_to_symbol={"HGNC:1": "X", "HGNC:2": "Y"},
        alias_to_ids={"Q": frozenset({"HGNC:1", "HGNC:2"})},
    )
    biogrid_symbols = {"X"}
    biogrid_hgnc_index = build_biogrid_hgnc_index(biogrid_symbols, t)
    target_index = build_biogrid_hgnc_index({"X"}, t)
    result = compute_coverage("test_set", {"Q"}, biogrid_symbols, biogrid_hgnc_index,
                               "v", target_index, t)
    assert result.undetermined_coverage_genes == ["Q"]
    assert result.targeted_genes == []
    assert result.untargeted_genes == []
    # n_total still includes the ambiguous gene in the denominator; it's
    # also never counted toward n_genes_in_biogrid either way.
    assert result.n_genes_total == 1
    assert result.n_genes_in_biogrid == 0
    assert result.coverage_fraction_of_total == 0.0


def test_unresolved_gene_is_undetermined_not_silently_untargeted():
    t = _tables(symbol_to_id={"X": "HGNC:1"}, id_to_symbol={"HGNC:1": "X"})
    biogrid_symbols = {"X"}
    biogrid_hgnc_index = build_biogrid_hgnc_index(biogrid_symbols, t)
    target_index = build_biogrid_hgnc_index({"X"}, t)
    result = compute_coverage("test_set", {"NOT_A_REAL_SYMBOL"}, biogrid_symbols, biogrid_hgnc_index,
                               "v", target_index, t)
    assert result.undetermined_coverage_genes == ["NOT_A_REAL_SYMBOL"]
    assert result.targeted_genes == [] and result.untargeted_genes == []


def test_coverage_fraction_of_biogrid_represented_is_none_when_denominator_is_zero():
    t = _tables(symbol_to_id={"X": "HGNC:1"}, id_to_symbol={"HGNC:1": "X"})
    biogrid_symbols: set[str] = set()  # X is not BioGRID-represented at all
    biogrid_hgnc_index: dict[str, set[str]] = {}
    target_index: dict[str, set[str]] = {}
    result = compute_coverage("test_set", {"X"}, biogrid_symbols, biogrid_hgnc_index,
                               "v", target_index, t)
    assert result.n_genes_in_biogrid == 0
    assert result.coverage_fraction_of_biogrid_represented is None
    assert result.coverage_fraction_of_total == 0.0


def test_two_denominators_differ_when_one_gene_is_not_biogrid_represented():
    t = _tables(symbol_to_id={"A": "HGNC:1", "B": "HGNC:2"}, id_to_symbol={"HGNC:1": "A", "HGNC:2": "B"})
    biogrid_symbols = {"A"}  # B is not BioGRID-represented
    biogrid_hgnc_index = build_biogrid_hgnc_index(biogrid_symbols, t)
    target_index = build_biogrid_hgnc_index({"A"}, t)
    result = compute_coverage("test_set", {"A", "B"}, biogrid_symbols, biogrid_hgnc_index,
                               "v", target_index, t)
    assert result.n_genes_total == 2
    assert result.n_genes_in_biogrid == 1
    assert result.n_genes_directly_targeted == 1
    assert result.coverage_fraction_of_total == 0.5
    assert result.coverage_fraction_of_biogrid_represented == 1.0


def test_biogrid_absent_gene_that_is_directly_targeted_does_not_inflate_restricted_coverage():
    # Regression test for the reported denominator bug: a gene that is NOT
    # BioGRID-represented can still be directly targeted (target matching
    # doesn't require BioGRID representation - see module docstring). The
    # restricted "BioGRID-represented coverage" statistic must exclude this
    # gene from BOTH its numerator and its denominator, never just the
    # denominator - otherwise the fraction could exceed 1.0.
    t = _tables(
        symbol_to_id={"A": "HGNC:1", "GHOST": "HGNC:2"},
        id_to_symbol={"HGNC:1": "A", "HGNC:2": "GHOST"},
    )
    biogrid_symbols = {"A"}  # GHOST has no BioGRID vertex at all
    biogrid_hgnc_index = build_biogrid_hgnc_index(biogrid_symbols, t)
    # Both A and GHOST are directly targeted by some drug.
    target_index = build_biogrid_hgnc_index({"A", "GHOST"}, t)

    result = compute_coverage("test_set", {"A", "GHOST"}, biogrid_symbols, biogrid_hgnc_index,
                               "v", target_index, t)

    assert set(result.targeted_genes) == {"A", "GHOST"}
    assert result.n_genes_directly_targeted == 2  # full-set numerator
    # Restricted numerator and denominator both exclude GHOST.
    assert result.n_genes_in_biogrid == 1
    assert result.n_genes_in_biogrid_directly_targeted == 1
    assert result.targeted_genes_in_biogrid == ["A"]
    assert result.coverage_fraction_of_biogrid_represented == 1.0
    # Never exceeds 1.0 even though a BioGRID-absent gene was targeted too.
    assert result.coverage_fraction_of_biogrid_represented <= 1.0
    # The full-set fraction differs from the restricted one, as expected.
    assert result.coverage_fraction_of_total == 1.0
