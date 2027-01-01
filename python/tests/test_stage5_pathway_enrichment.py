from __future__ import annotations

import pytest
from scipy.stats import false_discovery_control, hypergeom

from cancer_network.hgnc import HgncTables
from rq2.stage4_therapeutic_coverage import CoverageResult
from rq2.stage5_pathway_enrichment import (
    annotation_coverage_by_group,
    apply_bh_fdr_within_battery,
    apply_supplementary_family_fdr,
    build_four_category_breakdown,
    build_term_to_genes_index,
    hypergeometric_ora,
)


def _tables(**overrides) -> HgncTables:
    base = dict(
        symbol_to_id={}, id_to_symbol={}, alias_to_ids={}, prev_to_ids={},
        id_to_entrez={}, id_to_ensembl={}, n_approved_genes=0,
    )
    base.update(overrides)
    return HgncTables(**base)


def _coverage(targeted, untargeted, undetermined=0) -> CoverageResult:
    n_total = len(targeted) + len(untargeted) + undetermined
    return CoverageResult(
        gene_set_name="test_set", target_variant="v", n_genes_total=n_total,
        n_genes_in_biogrid=n_total, n_genes_directly_targeted=len(targeted),
        n_genes_in_biogrid_directly_targeted=len(targeted), n_genes_undetermined_coverage=undetermined,
        coverage_fraction_of_total=len(targeted) / n_total if n_total else 0.0,
        coverage_fraction_of_biogrid_represented=None,
        targeted_genes=list(targeted), untargeted_genes=list(untargeted),
        undetermined_coverage_genes=[], targeted_genes_in_biogrid=list(targeted),
    )


# --------------------------------------------------------------------------
# hypergeometric_ora
# --------------------------------------------------------------------------


def test_hypergeometric_ora_matches_hand_computed_scipy_call():
    background = frozenset(f"G{i}" for i in range(20))
    foreground = frozenset(f"G{i}" for i in range(10))
    term_to_genes = {"TERM_A": frozenset(f"G{i}" for i in [0, 1, 2, 15, 16])}  # K=5, k=3 (0,1,2 in foreground)
    term_names = {"TERM_A": "Term A"}

    results = hypergeometric_ora(foreground, background, term_to_genes, term_names, min_term_size=1, max_term_size=20)

    assert len(results) == 1
    r = results[0]
    assert (r.N, r.K, r.n, r.k) == (20, 5, 10, 3)
    expected_p = float(hypergeom.sf(3 - 1, 20, 5, 10))
    assert r.p_value == pytest.approx(expected_p)
    expected_ratio = (3 / 10) / (5 / 20)
    assert r.enrichment_ratio == pytest.approx(expected_ratio)
    assert set(r.genes) == {"G0", "G1", "G2"}


def test_hypergeometric_ora_excludes_terms_outside_size_bounds():
    background = frozenset(f"G{i}" for i in range(20))
    foreground = frozenset(f"G{i}" for i in range(10))
    term_to_genes = {
        "TOO_SMALL": frozenset({"G0", "G1"}),  # K=2
        "JUST_RIGHT": frozenset(f"G{i}" for i in range(5)),  # K=5
        "TOO_BIG": frozenset(f"G{i}" for i in range(20)),  # K=20
    }
    results = hypergeometric_ora(
        foreground, background, term_to_genes, {}, min_term_size=3, max_term_size=10
    )
    tested_terms = {r.term_id for r in results}
    assert tested_terms == {"JUST_RIGHT"}


def test_hypergeometric_ora_raises_when_foreground_is_not_a_subset_of_background():
    background = frozenset({"G1", "G2"})
    foreground = frozenset({"G1", "G3"})  # G3 not in background
    with pytest.raises(ValueError):
        hypergeometric_ora(foreground, background, {}, {})


def test_hypergeometric_ora_returns_empty_for_empty_foreground():
    background = frozenset({"G1", "G2"})
    assert hypergeometric_ora(frozenset(), background, {"T": frozenset({"G1"})}, {}) == []


# --------------------------------------------------------------------------
# BH-FDR, both tiers
# --------------------------------------------------------------------------


def test_apply_bh_fdr_within_battery_matches_scipy_directly():
    background = frozenset(f"G{i}" for i in range(30))
    foreground = frozenset(f"G{i}" for i in range(15))
    term_to_genes = {
        "A": frozenset(f"G{i}" for i in range(6)),
        "B": frozenset(f"G{i}" for i in range(10, 16)),
        "C": frozenset(f"G{i}" for i in [0, 10, 20, 21, 22, 23]),
    }
    results = hypergeometric_ora(foreground, background, term_to_genes, {}, min_term_size=1, max_term_size=30)
    corrected = apply_bh_fdr_within_battery(results)

    expected_q = false_discovery_control([r.p_value for r in results])
    for r, q in zip(corrected, expected_q):
        assert r.q_value_within_battery == pytest.approx(float(q))


def test_apply_supplementary_family_fdr_pools_across_batteries_within_one_source():
    background = frozenset(f"G{i}" for i in range(30))
    foreground = frozenset(f"G{i}" for i in range(15))
    term_to_genes = {"A": frozenset(f"G{i}" for i in range(6)), "B": frozenset(f"G{i}" for i in range(10, 16))}
    battery_1 = apply_bh_fdr_within_battery(
        hypergeometric_ora(foreground, background, term_to_genes, {}, min_term_size=1, max_term_size=30)
    )
    battery_2 = apply_bh_fdr_within_battery(
        hypergeometric_ora(foreground, background, term_to_genes, {}, min_term_size=1, max_term_size=30)
    )
    updated = apply_supplementary_family_fdr({"battery_1": battery_1, "battery_2": battery_2})

    all_p = [r.p_value for r in battery_1] + [r.p_value for r in battery_2]
    expected_q = false_discovery_control(all_p)
    all_q = [r.q_value_primary_family_supplementary for r in updated["battery_1"]] + [
        r.q_value_primary_family_supplementary for r in updated["battery_2"]
    ]
    assert all(q is not None for q in all_q)
    for q, expected in zip(all_q, expected_q):
        assert q == pytest.approx(float(expected))
    # within-battery q values must be untouched by the supplementary pass
    for original, after in zip(battery_1, updated["battery_1"]):
        assert after.q_value_within_battery == original.q_value_within_battery


# --------------------------------------------------------------------------
# Four-category breakdown
# --------------------------------------------------------------------------


def test_build_four_category_breakdown_partitions_with_no_overlap_or_gap():
    approved = _coverage(targeted=["A", "B"], untargeted=["C", "D"])
    investigational = _coverage(targeted=["B", "C"], untargeted=["A", "D"])
    tables = _tables(symbol_to_id={g: f"HGNC:{g}" for g in "ABCD"}, id_to_symbol={f"HGNC:{g}": g for g in "ABCD"})

    categories = build_four_category_breakdown(approved, investigational, tables)

    assert categories["approved_only"] == {"HGNC:A"}
    assert categories["investigational_only"] == {"HGNC:C"}
    assert categories["both"] == {"HGNC:B"}
    assert categories["neither"] == {"HGNC:D"}

    union = set().union(*categories.values())
    assert union == {"HGNC:A", "HGNC:B", "HGNC:C", "HGNC:D"}
    assert sum(len(g) for g in categories.values()) == len(union)  # no overlap


def test_build_four_category_breakdown_excludes_genes_undetermined_in_either_battery():
    # "E" is targeted (approved) but absent from the investigational
    # coverage's own targeted/untargeted lists entirely (e.g. ambiguous
    # there) - it must not be force-placed into any of the four categories.
    approved = _coverage(targeted=["A", "E"], untargeted=["C"])
    investigational = _coverage(targeted=["A"], untargeted=["C"])  # no mention of E at all
    tables = _tables(
        symbol_to_id={g: f"HGNC:{g}" for g in "ACE"}, id_to_symbol={f"HGNC:{g}": g for g in "ACE"}
    )
    categories = build_four_category_breakdown(approved, investigational, tables)
    all_categorized = set().union(*categories.values())
    assert "HGNC:E" not in all_categorized


# --------------------------------------------------------------------------
# Annotation-coverage-by-group diagnostic
# --------------------------------------------------------------------------


def test_annotation_coverage_by_group_reports_fraction_annotated_per_source():
    groups = {"group_a": {"HGNC:1", "HGNC:2", "HGNC:3"}}
    annotated = {"go_bp": {"HGNC:1", "HGNC:2"}, "reactome": {"HGNC:1"}}
    coverage = annotation_coverage_by_group(groups, annotated)

    assert coverage["group_a"]["n_genes"] == 3
    assert coverage["group_a"]["n_annotated_go_bp"] == 2
    assert coverage["group_a"]["fraction_annotated_go_bp"] == pytest.approx(2 / 3)
    assert coverage["group_a"]["n_annotated_reactome"] == 1
    assert coverage["group_a"]["fraction_annotated_reactome"] == pytest.approx(1 / 3)


def test_annotation_coverage_by_group_handles_empty_group_without_dividing_by_zero():
    coverage = annotation_coverage_by_group({"empty": set()}, {"go_bp": {"HGNC:1"}})
    assert coverage["empty"]["n_genes"] == 0
    assert coverage["empty"]["fraction_annotated_go_bp"] is None


# --------------------------------------------------------------------------
# Term-to-genes index inversion
# --------------------------------------------------------------------------


def test_build_term_to_genes_index_inverts_correctly():
    gene_to_terms = {
        "HGNC:1": frozenset({"T1", "T2"}),
        "HGNC:2": frozenset({"T2"}),
    }
    index = build_term_to_genes_index(gene_to_terms)
    assert index["T1"] == frozenset({"HGNC:1"})
    assert index["T2"] == frozenset({"HGNC:1", "HGNC:2"})
