"""Tests for cancer_network.chembl.classify_target.

Regression coverage for a specific bug: the multi-protein branch used to do
`for comp in human_protein_components or protein_components`, which fell
back to ALL protein components (regardless of species) whenever a
complex/family target had zero human protein components. That let a target
made entirely of non-human proteins be classified as "multi_protein_human"
and contribute non-human gene symbols to the human drug-target edge tables.
Fixed by removing the fallback: zero human protein components now always
classifies as "non_human_or_other".

Run with: .venv/bin/python -m pytest tests/test_chembl.py -v
"""
from __future__ import annotations

from cancer_network.chembl import classify_target


def _protein_component(organism: str | None, gene_symbol: str | None) -> dict:
    synonyms = []
    if gene_symbol:
        synonyms.append({"syn_type": "GENE_SYMBOL", "component_synonym": gene_symbol})
    return {"component_type": "PROTEIN", "organism": organism, "target_component_synonyms": synonyms}


def test_all_non_human_complex_is_excluded_not_multi_protein_human():
    """A complex with zero human protein components must be excluded, not
    folded into multi_protein_human via the old any-protein fallback."""
    target = {
        "target_type": "PROTEIN COMPLEX",
        "organism": "Mus musculus",
        "target_components": [
            _protein_component("Mus musculus", "Gene1"),
            _protein_component("Mus musculus", "Gene2"),
        ],
    }
    result = classify_target(target)
    assert result["category"] == "non_human_or_other"
    assert result["exclusion_reason"] == "multi_protein_no_human_component"
    assert result["gene_symbols"] == []


def test_mixed_species_complex_uses_only_human_components():
    """A complex with both human and non-human protein components should
    classify as multi_protein_human using ONLY the human components' gene
    symbols - the non-human component's gene symbol must not leak in."""
    target = {
        "target_type": "PROTEIN COMPLEX",
        "organism": None,
        "target_components": [
            _protein_component("Homo sapiens", "HUMANGENE"),
            _protein_component("Mus musculus", "MOUSEGENE"),
        ],
    }
    result = classify_target(target)
    assert result["category"] == "multi_protein_human"
    assert result["gene_symbols"] == ["HUMANGENE"]


def test_all_human_complex_still_classifies_as_multi_protein_human():
    """Baseline regression: an all-human complex is unaffected by the fix."""
    target = {
        "target_type": "PROTEIN FAMILY",
        "organism": "Homo sapiens",
        "target_components": [
            _protein_component("Homo sapiens", "GENEA"),
            _protein_component("Homo sapiens", "GENEB"),
        ],
    }
    result = classify_target(target)
    assert result["category"] == "multi_protein_human"
    assert set(result["gene_symbols"]) == {"GENEA", "GENEB"}


def test_human_complex_with_no_gene_symbol_synonym_is_excluded():
    """Human components with no GENE_SYMBOL synonym at all (distinct from the
    no-human-component case) still hits the existing
    multi_protein_no_gene_symbols reason."""
    target = {
        "target_type": "PROTEIN COMPLEX",
        "organism": "Homo sapiens",
        "target_components": [
            _protein_component("Homo sapiens", None),
        ],
    }
    result = classify_target(target)
    assert result["category"] == "non_human_or_other"
    assert result["exclusion_reason"] == "multi_protein_no_gene_symbols"
