"""Tests for rq2.build_population's parent-level approval reclassification.

Regression coverage for a specific bug: classifying P1 (approved) / P2
(investigational) per individual ChEMBL molecule record let the same active
drug land in BOTH populations when its marketed salt form and its
free-base/other-salt record(s) had separate drug_indication histories
recorded under different molecule_chembl_id values (confirmed on the real
dataset to affect 10 parent compounds, e.g. NERATINIB's free-base record
capping at phase 3 while NERATINIB MALEATE, the marketed salt sharing the
same ChEMBL parent, reaches phase 4). Fixed by classify_parent_level_population,
which aggregates the max oncology phase across every molecule record sharing
a parent before classifying.

Run with: .venv/bin/python -m pytest tests/test_build_population.py -v
"""
from __future__ import annotations

import pytest

from rq2.build_population import classify_parent_level_population, resolve_molecule_to_parent


def test_resolve_molecule_to_parent_reads_parent_id_off_mechanism_rows():
    mechanisms = [
        {"molecule_chembl_id": "SALT", "parent_molecule_chembl_id": "BASE"},
        {"molecule_chembl_id": "OTHER", "parent_molecule_chembl_id": None},
    ]
    result = resolve_molecule_to_parent(mechanisms)
    assert result == {"SALT": "BASE"}


def test_resolve_molecule_to_parent_raises_on_disagreeing_parent_ids():
    """A molecule's own mechanism rows must agree on parent id - ChEMBL's
    molecule-hierarchy field is assumed to be a stable, single-valued
    property of the molecule, not a per-mechanism-row detail."""
    mechanisms = [
        {"molecule_chembl_id": "SALT", "parent_molecule_chembl_id": "BASE"},
        {"molecule_chembl_id": "SALT", "parent_molecule_chembl_id": "OTHER_BASE"},
    ]
    with pytest.raises(AssertionError):
        resolve_molecule_to_parent(mechanisms)


def test_salt_form_reaching_phase_4_lifts_its_free_base_sibling_to_p1():
    """The exact NERATINIB / NERATINIB MALEATE pattern found in the real
    dataset: the free-base record's own oncology phase never reaches 4, but
    its marketed-salt sibling (same parent) does - the parent, and therefore
    both molecule records, must classify as P1."""
    molecule_oncology_phase = {
        "FREE_BASE": 3.0,
        "SALT": 4.0,
    }
    mol_to_parent = {"SALT": "FREE_BASE"}  # ChEMBL's hierarchy points the salt at the free base
    final_population, parent_oncology_phase = classify_parent_level_population(
        molecule_oncology_phase, mol_to_parent
    )
    assert final_population == {"FREE_BASE": "P1", "SALT": "P1"}
    assert parent_oncology_phase == {"FREE_BASE": 4.0}


def test_parent_with_no_molecule_reaching_phase_4_stays_p2():
    molecule_oncology_phase = {"FREE_BASE": 3.0, "SALT": 2.0}
    mol_to_parent = {"SALT": "FREE_BASE"}
    final_population, parent_oncology_phase = classify_parent_level_population(
        molecule_oncology_phase, mol_to_parent
    )
    assert final_population == {"FREE_BASE": "P2", "SALT": "P2"}
    assert parent_oncology_phase == {"FREE_BASE": 3.0}


def test_molecule_with_no_resolvable_parent_is_classified_on_its_own_phase():
    """A molecule absent from mol_to_parent (no mechanism row, or no parent
    id on it) is its own single-member parent - unaffected by any other
    molecule's phase."""
    molecule_oncology_phase = {"ISOLATED": 4.0, "OTHER_ISOLATED": 2.0}
    final_population, parent_oncology_phase = classify_parent_level_population(
        molecule_oncology_phase, mol_to_parent={}
    )
    assert final_population == {"ISOLATED": "P1", "OTHER_ISOLATED": "P2"}


def test_molecule_with_no_determinable_phase_does_not_contribute_to_parent_phase():
    """A molecule with phase=None under a parent must not count as phase 0
    and must not block a sibling's real phase from being the parent's max."""
    molecule_oncology_phase = {"NO_PHASE": None, "SALT": 4.0}
    mol_to_parent = {"SALT": "NO_PHASE"}
    final_population, parent_oncology_phase = classify_parent_level_population(
        molecule_oncology_phase, mol_to_parent
    )
    assert final_population == {"NO_PHASE": "P1", "SALT": "P1"}
    assert parent_oncology_phase == {"NO_PHASE": 4.0}


def test_result_partitions_every_input_molecule_exactly_once():
    molecule_oncology_phase = {"A": 4.0, "B": 3.0, "C": None}
    final_population, _ = classify_parent_level_population(molecule_oncology_phase, mol_to_parent={})
    assert set(final_population) == set(molecule_oncology_phase)
    assert set(final_population.values()) <= {"P1", "P2"}
