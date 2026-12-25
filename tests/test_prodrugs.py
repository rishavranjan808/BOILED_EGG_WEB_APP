"""Prodrug transformations and the permeability shift they predict."""

import pytest
from rdkit import Chem

from boiled_egg.descriptors import evaluate_mol
from boiled_egg.prodrugs import (
    MAX_ANALOGUES_PER_MOLECULE,
    TRANSFORMATIONS,
    enumerate_prodrugs,
)

ACID = "CC(=O)Oc1ccccc1C(=O)O"          # aspirin: one carboxylic acid
GLUCOSE = "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O"
AMIDE_ONLY = "CC(=O)Nc1ccc(O)cc1"       # paracetamol: amide N must not be masked
BENZENE = "c1ccccc1"                     # no maskable group at all


def _run(smiles, keys=None):
    mol = Chem.MolFromSmiles(smiles)
    parent = evaluate_mol(mol, name="parent")
    return parent, enumerate_prodrugs(parent, Chem.MolFromSmiles(parent.smiles), keys=keys)


def test_every_reaction_smarts_compiles():
    for transformation in TRANSFORMATIONS:
        assert transformation.reaction() is not None


def test_transformation_keys_are_unique():
    keys = [t.key for t in TRANSFORMATIONS]
    assert len(keys) == len(set(keys))


def test_carboxylic_acid_is_esterified():
    _, candidates = _run(ACID, keys=("methyl_ester",))
    assert len(candidates) == 1
    assert candidates[0].analogue.smiles.count("OC") >= 1


def test_esterification_lowers_tpsa():
    _, candidates = _run(ACID, keys=("methyl_ester",))
    assert candidates[0].delta_tpsa < 0


def test_phosphate_ester_raises_tpsa_sharply():
    _, candidates = _run(ACID, keys=("phosphate_ester",))
    assert candidates[0].delta_tpsa > 40


def test_amide_nitrogen_is_not_treated_as_an_amine():
    """Masking paracetamol's amide N would be chemically meaningless."""
    _, candidates = _run(AMIDE_ONLY, keys=("amine_carbamate", "amine_acetamide"))
    assert candidates == []


def test_molecule_with_no_maskable_group_yields_nothing():
    _, candidates = _run(BENZENE)
    assert candidates == []


def test_equivalent_sites_are_collapsed_into_one_row():
    """Glucose has five hydroxyls; acetylating any one gives the same descriptors."""
    _, candidates = _run(GLUCOSE, keys=("alcohol_acetate",))
    assert len(candidates) == 1
    assert candidates[0].equivalent_sites == 5


def test_analogue_cap_is_enforced():
    polyol = "OCC(O)C(O)C(O)C(O)C(O)C(O)C(O)CO"
    parent = evaluate_mol(Chem.MolFromSmiles(polyol), name="polyol")
    candidates = enumerate_prodrugs(
        parent, Chem.MolFromSmiles(polyol), max_analogues=3
    )
    assert len(candidates) <= 3
    assert MAX_ANALOGUES_PER_MOLECULE >= 3


def test_losing_bbb_is_reported_not_called_no_change():
    _, candidates = _run(ACID, keys=("phosphate_ester",))
    candidate = candidates[0]
    if candidate.parent.bbb and not candidate.analogue.bbb:
        assert "Loses" in candidate.verdict


def test_verdict_covers_every_candidate():
    _, candidates = _run(ACID)
    assert all(c.verdict for c in candidates)


def test_candidates_are_sorted_most_interesting_first():
    _, candidates = _run(ACID)
    assert [c.rank for c in candidates] == sorted(c.rank for c in candidates)


def test_parent_is_never_returned_as_its_own_analogue():
    parent, candidates = _run(ACID)
    assert all(c.analogue.smiles != parent.smiles for c in candidates)


def test_unknown_transformation_keys_are_ignored():
    _, candidates = _run(ACID, keys=("does_not_exist",))
    assert candidates == []


def test_as_row_contains_the_reported_columns():
    _, candidates = _run(ACID, keys=("methyl_ester",))
    row = candidates[0].as_row()
    for column in ("transformation", "delta_tpsa", "delta_wlogp", "verdict", "cleaved_by"):
        assert column in row
