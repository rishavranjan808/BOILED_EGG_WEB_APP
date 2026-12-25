"""Descriptors, standardization and applicability domain.

Reference values are RDKit's TPSA (S and P included) and Wildman-Crippen LogP,
which are the descriptors the BOILED-Egg model is applied to here. They are
pinned so a future RDKit upgrade that changes a descriptor is caught by CI
rather than silently changing predictions.
"""

import pytest

from boiled_egg.descriptors import MAX_PARENT_MW, evaluate, evaluate_mol
from boiled_egg.standardize import StandardizationError, backend_name

CAFFEINE = "CN1C=NC2=C1C(=O)N(C)C(=O)N2C"
DIAZEPAM = "CN1c2ccc(Cl)cc2C(=NCC1=O)c1ccccc1"
ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
GLUCOSE = "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O"


@pytest.mark.parametrize(
    "smiles, tpsa, wlogp",
    [
        (CAFFEINE, 61.82, -1.03),
        (DIAZEPAM, 32.67, 3.15),
        (ASPIRIN, 63.60, 1.31),
    ],
)
def test_reference_descriptor_values(smiles, tpsa, wlogp):
    result = evaluate(smiles)
    assert result.tpsa == pytest.approx(tpsa, abs=0.05)
    assert result.wlogp == pytest.approx(wlogp, abs=0.05)


def test_diazepam_is_brain_penetrant_and_absorbed():
    result = evaluate(DIAZEPAM, name="diazepam")
    assert result.in_domain
    assert result.gia is True
    assert result.bbb is True


def test_a_bbb_molecule_is_also_inside_the_white():
    """The yolk overlaps the white, so BBB implies GIA for these coordinates."""
    result = evaluate(DIAZEPAM)
    assert not (result.bbb and not result.gia)


def test_salt_is_reduced_to_its_neutral_parent():
    result = evaluate("[Na+].CC(=O)[O-]", name="sodium acetate")
    assert result.smiles == "CC(=O)O"
    assert result.standardized is True
    assert "mixture" not in result.domain_flags


def test_hydrochloride_salt_is_stripped():
    salt = evaluate("Cl.CN1CCC[C@H]1c1cccnc1")
    free_base = evaluate("CN1CCC[C@H]1c1cccnc1")
    assert salt.smiles == free_base.smiles
    assert salt.tpsa == free_base.tpsa


def test_quaternary_ammonium_stays_charged():
    result = evaluate("C[N+](C)(C)CCO.[Cl-]", name="choline chloride")
    assert "[N+]" in result.smiles


def test_standardization_can_be_disabled():
    from rdkit import Chem

    mol = Chem.MolFromSmiles("[Na+].CC(=O)[O-]")
    result = evaluate_mol(mol, standardize_input=False)
    assert "Na" in result.smiles
    assert "mixture" in result.domain_flags


def test_out_of_domain_labels_are_unreliable_not_a_guess():
    result = evaluate(GLUCOSE, name="glucose")
    assert result.in_domain is False
    assert result.gia_label == "Unreliable"
    assert result.bbb_label == "Unreliable"
    assert result.domain_note


@pytest.mark.parametrize(
    "smiles, flag",
    [
        ("[Fe]", "non_organic"),
        ("O", "no_carbon"),
        ("C" * 60, "too_heavy"),
    ],
)
def test_applicability_flags(smiles, flag):
    try:
        result = evaluate(smiles)
    except StandardizationError:
        pytest.skip(f"{smiles!r} is not parseable in this RDKit build")
    assert flag in result.domain_flags


def test_peptide_like_molecules_are_flagged():
    tripeptide = "NC(C)C(=O)NC(C)C(=O)NC(C)C(=O)O"
    assert "peptide_like" in evaluate(tripeptide).domain_flags


def test_heavy_molecule_threshold_is_respected():
    light = evaluate(ASPIRIN)
    assert light.mw < MAX_PARENT_MW
    assert "too_heavy" not in light.domain_flags


def test_invalid_smiles_raises():
    with pytest.raises(StandardizationError):
        evaluate("this is not a molecule")


def test_evaluate_mol_rejects_none():
    with pytest.raises(StandardizationError):
        evaluate_mol(None)


def test_inchikey_is_populated_or_empty_never_wrong_length():
    key = evaluate(CAFFEINE).inchikey
    assert key == "" or len(key) == 27


def test_backend_name_is_reported():
    assert backend_name() in {"chembl_structure_pipeline", "rdkit.MolStandardize"}


def test_as_row_is_serializable():
    row = evaluate(ASPIRIN, name="aspirin").as_row()
    assert row["name"] == "aspirin"
    assert "domain_flags" not in row
    assert "domain_note" in row
