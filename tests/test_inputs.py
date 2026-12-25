"""Input parsing: SDF, SMILES text and CSV."""

import pytest
from rdkit import Chem

from boiled_egg.inputs import (
    MAX_FILE_BYTES,
    InputTooLargeError,
    iter_csv,
    iter_sdf,
    iter_smiles_text,
)

CAFFEINE = "CN1C=NC2=C1C(=O)N(C)C(=O)N2C"
ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"


def _sdf_bytes(pairs):
    writer_output = []
    for name, smiles in pairs:
        mol = Chem.MolFromSmiles(smiles)
        mol.SetProp("_Name", name)
        writer_output.append(Chem.MolToMolBlock(mol) + "$$$$\n")
    return "".join(writer_output).encode("utf-8")


def test_sdf_reads_names_and_molecules():
    data = _sdf_bytes([("caffeine", CAFFEINE), ("aspirin", ASPIRIN)])
    problems = []
    molecules = list(iter_sdf(data, "test.sdf", problems))
    assert [m.name for m in molecules] == ["caffeine", "aspirin"]
    assert problems == []


def test_sdf_unnamed_molecule_gets_positional_name():
    mol = Chem.MolFromSmiles(CAFFEINE)
    data = (Chem.MolToMolBlock(mol) + "$$$$\n").encode("utf-8")
    molecules = list(iter_sdf(data, "unnamed.sdf", []))
    assert molecules[0].name == "unnamed.sdf#1"


def test_sdf_bad_record_is_reported_not_dropped_silently():
    good = _sdf_bytes([("caffeine", CAFFEINE)])
    broken = b"not a molblock at all\n$$$$\n"
    problems = []
    molecules = list(iter_sdf(broken + good, "mixed.sdf", problems))
    assert len(molecules) == 1
    assert len(problems) == 1
    assert "record 1" in problems[0].position


def test_oversized_file_is_rejected():
    with pytest.raises(InputTooLargeError):
        list(iter_sdf(b"x" * (MAX_FILE_BYTES + 1), "huge.sdf", []))


def test_smiles_text_with_names_blanks_and_comments():
    text = f"{CAFFEINE} caffeine\n\n# a comment\n{ASPIRIN}\nbroken_smiles\n"
    problems = []
    molecules = list(iter_smiles_text(text, problems=problems))
    assert [m.name for m in molecules] == ["caffeine", ASPIRIN]
    assert len(problems) == 1
    assert problems[0].position == "line 5"


def test_csv_detects_smiles_and_name_columns():
    data = f"compound_name,smiles\nCaffeine,{CAFFEINE}\nAspirin,{ASPIRIN}\n".encode()
    molecules = list(iter_csv(data, "library.csv", []))
    assert [m.name for m in molecules] == ["Caffeine", "Aspirin"]


def test_csv_column_detection_is_case_insensitive():
    data = f"NAME,SMILES\nCaffeine,{CAFFEINE}\n".encode()
    assert list(iter_csv(data, "upper.csv", []))[0].name == "Caffeine"


def test_csv_without_smiles_column_raises_a_clear_error():
    with pytest.raises(ValueError, match="no SMILES column"):
        list(iter_csv(b"name,mass\nfoo,1\n", "bad.csv", []))


def test_csv_bad_row_is_reported_with_its_row_number():
    data = f"smiles\n{CAFFEINE}\nnope%%\n".encode()
    problems = []
    molecules = list(iter_csv(data, "rows.csv", problems))
    assert len(molecules) == 1
    assert problems[0].position == "row 3"


def test_csv_handles_a_utf8_bom():
    data = ("\ufeff" + f"smiles,name\n{CAFFEINE},Caffeine\n").encode("utf-8")
    assert list(iter_csv(data, "bom.csv", []))[0].name == "Caffeine"


def test_blank_rows_are_skipped_without_a_problem_record():
    data = f"smiles\n{CAFFEINE}\n\n".encode()
    problems = []
    assert len(list(iter_csv(data, "blank.csv", problems))) == 1
    assert problems == []


def test_a_bad_record_does_not_abort_the_rest_of_the_file():
    """Regression: SDMolSupplier stops at the first unparseable record.

    A malformed entry at the top of a file used to discard every molecule
    after it without any indication that data had been lost.
    """
    good = _sdf_bytes([("caffeine", CAFFEINE), ("aspirin", ASPIRIN)])
    broken = b"not a molblock at all\n$$$$\n"
    problems = []
    molecules = list(iter_sdf(broken + good, "mixed.sdf", problems))
    assert [m.name for m in molecules] == ["caffeine", "aspirin"]
    assert len(problems) == 1


def test_bad_records_interleaved_between_good_ones():
    broken = b"garbage\n$$$$\n"
    data = (
        _sdf_bytes([("one", CAFFEINE)])
        + broken
        + _sdf_bytes([("two", ASPIRIN)])
        + broken
    )
    problems = []
    molecules = list(iter_sdf(data, "interleaved.sdf", problems))
    assert [m.name for m in molecules] == ["one", "two"]
    assert len(problems) == 2


def test_sd_data_fields_are_read_for_the_name():
    mol = Chem.MolFromSmiles(CAFFEINE)
    block = Chem.MolToMolBlock(mol)  # no title line name
    record = f"{block}>  <compound_name>\nTheophylline derivative\n\n$$$$\n"
    molecules = list(iter_sdf(record.encode(), "props.sdf", []))
    assert molecules[0].name == "Theophylline derivative"


def test_crlf_line_endings_are_handled():
    data = _sdf_bytes([("caffeine", CAFFEINE)]).replace(b"\n", b"\r\n")
    assert len(list(iter_sdf(data, "crlf.sdf", []))) == 1


def test_file_without_a_trailing_delimiter_still_yields_its_last_record():
    data = _sdf_bytes([("caffeine", CAFFEINE)]).replace(b"$$$$\n", b"")
    assert len(list(iter_sdf(data, "no_delimiter.sdf", []))) == 1
