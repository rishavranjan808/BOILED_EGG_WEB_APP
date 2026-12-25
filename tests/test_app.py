"""End-to-end tests of the Streamlit app via Streamlit's AppTest harness.

These exercise the real script: widgets, caching, the dataframes rendered and
the download buttons, without a browser.
"""

import pathlib

import pytest

from streamlit.testing.v1 import AppTest

APP = str(pathlib.Path(__file__).resolve().parents[1] / "frontend.py")

CAFFEINE = "CN1C=NC2=C1C(=O)N(C)C(=O)N2C"
DIAZEPAM = "CN1c2ccc(Cl)cc2C(=NCC1=O)c1ccccc1"
ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
GLUCOSE = "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O"

TIMEOUT = 120


def _app() -> AppTest:
    return AppTest.from_file(APP, default_timeout=TIMEOUT)


def test_app_starts_and_asks_for_input():
    at = _app().run()
    assert not at.exception
    assert any("Upload a file or paste SMILES" in i.value for i in at.info)


def test_pasted_smiles_produce_a_results_table():
    at = _app().run()
    at.text_area[0].set_value(f"{CAFFEINE} caffeine\n{DIAZEPAM} diazepam").run()
    assert not at.exception

    frame = at.dataframe[0].value
    assert len(frame) == 2
    assert set(frame["Name"]) == {"caffeine", "diazepam"}
    assert frame.loc[frame["Name"] == "diazepam", "BBB"].iloc[0] == "Yes"


def test_metrics_report_the_run():
    at = _app().run()
    at.text_area[0].set_value(f"{CAFFEINE}\n{DIAZEPAM}\n{GLUCOSE}").run()
    values = {m.label: m.value for m in at.metric}
    assert values["Molecules"] == "3"
    assert values["Out of domain"] == "1"


def test_unparseable_smiles_is_reported_not_silently_dropped():
    at = _app().run()
    at.text_area[0].set_value(f"{CAFFEINE} good\nnot_a_molecule bad").run()
    assert not at.exception
    assert {m.label: m.value for m in at.metric}["Not parsed"] == "1"


def test_all_invalid_input_shows_an_error_and_stops():
    at = _app().run()
    at.text_area[0].set_value("%%%%\n&&&&").run()
    assert not at.exception
    assert any("No valid molecules" in e.value for e in at.error)


def test_duplicate_structures_are_collapsed_into_one_row():
    at = _app().run()
    at.text_area[0].set_value(f"{ASPIRIN} first\n{ASPIRIN} second").run()
    assert len(at.dataframe[0].value) == 1


def test_download_buttons_are_offered():
    at = _app().run()
    at.text_area[0].set_value(CAFFEINE).run()
    labels = [b.label for b in at.download_button]
    assert "Download CSV" in labels
    assert "Download plot (PNG)" in labels
    assert "Download plot (PDF)" in labels


def test_disabling_standardization_changes_the_reported_structure():
    salt = "Cl.CN1CCC[C@H]1c1cccnc1"

    at = _app().run()
    at.text_area[0].set_value(salt).run()
    assert "Cl" not in at.dataframe[0].value["SMILES"].iloc[0]

    at.sidebar.checkbox[0].set_value(False).run()
    assert "Cl" in at.dataframe[0].value["SMILES"].iloc[0]


def test_prodrug_enumeration_produces_an_analogue_table():
    at = _app().run()
    at.text_area[0].set_value(f"{ASPIRIN} aspirin").run()

    prodrug_toggle = next(c for c in at.sidebar.checkbox if "prodrug" in c.label.lower())
    prodrug_toggle.set_value(True).run()
    assert not at.exception

    assert any("Prodrug analogues of aspirin" in h.value for h in at.subheader)
    analogues = at.dataframe[1].value
    assert len(analogues) > 0
    for column in ("Transformation", "\u0394TPSA", "\u0394WLogP", "Verdict"):
        assert column in analogues.columns


def test_molecule_with_no_maskable_group_says_so():
    at = _app().run()
    at.text_area[0].set_value("c1ccccc1 benzene").run()
    next(c for c in at.sidebar.checkbox if "prodrug" in c.label.lower()).set_value(True).run()
    assert any("No applicable masking sites" in i.value for i in at.info)


def test_out_of_domain_molecules_are_listed_separately():
    at = _app().run()
    at.text_area[0].set_value(f"{CAFFEINE}\n{GLUCOSE}").run()
    assert not at.exception
    assert {m.label: m.value for m in at.metric}["Out of domain"] == "1"
