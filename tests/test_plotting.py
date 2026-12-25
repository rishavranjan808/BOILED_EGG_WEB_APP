"""Figure construction for both themes."""

import pytest

from boiled_egg.descriptors import evaluate
from boiled_egg.plotting import (
    DEFAULT_THEME,
    _off_range_note,
    figure_bytes,
    interactive_figure,
    off_range_count,
    palette,
    static_figure,
)

CAFFEINE = "CN1C=NC2=C1C(=O)N(C)C(=O)N2C"
GLUCOSE = "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O"  # WLogP below the y-axis


@pytest.fixture
def results():
    return [evaluate(CAFFEINE, name="caffeine"), evaluate(GLUCOSE, name="glucose")]


def test_both_palettes_define_the_same_keys():
    assert palette("light").keys() == palette("dark").keys()


def test_unknown_theme_falls_back_to_the_default():
    assert palette("chartreuse") == palette(DEFAULT_THEME)


def test_default_theme_is_dark_to_match_the_app():
    assert DEFAULT_THEME == "dark"


def test_dark_and_light_backgrounds_differ(results):
    assert palette("dark")["background"] != palette("light")["background"]


@pytest.mark.parametrize("theme", ["light", "dark"])
def test_static_figure_renders_in_both_themes(results, theme):
    data = figure_bytes(static_figure(results, theme=theme), "png")
    assert data[:8] == b"\x89PNG\r\n\x1a\n"


@pytest.mark.parametrize("theme", ["light", "dark"])
def test_interactive_figure_renders_in_both_themes(results, theme):
    figure = interactive_figure(results, theme=theme)
    assert figure.layout.paper_bgcolor == palette(theme)["background"]


def test_pdf_export_is_a_pdf(results):
    assert figure_bytes(static_figure(results), "pdf")[:5] == b"%PDF-"


def test_unsupported_export_format_is_rejected(results):
    with pytest.raises(ValueError):
        figure_bytes(static_figure(results), "bmp")


def test_off_range_molecules_are_counted(results):
    assert off_range_count(results) == 1


def test_off_range_note_agrees_in_number():
    assert _off_range_note(1) == "1 molecule falls outside the plotted range and is not shown"
    assert "3 molecules fall" in _off_range_note(3)
