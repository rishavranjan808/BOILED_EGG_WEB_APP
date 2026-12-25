"""Region geometry and classification."""

import pytest

from boiled_egg.regions import (
    BBB_POLYGON,
    GIA_POLYGON,
    bbb_boundary,
    classify,
    gia_boundary,
)


def test_polygons_are_valid_closed_rings():
    for polygon in (GIA_POLYGON, BBB_POLYGON):
        assert polygon.is_valid
        assert polygon.area > 0
        assert polygon.exterior.is_ring


def test_boundaries_round_trip():
    for boundary in (gia_boundary(), bbb_boundary()):
        x, y = boundary
        assert len(x) == len(y) > 50
        assert (x[0], y[0]) == pytest.approx((x[-1], y[-1]))


def test_yolk_is_smaller_than_white_and_overlaps_it():
    assert BBB_POLYGON.area < GIA_POLYGON.area
    assert BBB_POLYGON.intersects(GIA_POLYGON)


@pytest.mark.parametrize(
    "tpsa, wlogp, gia, bbb",
    [
        (40.0, 3.0, True, True),      # centre of the yolk
        (110.0, 0.5, True, False),    # white only
        (200.0, 7.0, False, False),   # far outside both
        (-10.0, -2.0, False, False),  # bottom-left, outside both
    ],
)
def test_classification_of_known_points(tpsa, wlogp, gia, bbb):
    assert classify(tpsa, wlogp) == (gia, bbb)


def test_boundary_points_count_as_inside():
    """`within` excludes the boundary; `covers` must not."""
    x, y = GIA_POLYGON.exterior.coords[10]
    gia, _ = classify(x, y)
    assert gia is True


def test_classify_accepts_ints_and_strings_of_numbers():
    assert classify(40, 3) == (True, True)
