"""BOILED-Egg GIA ("white") and BBB ("yolk") regions in TPSA / WLogP space.

The polygon coordinates come from Daina & Zoete (2016) via pyBOILEDegg and are
stored verbatim in ``data/regions.json`` -- they are reference data, not fitted
here, so they are never recomputed at runtime.
"""

from __future__ import annotations

import json
from functools import lru_cache
from importlib import resources
from typing import Final

from shapely.geometry import Point, Polygon
from shapely.prepared import prep

__all__ = [
    "GIA_POLYGON",
    "BBB_POLYGON",
    "gia_boundary",
    "bbb_boundary",
    "classify",
    "PLOT_XLIM",
    "PLOT_YLIM",
]

# Axis limits used by every plot, so the static export and the interactive
# figure are always directly comparable.
PLOT_XLIM: Final[tuple[float, float]] = (-20.0, 220.0)
PLOT_YLIM: Final[tuple[float, float]] = (-3.0, 8.0)


@lru_cache(maxsize=1)
def _load() -> dict:
    with resources.files("boiled_egg.data").joinpath("regions.json").open(
        "r", encoding="utf-8"
    ) as handle:
        data = json.load(handle)
    for key in ("gia", "bbb"):
        if key not in data or len(data[key]) < 4:
            raise ValueError(f"regions.json is missing a usable '{key}' ring")
    return data


def _polygon(key: str) -> Polygon:
    polygon = Polygon(_load()[key])
    if not polygon.is_valid:  # pragma: no cover - guards corrupted data only
        polygon = polygon.buffer(0)
    return polygon


GIA_POLYGON: Final[Polygon] = _polygon("gia")
BBB_POLYGON: Final[Polygon] = _polygon("bbb")

# Prepared geometries make point-in-polygon ~10x faster for large libraries.
_GIA_PREPARED = prep(GIA_POLYGON)
_BBB_PREPARED = prep(BBB_POLYGON)


def gia_boundary() -> tuple[list[float], list[float]]:
    """Return the GIA ring as (tpsa, wlogp) lists, ready to plot."""
    x, y = GIA_POLYGON.exterior.coords.xy
    return list(x), list(y)


def bbb_boundary() -> tuple[list[float], list[float]]:
    """Return the BBB ring as (tpsa, wlogp) lists, ready to plot."""
    x, y = BBB_POLYGON.exterior.coords.xy
    return list(x), list(y)


def classify(tpsa: float, wlogp: float) -> tuple[bool, bool]:
    """Classify a (TPSA, WLogP) point against the GIA and BBB regions.

    Uses ``covers`` rather than ``within`` so a point lying exactly on a region
    boundary is counted as inside it. ``within`` excludes the boundary, which
    silently mislabels molecules that land on the edge.

    Returns:
        ``(gia, bbb)`` -- True means the point falls inside that region.
    """
    point = Point(float(tpsa), float(wlogp))
    return bool(_GIA_PREPARED.covers(point)), bool(_BBB_PREPARED.covers(point))
