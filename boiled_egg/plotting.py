"""The BOILED-Egg plot, as an interactive figure and as a static export.

Both figures use the same axis limits and the same region rings, so the PNG a
user downloads matches what they saw on screen.
"""

from __future__ import annotations

import io
from typing import Sequence

from .descriptors import MoleculeResult
from .prodrugs import ProdrugCandidate
from .regions import PLOT_XLIM, PLOT_YLIM, bbb_boundary, gia_boundary

__all__ = [
    "interactive_figure",
    "static_figure",
    "figure_bytes",
    "off_range_count",
    "palette",
]

# Two palettes over the same figures. The app runs dark, but a plot pasted
# into a document or a slide usually wants a white background, so the export
# can be rendered either way.
_PALETTES = {
    "light": {
        "white": "#f2f2f2",      # the GIA region ("the white")
        "white_edge": "#333333",
        "yolk": "#ffd34d",       # the BBB region ("the yolk")
        "yolk_edge": "#c79100",
        "in_domain": "#1f4e9c",
        "out_domain": "#9aa0a6",
        "analogue": "#c0392b",
        "background": "#ffffff",
        "text": "#1a1a1a",
        "grid": "#000000",
        "note": "#b00020",
        "marker_edge": "#ffffff",
    },
    "dark": {
        "white": "#3a4049",
        "white_edge": "#9aa4b2",
        "yolk": "#e8b63a",
        "yolk_edge": "#f5d77a",
        "in_domain": "#5fa8ff",
        "out_domain": "#8b949e",
        "analogue": "#ff6b5a",
        "background": "#0e1117",
        "text": "#e6edf3",
        "grid": "#ffffff",
        "note": "#ff7b72",
        "marker_edge": "#0e1117",
    },
}

DEFAULT_THEME = "dark"


def palette(theme: str | None = None) -> dict:
    """Colour set for a theme name; unknown names fall back to the default."""
    return _PALETTES.get(theme or DEFAULT_THEME, _PALETTES[DEFAULT_THEME])


def off_range_count(results: Sequence[MoleculeResult]) -> int:
    """How many molecules fall outside the plotted axes.

    Such points are invisible on the figure, so the count is shown as a note
    rather than letting the plot quietly under-report the run.
    """
    return sum(
        1
        for r in results
        if not (PLOT_XLIM[0] <= r.tpsa <= PLOT_XLIM[1] and PLOT_YLIM[0] <= r.wlogp <= PLOT_YLIM[1])
    )


def _off_range_note(count: int) -> str:
    if count == 1:
        return "1 molecule falls outside the plotted range and is not shown"
    return f"{count} molecules fall outside the plotted range and are not shown"


def _hover_text(result: MoleculeResult) -> str:
    lines = [
        f"<b>{result.name}</b>",
        f"TPSA {result.tpsa:.2f} &#8491;&#178;",
        f"WLogP {result.wlogp:.2f}",
        f"MW {result.mw:.1f} Da",
        f"GI absorption: {result.gia_label}",
        f"BBB: {result.bbb_label}",
    ]
    if result.source:
        lines.append(f"Source: {result.source}")
    if not result.in_domain:
        lines.append(f"<i>{result.domain_note}</i>")
    return "<br>".join(lines)


def interactive_figure(
    results: Sequence[MoleculeResult],
    candidates: Sequence[ProdrugCandidate] = (),
    *,
    theme: str | None = None,
):
    """Plotly figure: filled GIA/BBB regions, hover details, optional analogues."""
    import plotly.graph_objects as go

    colours = palette(theme)
    gia_x, gia_y = gia_boundary()
    bbb_x, bbb_y = bbb_boundary()

    figure = go.Figure()

    figure.add_trace(
        go.Scatter(
            x=gia_x, y=gia_y, fill="toself", fillcolor=colours["white"],
            line=dict(color=colours["white_edge"], width=1.5),
            name="GI absorption (white)", hoverinfo="skip",
        )
    )
    figure.add_trace(
        go.Scatter(
            x=bbb_x, y=bbb_y, fill="toself", fillcolor=colours["yolk"],
            line=dict(color=colours["yolk_edge"], width=1.5),
            name="BBB penetration (yolk)", hoverinfo="skip",
        )
    )

    in_domain = [r for r in results if r.in_domain]
    out_domain = [r for r in results if not r.in_domain]

    for subset, colour, label, symbol in (
        (in_domain, colours["in_domain"], "Molecules", "circle"),
        (out_domain, colours["out_domain"], "Out of applicability domain", "x"),
    ):
        if not subset:
            continue
        figure.add_trace(
            go.Scatter(
                x=[r.tpsa for r in subset],
                y=[r.wlogp for r in subset],
                mode="markers",
                marker=dict(size=10, color=colour, symbol=symbol,
                            line=dict(width=1, color=colours["marker_edge"])),
                name=label,
                text=[_hover_text(r) for r in subset],
                hovertemplate="%{text}<extra></extra>",
                customdata=[r.smiles for r in subset],
            )
        )

    if candidates:
        # Parent-to-analogue connectors, so the permeability shift is visible
        # as a direction rather than two unrelated points.
        for candidate in candidates:
            figure.add_trace(
                go.Scatter(
                    x=[candidate.parent.tpsa, candidate.analogue.tpsa],
                    y=[candidate.parent.wlogp, candidate.analogue.wlogp],
                    mode="lines",
                    line=dict(color=colours["analogue"], width=1, dash="dot"),
                    showlegend=False, hoverinfo="skip",
                )
            )
        figure.add_trace(
            go.Scatter(
                x=[c.analogue.tpsa for c in candidates],
                y=[c.analogue.wlogp for c in candidates],
                mode="markers",
                marker=dict(size=9, color=colours["analogue"], symbol="diamond",
                            line=dict(width=1, color=colours["marker_edge"])),
                name="Prodrug analogues",
                text=[
                    f"<b>{c.analogue.name}</b><br>{c.transformation.name}"
                    f"<br>&#916;TPSA {c.delta_tpsa:+.2f}"
                    f"<br>&#916;WLogP {c.delta_wlogp:+.2f}"
                    f"<br>{c.verdict}"
                    for c in candidates
                ],
                hovertemplate="%{text}<extra></extra>",
            )
        )

    hidden = off_range_count(results)
    if hidden:
        figure.add_annotation(
            text=_off_range_note(hidden),
            xref="paper", yref="paper", x=0, y=-0.13,
            showarrow=False, font=dict(size=11, color=colours["note"]), align="left",
        )

    figure.update_layout(
        xaxis=dict(
            title="TPSA (&#8491;&#178;)", range=list(PLOT_XLIM), zeroline=False,
            gridcolor=colours["white_edge"], linecolor=colours["white_edge"],
        ),
        yaxis=dict(
            title="WLogP", range=list(PLOT_YLIM), zeroline=False,
            gridcolor=colours["white_edge"], linecolor=colours["white_edge"],
        ),
        title="BOILED-Egg: predicted GI absorption and BBB penetration",
        plot_bgcolor=colours["background"],
        paper_bgcolor=colours["background"],
        font=dict(color=colours["text"]),
        legend=dict(orientation="h", yanchor="bottom", y=1.02, x=0),
        margin=dict(l=70, r=30, t=90, b=60),
        height=620,
        hovermode="closest",
    )
    return figure


def static_figure(
    results: Sequence[MoleculeResult],
    candidates: Sequence[ProdrugCandidate] = (),
    *,
    annotate: bool = False,
    theme: str | None = None,
):
    """Matplotlib figure for download. The caller must close it."""
    import matplotlib

    matplotlib.use("Agg", force=False)  # no GUI backend on a server
    import matplotlib.pyplot as plt

    colours = palette(theme)
    gia_x, gia_y = gia_boundary()
    bbb_x, bbb_y = bbb_boundary()

    figure, axes = plt.subplots(figsize=(12, 8), dpi=150)
    figure.patch.set_facecolor(colours["background"])
    axes.set_facecolor(colours["background"])
    for spine in axes.spines.values():
        spine.set_color(colours["white_edge"])
    axes.tick_params(colors=colours["text"])

    axes.fill(gia_x, gia_y, color=colours["white"], ec=colours["white_edge"], lw=1.5,
              zorder=1, label="GI absorption (white)")
    axes.fill(bbb_x, bbb_y, color=colours["yolk"], ec=colours["yolk_edge"], lw=1.5,
              zorder=2, label="BBB penetration (yolk)")

    in_domain = [r for r in results if r.in_domain]
    out_domain = [r for r in results if not r.in_domain]

    if in_domain:
        axes.scatter([r.tpsa for r in in_domain], [r.wlogp for r in in_domain],
                     s=55, color=colours["in_domain"], ec=colours["marker_edge"],
                     lw=0.8, zorder=4, label="Molecules")
    if out_domain:
        axes.scatter([r.tpsa for r in out_domain], [r.wlogp for r in out_domain],
                     s=60, color=colours["out_domain"], marker="x", lw=1.6,
                     zorder=4, label="Out of applicability domain")

    if candidates:
        for candidate in candidates:
            axes.plot(
                [candidate.parent.tpsa, candidate.analogue.tpsa],
                [candidate.parent.wlogp, candidate.analogue.wlogp],
                color=colours["analogue"], lw=0.9, ls=":", zorder=3,
            )
        axes.scatter([c.analogue.tpsa for c in candidates],
                     [c.analogue.wlogp for c in candidates],
                     s=50, color=colours["analogue"], marker="D",
                     ec=colours["marker_edge"], lw=0.8,
                     zorder=5, label="Prodrug analogues")

    if annotate and len(results) <= 30:
        for result in results:
            axes.annotate(result.name, (result.tpsa, result.wlogp),
                          textcoords="offset points", xytext=(6, 4), fontsize=7,
                          color=colours["text"])

    axes.set_xlim(*PLOT_XLIM)
    axes.set_ylim(*PLOT_YLIM)
    axes.set_xlabel("TPSA (\u00c5\u00b2)", color=colours["text"])
    axes.set_ylabel("WLogP", color=colours["text"])
    axes.set_title("BOILED-Egg: predicted GI absorption and BBB penetration",
                   color=colours["text"])
    axes.grid(alpha=0.15, zorder=0, color=colours["grid"])
    legend = axes.legend(loc="upper right", framealpha=0.9,
                         facecolor=colours["background"],
                         edgecolor=colours["white_edge"])
    for text in legend.get_texts():
        text.set_color(colours["text"])

    hidden = off_range_count(results)
    if hidden:
        axes.text(
            0.01, -0.12, _off_range_note(hidden), transform=axes.transAxes,
            fontsize=9, color=colours["note"], va="top",
        )

    figure.tight_layout()
    return figure


def figure_bytes(figure, fmt: str = "png") -> bytes:
    """Serialize a matplotlib figure, closing it afterwards.

    ``fmt`` must be a real format name; the earlier version shipped a JPEG under
    a ``pdf_buffer`` name with a broken ``application/`` MIME type.
    """
    import matplotlib.pyplot as plt

    if fmt not in {"png", "pdf", "svg", "jpeg"}:
        raise ValueError(f"unsupported export format: {fmt!r}")
    buffer = io.BytesIO()
    try:
        figure.savefig(buffer, format=fmt, bbox_inches="tight",
                       facecolor=figure.get_facecolor())
    finally:
        plt.close(figure)
    buffer.seek(0)
    return buffer.getvalue()
