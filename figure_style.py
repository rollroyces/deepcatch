"""The shared style for this repository's figures.

Why this file exists
--------------------
The figures are read at two very different sizes: on a screen, where a
browser scales them to whatever it likes, and in the manuscript, where a
panel can be three inches wide. A figure authored at eleven inches and
scaled down to three keeps its pixel count but loses three quarters of
its type size -- a 10-point label becomes a 3-point label, which is why
the figures used to read as cramped grey smudges in the PDF.

So the figures are drawn at the size they are printed, with type sized
for that size, and saved at 300 DPI. The style lives here so that the
web figure and the paper figure cannot drift into two different-looking
charts of the same numbers, and so that the palette is decided once.

The palette is Okabe-Ito, which stays distinguishable in greyscale and
for the common colour-vision deficiencies. The per-cancer figure used
to put a green next to a red -- the one pair a deuteranope cannot
separate -- so the three specificity levels are a single-hue ordered
ramp instead: specificity is an ordered quantity, and a ramp says so
where three unrelated hues would not.
"""
from __future__ import annotations

__all__ = [
    "FONT",
    "PALETTE",
    "PAPER_DPI",
    "PAPER_WIDTH_IN",
    "SPEC_RAMP",
    "panel_label",
    "style_axes",
]

#: Okabe-Ito: eight colours that stay apart in greyscale and under the
#: common colour-vision deficiencies.
PALETTE = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "green": "#009E73",
    "vermillion": "#D55E00",
    "purple": "#CC79A7",
    "grey": "#4D4D4D",
    "light_grey": "#9E9E9E",
}

#: Ordered ramp for the specificity levels (95% -> 99%): light to dark.
SPEC_RAMP = ("#9ECAE1", "#4292C6", "#08519C")

#: Type sizes in points, at the size the figure is printed.
FONT = {
    "panel": 9.0,
    "label": 8.0,
    "tick": 7.5,
    "legend": 7.5,
    "value": 6.8,
}

#: The manuscript is `\documentclass[11pt]{article}` with 1-inch
#: margins, so its text block is 6.5 inches wide; a figure included at
#: 0.95\textwidth is 6.2 inches wide on the page.
PAPER_WIDTH_IN = 6.2

#: DPI for the paper figures. 300 is the floor for a line-art figure a
#: journal prints; the figures are drawn small enough that the file
#: stays inside the repository's 500 KB-per-figure budget.
PAPER_DPI = 300


def style_axes(ax, *, ylabel: str | None = None,
               xlabel: str | None = None) -> None:
    """Apply the shared type sizes and a quiet frame to one axis."""
    if xlabel:
        ax.set_xlabel(xlabel, fontsize=FONT["label"])
    if ylabel:
        ax.set_ylabel(ylabel, fontsize=FONT["label"])
    ax.tick_params(labelsize=FONT["tick"], length=3, width=0.7)
    ax.grid(True, axis="y", alpha=0.22, linewidth=0.6)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(0.8)


def panel_label(ax, text: str) -> None:
    """Put a panel letter in the axis's own coordinates."""
    ax.text(-0.16, 1.06, text, transform=ax.transAxes,
            fontsize=FONT["panel"], fontweight="bold", ha="left", va="bottom")
