"""Plots of classification results."""

from __future__ import annotations

from pathlib import Path

import matplotlib
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.figure import Figure

from taxseedo.classify import Hit

KINGDOM_COLOURMAPS = {"bacteria": "Oranges", "fungi": "Blues"}
MAX_SLICES = 20
DPI = 600


def _slices(hits: list[Hit]) -> tuple[list[int], list[str], list]:
    shown, rest = hits[:MAX_SLICES], hits[MAX_SLICES:]
    colours = {}
    for kingdom, cmap in KINGDOM_COLOURMAPS.items():
        members = [hit for hit in shown if hit.kingdom == kingdom]
        palette = matplotlib.colormaps[cmap](np.linspace(0.9, 0.2, max(len(members), 1)))
        colours.update({id(hit): colour for hit, colour in zip(members, palette)})
    counts = [hit.count for hit in shown]
    labels = [hit.name for hit in shown]
    slice_colours = [colours.get(id(hit), "grey") for hit in shown]
    if rest:
        counts.append(sum(hit.count for hit in rest))
        labels.append(f"Other ({len(rest)} taxa)")
        slice_colours.append("lightgrey")
    return counts, labels, slice_colours


def _probability_bar(figure: Figure, axes, probability: float) -> None:
    colourbar = figure.colorbar(
        ScalarMappable(Normalize(0, 1), "plasma_r"), cax=axes, orientation="horizontal"
    )
    colourbar.set_ticks([0, 1])
    colourbar.set_label("Probability")
    top = axes.twiny()
    top.set_xlim(0, 1)
    top.set_xticks([probability])
    top.set_xticklabels([f"P(top hit correct) = {probability:.2f}"])


def donut_chart(
    hits: list[Hit], path: str | Path, rank: str, probability: float | None = None
) -> None:
    """Donut chart of unique seed hits per taxon, optionally with a confidence bar."""
    counts, labels, colours = _slices(hits)
    total = sum(counts)
    figure = Figure(layout="constrained")
    if probability is None:
        axes = figure.add_subplot()
    else:
        axes, bar_axes = figure.subplots(2, 1, gridspec_kw={"height_ratios": [15, 1]})
        _probability_bar(figure, bar_axes, probability)
    wedges, _, autotexts = axes.pie(
        counts,
        radius=0.9,
        colors=colours,
        autopct=lambda pct: f"{pct:.1f}%\n({round(pct * total / 100):d} hits)" if pct > 5 else "",
        pctdistance=0.78,
        wedgeprops={"width": 0.4, "edgecolor": None},
    )
    for text in autotexts:
        text.set_fontsize(7)
        text.set_color("white")
    axes.legend(wedges, labels, title=rank.title(), loc="center left", bbox_to_anchor=(1.02, 0.5))
    figure.savefig(path, dpi=DPI, bbox_inches="tight")


def bubble_plot(hits: list[Hit], path: str | Path) -> None:
    """Bubble plot of hits per kingdom, bubble area scaled by log hit count."""
    kingdoms = sorted({hit.kingdom for hit in hits})
    ordered = sorted(hits, key=lambda hit: hit.count)
    counts = np.array([hit.count for hit in ordered], dtype=float)
    spread = np.log(counts.max()) - np.log(counts.min())
    scaled = (np.log(counts) - np.log(counts.min())) / spread if spread else np.ones_like(counts)
    figure = Figure(figsize=(len(kingdoms) + 2, max(4.8, 0.25 * len(ordered))))
    axes = figure.add_subplot()
    axes.scatter(
        [kingdoms.index(hit.kingdom) for hit in ordered],
        range(len(ordered)),
        s=20 + 280 * scaled,
        c=matplotlib.colormaps["gnuplot"](np.linspace(0.1, 0.9, len(ordered))),
        alpha=0.8,
        edgecolors="black",
        linewidths=0.3,
    )
    axes.set_xticks(range(len(kingdoms)), [kingdom.title() for kingdom in kingdoms], fontsize=8)
    axes.set_yticks(range(len(ordered)), [hit.name for hit in ordered], fontsize=7)
    axes.set_xlim(-0.75, len(kingdoms) - 0.25)
    axes.margins(y=0.02)
    figure.savefig(path, dpi=DPI, bbox_inches="tight")
