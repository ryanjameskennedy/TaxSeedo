"""Scatter plot of pairwise ANI against dDDH with species boundaries."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.figure import Figure

from taxseedo.merge import ANI_SPECIES_THRESHOLD, DDDH_COLUMN, DDDH_SPECIES_THRESHOLD

COLOURS = {
    "Intergenus": "darkgrey",
    "Interspecific": "orange",
    "Intraspecific": "lightblue",
    "Isolate": "seagreen",
}
JITTER = 0.5


def plot_distances(table: pd.DataFrame, path: str | Path, seed: int = 0) -> None:
    """Plot ANI (x) against dDDH (y), coloured by relationship."""
    missing = {"ANI", DDDH_COLUMN, "Relationship"} - set(table.columns)
    if missing:
        raise ValueError("Input is missing column(s): " + ", ".join(sorted(missing)))
    rng = np.random.default_rng(seed)
    ani = table["ANI"].to_numpy(float) + rng.uniform(-JITTER, JITTER, len(table))
    dddh = table[DDDH_COLUMN].to_numpy(float) + rng.uniform(-JITTER, JITTER, len(table))
    figure = Figure(figsize=(9, 6))
    axes = figure.add_subplot()
    for relationship, colour in COLOURS.items():
        selected = (table["Relationship"] == relationship).to_numpy()
        if selected.any():
            axes.scatter(
                ani[selected],
                dddh[selected],
                s=40,
                c=colour,
                edgecolors="black",
                linewidths=0.3,
                label=relationship,
            )
    axes.axhline(DDDH_SPECIES_THRESHOLD, linestyle="--", color="grey")
    axes.axvline(ANI_SPECIES_THRESHOLD, linestyle="--", color="grey")
    text = {"color": "grey", "fontsize": 11}
    axes.text(
        ANI_SPECIES_THRESHOLD,
        DDDH_SPECIES_THRESHOLD,
        "Species boundaries ",
        ha="right",
        va="bottom",
        **text,
    )
    axes.text(ani.min(), DDDH_SPECIES_THRESHOLD, "y = 70", va="bottom", **text)
    axes.text(
        ANI_SPECIES_THRESHOLD, dddh.min(), "x = 96", rotation=90, ha="right", va="bottom", **text
    )
    axes.set_xlabel("Average Nucleotide Identity")
    axes.set_ylabel("Digital DNA-DNA Hybridisation")
    axes.legend(title="Relationship", frameon=False)
    figure.savefig(path, dpi=600, bbox_inches="tight")


def visualise(input_file: str | Path, output: str | Path) -> None:
    """Plot the CSV written by ``taxseedo merge``."""
    output = Path(output)
    if output.suffix.lower() not in {".png", ".pdf", ".svg"}:
        output = output.with_name(output.name + ".png")
    output.parent.mkdir(parents=True, exist_ok=True)
    plot_distances(pd.read_csv(input_file), output)
