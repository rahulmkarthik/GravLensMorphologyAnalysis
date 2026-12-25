"""Figures shared by the notebooks. Every function returns the figure."""

from itertools import pairwise

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

# Validated colour-blind-safe order; at most three series per panel.
BLUE, ORANGE, AQUA, GREY = "#257de0", "#f47230", "#00b894", "#666666"
plt.rcParams["axes.prop_cycle"] = plt.cycler(color=[BLUE, ORANGE, AQUA])

LABELS = {
    "GINI": "Gini",
    "RPETROreal": "Petrosian radius [Mpc]",
    "M20": r"$M_{20}$",
    "Axial_Ratio": "Axial ratio",
    "CONCPETRO": "Petrosian concentration",
    "RHALFreal": "Half-light radius [Mpc]",
    "ASYMMETRY": "Asymmetry",
    "photoz": "Photometric redshift",
}


def parameter_distributions(sample, parent, weights, ranges, bins=50):
    """Sample, parent and reweighted-sample histograms for each parameter."""
    ncols = 4
    nrows = -(-len(ranges) // ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 3.2 * nrows), squeeze=False)
    for ax in axes.flat[len(ranges):]:
        ax.set_visible(False)
    for ax, (name, limits) in zip(axes.flat, ranges.items()):
        style = {"bins": bins, "range": limits, "density": True, "histtype": "step", "lw": 1.8}
        ax.hist(parent[name], color=GREY, label="All matched stamps", **style)
        ax.hist(sample[name], color=BLUE, label="Selected", **style)
        ax.hist(sample[name], weights=weights[name], color=ORANGE, label="Selected, reweighted", **style)
        ax.set(xlabel=LABELS.get(name, name), ylabel="Density")
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.legend(handles, labels, loc="upper center", ncols=3, frameon=False)
    return fig


def redshift_evolution(catalog, ranges, edges=(0, 0.5, 1.0, 2.0), bins=40):
    """Parameter distributions split by photometric redshift."""
    fig, axes = plt.subplots(1, len(ranges), figsize=(4 * len(ranges), 3.2), squeeze=False)
    z = np.asarray(catalog["photoz"])
    for ax, (name, limits) in zip(axes.flat, ranges.items()):
        for lo, hi in pairwise(edges):
            values = np.asarray(catalog[name])[(z > lo) & (z <= hi)]
            ax.hist(values, bins=bins, range=limits, density=True, histtype="step", lw=1.8, label=f"{lo} < z ≤ {hi}")
        ax.set(xlabel=LABELS.get(name, name), ylabel="Density")
    axes.flat[0].legend(fontsize=8)
    fig.tight_layout()
    return fig


def stamp_grid(images, titles=None, ncols=5):
    """Galaxy stamps on a logarithmic grey scale."""
    nrows = -(-len(images) // ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(2.2 * ncols, 2.8 * nrows), squeeze=False)
    for ax in axes.flat:
        ax.axis("off")
    for k, (ax, image) in enumerate(zip(axes.flat, images)):
        top = np.nanmax(image)
        ax.imshow(np.clip(image, top * 1e-3, None), norm=LogNorm(top * 1e-3, top), cmap="gray", origin="lower")
        if titles is not None:
            ax.set_title(titles[k], fontsize=8)
    fig.tight_layout()
    return fig
