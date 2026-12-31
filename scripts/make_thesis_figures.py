"""Figures of the corrected thesis (docs/thesis/v2) that no notebook writes.

Run from anywhere: ``python scripts/make_thesis_figures.py``. Needs ``data/interim``, the original
stamps, the notebook figures in ``figures/`` and the sky map in ``docs/thesis/v1/figures``.
"""

import shutil
import warnings

import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table
from astropy.units import UnitsWarning
from getdist import MCSamples, plots

from gravlens_analysis import paths, plotting, selection
from gravlens_analysis.catalog import iter_stamps

OUT = paths.REPO / "docs" / "thesis" / "v2" / "figures"
FROM_NOTEBOOKS = ("asymmetry_weights", "matching_fraction", "matching_plane", "matching_reuse",
                  "morphology_archetypes", "sersic_vs_real", "training_distributions")
SAMPLE = (68335, 140249, 168062, 51746)  # the four galaxies of Figure 3 in the submitted thesis
PHYSICAL = {"GINI": (0, 1), "M20": (-4, 0), "CONCPETRO": (1, 8), "Axial_Ratio": (0, 1), "ASYMMETRY": (-0.1, 2)}
Z_BINS = ((0, 1), (1, 2), (2, 3))


def sample_galaxies(catalog):
    rows = [int(np.flatnonzero(catalog["IDENT"] == ident)[0]) for ident in SAMPLE]
    chosen = catalog[rows]
    images = dict(iter_stamps(chosen))
    titles = [f"{r['IDENT']}   F814W = {r['MAG']:.2f}   z = {r['photoz']:.2f}\n"
              f"G = {r['GINI']:.2f}   $M_{{20}}$ = {r['M20']:.2f}   C = {r['CONCPETRO']:.2f}\n"
              f"A = {r['ASYMMETRY']:.2f}   b/a = {r['Axial_Ratio']:.2f}   "
              f"$r_{{1/2}}$ = {r['RHALF'] * r['PIXEL_SCALE']:.2f}\"" for r in chosen]
    return plotting.stamp_grid([images[k] for k in range(len(rows))], titles, ncols=4)


def redshift_evolution(catalog):
    size = np.asarray(catalog["RHALF"]) * np.asarray(catalog["PIXEL_SCALE"])
    panels = {**{n: (np.ma.filled(np.ma.asarray(catalog[n], float), np.nan), plotting.LABELS[n]) for n in PHYSICAL},
              "size": (size, "Half-light radius [arcsec]")}
    limits = {"GINI": (0.2, 0.7), "M20": (-3, -0.5), "CONCPETRO": (2, 5.5), "Axial_Ratio": (0, 1),
              "ASYMMETRY": (0, 0.8), "size": (0, 1)}
    z = np.asarray(catalog["photoz"])
    fig, axes = plt.subplots(2, 3, figsize=(11, 6))
    for ax, name in zip(axes.flat, ("ASYMMETRY", "M20", "GINI", "CONCPETRO", "Axial_Ratio", "size")):
        values, label = panels[name]
        for lo, hi in Z_BINS:
            s = (z > lo) & (z <= hi)
            ax.hist(values[s], bins=30, range=limits[name], density=True, histtype="step", lw=1.8,
                    label=f"{lo} < z ≤ {hi} ({s.sum():,})")
        ax.set(xlabel=label, ylabel="Density")
    axes.flat[0].legend(fontsize=8, frameon=False)
    fig.tight_layout()
    return fig


def corner(parent, training):
    names = ["GINI", "M20", "CONCPETRO", "Axial_Ratio", "photoz", "MAG"]
    limits = {"GINI": (0.2, 0.7), "M20": (-3, 0), "CONCPETRO": (2, 6), "Axial_Ratio": (0.1, 1),
              "photoz": (0, 2), "MAG": (16, 23.5)}
    samples = []
    for table, label, faintest in ((parent, "All matched galaxies", 23.5), (training, "Selected for training", 20)):
        x = np.column_stack([np.ma.filled(np.ma.asarray(table[n], float), np.nan) for n in names])
        inside = np.all([(x[:, i] > limits[n][0]) & (x[:, i] <= limits[n][1]) for i, n in enumerate(names)], axis=0)
        print(f"corner, {label}: {inside.sum():,} of {len(table):,} galaxies shown")
        samples.append(MCSamples(samples=x[inside], names=names, label=label,
                                 labels=["G", "M_{20}", "C", "b/a", "z", r"\mathrm{F814W}"],
                                 ranges={"Axial_Ratio": (None, 1), "photoz": (0, None), "MAG": (None, faintest)},
                                 settings={"smooth_scale_2D": 0.4, "smooth_scale_1D": 0.3}))
    grid = plots.get_subplot_plotter(width_inch=7)
    grid.triangle_plot(samples, filled=True, contour_colors=[plotting.GREY, plotting.BLUE])
    return grid.fig


def main():
    warnings.simplefilter("ignore", UnitsWarning)
    OUT.mkdir(parents=True, exist_ok=True)
    catalog = Table.read(paths.require(paths.MORPHOLOGY_CATALOG))
    physical = np.all([np.ma.filled((catalog[n] >= lo) & (catalog[n] <= hi), False)
                       for n, (lo, hi) in PHYSICAL.items()], axis=0)
    training, _ = selection.split_catalog(catalog)
    print(f"{physical.sum():,} of {len(catalog):,} galaxies have physically possible values")
    for name, fig in (("sample_galaxies", sample_galaxies(catalog)),
                      ("redshift_evolution", redshift_evolution(catalog[physical])),
                      ("corner", corner(catalog, training))):
        fig.savefig(OUT / f"{name}.png", dpi=170, bbox_inches="tight")
        plt.close(fig)
    for name in FROM_NOTEBOOKS:
        shutil.copy2(paths.REPO / "figures" / f"{name}.png", OUT)
    shutil.copy2(OUT.parents[1] / "v1" / "figures" / "sky_coverage.png", OUT)


if __name__ == "__main__":
    main()
