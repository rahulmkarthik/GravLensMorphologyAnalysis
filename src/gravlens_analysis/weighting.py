"""Weights that make a down-selected sample follow its parent distribution."""

import numpy as np

#: Asymmetry range up to version 0.2. It gives 41% of the training sample zero weight (asymmetry above 0.1).
ASYMMETRY_RANGE_V02 = (0.0, 0.1)
#: Default asymmetry range: every finite Cassata asymmetry in the parent catalog (-0.014 to 0.963) lies inside,
#: so no training galaxy gets zero asymmetry weight for falling outside the histogram. With the default 100 bins each
#: asymmetry bin is about ten times wider than before; notebook 3 shows how the weights depend on that.
ASYMMETRY_RANGE = (-0.02, 1.0)


def make_ranges(asymmetry_range=ASYMMETRY_RANGE):
    """Histogram range per morphology parameter (sizes in physical Mpc), with the given asymmetry range."""
    return {
        "GINI": (0.3, 0.7),
        "RPETROreal": (0.0, 0.03),
        "M20": (-3.0, 0.0),
        "Axial_Ratio": (0.1, 1.0),
        "CONCPETRO": (2.0, 6.0),
        "RHALFreal": (0.0, 0.01),
        "ASYMMETRY": tuple(asymmetry_range),
    }


#: Default ranges. ``RANGES_V02`` reproduces the weights of version 0.2 (the files in ``data/processed``).
RANGES = make_ranges()
RANGES_V02 = make_ranges(ASYMMETRY_RANGE_V02)


def compute_weights(sample, parent, value_range, bins=100, cap_percentile=95):
    """Histogram-ratio weights for one parameter.

    Each bin gets ``N_parent / N_sample``. Bin weights are capped at
    ``cap_percentile`` (taken over all bins) so that a few sparsely populated
    bins cannot dominate, then normalised to sum to one *over bins*. Relative
    weights are what matter; they do not sum to one over galaxies.

    Parameters
    ----------
    sample, parent : array-like
        Parameter values of the selected sample and of the parent population.
    value_range : (float, float)
        Histogram range. Sample values outside it (or non-finite) get weight 0.
    cap_percentile : float or None
        ``None`` disables capping.

    Returns
    -------
    numpy.ndarray
        One weight per element of ``sample``, in the same order.
    """
    sample = np.asarray(sample, dtype=float)
    parent = np.asarray(parent, dtype=float)
    n_sample, edges = np.histogram(sample[np.isfinite(sample)], bins, value_range)
    n_parent, _ = np.histogram(parent[np.isfinite(parent)], edges)

    ratio = np.divide(n_parent, n_sample, out=np.zeros(bins), where=n_sample > 0)
    if cap_percentile is not None:
        ratio = np.minimum(ratio, np.percentile(ratio, cap_percentile))
    if ratio.sum() > 0:
        ratio /= ratio.sum()

    inside = (sample >= edges[0]) & (sample <= edges[-1])
    weights = np.zeros(sample.shape)
    index = np.searchsorted(edges, sample[inside], side="right") - 1
    weights[inside] = ratio[np.minimum(index, bins - 1)]  # last bin is closed
    return weights


def compute_all_weights(sample, parent, ranges=RANGES, **kwargs):
    """Weights for every parameter in ``ranges``; dict of name -> array."""
    return {
        name: compute_weights(sample[name], parent[name], limits, **kwargs)
        for name, limits in ranges.items()
    }
