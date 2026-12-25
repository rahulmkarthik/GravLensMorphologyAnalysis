"""Pair simulated galaxies with real ones of similar luminosity and size."""

import numpy as np
from scipy.spatial import cKDTree


def match_magnitude_size(mag, size, catalog_mag, catalog_size, mag_tolerance=0.2, size_tolerance=0.1):
    """Closest catalog galaxy within a magnitude and fractional size tolerance.

    Both inputs are scaled by the *same* tolerances. The thesis version scaled
    each table to [0, 1] by its own range, so its "nearest" galaxies could
    differ by magnitudes in brightness and several times in size.

    Parameters
    ----------
    mag, size : array-like
        Absolute magnitudes and sizes of the simulated galaxies.
    catalog_mag, catalog_size : array-like
        The same for real galaxies, using the same band, cosmology and size unit.
    mag_tolerance : float
        Largest allowed magnitude difference.
    size_tolerance : float
        Largest allowed size ratio minus one (0.1 allows a factor of 1.1 either way).

    Returns
    -------
    numpy.ndarray of int
        Catalog row per simulated galaxy, or -1 without a match. A catalog
        galaxy can be used more than once.
    """
    def features(m, s):
        with np.errstate(divide="ignore", invalid="ignore"):
            columns = [np.asarray(m, float) / mag_tolerance,
                       np.log(np.asarray(s, float)) / np.log1p(size_tolerance)]
        return np.column_stack(columns)

    sim, real = features(mag, size), features(catalog_mag, catalog_size)
    sim_ok = np.flatnonzero(np.isfinite(sim).all(axis=1))
    real_ok = np.flatnonzero(np.isfinite(real).all(axis=1))
    match = np.full(len(sim), -1)
    if len(sim_ok) and len(real_ok):
        distance, index = cKDTree(real[real_ok]).query(sim[sim_ok], p=np.inf)
        found = distance <= 1 + 1e-9
        match[sim_ok[found]] = real_ok[index[found]]
    return match
