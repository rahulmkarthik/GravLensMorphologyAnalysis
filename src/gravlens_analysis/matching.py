"""Pair simulated galaxies with real ones of similar luminosity and size."""

import numpy as np
from scipy.spatial import cKDTree


def as_float(values):
    """Float array with masked entries (astropy MaskedColumn, numpy masked array) set to NaN."""
    return np.ma.filled(np.ma.asarray(values, dtype=float), np.nan)


def _check_match(match, n_catalog=None):
    if np.ma.is_masked(match):
        raise ValueError("match must not be masked; use -1 for no match")
    match = np.asarray(match)
    if match.size == 0:
        return match.astype(int)
    if not np.issubdtype(match.dtype, np.integer) or np.issubdtype(match.dtype, np.bool_):
        raise ValueError("match must hold integer catalog rows, as match_magnitude_size returns")
    if match.min() < -1 or (n_catalog is not None and match.max() >= n_catalog):
        raise ValueError("match holds indices outside the catalog")
    return match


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
    if not all(np.isfinite(x) and x > 0 for x in (mag_tolerance, size_tolerance)):
        raise ValueError("mag_tolerance and size_tolerance must be positive and finite")

    def features(m, s):
        with np.errstate(divide="ignore", invalid="ignore"):
            columns = [as_float(m) / mag_tolerance, np.log(as_float(s)) / np.log1p(size_tolerance)]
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


#: Default magnitude column for matching: rest-frame Bessell B absolute magnitude (``kcorrection.py`` for the real
#: galaxies, SkyPy's ``M`` for the simulated ones). ``"MAGabs"`` (observed F814W, no K-correction) was the default
#: before; pass ``magnitude="MAGabs"`` to reproduce it.
DEFAULT_MAGNITUDE = "MB_rest"
DEFAULT_SIZE = "RHALFreal"


def match_catalogs(sim, real, magnitude=DEFAULT_MAGNITUDE, size=DEFAULT_SIZE, **tolerances):
    """``match_magnitude_size`` on two tables that share the ``magnitude`` and ``size`` columns."""
    for table, name in ((sim, "simulated"), (real, "real")):
        missing = [c for c in (magnitude, size) if c not in table.colnames]
        if missing:
            raise KeyError(f"{name} table lacks {missing}; see kcorrection.add_rest_frame_magnitudes")
    return match_magnitude_size(sim[magnitude], sim[size], real[magnitude], real[size], **tolerances)


def fraction_matched(mag, match, bins):
    """Fraction of simulated galaxies with a match, per magnitude bin.

    Returns ``(fraction, matched, total)`` per bin; ``fraction`` is NaN for an empty bin. Galaxies outside
    ``bins`` or with a non-finite magnitude are left out. ``bins`` is as for ``numpy.histogram``; an integer
    gives edges spanning the finite magnitudes of all galaxies, matched or not.
    """
    mag, found = as_float(mag), _check_match(match) >= 0
    if mag.shape != found.shape:
        raise ValueError("mag and match must have the same length")
    finite = np.isfinite(mag)
    edges = np.histogram_bin_edges(mag[finite], bins)
    total, _ = np.histogram(mag[finite], edges)
    matched, _ = np.histogram(mag[finite & found], edges)
    with np.errstate(divide="ignore", invalid="ignore"):
        fraction = np.where(total > 0, matched / total, np.nan)
    return fraction, matched, total


def reuse_counts(match, n_catalog):
    """How many simulated galaxies were matched to each of the ``n_catalog`` real galaxies."""
    match = _check_match(match, n_catalog)
    return np.bincount(match[match >= 0], minlength=n_catalog)
