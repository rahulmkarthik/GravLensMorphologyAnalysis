"""Quality cuts and the training/validation split."""

from importlib.resources import files

import numpy as np

#: Cuts used by paltas (Wagner-Carena et al. 2023) for COSMOS lensing sources.
TRAINING_CUTS = {
    "faintest_mag": 20.0,       # F814W mag_auto, strictly brighter
    "min_size_pixels": 50,      # smaller side of the stamp
    "max_z": 1.0,               # photometric redshift, strictly below
    "min_flux_radius": 10.0,    # pixels, strictly larger
}


def load_index_list(name):
    """Load ``"bad"`` or ``"val"`` galaxies from the lists shipped with paltas.

    The numbers are **row indices** into ``real_galaxy_catalog_23.5.fits``
    (column ``ROW`` here), not ``IDENT`` values.
    """
    # val_galaxies.csv has a leading counter column; the index is the last one.
    text = files(__package__).joinpath("resources", f"{name}_galaxies.csv").read_text("utf-8-sig")
    return np.array([line.split(",")[-1] for line in text.split()], dtype=int)


def quality_mask(catalog, faintest_mag, min_size_pixels, max_z, min_flux_radius):
    """Boolean mask equivalent to paltas ``COSMOSCatalog._passes_cuts``."""
    size = np.minimum(catalog["size_x"], catalog["size_y"])
    return np.asarray(
        (catalog["mag_auto"] < faintest_mag)
        & (size >= min_size_pixels)
        & (catalog["photoz"] < max_z)
        & (catalog["flux_radius"] > min_flux_radius)
    )


def split_catalog(catalog, cuts=None):
    """Return disjoint ``(training, validation)`` tables.

    Training galaxies pass ``cuts`` and are on neither paltas list. Validation
    galaxies are those on the ``val`` list, all of which pass the default cuts.
    """
    row = np.asarray(catalog["ROW"])
    validation = np.isin(row, load_index_list("val"))
    excluded = validation | np.isin(row, load_index_list("bad"))
    training = quality_mask(catalog, **(cuts or TRAINING_CUTS)) & ~excluded
    return catalog[training], catalog[validation]


def percentile_neighbours(values, ident, quantile):
    """Indices of the three galaxies around a quantile of ``values``, the same on every platform.

    Many galaxies can share a value, so ``np.argsort`` alone picks different
    ones on different platforms. Ties are broken by ``ident``, which must be
    unique, so the result depends only on the data. Raises ``ValueError`` if the
    quantile leaves fewer than three galaxies, or if ``values`` has masked or
    non-finite entries, rather than returning a shorter selection.
    """
    if np.ma.is_masked(values) or not np.all(np.isfinite(np.ma.getdata(values))):
        raise ValueError("values must be finite and unmasked")
    if np.ma.is_masked(ident):
        raise ValueError("ident must be unmasked")
    if not np.isfinite(quantile):
        raise ValueError("quantile must be finite")
    values, ident = np.asarray(values), np.asarray(ident)
    if values.ndim != 1 or values.shape != ident.shape:
        raise ValueError("values and ident must be 1-D and the same length")
    if len(np.unique(ident)) != len(ident):
        raise ValueError("ident must be unique")
    middle = int(quantile * len(values))
    if not 1 <= middle <= len(values) - 2:
        raise ValueError(f"quantile {quantile} leaves fewer than three galaxies in {len(values)}")
    order = np.lexsort((ident, values))
    return order[middle - 1:middle + 2]
