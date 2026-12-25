"""COSMOS2020 photometry (Weaver et al. 2022): flags and flux corrections.

Follows the catalog's public example notebook. Fluxes are in microjansky, so
``mag_AB = 23.9 - 2.5 log10(flux)``.
"""

import numpy as np
from astropy.io import fits
from astropy.table import Table

from . import paths

#: A_lambda / E(B-V) and magnitude offsets per filter. Offsets are ordered
#: (Farmer+LePhare, Classic+LePhare, Farmer+EAZY, Classic+EAZY).
FILTERS = {
    "CFHT_ustar": (4.674, (-0.023, 0.053, -0.054, -0.021)),
    "CFHT_u": (4.807, (-0.077, -0.006, -0.196, 0.000)),
    "HSC_g": (3.690, (0.073, 0.128, 0.006, 0.055)),
    "HSC_r": (2.715, (0.101, 0.127, 0.090, 0.124)),
    "HSC_i": (2.000, (0.038, 0.094, 0.043, 0.121)),
    "HSC_z": (1.515, (0.036, 0.084, 0.071, 0.121)),
    "HSC_y": (1.298, (0.086, 0.100, 0.118, 0.145)),
    "UVISTA_Y": (1.213, (0.054, 0.049, 0.078, 0.085)),
    "UVISTA_J": (0.874, (0.017, 0.025, 0.047, 0.057)),
    "UVISTA_H": (0.565, (-0.045, -0.044, -0.034, -0.036)),
    "UVISTA_Ks": (0.365, (0.000, 0.000, 0.000, 0.000)),
    "IRAC_CH1": (0.163, (-0.212, -0.087, -0.102, 0.021)),
    "IRAC_CH2": (0.112, (-0.219, -0.111, -0.044, 0.025)),
}

#: Column of the offset tuple for each (catalog, SED code) pair. Before v0.2
#: the two middle entries were swapped, so "Farmer"+"ez" used Classic+LePhare.
OFFSET_INDEX = {
    ("Farmer", "lp"): 0,
    ("Classic", "lp"): 1,
    ("Farmer", "ez"): 2,
    ("Classic", "ez"): 3,
}


def correction_factor(name, ebv, catalog="Farmer", sed_code="lp"):
    """Multiplicative flux correction: Milky Way extinction and zero point."""
    extinction, offsets = FILTERS[name]
    offset = offsets[OFFSET_INDEX[catalog, sed_code]]
    return 10 ** (0.4 * (extinction * np.asarray(ebv, float) - offset))


def ab_magnitude(flux):
    """AB magnitude of a flux in microjansky (NaN where not positive)."""
    flux = np.asarray(flux, dtype=float)
    return 23.9 - 2.5 * np.log10(np.where(flux > 0, flux, np.nan))


def build_farmer_photometry(path=None, sed_code="lp"):
    """Corrected Farmer photometry for sources with ``FLAG_COMBINED == 0``.

    Total fluxes and errors are scaled by the same factor, which preserves
    signal-to-noise. ``photoz`` is LePhare ``lp_zBEST``, hence the ``"lp"``
    default; ``type`` is LePhare ``lp_type`` (0 galaxy, 1 star, 2 X-ray).
    """
    path = paths.FARMER if path is None else path
    with fits.open(paths.require(path), memmap=True) as hdus:
        data = hdus[1].data
        good = np.flatnonzero(data["FLAG_COMBINED"] == 0)

        def column(name):
            return np.ma.filled(data[name][good])

        ebv = column("EBV_MW")
        out = Table({
            "ID": column("ID"),
            "RA": column("ALPHA_J2000"),
            "DEC": column("DELTA_J2000"),
            "photoz": column("lp_zBEST"),
            "type": column("lp_type"),
        })
        for name in FILTERS:
            factor = correction_factor(name, ebv, "Farmer", sed_code)
            for suffix in ("_FLUX", "_FLUXERR"):
                out[name + suffix] = (column(name + suffix) * factor).astype("f4")
    out.meta["SEDCODE"] = sed_code
    return out
