"""SkyPy galaxy catalogs from upstream slsim, in the same band, cosmology and units as the real catalog.

The real galaxies (``catalog.build_morphology_catalog``) have F814W magnitudes and Cassata half-light
radii. Their ``MAGabs`` is the apparent magnitude minus the distance modulus (luminosity distance,
no K-correction) and ``RHALFreal`` is the proper half-light radius in Mpc, both with Planck13.
:func:`simulate_galaxies` gives the simulated galaxies the same two columns, computed by the same
functions, so :func:`matching.match_magnitude_size` compares like with like.

slsim, SkyPy and speclite are optional: install upstream slsim to use this module (see
``docs/matching.md``).
"""

from importlib.resources import files

import astropy.units as u
import numpy as np
from astropy.cosmology import Planck13

from .catalog import absolute_magnitude, physical_size
from .matching import as_float

#: speclite name of the HST ACS/WFC F814W response shipped in ``resources/``.
F814W = "hstacs-f814w"

#: Magnitude columns written by slsim's SkyPy configurations, and the filters they use.
SLSIM_MAG_COLUMNS = "mag_g, mag_r, mag_i, mag_z, mag_y"
SLSIM_FILTERS = "filters: ['lsst2016-g', 'lsst2016-r', 'lsst2016-i', 'lsst2016-z', 'lsst2016-y']"
SLSIM_COSMOLOGY = "cosmology: !astropy.cosmology.default_cosmology.get []"


def load_f814w():
    """Register the F814W response with speclite (idempotent) and return it."""
    import speclite.filters

    path = files(__package__).joinpath("resources", F814W + ".ecsv")
    return speclite.filters.load_filter(str(path))


def prepare_config(config_text, cosmology=Planck13):
    """Return an slsim SkyPy configuration that computes ``mag_F814W`` in ``cosmology``.

    Keeps the LSST i band (``mag_i``) for reference. The cosmology is set by its astropy realization name,
    not through ``SkyPyPipeline(cosmo=...)``: slsim's ``update_cosmology_in_yaml_file`` rounds neutrino
    masses to one decimal, so Planck13's 0.06 eV would become 0.1 eV and distances would shift by ~0.1%.

    Raises ``ValueError`` if the configuration lacks slsim's usual filter, magnitude or cosmology lines,
    or if ``cosmology`` is not a named astropy realization, rather than silently using something else.
    """
    from astropy.cosmology import realizations

    if cosmology.name not in realizations.available:
        raise ValueError(f"cosmology must be a named astropy realization, not {cosmology.name!r}")
    if getattr(realizations, cosmology.name) != cosmology:
        raise ValueError(f"cosmology named {cosmology.name!r} differs from astropy's realization")
    lines = (SLSIM_FILTERS, SLSIM_COSMOLOGY)
    if any(config_text.count(line) != 1 for line in lines) or SLSIM_MAG_COLUMNS not in config_text:
        raise ValueError("Unexpected slsim SkyPy configuration: filter, magnitude or cosmology line not found")
    text = config_text.replace(SLSIM_FILTERS, f"filters: ['lsst2016-i', '{F814W}']")
    text = text.replace(SLSIM_COSMOLOGY, f"cosmology: !astropy.cosmology.{cosmology.name}")
    return text.replace(SLSIM_MAG_COLUMNS, "mag_i, mag_F814W")


def add_matching_columns(table, cosmology=Planck13):
    """Add ``MAGabs`` and ``RHALFreal`` exactly as the real catalog defines them, and ``MB_rest``.

    ``table`` needs ``z``, ``mag_F814W`` and ``angular_size`` (arcsec; slsim converts SkyPy's radians).
    ``MB_rest`` is SkyPy's ``M`` (rest-frame Bessell B, AB, from the same templates ``kcorrection.py`` fits to
    the real galaxies); NaN if the table has no ``M``.
    """
    z = as_float(table["z"])
    z[~(z > 0)] = np.nan  # z <= 0 has no distance modulus; NaN never matches
    size = table["angular_size"]
    if getattr(size, "unit", None) is None:
        raise ValueError("angular_size needs a unit")
    arcsec = as_float(size) * u.Unit(size.unit).to(u.arcsec)  # as_float first: Quantity() drops masks
    table["MAGabs"] = absolute_magnitude(as_float(table["mag_F814W"]), z, cosmology)
    table["RHALFreal"] = physical_size(arcsec, 1.0, z, cosmology)
    table["MB_rest"] = as_float(table["M"]) if "M" in table.colnames else np.full(len(z), np.nan)
    return table


def simulate_galaxies(sky_area, z_max=5.0, cosmology=Planck13, seed=0, config=None):
    """Blue and red SkyPy galaxies from upstream slsim, with F814W ``MAGabs`` and ``RHALFreal``.

    Parameters
    ----------
    sky_area : astropy.units.Quantity
        Solid angle to simulate. 0.01 deg2 gives about 10^4 to 10^5 galaxies.
    z_max : float
        Highest redshift (slsim's default is 5).
    cosmology : astropy.cosmology.Cosmology
        Used by SkyPy *and* for ``MAGabs`` and ``RHALFreal``. Keep it equal to the real catalog's.
    seed : int
        SkyPy draws from NumPy's global random state; it is seeded here and restored afterwards.
    config : str, optional
        Path of an slsim SkyPy configuration; default is slsim's default (``lsst-like_triple_SF.yml``).

    Returns
    -------
    astropy.table.Table
        One row per galaxy, with ``type`` ("blue" or "red"), SkyPy's columns and the two matching columns.
    """
    import os
    import tempfile

    if not (0 < z_max < np.inf and np.isclose(round(z_max, 2), z_max, rtol=0, atol=1e-9)):
        raise ValueError("z_max must be positive and a multiple of 0.01 (slsim's redshift step)")

    from astropy.table import vstack
    from slsim.Pipelines.skypy_pipeline import SkyPyPipeline
    from slsim.Util.data_path import data_path

    load_f814w()
    config = config or data_path("SkyPy", "lsst-like_triple_SF.yml")
    with open(config, encoding="utf-8") as file:
        text = prepare_config(file.read(), cosmology)
    random_state = np.random.get_state()
    with tempfile.NamedTemporaryFile("w", suffix=".yml", delete=False, encoding="utf-8") as tmp:
        name = tmp.name
    try:
        with open(name, "w", encoding="utf-8") as file:
            file.write(text)
        np.random.seed(seed)
        # cosmo=None: the cosmology is already in the configuration (see prepare_config).
        # slsim's redshift grid is arange(z_min, z_max, 0.01), which excludes z_max: add half a step,
        # so z_max is included and z_max + 0.01 is not, whatever the float rounding.
        pipeline = SkyPyPipeline(skypy_config=name, sky_area=sky_area, cosmo=None,
                                 z_min=0.0, z_max=round(z_max + 0.005, 6))
    finally:
        np.random.set_state(random_state)
        os.remove(name)
    state = pipeline._pipeline  # SkyPy's Pipeline; checked so a changed slsim cannot drift silently
    z_range = np.asarray(state["z_range"])
    if (state["cosmology"] != cosmology or not u.isclose(u.Quantity(state["fsky"]), sky_area)
            or not np.isclose(z_range.max(), z_max) or not np.isclose(z_range.min(), 0.0)):
        raise RuntimeError("slsim's SkyPy pipeline did not use the requested cosmology, sky area or z_max")
    tables = []
    for kind, table in (("blue", pipeline.blue_galaxies), ("red", pipeline.red_galaxies)):
        table = table.copy()
        table["type"] = kind
        tables.append(table)
    return add_matching_columns(vstack(tables, join_type="inner"), cosmology)
