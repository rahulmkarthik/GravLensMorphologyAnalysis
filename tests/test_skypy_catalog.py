"""The simulated side of the matching must use the real catalog's band, cosmology and units."""

import astropy.units as u
import numpy as np
import pytest
from astropy.cosmology import FlatLambdaCDM, Planck13, Planck18
from astropy.table import MaskedColumn, Table

from gravlens_analysis.catalog import absolute_magnitude, physical_size
from gravlens_analysis.matching import match_magnitude_size
from gravlens_analysis.skypy_catalog import (
    F814W,
    SLSIM_COSMOLOGY,
    SLSIM_FILTERS,
    SLSIM_MAG_COLUMNS,
    add_matching_columns,
    prepare_config,
)

CONFIG = f"""{SLSIM_COSMOLOGY}
{SLSIM_FILTERS}
tables:
  blue:
    {SLSIM_MAG_COLUMNS}: !skypy.galaxies.spectrum.kcorrect.apparent_magnitudes
  red:
    {SLSIM_MAG_COLUMNS}: !skypy.galaxies.spectrum.kcorrect.apparent_magnitudes
"""


def test_prepare_config_sets_band_and_cosmology():
    text = prepare_config(CONFIG, Planck13)
    assert f"filters: ['lsst2016-i', '{F814W}']" in text
    assert text.count("mag_i, mag_F814W:") == 2 and SLSIM_MAG_COLUMNS not in text
    assert "cosmology: !astropy.cosmology.Planck13\n" in text


def test_prepare_config_refuses_what_it_cannot_reproduce():
    with pytest.raises(ValueError):
        prepare_config(CONFIG, FlatLambdaCDM(H0=70, Om0=0.3))  # no realization name
    with pytest.raises(ValueError):
        prepare_config(CONFIG, Planck13.clone(name="Planck13", H0=70))  # name does not match parameters
    with pytest.raises(ValueError):
        prepare_config(CONFIG.replace(SLSIM_FILTERS, "filters: ['lsst2016-r']"), Planck13)


def _fake_sim(n=200, seed=1):
    rng = np.random.default_rng(seed)
    return Table({
        "z": rng.uniform(0.1, 3.0, n),
        "mag_F814W": rng.uniform(18.0, 27.0, n),
        "angular_size": rng.uniform(0.05, 1.5, n) * u.arcsec,
    })


def test_matching_columns_use_luminosity_distance_and_proper_size():
    sim = add_matching_columns(_fake_sim())
    z = np.asarray(sim["z"])
    d_l = Planck13.luminosity_distance(z).to_value(u.pc)
    assert np.allclose(sim["MAGabs"], sim["mag_F814W"] - 5 * np.log10(d_l / 10))
    proper = (u.Quantity(sim["angular_size"]).to_value(u.rad) * Planck13.angular_diameter_distance(z)).to_value(u.Mpc)
    assert np.allclose(sim["RHALFreal"], proper)


def test_matching_columns_reject_masked_and_zero_redshift():
    sim = _fake_sim(3)
    sim["z"] = MaskedColumn([0.5, 0.5, 0.0], mask=[False, True, False])
    sim = add_matching_columns(sim)
    assert np.isfinite(sim["MAGabs"]).tolist() == [True, False, False]
    assert np.isfinite(sim["RHALFreal"]).tolist() == [True, False, False]
    sim = _fake_sim(2)
    sim["angular_size"] = MaskedColumn([0.5, 0.5], mask=[False, True], unit=u.arcsec, fill_value=0.5)
    assert np.isfinite(add_matching_columns(sim)["RHALFreal"]).tolist() == [True, False]
    arcsec = add_matching_columns(_fake_sim(2))
    radians = _fake_sim(2)
    radians["angular_size"] = radians["angular_size"].to(u.rad)
    assert np.allclose(add_matching_columns(radians)["RHALFreal"], arcsec["RHALFreal"], rtol=1e-12)
    unitless = _fake_sim(2)
    unitless["angular_size"] = [0.5, 0.5]
    with pytest.raises(ValueError):
        add_matching_columns(unitless)
    plain = {"z": np.array([0.5]), "mag_F814W": np.array([20.0]), "angular_size": np.array([0.5])}
    with pytest.raises(ValueError):
        add_matching_columns(plain)


@pytest.mark.parametrize("z_max", [1.234, 0.0, -1.0, np.inf, np.nan, 5.00004])
def test_simulate_galaxies_rejects_z_max_off_grid(z_max):
    from gravlens_analysis.skypy_catalog import simulate_galaxies

    with pytest.raises(ValueError):
        simulate_galaxies(0.0005 * u.deg**2, z_max=z_max)


def test_galaxy_seen_both_ways_matches_itself():
    """A simulated galaxy entered as if it were a real one (F814W mag, half-light radius in 0.03 arcsec
    pixels, photo-z) gets the same MAGabs and RHALFreal, so it matches itself."""
    sim = add_matching_columns(_fake_sim())
    scale = 0.03
    pixels = u.Quantity(sim["angular_size"]).to_value(u.arcsec) / scale
    real_mag = absolute_magnitude(np.asarray(sim["mag_F814W"]), sim["z"], Planck13)
    real_size = physical_size(pixels, scale, sim["z"], Planck13)
    match = match_magnitude_size(sim["MAGabs"], sim["RHALFreal"], real_mag, real_size,
                                 mag_tolerance=1e-6, size_tolerance=1e-6)
    assert match.tolist() == list(range(len(sim)))
    # A different cosmology on one side breaks this, which is why it is a parameter on both sides.
    other = add_matching_columns(_fake_sim(), Planck18)
    assert not np.allclose(other["MAGabs"], sim["MAGabs"], atol=1e-3, rtol=0)


@pytest.mark.slsim
def test_upstream_slsim_catalog_uses_our_cosmology():
    pytest.importorskip("slsim", reason="upstream slsim not installed (see docs/matching.md)")
    from gravlens_analysis.skypy_catalog import simulate_galaxies

    np.random.seed(123)
    expected_next = np.random.rand()
    np.random.seed(123)
    sim = simulate_galaxies(0.0005 * u.deg**2, z_max=3.0, seed=3)
    assert np.random.rand() == expected_next  # the caller's random state is restored
    assert 2.5 < sim["z"].max() <= 3.0
    assert len(sim) > 100 and set(sim["type"]) == {"blue", "red"}
    # SkyPy's own proper size agrees with ours only if SkyPy ran in Planck13 (slsim's cosmo=... would not).
    assert np.allclose(u.Quantity(sim["physical_size"]).to_value(u.Mpc), sim["RHALFreal"], rtol=1e-8)
    assert np.isfinite(sim["mag_F814W"]).all()
    # F814W lies between LSST i and z: close to i, but not identical.
    diff = np.asarray(sim["mag_F814W"] - sim["mag_i"])
    assert 0 < np.abs(np.median(diff)) < 0.5
    again = simulate_galaxies(0.0005 * u.deg**2, z_max=3.0, seed=3)
    assert np.array_equal(sim["MAGabs"], again["MAGabs"])
