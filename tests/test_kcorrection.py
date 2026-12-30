"""Rest-frame magnitudes: the fallback calibration (no optional packages), the template fit against SkyPy's own
galaxies (needs kcorrect and SkyPy), and the real catalog (needs the data)."""

import numpy as np
import pytest
from astropy.table import Table

from gravlens_analysis import kcorrection as K
from gravlens_analysis.matching import DEFAULT_MAGNITUDE, match_catalogs


def test_offset_calibration_recovers_cell_offsets():
    rng = np.random.default_rng(0)
    n = 4000
    z, mag = rng.uniform(0.0, 1.0, n), rng.uniform(17.0, 22.0, n)
    magabs = rng.uniform(-23, -18, n)
    truth = 0.5 + 0.3 * (mag > 20)  # depends on magnitude, as for the real galaxies
    rest = magabs + truth + rng.normal(0, 0.01, n)
    fitted = rest.copy()
    fitted[::3] = np.nan  # a third have no fit
    fallback, calibration = K.offset_magnitudes(z, mag, magabs, fitted)
    assert np.allclose(fallback, rest, atol=0.05)
    assert calibration["fine"][2].sum() == np.isfinite(fitted).sum()


def test_offset_needs_enough_galaxies_and_stays_inside_cells():
    z, mag = np.full(5, 0.55), np.full(5, 19.5)
    median, _, count = K.calibrate_offset(z, mag, np.zeros(5), np.zeros(5), min_count=20)
    assert count.sum() == 5 and np.isnan(median).all()
    median = np.zeros((len(K.OFFSET_Z_EDGES) - 1, len(K.OFFSET_MAG_EDGES) - 1))
    out = K.apply_offset([0.5, 3.5, np.nan], [19.0, 19.0, 19.0], [-20.0, -20.0, -20.0], median)
    assert out[0] == -20.0 and np.isnan(out[1:]).all()


def test_match_catalogs_defaults_to_rest_frame():
    assert DEFAULT_MAGNITUDE == "MB_rest"
    sim = Table({"MB_rest": [-20.0, -21.0], "MAGabs": [-21.0, -20.0], "RHALFreal": [0.003, 0.003]})
    real = Table({"MB_rest": [-21.0], "MAGabs": [-21.0], "RHALFreal": [0.003]})
    assert match_catalogs(sim, real).tolist() == [-1, 0]
    assert match_catalogs(sim, real, magnitude="MAGabs").tolist() == [0, -1]
    with pytest.raises(KeyError):
        match_catalogs(sim, Table({"MAGabs": [-21.0], "RHALFreal": [0.003]}))


# ---- the template fit, against galaxies made by SkyPy itself -------------------------------------------------

@pytest.fixture(scope="module")
def skypy_and_fitter():
    pytest.importorskip("kcorrect", reason="kcorrect not installed (sims extra)")
    spectrum = pytest.importorskip("skypy.galaxies.spectrum", reason="SkyPy not installed (sims extra)")
    for name in K.FIT_BANDS.values():
        K.load_filter(name)
    return spectrum.kcorrect, K.RestFrameFitter()


def _observe(skc, coeffs, z, stellar_mass):
    from astropy.cosmology import Planck13

    mags = skc.apparent_magnitudes(coeffs, z, list(K.FIT_BANDS.values()), Planck13, stellar_mass=stellar_mass)
    return 10 ** (-0.4 * (np.atleast_2d(mags) - 23.9))


@pytest.mark.slsim
@pytest.mark.parametrize("z", [0.2, 0.5, 0.9])
def test_each_template_gives_skypy_rest_frame_magnitude(skypy_and_fitter, z):
    """Regression: kcorrect's absmag(reconstruct=True) was off by up to 2 mag, depending on the template."""
    skc, fitter = skypy_and_fitter
    coeffs, mass = np.eye(5), np.full(5, 1e10)
    flux = _observe(skc, coeffs, np.full(5, z), mass)
    fitted = fitter.absolute_magnitude(fitter.coefficients(flux, 0.01 * flux, np.full(5, z)), np.full(5, z))
    truth = np.ravel(skc.absolute_magnitudes(coeffs, K.REST_BAND, mass))
    assert np.allclose(fitted, truth, atol=0.01)


@pytest.mark.slsim
def test_noisy_mock_galaxies(skypy_and_fitter):
    skc, fitter = skypy_and_fitter
    rng = np.random.default_rng(1)
    n = 300
    coeffs = rng.dirichlet(np.ones(5), n)
    z, mass = rng.uniform(0.05, 1.0, n), 10 ** rng.uniform(9, 11.5, n)
    flux = _observe(skc, coeffs, z, mass)
    error = 0.03 * flux
    noisy = flux + rng.normal(size=flux.shape) * error
    fitted = fitter.absolute_magnitude(fitter.coefficients(noisy, error, z), z)
    d = fitted - np.ravel(skc.absolute_magnitudes(coeffs, K.REST_BAND, mass))
    assert np.isfinite(d).all()
    assert abs(np.median(d)) < 0.02 and 1.4826 * np.median(np.abs(d - np.median(d))) < 0.05


@pytest.mark.slsim
def test_unfittable_galaxies_are_nan(skypy_and_fitter):
    _, fitter = skypy_and_fitter
    flux = np.ones((3, len(K.FIT_BANDS)))
    flux[1, 2:] = np.nan  # two usable bands only
    z = np.array([0.5, 0.5, 0.0])
    fitted = fitter.absolute_magnitude(fitter.coefficients(flux, 0.1 * flux, z), z)
    assert np.isfinite(fitted).tolist() == [True, False, False]


# ---- the real catalog ----------------------------------------------------------------------------------------

@pytest.mark.data
@pytest.mark.slsim
def test_every_training_galaxy_gets_a_rest_frame_magnitude():
    pytest.importorskip("kcorrect", reason="kcorrect not installed (sims extra)")
    from gravlens_analysis import paths, selection

    if not (paths.MORPHOLOGY_CATALOG.exists() and paths.PHOTOMETRY.exists()):
        pytest.skip("run `gravlens catalog` and `gravlens photometry` first")
    parent = Table.read(paths.MORPHOLOGY_CATALOG)
    photometry = Table.read(paths.PHOTOMETRY)
    rest, method, _ = K.rest_frame_magnitudes(parent, photometry)
    training = np.isin(parent["IDENT"], selection.split_catalog(parent)[0]["IDENT"])
    assert training.sum() == 2140
    assert np.isfinite(rest[training]).all()
    assert set(method[training]) <= {"fit", "offset"}
    assert np.mean(np.isfinite(rest)) > 0.99
