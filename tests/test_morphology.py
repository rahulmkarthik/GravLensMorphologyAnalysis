import numpy as np
import pytest
from scipy.ndimage import gaussian_filter

from gravlens_analysis import morphology


def sersic(n, r_half=10.0, size=161, centre=None):
    c = (size // 2, size // 2) if centre is None else centre
    y, x = np.indices((size, size))
    r = np.hypot(x - c[0], y - c[1])
    return np.exp(-(2 * n - 1 / 3) * (r / r_half) ** (1 / n))


def test_symmetric_galaxy_has_no_asymmetry():
    assert morphology.asymmetry(sersic(1), 25) == pytest.approx(0, abs=1e-6)


@pytest.mark.parametrize("size", [160, 161])
def test_asymmetry_handles_off_centre_stamps(size):
    assert morphology.asymmetry(sersic(1, size=size, centre=(70, 84)), 25) < 0.01


def test_gini_limits():
    point = np.zeros((41, 41)); point[20, 20] = 1; point += 1e-9
    assert morphology.gini(np.ones((41, 41)), 10) == pytest.approx(0, abs=1e-9)
    assert morphology.gini(point, 10) > 0.99


def test_steeper_profiles_are_more_concentrated():
    # Smoothed like a PSF would, so that no single pixel holds 20% of the flux.
    disk, bulge = (morphology.measure(gaussian_filter(sersic(n), 1.5), 28) for n in (1, 4))
    assert bulge["C"] > disk["C"] and bulge["GINI"] > disk["GINI"] and bulge["M20"] < disk["M20"]


def test_m20_ranks_by_flux():
    # An exponential disc has M20 near -2; ranking by moment gave about -0.8.
    assert -2.2 < morphology.m20(sersic(1), 28) < -1.7


def test_empty_stamp_is_nan():
    assert all(np.isnan(v) for v in morphology.measure(np.zeros((20, 20)), 5).values())


def test_m20_ties_go_to_the_lowest_pixel_index():
    # Every lit pixel in the aperture ties, so the 20% "brightest" are the first in raster order.
    # Half of the stamp is dark (a triangle) so the lit region is not symmetric: first and last pixels then differ.
    flat = np.tril(np.ones((21, 21)))
    masked = morphology.aperture(flat, 7)
    xc, yc = morphology.flux_center(masked)
    y, x = np.indices(masked.shape)
    moment = (masked * ((x - xc) ** 2 + (y - yc) ** 2)).ravel()
    lit = np.flatnonzero(masked.ravel() > 0)
    n = int(0.2 * masked.sum())

    def m20_of(pixels):
        return np.log10(moment[pixels].sum() / moment.sum())

    assert m20_of(lit[:n]) != pytest.approx(m20_of(lit[-n:]))  # the test can tell the two rules apart
    assert morphology.m20(flat, 7) == pytest.approx(m20_of(lit[:n]))
