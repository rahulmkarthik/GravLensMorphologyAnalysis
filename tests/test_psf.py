"""PSF blurring of half-light radii: the measuring tools on synthetic galaxies, and the real HST PSFs."""

import numpy as np
import pytest

from gravlens_analysis import psf as P


def test_half_light_radius_of_rendered_profiles():
    for n in (0.5, 1.0):
        image = P.sersic_image((121, 121), 6.0, n)
        assert P.half_light_radius(image) == pytest.approx(6.0, rel=0.01)
    assert np.isnan(P.half_light_radius(np.zeros((5, 5))))


@pytest.mark.parametrize("n", [1.0, 4.0, 6.0])
@pytest.mark.parametrize("center", [(100.0, 100.0), (100.3, 99.8)])
def test_rendered_profile_matches_the_analytic_light_growth(n, center):
    """Light inside a square stamp aperture against scipy's integral of the exact profile (q = 1)."""
    from scipy.integrate import quad
    from scipy.special import gammainc, gammaincinv

    r_half, image = 15.0, P.sersic_image((201, 201), 15.0, n, center=center)
    b = gammaincinv(2 * n, 0.5)

    def in_square(x0, x1, y0, y1):
        """Fraction of the total light in a box around the origin: growth curve integrated over angle."""
        def edge(t):
            cos, sin = np.cos(t), np.sin(t)
            rx = (x1 if cos > 0 else x0) / cos if abs(cos) > 1e-12 else np.inf
            ry = (y1 if sin > 0 else y0) / sin if abs(sin) > 1e-12 else np.inf
            return gammainc(2 * n, b * (min(rx, ry) / r_half) ** (1 / n)) / (2 * np.pi)
        corners = sorted(np.arctan2(y, x) for x in (x0, x1) for y in (y0, y1))
        return quad(edge, -np.pi, np.pi, points=corners, limit=400)[0]

    cx, cy = center
    stamp = in_square(-0.5 - cx, 200.5 - cx, -0.5 - cy, 200.5 - cy)
    for k in (0, 1, 3, 10):  # the central pixel, 3x3, 7x7 and 21x21 boxes
        want = in_square(99.5 - k - cx, 100.5 + k - cx, 99.5 - k - cy, 100.5 + k - cy) / stamp
        got = image[100 - k:101 + k, 100 - k:101 + k].sum()
        assert got == pytest.approx(want, rel=2e-3)


def test_blur_factor_of_cuspy_galaxies_is_modest():
    """n = 6 galaxies of 15 pixels once came out blurred by 2.6-5 times: the centre was sampled at r = 0."""
    gaussian_psf = P.sersic_image((41, 41), 2.5, 0.5)
    image = P.sersic_image((181, 181), 15.0, 6.0, q=0.76)
    assert 10 < P.half_light_radius(image) < 15  # below 15 only because the stamp cuts the wings
    assert 1.0 < P.blur_factor(15.0, 6.0, 0.76, 0.3, gaussian_psf) < 1.2


def test_quadrature_is_exact_for_gaussians():
    """A Sérsic n = 0.5 profile is a Gaussian, and Gaussian half-light radii add in quadrature."""
    galaxy, gaussian_psf = P.sersic_image((161, 161), 8.0, 0.5), P.sersic_image((41, 41), 3.0, 0.5)
    observed = P.half_light_radius(P.convolve(galaxy, gaussian_psf))
    assert observed == pytest.approx(np.hypot(8.0, 3.0), rel=0.01)
    assert P.intrinsic_size([observed], 3.0)[0] == pytest.approx(8.0, rel=0.01)


def test_unresolved_sizes_are_nan():
    assert np.isnan(P.intrinsic_size([2.0, 1.0, np.nan], 2.0)).all()


def test_blur_factor_shrinks_with_size():
    gaussian_psf = P.sersic_image((41, 41), 3.0, 0.5)
    factors = [P.blur_factor(r, 1.0, 0.7, 0.3, gaussian_psf) for r in (4.0, 10.0, 30.0)]
    assert factors[0] > factors[1] > factors[2] > 1.0
    assert factors[2] < 1.02
    assert np.isnan(P.blur_factor(5.0, 8.0, 0.7, 0.3, gaussian_psf))  # n outside the GalSim fit range


@pytest.mark.data
def test_quadrature_under_corrects_with_real_hst_psfs():
    """Why sizes are not corrected by quadrature: the real ACS PSF's wings inflate a galaxy's half-light radius
    by more than the PSF's own half-light radius (about 2.5 pixels) implies."""
    from astropy.table import Table

    from gravlens_analysis import paths

    if not paths.MORPHOLOGY_CATALOG.exists():
        pytest.skip("run `gravlens catalog` first")
    catalog = Table.read(paths.MORPHOLOGY_CATALOG)
    catalog = catalog[np.linspace(0, len(catalog) - 1, 12).astype(int)]
    psfs = [image for _, image in P.iter_psfs(catalog)]
    radii = [P.half_light_radius(image) for image in psfs]
    assert 2.3 < np.median(radii) < 2.8
    for n, residual in ((1.0, 1.04), (2.0, 1.06), (4.0, 1.1)):
        galaxy = P.sersic_image((161, 161), 8.0, n, q=0.6, angle=0.5)
        intrinsic = P.half_light_radius(galaxy)
        for image in psfs:
            observed = P.half_light_radius(P.convolve(galaxy, image))
            corrected = P.intrinsic_size([observed], np.median(radii))[0]
            assert corrected / intrinsic > residual  # well above the few-percent level the correction should reach
