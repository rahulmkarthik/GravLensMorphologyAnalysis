"""The HST point-spread function in the real galaxies' sizes.

Cassata's ``RHALF`` is the radius of the circle holding half the light, measured on the HST ACS images, so it is
the half-light radius of the galaxy *convolved with the PSF*. SkyPy's sizes are intrinsic. For two Gaussians the
squares of the half-light radii add, so

    r_intrinsic = sqrt(r_observed**2 - r_psf**2).

``docs/matching.md`` and ``tests/test_psf.py`` show how well this holds for Sérsic galaxies convolved with the
real HST PSFs that come with the stamps.
"""

import numpy as np
from astropy.io import fits
from scipy.signal import fftconvolve
from scipy.special import gammaincinv

from . import paths
from .matching import as_float
from .morphology import flux_center


def half_light_radius(image, center=None):
    """Radius (pixels) of the circle about ``center`` (default: flux centroid) that holds half the image's
    total flux, interpolated between pixel radii. NaN if the image has no positive total flux."""
    image = np.asarray(image, float)
    total = image.sum()
    if not total > 0:
        return np.nan
    cx, cy = flux_center(image) if center is None else center
    y, x = np.indices(image.shape)
    r = np.hypot(x - cx, y - cy).ravel()
    order = np.argsort(r, kind="stable")
    growth = np.cumsum(image.ravel()[order]) / total
    k = int(np.searchsorted(growth, 0.5))
    if k == 0:
        return float(r[order][0])
    r0, r1, g0, g1 = r[order][k - 1], r[order][k], growth[k - 1], growth[k]
    return float(r0 + (0.5 - g0) * (r1 - r0) / (g1 - g0)) if g1 > g0 else float(r1)


def intrinsic_size(observed, psf_radius):
    """Quadrature PSF correction: ``sqrt(observed**2 - psf_radius**2)``; NaN where ``observed <= psf_radius``
    (unresolved: the correction is undefined, and such a galaxy should not be matched on size)."""
    observed = as_float(observed)
    with np.errstate(invalid="ignore"):
        out = np.sqrt(observed**2 - np.asarray(psf_radius, float) ** 2)
    out[~(observed > psf_radius)] = np.nan
    return out


def iter_psfs(catalog, folder=None):
    """Yield ``(k, psf_image)`` for rows of ``catalog``, grouped by file (not in catalog order: use ``k``)."""
    folder = paths.STAMPS if folder is None else folder
    names = np.char.strip(np.asarray(catalog["PSF_FILENAME"]).astype(str))
    hdu = np.asarray(catalog["PSF_HDU"], dtype=int)
    for name in np.unique(names):
        rows = np.flatnonzero(names == name)
        with fits.open(paths.require(folder / name), memmap=False) as hdus:
            for k in rows[np.argsort(hdu[rows], kind="stable")]:
                yield int(k), np.array(hdus[hdu[k]].data, dtype=float)


def psf_half_light_radii(catalog, folder=None):
    """Half-light radius (pixels) of each row's PSF image, in catalog order."""
    radii = np.full(len(catalog), np.nan)
    for k, image in iter_psfs(catalog, folder):
        radii[k] = half_light_radius(image)
    return radii


def sersic_image(shape, r_half, n, q=1.0, angle=0.0, center=None, oversample=5):
    """Unit-flux elliptical Sérsic image; ``r_half`` is the circularized half-light radius sqrt(a b) in pixels.

    Each pixel is the mean of ``oversample``**2 sub-pixel samples (more near a steep centre would be better,
    but 5 suffices for ``r_half`` of a few pixels, as the tests check against the analytic profile).
    """
    ny, nx = shape
    cx, cy = ((nx - 1) / 2, (ny - 1) / 2) if center is None else center
    s = (np.arange(oversample) + 0.5) / oversample - 0.5
    y, x = np.indices(shape, dtype=float)
    x = (x[..., None, None] + s[None, None, None, :]) - cx
    y = (y[..., None, None] + s[None, None, :, None]) - cy
    c, si = np.cos(angle), np.sin(angle)
    u, v = c * x + si * y, -si * x + c * y
    radius = np.sqrt(q * u**2 + v**2 / q)
    b = gammaincinv(2 * n, 0.5)
    image = np.exp(-b * (radius / r_half) ** (1 / n)).mean(axis=(-1, -2))
    return image / image.sum()


def convolve(image, psf):
    """``image`` convolved with the unit-normalized ``psf`` (same shape as ``image``)."""
    psf = np.asarray(psf, float)
    return fftconvolve(image, psf / psf.sum(), mode="same")


def blur_factor(r_half, n, q, angle, psf_image, max_size=301):
    """Measured over intrinsic half-light radius of a Sérsic galaxy convolved with ``psf_image``.

    Both radii are measured with :func:`half_light_radius` on the same grid, so truncation by the stamp
    cancels to first order. ``r_half`` is circularized, in pixels. NaN for unusable parameters, and when the
    intrinsic radius measures below one pixel (too small to measure on this grid).
    """
    if not (np.isfinite([r_half, n, q, angle]).all() and r_half > 0 and 0.2 <= n <= 6 and 0 < q <= 1):
        return np.nan
    size = int(min(max(8 * r_half + 60, 101), max_size)) | 1
    image = sersic_image((size, size), r_half, n, q, angle)
    intrinsic = half_light_radius(image)
    if not intrinsic >= 1.0:
        return np.nan
    return half_light_radius(convolve(image, psf_image)) / intrinsic


def blur_factors(catalog, folder=None):
    """:func:`blur_factor` per row from its GalSim Sérsic fit (``sersicfit``: R_half along the major axis, n,
    q, angle) and its own PSF image; NaN where ``viable_sersic`` is false. In catalog order."""
    fit = np.asarray(catalog["sersicfit"], float)
    viable = np.asarray(catalog["viable_sersic"]).astype(bool)
    out = np.full(len(catalog), np.nan)
    for k, image in iter_psfs(catalog, folder):
        if viable[k]:
            r_major, n, q, angle = fit[k, 1], fit[k, 2], fit[k, 3], fit[k, 7]
            out[k] = blur_factor(np.sqrt(q) * r_major, n, q, angle, image)
    return out
