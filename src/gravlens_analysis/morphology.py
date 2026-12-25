"""Non-parametric morphology measured directly from galaxy stamps.

All statistics use a circular aperture of ``1.5 * r_petro`` (pixels) around the
flux centroid. There is no segmentation map, sky subtraction or neighbour
masking, so values agree with published catalogs in rank much better than in
absolute scale.
"""

import numpy as np
from scipy.ndimage import uniform_filter


def flux_center(image):
    """Flux-weighted centroid ``(x, y)`` in pixels (stamp centre if no flux)."""
    total = image.sum()
    if total == 0:
        return (image.shape[1] - 1) / 2, (image.shape[0] - 1) / 2
    y, x = np.indices(image.shape)
    return (x * image).sum() / total, (y * image).sum() / total


def aperture(image, r_petro):
    """Copy of ``image`` with pixels beyond ``1.5 * r_petro`` set to zero."""
    image = np.asarray(image, dtype=float)
    xc, yc = flux_center(image)
    y, x = np.indices(image.shape)
    return np.where((x - xc) ** 2 + (y - yc) ** 2 <= (1.5 * r_petro) ** 2, image, 0.0)


def concentration(image, r_petro):
    """Abraham-style concentration: flux within 0.3 r_petro over aperture flux.

    This is not the ``5 log(r80/r20)`` definition behind ``CONCPETRO``.
    """
    masked = aperture(image, r_petro)
    total = masked.sum()
    if total == 0:
        return np.nan
    xc, yc = flux_center(masked)
    y, x = np.indices(masked.shape)
    return masked[(x - xc) ** 2 + (y - yc) ** 2 <= (0.3 * r_petro) ** 2].sum() / total


def gini(image, r_petro):
    """Gini coefficient of the positive aperture pixels (0 uniform, 1 one pixel)."""
    flux = aperture(image, r_petro).ravel()
    flux = np.sort(flux[flux > 0])
    n = flux.size
    if n < 2:
        return np.nan
    rank = np.arange(1, n + 1)
    return ((2 * rank - n - 1) * flux).sum() / (flux.mean() * n * (n - 1))


def m20(image, r_petro):
    """Second moment of the brightest 20% of the flux (Lotz et al. 2004, eq. 8).

    Pixels are ranked by **flux**. The original project code ranked them by
    second moment, which picks out the faint outskirts instead.
    """
    masked = aperture(image, r_petro)
    total = masked.sum()
    if total <= 0:
        return np.nan
    xc, yc = flux_center(masked)
    y, x = np.indices(masked.shape)
    moment = (masked * ((x - xc) ** 2 + (y - yc) ** 2)).ravel()
    flux = masked.ravel()
    order = np.argsort(-flux, kind="stable")  # ties go to the lower pixel index
    brightest = order[np.cumsum(flux[order]) <= 0.2 * total]
    ratio = moment[brightest].sum() / moment.sum()
    return np.log10(ratio) if ratio > 0 else np.nan


def asymmetry(image, r_petro):
    """180-degree rotational asymmetry about the (integer-shifted) centroid.

    No background term and no minimisation over the centre.
    """
    masked = aperture(image, r_petro)
    total = np.abs(masked).sum()
    if total == 0:
        return np.nan
    xc, yc = flux_center(masked)
    ny, nx = masked.shape
    # Rotating about (xc, yc) maps index i to 2c - i.
    y = np.round(2 * yc).astype(int) - np.arange(ny)
    x = np.round(2 * xc).astype(int) - np.arange(nx)
    rotated = np.zeros_like(masked)
    ok_y, ok_x = (y >= 0) & (y < ny), (x >= 0) & (x < nx)
    rotated[np.ix_(ok_y, ok_x)] = masked[np.ix_(y[ok_y], x[ok_x])]
    return np.abs(masked - rotated).sum() / (2 * total)


def clumpiness(image, noise, r_petro):
    """Flux in small-scale structure, minus the same quantity for ``noise``."""
    masked, background = aperture(image, r_petro), aperture(noise, r_petro)
    total = masked.sum()
    if total == 0:
        return np.nan
    width = max(1, int(0.25 * r_petro))

    def residual(a):
        return np.abs(a - uniform_filter(a, size=width)).sum() / 2

    return (residual(masked) - residual(background)) / total


def measure(image, r_petro):
    """Concentration, Gini, M20 and asymmetry of one stamp, as a dict."""
    return {
        "C": concentration(image, r_petro),
        "GINI": gini(image, r_petro),
        "M20": m20(image, r_petro),
        "ASYMMETRY": asymmetry(image, r_petro),
    }
