"""Rest-frame absolute magnitudes for the real galaxies, in the band SkyPy uses for its luminosity function.

SkyPy draws each galaxy's absolute magnitude ``M`` in rest-frame Bessell B and builds its spectrum from the five
Blanton & Roweis (2007) kcorrect templates. For the real galaxies this module fits the same five templates to the
COSMOS2020 Farmer photometry (u to Ks, corrected in ``cosmos2020.py``) at the stamp catalog's redshift with the
``kcorrect`` package, and integrates the fitted spectrum through the same Bessell B curve (speclite's
``bessell-B``). Both sides then use the same rest-frame band, templates, AB system and cosmology.

kcorrect and speclite are optional (the ``sims`` extra). Error budget: ``docs/matching.md``.
"""

from importlib.resources import files

import astropy.units as u
import numpy as np
from astropy.cosmology import Planck13

from .catalog import crossmatch
from .matching import as_float

#: Rest-frame band of the comparison: the band of SkyPy's luminosity function.
REST_BAND = "bessell-B"

#: Farmer flux column prefix -> speclite filter. IRAC is left out: rest-frame B needs only u to Ks at z < 3,
#: and the kcorrect templates are least reliable in the rest-frame near-infrared that IRAC samples.
FIT_BANDS = {
    "CFHT_ustar": "cfht_megacam-ustar",
    "CFHT_u": "cfht_megacam-u",
    "HSC_g": "hsc2017-g",
    "HSC_r": "hsc2017-r",
    "HSC_i": "hsc2017-i",
    "HSC_z": "hsc2017-z",
    "HSC_y": "hsc2017-y",
    "UVISTA_Y": "vista-y",
    "UVISTA_J": "vista-j",
    "UVISTA_H": "vista-h",
    "UVISTA_Ks": "vista-ks",
}

#: Observed band whose model flux, with kcorrect's K-correction, gives the rest-frame magnitude.
MAPPED_BAND = "hsc2017-i"

#: Added in quadrature to every flux error, as a fraction of the flux (0.05 mag): covers zero points and the
#: templates' limited flexibility, as is usual for template fits.
ERROR_FLOOR = 0.05

#: Filters shipped in ``resources/`` (made by ``scripts/make_filter.py``).
PACKAGE_FILTERS = ("hstacs-f814w", "vista-y", "vista-j", "vista-h", "vista-ks")


def load_filter(name):
    """speclite filter by name, loading this package's own curves from ``resources/``."""
    import speclite.filters

    if name in PACKAGE_FILTERS:
        return speclite.filters.load_filter(str(files(__package__).joinpath("resources", name + ".ecsv")))
    return speclite.filters.load_filter(name)


def register_kcorrect_responses(names):
    """Make speclite filters available to ``kcorrect`` under their speclite names (idempotent)."""
    from kcorrect.response import Response, ResponseDict

    responses = ResponseDict()
    for name in names:
        if name not in responses:
            curve = load_filter(name)
            response = Response(wave=curve.wavelength.astype(np.float32),
                                response=curve.response.astype(np.float32))
            responses[name] = response
    return list(names)


def fluxes_for(catalog, photometry, max_sep=1 * u.arcsec):
    """Farmer fluxes and errors (microjansky) for each catalog row, NaN where no Farmer source lies within
    ``max_sep``. Returns ``(flux, error, separation)``; flux and error have one column per ``FIT_BANDS`` entry.
    """
    flux = np.full((len(catalog), len(FIT_BANDS)), np.nan)
    error = np.full_like(flux, np.nan)
    separation = np.full(len(catalog), np.nan)
    i, j, sep = crossmatch(catalog, photometry, max_sep=max_sep)
    for k, band in enumerate(FIT_BANDS):
        flux[i, k] = as_float(photometry[band + "_FLUX"])[j]
        error[i, k] = as_float(photometry[band + "_FLUXERR"])[j]
    separation[i] = sep.to_value(u.arcsec)
    return flux, error, separation


class RestFrameFitter:
    """kcorrect fitter for ``FIT_BANDS`` with output in ``REST_BAND``.

    Parameters
    ----------
    cosmology : astropy.cosmology.Cosmology
        Used for the distance modulus; keep it equal to the simulated side's.
    z_max : float
        Highest redshift the fitter tabulates.
    """

    def __init__(self, cosmology=Planck13, z_max=3.0, bands=None):
        import kcorrect.kcorrect

        self.bands = register_kcorrect_responses(bands or list(FIT_BANDS.values()))
        register_kcorrect_responses([REST_BAND])
        self.cosmology = cosmology
        self.z_max = z_max
        # The K-correction is taken from a red band where every template has flux; with u* a model with no
        # ultraviolet flux returned -9999 and silently fell back.
        mapped = MAPPED_BAND if MAPPED_BAND in self.bands else self.bands[len(self.bands) // 2]
        self.kc = kcorrect.kcorrect.Kcorrect(responses=self.bands, responses_out=[REST_BAND],
                                             responses_map=[mapped], redshift_range=[0.0, z_max],
                                             nredshift=int(z_max * 1000), cosmo=cosmology)

    def coefficients(self, flux, error, z, error_floor=ERROR_FLOOR):
        """Template coefficients per galaxy; NaN rows for galaxies that cannot be fitted.

        A galaxy is fitted if its redshift lies in (0, z_max] and at least three bands have a positive error.
        Non-finite fluxes or errors get zero weight.
        """
        flux, error, z = np.atleast_2d(as_float(flux)), np.atleast_2d(as_float(error)), as_float(z)
        maggies = flux * 1e-6 / 3631.0
        sigma = np.hypot(error, error_floor * np.abs(flux)) * 1e-6 / 3631.0
        with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
            weight_ok = np.isfinite((1.0 / sigma**2).astype(np.float32))  # kcorrect works in float32
        good = np.isfinite(maggies) & (error > 0) & np.isfinite(sigma) & weight_ok
        ivar = np.where(good, 1.0 / np.where(good, sigma, 1.0) ** 2, 0.0)
        maggies = np.where(good, maggies, 0.0)
        ok = (z > 0) & (z <= self.z_max) & (good.sum(axis=1) >= 3)
        coeffs = np.full((len(z), self.kc.templates.nsed), np.nan)
        if ok.any():
            coeffs[ok] = self.kc.fit_coeffs(redshift=z[ok].astype(np.float32),
                                            maggies=maggies[ok].astype(np.float32),
                                            ivar=ivar[ok].astype(np.float32))
        return coeffs

    def absolute_magnitude(self, coeffs, z):
        """Rest-frame ``REST_BAND`` absolute magnitude (AB) of the fitted spectra; NaN where there is no fit.

        The model's flux in the mapped observed band, minus the distance modulus and kcorrect's K-correction to
        ``REST_BAND``. Because both terms come from the same model, this is the model's own rest-frame magnitude
        and does not depend on the mapped band. (kcorrect's ``absmag(reconstruct=True)`` is not used: it takes
        the *output* band's flux at the galaxy's redshift with the *mapped* band's K-correction, which is
        consistent only when the two bands are the same.)
        """
        coeffs, z = np.atleast_2d(coeffs), as_float(z)
        out = np.full(len(z), np.nan)
        ok = np.isfinite(coeffs).all(axis=1) & (np.nansum(coeffs, axis=1) > 0) & (z > 0) & (z <= self.z_max)
        if ok.any():
            zf, cf = z[ok].astype(np.float32), coeffs[ok].astype(np.float32)
            model = self.kc.reconstruct(redshift=zf, coeffs=cf)
            result = self.kc.absmag(maggies=model, ivar=np.ones_like(model), redshift=zf, coeffs=cf)
            absmag = np.asarray(result[0] if isinstance(result, tuple) else result)[:, 0].astype(float)
            out[ok] = np.where(absmag > -9000, absmag, np.nan)
        return out

    def predict(self, coeffs, z, band):
        """Observed-frame AB magnitude in a speclite ``band`` predicted from the fitted spectra."""
        import kcorrect.kcorrect

        register_kcorrect_responses([band])
        kc = kcorrect.kcorrect.Kcorrect(responses=[band], templates=self.kc.templates,
                                        redshift_range=[0.0, self.z_max], nredshift=int(self.z_max * 1000),
                                        cosmo=self.cosmology)
        coeffs, z = np.atleast_2d(coeffs), as_float(z)
        out = np.full(len(z), np.nan)
        ok = np.isfinite(coeffs).all(axis=1) & (np.nansum(coeffs, axis=1) > 0) & (z > 0) & (z <= self.z_max)
        if ok.any():
            maggies = kc.reconstruct(redshift=z[ok].astype(np.float32), coeffs=coeffs[ok].astype(np.float32))[:, 0]
            with np.errstate(divide="ignore", invalid="ignore"):
                out[ok] = -2.5 * np.log10(maggies)
        return out


#: Bins of the fallback calibration: photometric redshift, and stamp F814W magnitude (open-ended at both ends).
OFFSET_Z_EDGES = np.round(np.arange(0.0, 3.01, 0.1), 2)
OFFSET_MAG_EDGES = np.array([-np.inf, 18.0, 19.0, 20.0, 21.0, 22.0, 23.0, np.inf])
#: Coarser redshift bins, used where a fine cell has too few fitted galaxies (galaxy groups make some sparse).
OFFSET_Z_EDGES_COARSE = np.arange(0.0, 3.01, 0.5)


def _cells(z, mag, z_edges, mag_edges):
    iz = np.digitize(z, z_edges) - 1
    iz = np.where(z == z_edges[-1], len(z_edges) - 2, iz)  # the last bin includes its upper edge
    im = np.digitize(mag, mag_edges) - 1
    inside = (iz >= 0) & (iz < len(z_edges) - 1) & (im >= 0) & (im < len(mag_edges) - 1)
    return iz, im, inside & np.isfinite(z) & np.isfinite(mag)


def calibrate_offset(z, mag, rest_mag, magabs, z_edges=OFFSET_Z_EDGES, mag_edges=OFFSET_MAG_EDGES,
                     min_count=20):
    """Median of ``rest_mag - magabs`` per (redshift, F814W magnitude) cell, from galaxies with both.

    ``magabs`` is the observed-frame F814W ``MAGabs``, so the offset is an effective K-correction that also
    absorbs the difference between the stamp's MAG_AUTO and Farmer's total flux. Binning in magnitude as well
    as redshift matters: brighter galaxies are redder and lose more light outside MAG_AUTO, and a
    redshift-only calibration is 0.4 mag off for the bright training galaxies. Cells with fewer than
    ``min_count`` galaxies get NaN. Returns ``(median, nmad, count)``, each of shape (n_z, n_mag).
    """
    z, mag = as_float(z), as_float(mag)
    d = as_float(rest_mag) - as_float(magabs)
    iz, im, inside = _cells(z, mag, z_edges, mag_edges)
    ok = inside & np.isfinite(d)
    shape = (len(z_edges) - 1, len(mag_edges) - 1)
    median, nmad, count = np.full(shape, np.nan), np.full(shape, np.nan), np.zeros(shape, int)
    np.add.at(count, (iz[ok], im[ok]), 1)
    for a, b in zip(*np.nonzero(count >= min_count)):
        values = d[ok & (iz == a) & (im == b)]
        median[a, b] = np.median(values)
        nmad[a, b] = 1.4826 * np.median(np.abs(values - median[a, b]))
    return median, nmad, count


def apply_offset(z, mag, magabs, median, z_edges=OFFSET_Z_EDGES, mag_edges=OFFSET_MAG_EDGES):
    """``magabs`` plus the calibrated offset of its cell; NaN outside the calibrated cells."""
    z, mag, magabs = as_float(z), as_float(mag), as_float(magabs)
    iz, im, inside = _cells(z, mag, z_edges, mag_edges)
    out = np.full(len(z), np.nan)
    out[inside] = magabs[inside] + np.asarray(median)[iz[inside], im[inside]]
    return out


def offset_magnitudes(z, mag, magabs, rest_mag):
    """Fallback rest-frame magnitudes from fine (redshift, magnitude) cells, then coarse ones where the fine
    cell is uncalibrated. Calibrated on the galaxies where ``rest_mag`` is finite. Returns ``(fallback,
    calibration)``; ``calibration`` holds the fine and coarse ``calibrate_offset`` outputs.
    """
    fine = calibrate_offset(z, mag, rest_mag, magabs)
    coarse = calibrate_offset(z, mag, rest_mag, magabs, z_edges=OFFSET_Z_EDGES_COARSE)
    fallback = apply_offset(z, mag, magabs, fine[0])
    missing = ~np.isfinite(fallback)
    fallback[missing] = apply_offset(as_float(z)[missing], as_float(mag)[missing], as_float(magabs)[missing],
                                     coarse[0], z_edges=OFFSET_Z_EDGES_COARSE)
    return fallback, {"fine": fine, "coarse": coarse}


def rest_frame_magnitudes(catalog, photometry, cosmology=Planck13, fitter=None):
    """Rest-frame Bessell B absolute magnitude for every catalog row.

    Galaxies with a Farmer counterpart and at least three usable bands get a template fit (``method`` "fit").
    The others get their F814W ``MAGabs`` plus the median fit-minus-F814W offset of fitted galaxies with the same
    redshift and F814W magnitude (``method`` "offset"), calibrated on this catalog. Galaxies outside the calibrated redshifts get NaN ("none") and never match.

    Returns ``(rest_mag, method, calibration)``; ``calibration`` is ``offset_magnitudes``'s.
    """
    fitter = fitter or RestFrameFitter(cosmology)
    z = as_float(catalog["photoz"])
    flux, error, _ = fluxes_for(catalog, photometry)
    fitted = fitter.absolute_magnitude(fitter.coefficients(flux, error, z), z)
    fallback, calibration = offset_magnitudes(z, catalog["MAG"], catalog["MAGabs"], fitted)
    rest = np.where(np.isfinite(fitted), fitted, fallback)
    method = np.where(np.isfinite(fitted), "fit", np.where(np.isfinite(fallback), "offset", "none"))
    return rest, method, calibration


def add_rest_frame_magnitudes(catalog, photometry, cosmology=Planck13):
    """Return a copy of ``catalog`` with ``MB_rest`` (rest-frame Bessell B, AB) and ``MB_method``."""
    rest, method, _ = rest_frame_magnitudes(catalog, photometry, cosmology)
    out = catalog.copy(copy_data=False)
    out["MB_rest"] = rest
    out["MB_method"] = method
    return out
