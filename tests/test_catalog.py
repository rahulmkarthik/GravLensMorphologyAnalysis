import astropy.units as u
import numpy as np
import pytest
from astropy.cosmology import Planck13
from astropy.table import Table

from gravlens_analysis import catalog


def table(ra, dec):
    return Table({"RA": ra, "DEC": dec})


def test_crossmatch_applies_tolerance():
    left = table([150.0, 150.1], [2.0, 2.0])
    right = table([150.1, 150.0 + 0.5 / 3600], [2.0 + 5 / 3600, 2.0])
    i, j, sep = catalog.crossmatch(left, right)
    assert i.tolist() == [0] and j.tolist() == [1]
    assert sep[0].to_value(u.arcsec) == pytest.approx(0.5, abs=1e-3)


def test_crossmatch_unique_keeps_closest():
    left = table([150.0 + 0.4 / 3600, 150.0 + 0.1 / 3600], [2.0, 2.0])
    right = table([150.0], [2.0])
    assert catalog.crossmatch(left, right)[0].tolist() == [1]
    assert catalog.crossmatch(left, right, unique=False)[0].tolist() == [0, 1]


def test_physical_size():
    # 100 pixels of 0.03 arcsec at z=0.5
    expected = (3 * u.arcsec).to_value(u.rad) * Planck13.angular_diameter_distance(0.5).value
    assert catalog.physical_size(100, 0.03, 0.5) == pytest.approx(expected)


def test_absolute_magnitude_uses_luminosity_distance():
    z = 0.8
    d_l = Planck13.luminosity_distance(z).to_value(u.pc)
    assert catalog.absolute_magnitude(20.0, z) == pytest.approx(20 - 5 * np.log10(d_l / 10))


def test_iter_stamps_yields_by_hdu_with_ties_in_catalog_order(tmp_path):
    from astropy.io import fits

    hdus = fits.HDUList([fits.PrimaryHDU()] + [fits.ImageHDU(np.full((2, 2), float(i))) for i in range(1, 4)])
    hdus.writeto(tmp_path / "stamps.fits")
    # 60 rows: numpy sorts very short arrays with a stable insertion sort, which would hide a regression.
    cat = Table({"ROW": np.arange(60), "GAL_FILENAME": ["stamps.fits"] * 60, "GAL_HDU": [3, 1, 3] * 20})
    out = list(catalog.iter_stamps(cat, folder=tmp_path, use_cache=False))
    assert [k for k, _ in out] == list(range(1, 60, 3)) + [k for k in range(60) if k % 3 != 1]
    assert [img[0, 0] for _, img in out] == [1.0] * 20 + [3.0] * 40
