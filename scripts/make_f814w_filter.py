"""Make resources/hstacs-f814w.ecsv from the SVO Filter Profile Service curve HST/ACS_WFC.F814W.

Usage: python scripts/make_f814w_filter.py <svo_ascii_file> src/gravlens_analysis/resources/
Download: https://svo2.cab.inta-csic.es/theory/fps/getdata.php?format=ascii&id=HST/ACS_WFC.F814W
"""
import sys

import astropy.units as u
import numpy as np
import speclite.filters as sf

src, out = sys.argv[1], sys.argv[2]
w, r = np.loadtxt(src, unpack=True)
grid = np.arange(6735.0, 9785.0, 5.0)
resp = np.interp(grid, w, r, left=0.0, right=0.0)
resp[0] = resp[-1] = 0.0
f = sf.FilterResponse(wavelength=grid * u.Angstrom, response=resp,
    meta={"group_name": "hstacs", "band_name": "f814w",
              "comment": "HST ACS/WFC F814W total system throughput from the SVO Filter Profile Service "
                      "(id HST/ACS_WFC.F814W), resampled to 5 A"})
f.save(out)
print(f.name, f.effective_wavelength, len(grid))
