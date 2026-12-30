"""Make a speclite filter file in resources/ from an SVO Filter Profile Service curve.

Usage: python scripts/make_filter.py <svo_ascii_file> <svo_id> <group> <band> <step_angstrom> <out_dir>
Download: https://svo2.cab.inta-csic.es/theory/fps/getdata.php?format=ascii&id=<svo_id>

Files made this way (resources/):
  hstacs-f814w.ecsv  HST/ACS_WFC.F814W  step 5
  vista-y.ecsv       Paranal/VISTA.Y    step 10   (likewise J, H, Ks as vista-j, vista-h, vista-ks)
"""

import sys

import astropy.units as u
import numpy as np
import speclite.filters as sf

src, svo_id, group, band, step, out = sys.argv[1:7]
w, r = np.loadtxt(src, unpack=True)
if np.any(np.diff(w) <= 0):
    raise ValueError("wavelengths must be strictly increasing")
step = float(step)
grid = np.arange(np.floor(w[0] / step) * step - step, w[-1] + 2 * step, step)
resp = np.interp(grid, w, r, left=0.0, right=0.0)
resp[0] = resp[-1] = 0.0
f = sf.FilterResponse(
    wavelength=grid * u.Angstrom, response=resp,
    meta={"group_name": group, "band_name": band,
          "comment": f"{svo_id} total system throughput from the SVO Filter Profile Service, "
                     f"resampled to {step:g} A"},
)
f.save(out)
print(f.name, f.effective_wavelength, len(grid))
