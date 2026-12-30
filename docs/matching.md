# Matching real galaxies to SkyPy galaxies

Roadmap section 2, first item. Notebook `06_skypy_matching.ipynb` shows the result; this page says how it is
built and what it assumes.

## Install

Upstream slsim is optional and pinned in the `sims` extra (commit `70f1a50`, 29 December 2026). The PyPI
release 0.1.1 lacks the SkyPy configuration files, so the extra installs from GitHub.

```bash
pip install -e ".[notebooks,dev,sims]"
```

Without it, `skypy_catalog.simulate_galaxies` and `kcorrection` cannot run and the tests marked `slsim` skip.
CI does not install it.

## Same quantities on both sides

The default comparison is in **rest-frame Bessell B** (`matching.DEFAULT_MAGNITUDE = "MB_rest"`). The earlier one,
observed-frame F814W `MAGabs` with no K-correction, stays available as `match_catalogs(..., magnitude="MAGabs")`.

| | Real | Simulated |
|---|---|---|
| `MB_rest` (default) | `kcorrection.add_rest_frame_magnitudes`: template fit, or F814W + calibrated offset (below) | SkyPy's `M` |
| `MAGabs` (old) | F814W `MAG` minus `distmod` | F814W `mag_F814W` minus `distmod`, the same function |
| Size | Cassata `RHALF` → `RHALFreal` (proper Mpc) via `catalog.physical_size` | SkyPy `angular_size` → `RHALFreal` via the same function |
| Cosmology | Planck13 | Planck13, inside SkyPy too |

## Rest-frame magnitudes of the real galaxies

**Why Bessell B.** SkyPy draws each galaxy's absolute magnitude `M` in rest-frame Bessell B (speclite
`bessell-B`, AB) and builds its spectrum from the five Blanton & Roweis (2007) kcorrect templates; `M` equals
SkyPy's own `absolute_magnitudes(coeff, "bessell-B", stellar_mass)` to 1e-14 mag. The simulated side therefore
needs no K-correction, and the real side is put into the same band with the same templates.

**Template fit** (`method == "fit"`): the kcorrect package's non-negative fit of those five templates to the
COSMOS2020 Farmer total fluxes in eleven bands (CFHT u and u\*, HSC grizy, UltraVISTA YJHKs; IRAC left out),
corrected for Milky Way extinction and zero points as in `cosmos2020.py`, at the stamp catalog's `photoz`, with a
5% error floor. Counterpart: nearest Farmer source within 1 arcsec. The magnitude is the model's flux in an
observed band minus the distance modulus and kcorrect's K-correction to Bessell B. kcorrect's
`absmag(reconstruct=True)` is *not* used: it combines the output band's flux at the galaxy's redshift with the
mapped band's K-correction, and was off by up to 2 mag on single templates.

**Fallback** (`method == "offset"`): 27% of the training galaxies lie outside the COSMOS2020 footprint or its
masks, and 14% more have no usable Farmer fluxes. They get their F814W `MAGabs` plus the median
`MB_rest - MAGabs` of fitted parent galaxies in the same cell of photometric redshift (0.1 wide) and stamp F814W
magnitude (1 mag wide, open-ended), or of a 0.5-wide redshift cell where the fine one has fewer than 20 galaxies.
Binning in magnitude matters: a redshift-only calibration was 0.4 mag off for the bright training galaxies.

| Sample | Fit | Fallback | None |
|---|---|---|---|
| Parent (55,360) | 41,140 | 14,177 | 43 (37 above z = 3, where the fitter stops; 6 in uncalibrated cells) |
| Training (2,140) | 1,262 | 878 | 0 |

**Error budget** (notebook 06 and `tests/test_kcorrection.py`):

| Source | Size |
|---|---|
| Template fit, same-template mock with 3% noise | bias < 0.02, NMAD < 0.05 mag (test); 0.000 and 0.013 in a SkyPy mock |
| Template fit on real data: predicted F814W (not fitted) minus stamp F814W | median -0.09, NMAD 0.085 mag; the offset is mostly MAG_AUTO missing light that Farmer's total flux includes |
| Fallback, cross-validated on fitted galaxies | parent: median -0.003, NMAD 0.16 mag; training-like: median +0.02, NMAD 0.26, 95% within 0.59 mag |
| Photometric redshift, shifted by 0.01 (1 + z) | median -0.13, NMAD 0.03 mag on the training galaxies |

The fallback scatter is larger than the 0.2 mag matching tolerance, so the matches of fallback galaxies are less
certain than those of fitted ones. The tolerance was not changed.

The filter curves not in speclite (HST ACS/WFC F814W, VISTA YJHKs) are SVO Filter Profile Service curves in
`resources/`, made by `scripts/make_filter.py`.

## Things to know

- **slsim's cosmology helper rounds neutrino masses.** `SkyPyPipeline(cosmo=...)` writes the cosmology into
  the configuration with `update_cosmology_in_yaml_file`, which formats `m_nu` to one decimal: Planck13's
  0.06 eV becomes 0.1 eV, a ~0.1% shift in distances. `skypy_catalog.prepare_config` names the astropy
  realization in the configuration instead, and `simulate_galaxies` checks that SkyPy ran in the requested
  cosmology. The test confirms SkyPy's own `physical_size` equals our `RHALFreal` to 1e-8.
- **K-correction is now the default** (above). With the old `MAGabs`, a simulated galaxy at z = 2 and a real
  one at z = 0.3 were compared in different rest-frame light.
- **Real sizes include the PSF; SkyPy sizes do not.** Cassata measured `RHALF` on PSF-convolved HST images,
  so small real galaxies appear slightly larger than their intrinsic size.
- **The matching ignores redshift**, so pairs are typically far apart in redshift (median |Δz| 2.3 in
  notebook 06). With rest-frame magnitudes this no longer mixes rest-frame bands.
- **slsim's default population has its own limits.** Its magnitude limit (30) applies to the rest-frame
  B-band luminosity function, not to F814W, and its faint red component gets early-type (Shen et al. 2003)
  sizes extrapolated far below the luminosities they were fitted at, which gives very compact galaxies.
  Neither changes the real side; both shape the faint, unmatched end of notebook 06.
- **Cassata radii are assumed to be in 0.03 arcsec pixels** (see `known_issues.md`).
- SkyPy draws from NumPy's global random state; `simulate_galaxies` seeds it and restores it afterwards.
- slsim's redshift grid excludes its upper end; `simulate_galaxies` adds one 0.01 step so `z_max` is included,
  and checks the grid it got.
- Moving a real galaxy to the simulated galaxy's redshift is the next
  roadmap item.
