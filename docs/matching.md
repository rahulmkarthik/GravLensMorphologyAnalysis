# Matching real galaxies to SkyPy galaxies

Roadmap section 2, first item. Notebook `06_skypy_matching.ipynb` shows the result; this page says how it is
built and what it assumes.

## Install

Upstream slsim is optional and pinned in the `sims` extra (commit `70f1a50`, 29 December 2026). The PyPI
release 0.1.1 lacks the SkyPy configuration files, so the extra installs from GitHub.

```bash
pip install -e ".[notebooks,dev,sims]"
```

Without it, `skypy_catalog.simulate_galaxies` cannot run and the test `test_upstream_slsim_catalog_uses_our_cosmology`
skips (marker `slsim`). CI does not install it.

## Same quantities on both sides

| | Real | Simulated |
|---|---|---|
| Magnitude | F814W `MAG` | F814W `mag_F814W`: slsim's default SkyPy configuration with an HST ACS/WFC F814W filter added |
| `MAGabs` | `catalog.absolute_magnitude` | the same function |
| Distance | luminosity distance (`distmod`) | the same |
| Size | Cassata `RHALF` → `RHALFreal` (proper Mpc) via `catalog.physical_size` | SkyPy `angular_size` → `RHALFreal` via the same function |
| Cosmology | Planck13 | Planck13, inside SkyPy too |

The F814W response (`resources/hstacs-f814w.ecsv`) is the SVO Filter Profile Service curve
`HST/ACS_WFC.F814W`, resampled to 5 Å by `scripts/make_f814w_filter.py`. Its effective wavelength is 8,129 Å.

## Things to know

- **slsim's cosmology helper rounds neutrino masses.** `SkyPyPipeline(cosmo=...)` writes the cosmology into
  the configuration with `update_cosmology_in_yaml_file`, which formats `m_nu` to one decimal: Planck13's
  0.06 eV becomes 0.1 eV, a ~0.1% shift in distances. `skypy_catalog.prepare_config` names the astropy
  realization in the configuration instead, and `simulate_galaxies` checks that SkyPy ran in the requested
  cosmology. The test confirms SkyPy's own `physical_size` equals our `RHALFreal` to 1e-8.
- **No K-correction on either side.** `MAGabs` is the observed F814W magnitude moved to 10 pc. A simulated
  galaxy at z = 2 and a real one at z = 0.3 are compared in different rest-frame light.
- **Real sizes include the PSF; SkyPy sizes do not.** Cassata measured `RHALF` on PSF-convolved HST images,
  so small real galaxies appear slightly larger than their intrinsic size.
- **The matching ignores redshift**, so pairs are typically far apart in redshift (median |Δz| about 2.5 in
  notebook 06), which with no K-correction means different rest-frame light.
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
