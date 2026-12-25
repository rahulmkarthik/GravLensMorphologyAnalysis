# Known issues

## Fixed in 0.2, but still present in older files

These affect anything made before version 0.2, including the files in `data/legacy/`. Each fix has a test.

| Problem | Affected | Size of the effect |
|---|---|---|
| **Images paired with the wrong labels.** Images were stored in alphabetical key order (0, 1, 10, 100, ...) but weights and redshifts in catalog order | Every old `weighted_catalog*.h5` and `cosmos_catalog_*.h5`, and any network trained on one | Nearly every galaxy |
| **Wrong validation set.** The paltas list holds row numbers but was matched against `IDENT` | Every old validation file | 24 arbitrary galaxies instead of the intended 98. The training set was not affected |
| **M20 measured incorrectly.** Pixels were ranked by second moment instead of flux, and the saved run also used the total flux as the radius | `m20` in `Updated_catalog_with_morph_params.pkl`. The published `M20` column is fine | Correlation with Cassata was -0.28; it is now +0.95 |
| **Absolute magnitudes too faint.** They used the angular-diameter distance instead of the luminosity distance | `MAGabs` in every old catalog, and the slsim matching code below | 10 log10(1+z) mag: 1.8 at z = 0.5, 3.0 at z = 1. Does not affect weights |
| **Simulated and real galaxies mismatched.** Each catalog was scaled by its own range before finding the nearest match | Real against Sérsic comparisons made with the slsim fork | In a mock test, typically 3 mag and a factor of about 6 in size |
| **Wrong photometric zero points** for Farmer with EAZY and Classic with LePhare | Old `Morphology_and_Redshifts_manipulation` notebooks | Up to 0.19 mag (CFHT u) |

The intermediate files `source_morphology_down_selected_catalog*.h5` have correctly paired images, checked on a sample of rows.

The rebuilt training set contains exactly the same 2,140 galaxies as the old one, with the same weights to within
rounding, apart from a few galaxies on histogram bin edges.

## Open questions

These are scientific choices, left as they were:

* **The asymmetry weights ignore 41% of the training sample.** Their range stops at 0.1, and galaxies beyond it get weight zero.
* **Weights are one-dimensional.** Correcting one parameter does not correct the others, although they are strongly correlated.
* **The selection has almost no galaxies with Gini below 0.4**, so weighting cannot recover that part of the population.
* **Validation weights are computed from 98 galaxies in 100 bins**, so they are very noisy.
* **Measured Gini values are about 0.1 higher than Cassata's**, probably because we use a circular aperture and no segmentation map.
* **Cassata radii are assumed to be in 0.03 arcsec pixels**, the scale of the stamps.

## The slsim fork

An earlier study matched real COSMOS galaxies to SkyPy simulations and lensed both for LSST. It depends on the branch
`interpolated_source` of the fork `slsim-COSMOS-source-class` (`slsim/Util/real_to_sim_matching.py`) and is not part of this repository.
Do not revive its matching code; use `matching.py` here instead. The fork also computes `MAGabs` from the angular-diameter distance and compares
`source_exclusion_list` with `IDENT` although it holds row numbers. The old notebooks are in `data/legacy/notebooks/`.
