# Data guide

Nothing under `data/` is tracked by git. The code finds it through `gravlens_analysis/paths.py`; set the
`GRAVLENS_DATA` environment variable to use another location.

## What to copy to a new machine

| Goal | Copy | Size |
|---|---|---|
| Train on the finished sample | `processed/` | 0.6 GB |
| Also run notebooks 2 to 5 | the above, `interim/stamps_with_morphology.fits`, and the stamps | about 6.6 GB |
| Rebuild everything | the above, `raw/morphology/`, and the Farmer catalog for `gravlens photometry` | about 10 GB |

"The stamps" means `raw/COSMOS_23.5_training_sample/` without `npy_files/`. That folder (7.7 GB) is an optional cache: with it
`gravlens training` takes about 10 seconds instead of 90. Results are identical.

## Folders

| Path in `data/` | Contents | Source |
|---|---|---|
| `raw/COSMOS_23.5_training_sample/` | 56,062 HST F814W stamps, PSFs, catalogs, Sérsic fits | GalSim COSMOS sample ([Zenodo 3242143](https://zenodo.org/record/3242143)); its `README` defines every column |
| `raw/COSMOS_23.5_training_sample/paltas_catalog.npy`, `npy_files/` | Merged catalog with stamp sizes, and one image file per galaxy | Written by paltas the first time it opens the sample |
| `raw/morphology/cosmos_morph_cassata_1.1.tbl` | Morphology of 232,022 galaxies | [IRSA](https://irsa.ipac.caltech.edu/data/COSMOS/tables/morphology/cosmos_morph_cassata_1.1.tbl) |
| `raw/morphology/` (others) | Tasca table, and edited copies of the Cassata table | Not used by the code |
| `raw/cosmos2020/` | Farmer v2.2 (used), Classic and EAZY (not used) | [COSMOS2020](https://cosmos2020.calet.org/) |
| `raw/cosmos2006/` | 2006 photometry and photo-z tables, 1.4 GB | IRSA; not used |
| `interim/stamps_with_morphology.fits` | Stamps matched to Cassata, 55,360 rows | `gravlens catalog` |
| `interim/cosmos2020_farmer_photometry.fits` | Corrected 13-band photometry in µJy, 746,976 rows | `gravlens photometry` |
| `processed_asym_extended/weighted_catalog_training.h5` | 2,140 galaxies; default, asymmetry weights over -0.02 to 1.0 | `gravlens training` |
| `processed_asym_extended/weighted_catalog_validation.h5` | 98 galaxies, none shared with training | `gravlens training` |
| `processed/weighted_catalog_*.h5` | Version 0.2 files: same galaxies, asymmetry weights over 0 to 0.1 (41% of training at zero). `paths.training_file(split, "v0.2")` | `gravlens training --asymmetry-range v0.2` |
| `simulations/paltas_nfw_subhalos/` | 100,000 simulated lenses, see below | `make_images_nfwsh.py` |
| `legacy/` | Everything from before the 0.2 clean-up | See [legacy_map.md](legacy_map.md) |

## Key columns

| Column | Meaning |
|---|---|
| `IDENT` | COSMOS identifier. Not comparable between COSMOS catalog versions |
| `ROW` | Row in `real_galaxy_catalog_23.5.fits`. This is what paltas calls `catalog_i` |
| `RPETRO`, `RHALF` | Petrosian and half-light radius in pixels |
| `RPETROreal`, `RHALFreal` | The same as proper sizes in **Mpc** |
| `CONCPETRO`, `ASYMMETRY`, `GINI`, `M20`, `Axial_Ratio` | Cassata et al. morphology. A few values are unphysical (Gini above 1) and get zero weight |
| `MAG`, `MAGabs` | F814W magnitude; absolute magnitude from the luminosity distance, without K-correction |
| `photoz` | Photometric redshift |

The HDF5 layout is described at the top of `training_set.py`.

## The simulated lenses

100,000 noisy 100 x 100 pixel images (0.08 arcsec/pixel) of an isothermal lens at z = 0.2 with 30 to 49 NFW
subhalos (10^8 to 10^10 solar masses) and a source at z = 0.6. Files share an index: `SLimage_i`, `lensarg_i`, `modelarg_i` and
`sourcearg_i`. `sourceargs/` is incomplete: it holds 53,761 files.

* They were made by `make_images_nfwsh.py` in the separate `neural-subhalo-slope` repository, using paltas. It is not copied
  here because it builds on another author's code.
* **They contain only 70 distinct source galaxies**, the first 70 on the paltas validation list, because `--data_type`
  was never set. Networks trained on them may memorise the sources.
* They do **not** use the morphology weights.
* `modelarg` files are pickles that need the older astropy they were written with. Unpickle only files you trust.

On the original PC, `images/` could not be moved because another program was holding it. Close VS Code, pause OneDrive, and run this in PowerShell from the
repository root:

```powershell
Move-Item Paltas_Image_outputs\images data\simulations\paltas_nfw_subhalos\images
```
