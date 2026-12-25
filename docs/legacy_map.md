# Where the old files went

Version 0.2 replaced 24 notebooks and the first version of the package. Only exact duplicate data files were deleted. Old files are in
`data/legacy/` on the original PC, and the notebooks that were tracked are also in the git history before the 0.2 commit.
`data/restructure_log.csv` lists every move.

## Notebooks

| Old notebook | Replaced by |
|---|---|
| `COSMOS2020_readcat_original`, `COSMOS2020_read_catalog` | `cosmos2020.py`, notebook 1 |
| `Morphology_and_Redshifts_manipulation` (3 versions), `catalog_merging_2`, `Catalog_merging_and cornerplotting` | `catalog.py`, notebook 2. Their three-way match to COSMOS2020 was dropped: it cut on u-band minus I-band magnitude, which selects on colour |
| `cassata_morphology_table_plots`, `Reading_COSMOS_23.5_FITS_table` | Notebook 2 |
| `Merging_morphology_and_down_selecting...` (3 copies), `Down_selecting_training_sample` (3 versions) | `catalog.py`, `selection.py`, notebook 3 |
| `Generating_merged_weighted_catalogs...`, `catalog_to_hdf5` | `weighting.py`, `training_set.py`, notebook 3 |
| `Calculate_morph_parameters_from_h5_catalog` (2 versions), `Calculating_morph_parameters_using_image_pixel_values` | `morphology.py`, notebook 4 |
| `sersic_vs_interpolated_demo` | Notebook 5, without the slsim dependency |
| `skypy_source_image_plotting`, `slsim_source_image_plotting_modified` | Not replaced; see "The slsim fork" in [known_issues.md](known_issues.md) |

## Folders

| Old path | New path |
|---|---|
| `Datasets/COSMOS_23.5_Image_catalog/COSMOS_23.5_training_sample` | `data/raw/COSMOS_23.5_training_sample` |
| `Datasets/Morphology` | `data/raw/morphology` |
| `Datasets/Photometric_redshifts` | `data/raw/cosmos2020` |
| `Paltas_Image_outputs` | `data/simulations/paltas_nfw_subhalos` |
| `COSMOS_H5_conversion`, `Plots`, `Thesis_document`, `Simulated_images` | `data/legacy/` |

Notebooks and scripts in the sibling repositories `slsim`, `slsim-COSMOS-source-class`, `paltas` and
`neural-subhalo-slope` still contain the old absolute paths.
