# Source morphology in strong gravitational lensing

Simulated strong lenses are only as realistic as the galaxies placed behind them. Real galaxy images make good
sources, but only bright, large, well-resolved galaxies are usable, and those are not typical galaxies.

This project measures that bias for COSMOS galaxies and corrects it. It matches Hubble images to a published
morphology catalog, selects a training sample, and computes weights that bring each morphology parameter back to the
distribution of the parent population. The result is an HDF5 file of images, redshifts, morphologies and weights,
ready for training lens-modelling networks.

It began as the Master's thesis *Source Morphology in Gravitational Lensing and its Impact on Dark Matter Inference*
(Stony Brook University, 2025, supervised by Dr. Simon Birrer; [corrected version](docs/thesis/v2/thesis.pdf), [list of corrections](docs/thesis/v2/corrections.pdf), [as submitted](docs/thesis/v1/thesis_submitted.pdf)). [docs/thesis.md](docs/thesis.md) explains the motivation, which
thesis results have been re-checked, and what is still open.

![Parameter distributions before and after reweighting](figures/training_distributions.png)

*Grey: all 55,360 matched galaxies. Blue: the 2,140 selected for training. Orange: the same 2,140 after weighting.*

## Quick start

```bash
git clone https://github.com/rahulmkarthik/GravLensMorphologyAnalysis.git
cd GravLensMorphologyAnalysis
python -m venv .venv && source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -e ".[notebooks,dev]"
pytest                                              # data tests skip themselves if there is no data
```

The data is not in git. [docs/data.md](docs/data.md) lists what to download and where to put it. If it is
stored elsewhere, set `GRAVLENS_DATA` to that folder. Then:

```bash
gravlens catalog training    # build the matched catalog and the training files
gravlens photometry          # optional: corrected COSMOS2020 photometry, used by notebooks 1, 2 and 6
```

## Using the training files

```python
from gravlens_analysis import paths, training_set

data = training_set.read_training_set(paths.training_file("training"))
images = data["galaxy_images"]       # (2140, 256, 256)
weights = data["GINI_weights"]       # relative sampling weight; row k matches images[k]
```

There is one set of weights per parameter. Each corrects only that parameter's distribution, so pick one; do not
multiply them.

## Notebooks

| Notebook | Question it answers |
|---|---|
| [01_cosmos2020_photometry](notebooks/01_cosmos2020_photometry.ipynb) | Is the corrected COSMOS2020 photometry sensible? |
| [02_morphology_catalog](notebooks/02_morphology_catalog.ipynb) | What does the parent population look like? |
| [03_training_sample](notebooks/03_training_sample.ipynb) | How biased is the selection, and do the weights fix it? |
| [04_morphology_from_stamps](notebooks/04_morphology_from_stamps.ipynb) | Do our own measurements agree with the published ones? |
| [05_lensing_sersic_vs_real](notebooks/05_lensing_sersic_vs_real.ipynb) | What does a smooth Sérsic source miss once lensed? |
| [06_skypy_matching](notebooks/06_skypy_matching.ipynb) | How much of a SkyPy population can real galaxies stand in for, and how often is each reused? Needs the `sims` extra ([docs/matching.md](docs/matching.md)) |

## What the parameters look like

![Galaxies at the 5th and 95th percentile of each morphology parameter](figures/morphology_archetypes.png)

*One parameter per row: Gini, M20, concentration, axial ratio. Left three columns: near the 5th percentile. Right three: near the 95th.*

## Status and next steps

The catalog, selection and weights are complete and tested. Whether they improve dark-matter inference has **not** been shown yet;
[docs/roadmap.md](docs/roadmap.md) sets out the experiment that would test it.

## Layout

```
src/gravlens_analysis/   the package; its __init__ lists the modules in pipeline order
notebooks/               five notebooks that plot and explain, with no pipeline logic
tests/                   unit tests, plus checks on the real data when present
figures/                 figures written by the notebooks
docs/                    thesis context, roadmap, data guide, known issues, map from the old repository
data/                    not in git
```

**Read [docs/known_issues.md](docs/known_issues.md) before reusing any file made before version 0.2.** Several had
errors that affect results, including training images paired with the wrong labels.

## Credits

Galaxy images: the COSMOS F814W < 23.5 sample distributed for GalSim. Morphology: Cassata et al. (2007). Photometry: COSMOS2020,
Weaver et al. (2022). Selection cuts and galaxy exclusion lists:
[paltas](https://github.com/swagnercarena/paltas), Wagner-Carena et al. (2023), MIT licence.
