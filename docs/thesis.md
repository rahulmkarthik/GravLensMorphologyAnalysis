# Thesis context

This repository holds the data work behind the Master's thesis *Source Morphology in Gravitational Lensing and its
Impact on Dark Matter Inference* (Rahul Karthik, PHY595, Stony Brook University, 2025, supervised by
Dr. Simon Birrer).

## The question

Strong lensing maps mass directly, including dark-matter clumps too small to host visible galaxies. Those clumps leave faint
distortions in lensed arcs. Simulations used to interpret the distortions often place smooth Sérsic profiles behind the
lens, but real galaxies have spiral arms, star-forming clumps and asymmetries, and structure in the source can look like
structure in the lens. The thesis asked how to put realistic galaxies into those simulations without biasing the population.

## What the thesis did, and where it is now

| Thesis component | In this repository | Status |
|---|---|---|
| Match COSMOS images to a morphology catalog | `catalog.py`, [notebook 2](../notebooks/02_morphology_catalog.ipynb) | Rebuilt and tested |
| Select galaxies usable as lensed sources (about 2,200) | `selection.py` | Reproduced: the same 2,140 galaxies |
| Weight them back to the parent population | `weighting.py`, [notebook 3](../notebooks/03_training_sample.ipynb) | Reproduced |
| Compare a real source with a Sérsic source | [Notebook 5](../notebooks/05_lensing_sersic_vs_real.ipynb) | Redone: one galaxy against its own fit |
| Match real galaxies to simulated ones by luminosity and size | `matching.py` | Algorithm corrected and tested; **not yet rerun** on a simulated catalog |
| Use real images in the LSST simulator slsim | Separate slsim fork | Not ported |
| Infer the subhalo mass function | Not here | **No dark-matter inference result exists in this repository** |

## Thesis statements checked against the rebuilt catalog

| Statement | Result |
|---|---|
| Gini, M20 and concentration are strongly correlated | **Holds.** Rank correlations between 0.76 and 0.84 in size |
| Axial ratio and size are part of the same strong correlation | **Weaker.** Size correlates moderately with Gini (-0.49); axial ratio barely correlates with anything (up to 0.22) |
| Gini and concentration fall with redshift | **Mostly selection.** Weak overall (-0.16 and -0.07), and gone at fixed apparent magnitude (-0.03 and +0.02) |
| M20 and asymmetry rise with redshift | **Partly holds.** The trends survive at fixed magnitude (0.10 and 0.26), but image noise and bluer rest-frame light push the same way |
| Galaxies get smaller with redshift | **Only in angular size, and weakly.** Physical size rises in this sample, because only large, luminous galaxies are bright enough to be seen far away |
| The selected galaxies represent the full range of morphology | **Only after weighting, and not fully.** Almost none have Gini below 0.4 |

## Figures not carried over

* **Sérsic against real source, made with slsim.** The pairs came from a matching step that could pair galaxies of very different size
  and luminosity, so the visible difference is not only morphology. See [known_issues.md](known_issues.md).
* **Galaxies at the extremes of each parameter.** Several were failed catalog measurements. `figures/morphology_archetypes.png`
  replaces them.

## Key references

* Cassata et al. 2007, ApJS 172, 270: the morphology catalog
* Weaver et al. 2022, ApJS 258, 11: COSMOS2020
* Wagner-Carena et al. 2023, ApJ 942, 75: inferring substructure from many lenses; source of the selection cuts
* Conselice 2014, ARA&A 52, 291: review of galaxy structure measurements
* Shibuya et al. 2015, ApJS 219, 15: galaxy size evolution
