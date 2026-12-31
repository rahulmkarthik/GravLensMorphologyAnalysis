# Thesis context

This repository holds the data work behind the Master's thesis *Source Morphology in Gravitational Lensing and its
Impact on Dark Matter Inference* (Rahul Karthik, PHY595, Stony Brook University, 2025, supervised by
Dr. Simon Birrer).

| Document | What it is |
|---|---|
| [v2/thesis.pdf](thesis/v2/thesis.pdf) | **Read this first.** The thesis rewritten with every correction built in, December 2026 |
| [v2/corrections.pdf](thesis/v2/corrections.pdf) | What was wrong in the submitted version, by section and figure |
| [v1/thesis_submitted.pdf](thesis/v1/thesis_submitted.pdf) | The thesis as submitted, 30 pages, May 2025 |
| [defense_slides.pptx](thesis/defense/defense_slides.pptx) | Defense slides |
| [defense_script.docx](thesis/defense/defense_script.docx), [defense_talking_points.docx](thesis/defense/defense_talking_points.docx) | Speaking notes; drafts with placeholders |

The submitted thesis, slides and speaking notes are unedited and predate the fixes in version 0.2. Where they disagree with version 2, this page or
[known_issues.md](known_issues.md), trust the latter. Do not quote numbers from the speaking notes: several, such as a 20% bias in the
subhalo mass function, have no supporting calculation in this repository.

## The question

Strong lensing maps mass directly, including dark-matter clumps too small to host visible galaxies. Those clumps leave faint
distortions in lensed arcs. Simulations used to interpret the distortions often place smooth Sérsic profiles behind the
lens, but real galaxies have spiral arms, star-forming clumps and asymmetries, and structure in the source can look like
structure in the lens. The thesis asked how to put realistic galaxies into those simulations without biasing the population.

## What the thesis did, and where it is now

| Thesis component | In this repository | Status |
|---|---|---|
| Match COSMOS images to a morphology catalog | `catalog.py`, [notebook 2](../notebooks/02_morphology_catalog.ipynb) | Rebuilt and tested |
| Select galaxies usable as lensed sources (2,238) | `selection.py` | Reproduced: 2,140 training + 98 validation |
| Weight them back to the parent population | `weighting.py`, [notebook 3](../notebooks/03_training_sample.ipynb) | Reproduced, then corrected: the asymmetry range stopped at 0.1 and gave 41% of the training galaxies zero weight; it now covers all of them (reweighted mean asymmetry 0.170 against 0.191 for the parent, was 0.061) |
| Compare a real source with a Sérsic source | [Notebook 5](../notebooks/05_lensing_sersic_vs_real.ipynb) | Redone: one galaxy against its own fit |
| Match real galaxies to simulated ones by luminosity and size | `matching.py`, `kcorrection.py` | Corrected, tested and rerun ([notebook 6](../notebooks/06_skypy_matching.ipynb)) in K-corrected rest-frame B: 62.7-63.9% of simulated galaxies find a match (50.0-50.7% without K-correction) and 78-79% of training galaxies are used. Sizes still include the telescope's blurring (median 3%) |
| Use real images in the LSST simulator slsim | Separate slsim fork | Not ported |
| Infer the subhalo mass function | Not here: work led by Alan Huang and Sebastian Wagner-Carena, to whom the thesis supplied the image catalog | **No dark-matter inference result exists in this repository** |

Every old weighted catalog had images paired with the wrong labels, so any network trained on one needs checking.

## Thesis statements checked against the rebuilt catalog

| Statement | Result |
|---|---|
| Gini, M20 and concentration are strongly correlated | **Holds.** Rank correlations between 0.76 and 0.84 in size |
| Axial ratio and size are part of the same strong correlation | **Weaker.** Size correlates moderately with Gini (-0.49); axial ratio barely correlates with anything (up to 0.22) |
| Gini and concentration fall with redshift | **Holds at fixed luminosity**, where it is stronger (-0.34 to -0.47 and -0.24 to -0.37) than overall (-0.16 and -0.07). Lower resolution, noise and bluer rest-frame light push the same way, so the cause is not established |
| M20 and asymmetry rise with redshift | **Holds at fixed luminosity** (0.30 to 0.43 and 0.26 to 0.46), with the same caveat about the cause |
| Axial ratios spread out with redshift, with more elongated galaxies (Fig. 11) | **Not supported.** The share below 0.4 falls from 17% at z < 1 to 8% at 1 < z < 2, but only because distant galaxies in the sample are luminous, and those are rounder. At fixed luminosity it is flat (6.4% and 6.9%; 14.8% and 15.2%), apart from a small rise among the most luminous (3% to 5%) |
| Galaxies get smaller with redshift | **Weakly, at fixed luminosity** (-0.16 to -0.01; -0.39 for the most luminous). In the whole sample physical size rises (0.39), because only large, luminous galaxies are bright enough to be seen far away |
| Realistic sources affect subhalo detectability and mass function recovery (Sec. 1.3) | **Not shown.** Chapters 7 and 8 describe the comparison as visual only and leave the measurement to future work |
| The selected galaxies represent the full range of morphology | **Only after weighting, and not fully.** Almost none have Gini below 0.4 |

## Where the thesis text differs from the code

* **Selection cuts.** Section 3.3 describes z < 2.5 and a magnitude match to SkyPy galaxies. The 2,238 galaxies actually come from the
  paltas cuts: F814W < 20, stamps of at least 50 pixels, z < 1 and flux radius above 10 pixels.
* **1 mag matching cut.** Section 3.2 rejects matches differing by more than 1 mag. The rebuilt catalog keeps them and records `MAG_DIFF`;
  the cut would remove 6 of 55,360 galaxies, none of them selected.
* **Redshifts.** Chapter 3 credits COSMOS2020. The training files hold the photometric redshifts shipped with the GalSim images.
* **M20.** The thesis gives the correct definition, but the old code did not implement it.

## Figures not carried over

* **Sérsic against real source, made with slsim.** The pairs came from a matching step that could pair galaxies of very different size
  and luminosity, so the visible difference is not only morphology. See [known_issues.md](known_issues.md).
* **Example galaxies (Figs. 3-7).** 15 of the 20 carry the measurements of a different source, and several extremes were failed
  catalog measurements. Figures 3 and 4 of version 2 replace them.

## Key references

* Cassata et al. 2007, ApJS 172, 270: the morphology catalog
* Weaver et al. 2022, ApJS 258, 11: COSMOS2020
* Wagner-Carena et al. 2023, ApJ 942, 75: inferring substructure from many lenses; source of the selection cuts
* Conselice 2014, ARA&A 52, 291: review of galaxy structure measurements
* Shibuya et al. 2015, ApJS 219, 15: galaxy size evolution
