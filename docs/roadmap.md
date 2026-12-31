# Roadmap

Work in this order. Each item says when it is done. Read [thesis.md](thesis.md) and [known_issues.md](known_issues.md) first.

## 1. Before refactoring

- [ ] Run `pytest` with `data/processed` and `data/interim` in place. *Done when nothing is skipped, or the skips are understood.*
- [ ] Add a GitHub Actions workflow running `pytest` and `ruff` on macOS and Linux. *Done when it passes on `main`.*
- [ ] Choose a licence and add the file. This is the author's decision.
- [ ] Clean up `docs/thesis/`: check personal details and third-party figures in the slides, and placeholders in the speaking notes.
  Deleting a file does not remove it from git history. *Done when the author has decided what stays.*

## 2. Finish what the thesis started

- [ ] **Rerun the luminosity and size matching.** Generate a SkyPy galaxy catalog (upstream slsim can do this) and pass it to
  `matching.match_magnitude_size`. Use luminosity distances and the same band and cosmology on both sides.
  *Done when a notebook shows the fraction matched against magnitude, and how often each real galaxy is reused.*
- [ ] **Use real galaxies as slsim sources**, with upstream slsim's interpolated light profile instead of the old fork.
  Preserve total flux and physical size when moving a galaxy to a new redshift. *Done when a test confirms both.*

## 3. Answer the research question

- [ ] **Simulate lenses from the corrected sample**, drawing sources from all 2,140 training galaxies. Make three matched sets that share
  lenses and noise: Sérsic fits, real galaxies unweighted, and real galaxies weighted by one parameter.
  Start with about 1,000 lenses per set to check the pipeline.
- [ ] **Train the same network on each set and test all three on held-out real galaxies** from the validation sample.
  *Done when the bias and scatter in the recovered subhalo parameter are reported with uncertainties from several seeds.*
  A null result is a result.

## Decisions to make along the way

- Which parameter to weight by, or whether to replace the one-dimensional weights with a joint scheme. Gini, M20 and concentration are
  strongly correlated, so multiplying their weights would over-correct.
- ~~Whether to extend the asymmetry range beyond 0.1.~~ Done: the default range is now -0.02 to 1.0; the 0.1 range stays available as `weighting.RANGES_V02`.
- Whether the galaxies' own HST noise and PSF need removing before lensing. They are lensed along with the galaxy at present.
