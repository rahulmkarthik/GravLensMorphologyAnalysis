# State: feat/c3-rerun-matching (milestone C3)

- Branch: feat/c3-rerun-matching, from chore/c1-portability-ci (519abbb; PR #1 already merged into main)
- Last code commit: f269605 (handoff commit follows)
- Done: skypy_catalog.py (upstream slsim SkyPyPipeline, F814W filter, Planck13 named in config),
  matching.fraction_matched / reuse_counts, notebook 06 + 3 figures, docs/matching.md, `sims` extra, tests (51 pass, 0 skip)
- Review round 1 (Neon, agy_review.sh vs origin/main): 0 HIGH, 10 MEDIUM, review_errors empty.
  Fixed: bool/float match input, tolerance validation, masked columns, z<=0, z_max exclusive in slsim,
  global RNG restored, PSF + redshift-gap caveats, README row.
- Review round 2: 0 HIGH, 11 MEDIUM, no errors. Fixed: masks on unit/match columns, inf tolerances,
  integer bins, z-grid float edge, z_min check, slsim population caveats. Tests 55 pass, 0 skip.
- Round 3: Neon quota exhausted (429) -> not a pass. Interim Opus review: 0 HIGH, 0 MEDIUM, 3 LOW (2 fixed). Tests 58 pass, 0 skip.
- Open: Neon review of round-2/3 fixes still owed; author decisions in handoff HTML; roadmap box unticked.
- Next step: rerun agy_review.sh once quota resets; otherwise milestone done (draft PR open).
- Gotchas:
  - PyPI slsim 0.1.1 lacks SkyPy configs; install pinned GitHub commit 70f1a50 (`.[sims]`).
  - slsim's update_cosmology_in_yaml_file rounds m_nu (0.06 -> 0.1 eV): never pass cosmo= to SkyPyPipeline.
  - Installing slsim's requirements moved the venv to astropy 8; notebooks 01-05 text outputs unchanged,
    three figures re-render with pixel differences (restored, not committed).
  - data/ untouched (sha256 checked); backup in session scratchpad only.
  - Roadmap box left unticked (author merges).
