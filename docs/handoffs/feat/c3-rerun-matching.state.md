# State: feat/c3-rerun-matching (milestone C3 + correct-physics pass)

- Branch: feat/c3-rerun-matching (draft PR #2). Commits after d023c04 are LOCAL, not pushed.
- Last code commit: 65c71ef (handoff commit follows)
- Done (second pass, one commit each): 55b2ad3 K-corrected matching (MB_rest, rest-frame Bessell B, default);
  4fb2608 PSF blur measured, quadrature rejected, sizes uncorrected; d1c590c asymmetry range -0.02..1.0
  (v0.2 kept; files in data/processed_asym_extended); 6a10661 docs + corrections.pdf; 65c71ef review fixes.
- Results, 4 seeds: matched 62.7-63.9% (was 50.0-50.7%); training used 77.8-79.4% (was 51.4-53.0%).
- Tests 78 pass, 0 skip; ruff clean; data/ checksums unchanged; thesis.pdf/slides/notes unchanged.
- Reviews: Neon r1, r2 0 HIGH; r3 quota-failed. Interim Opus r3b 0 HIGH; Opus r4 (second pass) 0 HIGH,
  1 MEDIUM (asymmetry bin width) -> wording fixed, sensitivity shown, default kept.
- Open: Neon review (orchestrator runs it after 5:38 PM ET; do not run here); push after; owner decisions.
- Next step: wait for Neon; fix findings; push branch; update PR #2 body.
- Gotchas:
  - Use .venv/bin/python; never `uv run` (rewrites the env).
  - Never pass cosmo= to SkyPyPipeline (m_nu rounding). kcorrect absmag(reconstruct=True) is wrong for mapped bands.
  - data/processed is read-only; default weighted files are in data/processed_asym_extended.
  - Owner decision pending: asymmetry bin count (100 default vs 1,020 at old width).
