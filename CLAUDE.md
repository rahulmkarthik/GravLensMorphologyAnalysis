# Notes for coding agents

@HANDOFF.md (temporary: read it first)

Read `README.md` for the purpose and `docs/known_issues.md` before touching the science. `docs/roadmap.md` lists the work to do, in order;
`docs/thesis.md` says which thesis claims hold; the originals in `docs/thesis/` predate the fixes, so never quote results from them. Do not present anything as a dark-matter inference result: there are none yet.

- Setup: `pip install -e ".[notebooks,dev]"`. Checks: `pytest` and `ruff check src tests`.
- Data is not in git and may be absent on this machine. Data tests skip themselves; a skipped test is not a passing one.
- All paths go through `paths.py`. Never hardcode an absolute path or commit anything from `data/`.
- Logic goes in `src/`, with a test. Notebooks only load, plot and explain; rerun them top to bottom before committing.
- Row alignment is the bug that hurt this project most. `iter_stamps` may yield out of catalog order, so always use its index `k`.
- The paltas galaxy lists hold row numbers (`ROW`), not `IDENT`.
- Sizes ending in `real` are in Mpc. `RPETRO` and `RHALF` are in pixels.
- Expected counts: 55,360 matched, 2,140 training, 98 validation. If a change alters these, say so explicitly.
- Treat `data/raw/` and `data/legacy/` as read-only.
