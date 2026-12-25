# Handoff: start of the refactor (temporary)

Written 25 December 2026 for the agent continuing this work on the author's Mac. When section 1 of `docs/roadmap.md` is done, delete
this file and the `@HANDOFF.md` line in `CLAUDE.md`.

## Where things stand

The catalog, selection, weights and five notebooks were rebuilt and checked against the raw data. On Windows, a fresh clone plus the data
archive below gave 33 passing tests and five clean notebooks. **Nothing has been run on macOS yet**, so treat the first failure there as a
possible portability bug, not as a mistake by the author.

No dark-matter result exists. That experiment is section 3 of the roadmap.

## First session

1. **Use a fresh clone.** History was rewritten to remove large files. Never pull into, merge from or push from a clone made before
   December 2026. If one exists, ask the author before deleting it: it may hold unpushed work.
2. **Unpack the data** from the repository root. The author carries `gravlens_data.tar` (6.7 GB) over by hand:
   ```bash
   shasum -a 256 ~/Downloads/gravlens_data.tar
   # 2d9cb306584e0f384736c68ab61dd4121a5cb88f16a1e727e1aa9b3802f5b7b6
   tar -xf ~/Downloads/gravlens_data.tar
   ```
3. **Install** with Python 3.10 or newer, and keep the environment active for everything that follows:
   ```bash
   python3 -m venv .venv && source .venv/bin/activate
   pip install -e ".[notebooks,dev]"
   ```
4. **Get a baseline before changing any code:**
   ```bash
   pytest -rs                      # expect 33 passed, 0 skipped
   ruff check src tests
   for n in notebooks/*.ipynb; do
     jupyter nbconvert --to notebook --execute --output-dir /tmp/gravlens_nb "$n" || echo "FAILED $n"
   done
   ```
   Report the result to the author, including anything skipped.
5. **Start section 1 of `docs/roadmap.md`**, working on a branch.

## What is not on this machine

The archive holds the training files, the matched catalog, the corrected photometry, the Cassata table and the original stamps. These stayed
on the Windows PC; ask the author if you need them:

| Missing | Consequence |
|---|---|
| `data/legacy/` | Old notebooks and files that `docs/legacy_map.md` refers to cannot be opened |
| `data/raw/cosmos2020/` | `gravlens photometry` cannot run. Its output is already in `data/interim/` |
| `npy_files/` cache | `gravlens training` takes about 90 seconds instead of 10, with the same result |
| `data/simulations/` | Not needed: those lenses use only 70 source galaxies |
| Uncommitted work in the author's slsim fork | Not needed: the roadmap uses upstream slsim |

## Traps

- `ModuleNotFoundError` in a notebook usually means it ran on the system Python. Activate `.venv` first.
- `gravlens catalog` and `gravlens training` overwrite files in `data/interim/` and `data/processed/`. Copy those folders before testing a
  change to the pipeline, then compare the old and new contents.
- The training-image labels were wrong in every file made before version 0.2. Do not bring in an old HDF5 file from elsewhere.

## Ask the author; do not decide

- Which licence to use.
- What stays in `docs/thesis/`.
- Any change to the selection cuts, the weighting scheme or the asymmetry range. These change the science; see "Decisions to make along the
  way" in the roadmap.
