"""Command line interface: rebuild every derived data product from raw data."""

import argparse
import time

from astropy.table import Table

from . import catalog, cosmos2020, paths, selection, training_set, weighting


def _save(table, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    table.write(path, overwrite=True)
    print(f"  {len(table)} rows -> {path}")


def run_photometry():
    """COSMOS2020 Farmer catalog -> corrected 13-band photometry."""
    _save(cosmos2020.build_farmer_photometry(), paths.PHOTOMETRY)


def run_catalog():
    """Stamps x Cassata morphology -> merged catalog."""
    _save(catalog.build_morphology_catalog(), paths.MORPHOLOGY_CATALOG)


ASYMMETRY_VARIANTS = {"extended": weighting.RANGES, "v0.2": weighting.RANGES_V02}


def run_training(asymmetry="extended"):
    """Merged catalog -> weighted training and validation HDF5 files.

    ``asymmetry`` "extended" (default) writes to ``paths.PROCESSED_ASYM_EXTENDED``; "v0.2" rewrites the
    version 0.2 files in ``paths.PROCESSED``.
    """
    ranges = ASYMMETRY_VARIANTS[asymmetry]
    parent = Table.read(paths.require(paths.MORPHOLOGY_CATALOG))
    for split, sample in zip(("training", "validation"), selection.split_catalog(parent)):
        weights = weighting.compute_all_weights(sample, parent, ranges=ranges)
        path = training_set.write_training_set(paths.training_file(split, asymmetry), sample, weights)
        print(f"  {len(sample)} galaxies -> {path}")


STEPS = {"photometry": run_photometry, "catalog": run_catalog, "training": run_training}


def main(argv=None):
    parser = argparse.ArgumentParser(prog="gravlens", description=__doc__)
    parser.add_argument("steps", nargs="+", choices=[*STEPS, "all"],
                        help="'training' needs the output of 'catalog'; 'photometry' is independent")
    parser.add_argument("--asymmetry-range", choices=list(ASYMMETRY_VARIANTS), default="extended",
                        help="'extended' (default, new folder) or 'v0.2' (asymmetry 0-0.1, rewrites data/processed)")
    args = parser.parse_args(argv)
    for name in STEPS if "all" in args.steps else dict.fromkeys(args.steps):
        print(f"[{name}] {STEPS[name].__doc__.splitlines()[0]}")
        start = time.perf_counter()
        if name == "training":
            STEPS[name](args.asymmetry_range)
        else:
            STEPS[name]()
        print(f"  done in {time.perf_counter() - start:.0f} s")


if __name__ == "__main__":
    main()
