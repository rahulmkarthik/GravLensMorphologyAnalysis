"""Data locations. Nothing else in the project hardcodes a path.

The data directory is ``$GRAVLENS_DATA`` if set, else ``<repo>/data``.
See ``docs/data.md`` for what belongs in each folder and where to download it.
"""

import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DATA = Path(os.environ.get("GRAVLENS_DATA", REPO / "data")).expanduser()

RAW = DATA / "raw"
INTERIM = DATA / "interim"
PROCESSED = DATA / "processed"
SIMULATIONS = DATA / "simulations"

STAMPS = RAW / "COSMOS_23.5_training_sample"
CASSATA = RAW / "morphology" / "cosmos_morph_cassata_1.1.tbl"
FARMER = RAW / "cosmos2020" / "COSMOS2020_FARMER_R1_v2.2_p3.fits"

PHOTOMETRY = INTERIM / "cosmos2020_farmer_photometry.fits"
MORPHOLOGY_CATALOG = INTERIM / "stamps_with_morphology.fits"


#: Weighted files made with the default (extended) asymmetry range. ``PROCESSED`` keeps the version 0.2 files,
#: whose asymmetry range stops at 0.1; they are never overwritten by the default pipeline.
PROCESSED_ASYM_EXTENDED = DATA / "processed_asym_extended"
TRAINING_VARIANTS = {"extended": PROCESSED_ASYM_EXTENDED, "v0.2": PROCESSED}


def training_file(split, variant="extended"):
    """Path of the HDF5 file for ``split`` ("training" or "validation").

    ``variant`` "extended" (default): weights with the full asymmetry range. "v0.2": the original files.
    """
    if variant not in TRAINING_VARIANTS:
        raise ValueError(f"variant must be one of {sorted(TRAINING_VARIANTS)}")
    return TRAINING_VARIANTS[variant] / f"weighted_catalog_{split}.h5"


def require(path):
    """Return ``path``, or raise an error that says how to obtain the file."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(
            f"{path} not found. See docs/data.md for how to obtain or build it, "
            "or set GRAVLENS_DATA to your data directory."
        )
    return path
