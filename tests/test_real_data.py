"""Checks on the real data products. Skipped where the data is not present."""

import numpy as np
import pytest
from astropy.table import Table

from gravlens_analysis import catalog, paths, training_set, weighting

pytestmark = pytest.mark.data


@pytest.fixture(scope="module")
def parent():
    if not paths.MORPHOLOGY_CATALOG.exists():
        pytest.skip("run `gravlens catalog` first")
    return Table.read(paths.MORPHOLOGY_CATALOG)


def test_catalog(parent):
    assert len(parent) == 55360
    assert len(np.unique(parent["IDENT"])) == len(np.unique(parent["CASSATA_ID"])) == len(parent)
    assert parent["MATCH_SEP"].max() < 1


@pytest.mark.parametrize("split, size", [("training", 2140), ("validation", 98)])
def test_training_files_are_aligned(parent, split, size):
    path = paths.training_file(split)
    if not path.exists():
        pytest.skip("run `gravlens training` first")
    data = training_set.read_training_set(path)
    assert len(data["IDENT"]) == size
    row = np.searchsorted(parent["IDENT"], data["IDENT"])
    np.testing.assert_array_equal(parent["IDENT"][row], data["IDENT"])
    np.testing.assert_array_equal(parent["photoz"][row], data["redshifts"])
    for name in weighting.RANGES:
        np.testing.assert_array_equal(parent[name][row], data[name])

    # Compare images with the original FITS files, bypassing the stamp cache.
    names = np.asarray(parent["GAL_FILENAME"][row])
    for name in np.unique(names)[::20]:
        where = np.flatnonzero(names == name)
        for k, stamp in catalog.iter_stamps(parent[row[where]], use_cache=False):
            np.testing.assert_array_equal(
                data["galaxy_images"][where[k]], training_set.center_fit(stamp)
            )
