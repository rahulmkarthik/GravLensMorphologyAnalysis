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


@pytest.mark.parametrize("variant", ["extended", "v0.2"])
@pytest.mark.parametrize("split, size", [("training", 2140), ("validation", 98)])
def test_training_files_are_aligned(parent, split, size, variant):
    path = paths.training_file(split, variant)
    if not path.exists():
        pytest.skip(f"run `gravlens training --asymmetry-range {variant}` first")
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


@pytest.mark.parametrize("split", ["training", "validation"])
def test_v02_weights_reproduced_and_extended_range_drops_no_galaxy(parent, split):
    from gravlens_analysis import selection

    old, new = paths.training_file(split, "v0.2"), paths.training_file(split, "extended")
    if not (old.exists() and new.exists()):
        pytest.skip("run `gravlens training` for both asymmetry ranges first")
    sample = dict(zip(("training", "validation"), selection.split_catalog(parent)))[split]
    stored_old = training_set.read_training_set(old, images=False)
    stored_new = training_set.read_training_set(new, images=False)
    np.testing.assert_array_equal(stored_old["IDENT"], sample["IDENT"])
    np.testing.assert_array_equal(stored_new["IDENT"], sample["IDENT"])
    recomputed = weighting.compute_all_weights(sample, parent, ranges=weighting.RANGES_V02)
    for name in weighting.RANGES:
        np.testing.assert_allclose(recomputed[name], stored_old[f"{name}_weights"], rtol=1e-6, atol=0)
        if name != "ASYMMETRY":  # only the asymmetry range changed
            np.testing.assert_array_equal(stored_new[f"{name}_weights"], stored_old[f"{name}_weights"])
    assert np.all(stored_new["ASYMMETRY_weights"] > 0)
    if split == "training":
        assert np.mean(stored_old["ASYMMETRY_weights"] == 0) == pytest.approx(0.406, abs=0.001)
