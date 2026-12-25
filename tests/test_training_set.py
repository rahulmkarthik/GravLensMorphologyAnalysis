import numpy as np
import pytest
from astropy.table import Table

from gravlens_analysis import training_set


@pytest.mark.parametrize("shape", [(5, 4), (300, 301), (300, 20)])
def test_center_fit_shape_and_centre(shape):
    image = np.zeros(shape, "f4")
    image[shape[0] // 2, shape[1] // 2] = 1
    out = training_set.center_fit(image, 64)
    assert out.shape == (64, 64) and out.sum() == 1
    assert np.abs(np.array(np.unravel_index(out.argmax(), out.shape)) - 32).max() <= 1


def test_images_stay_aligned_with_labels(tmp_path):
    """Regression: with more than 10 rows, alphabetical keys scrambled the images."""
    n = 25
    cat = Table({"IDENT": np.arange(n) + 100, "photoz": np.arange(n) / 10,
                 "PIXEL_SCALE": np.full(n, 0.03), "GINI": np.arange(n) / 100})
    path = training_set.write_training_set(
        tmp_path / "t.h5", cat, {"GINI": np.arange(n, dtype=float)}, size=8,
        stamps=lambda c: ((k, np.full((9, 8), c["IDENT"][k], "f4")) for k in reversed(range(n))),
    )
    data = training_set.read_training_set(path, parameters=("GINI",))
    assert np.array_equal(data["galaxy_images"][:, 4, 4], data["IDENT"])
    assert np.array_equal(data["GINI_weights"], np.arange(n))


def test_misaligned_weights_rejected(tmp_path):
    with pytest.raises(ValueError):
        training_set.write_training_set(tmp_path / "t.h5", Table({"IDENT": [1, 2]}), {"GINI": np.ones(3)})
