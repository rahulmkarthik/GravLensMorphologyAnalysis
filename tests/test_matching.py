import numpy as np

from gravlens_analysis.matching import match_magnitude_size


def test_respects_both_tolerances():
    real_mag, real_size = [-20.0, -22.0], [5.0, 10.0]
    match = match_magnitude_size([-20.1, -20.3, -20.0, -22.0], [5.2, 5.0, 6.0, 9.5], real_mag, real_size)
    assert match.tolist() == [0, -1, -1, 1]


def test_result_does_not_depend_on_catalog_range():
    """Regression: an outlier in one table used to shift every match."""
    rng = np.random.default_rng(0)
    mag, size = rng.uniform(-23, -18, 300), rng.uniform(1, 10, 300)
    real_mag, real_size = np.append(mag, -9.0), np.append(size, 90.0)
    assert match_magnitude_size(mag, size, real_mag, real_size).tolist() == list(range(300))


def test_invalid_values_never_match():
    assert match_magnitude_size([np.nan, -20.0], [5.0, 0.0], [-20.0, np.nan], [5.0, 5.0]).tolist() == [-1, -1]
