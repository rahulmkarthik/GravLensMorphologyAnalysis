import numpy as np
import pytest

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


def test_fraction_matched_per_bin():
    from gravlens_analysis.matching import fraction_matched

    mag = [-22.5, -22.4, -21.5, -20.5, np.nan, -30.0]
    match = [3, -1, 0, -1, 2, 1]
    fraction, matched, total = fraction_matched(mag, match, bins=[-23, -22, -21, -20, -19])
    assert total.tolist() == [2, 1, 1, 0]
    assert matched.tolist() == [1, 1, 0, 0]
    assert fraction[:3].tolist() == [0.5, 1.0, 0.0] and np.isnan(fraction[3])


def test_reuse_counts():
    from gravlens_analysis.matching import reuse_counts

    assert reuse_counts([2, -1, 2, 0], 4).tolist() == [1, 0, 2, 0]
    assert reuse_counts([], 2).tolist() == [0, 0]
    for bad in ([4], [-2], [1.0]):
        with pytest.raises(ValueError):
            reuse_counts(bad, 4)


def test_masked_values_never_match():
    from astropy.table import MaskedColumn

    mag = MaskedColumn([-20.0, -20.0], mask=[False, True], fill_value=-20.0)
    assert match_magnitude_size(mag, [5.0, 5.0], [-20.0], [5.0]).tolist() == [0, -1]


@pytest.mark.parametrize("tolerances", [(0, 0.1), (0.2, 0), (-0.2, 0.1), (0.2, -0.5), (np.inf, 0.1),
                                        (0.2, np.inf), (np.nan, 0.1)])
def test_rejects_non_positive_tolerances(tolerances):
    with pytest.raises(ValueError):
        match_magnitude_size([-20.0], [5.0], [-20.0], [5.0], *tolerances)


def test_fraction_matched_rejects_masks_and_bad_rows():
    from gravlens_analysis.matching import fraction_matched

    for bad in ([True, False], [0.5, -1.0], [0, -2]):
        with pytest.raises(ValueError):
            fraction_matched([-20.0, -21.0], bad, [-22, -19])
    with pytest.raises(ValueError):
        fraction_matched([-20.0], [0, 1], [-22, -19])


def test_fraction_matched_integer_bins_and_masked_match():
    from astropy.table import MaskedColumn

    from gravlens_analysis.matching import fraction_matched, reuse_counts

    mag = [-23.0, -22.0, -21.0, -20.0, -19.0, -18.0]
    _, matched, total = fraction_matched(mag, [-1, -1, 0, 0, -1, -1], 3)
    assert total.tolist() == [2, 2, 2] and matched.tolist() == [0, 2, 0]
    masked = MaskedColumn([0, 1], mask=[False, True], fill_value=0)
    with pytest.raises(ValueError):
        fraction_matched([-20.0, -21.0], masked, [-22, -19])
    with pytest.raises(ValueError):
        reuse_counts(masked, 2)
