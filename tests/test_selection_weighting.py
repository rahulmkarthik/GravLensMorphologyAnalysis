import numpy as np
from astropy.table import Table

from gravlens_analysis import selection, weighting


def test_index_lists():
    bad, val = selection.load_index_list("bad"), selection.load_index_list("val")
    assert bad[:3].tolist() == [79, 309, 1512] and len(bad) == 110
    assert val[:3].tolist() == [548, 808, 882] and len(val) == 99  # not the counter column


def test_split_uses_row_not_ident():
    rows = [0, 1, 79, 548, 2]
    cat = Table({
        "ROW": rows, "IDENT": [548, 10, 11, 12, 13],  # IDENT 548 must not count as validation
        "mag_auto": [19, 19, 19, 19, 21.0], "size_x": [100] * 5, "size_y": [100, 49, 100, 100, 100],
        "photoz": [0.5] * 5, "flux_radius": [20.0] * 5,
    })
    training, validation = selection.split_catalog(cat)
    assert training["ROW"].tolist() == [0]
    assert validation["ROW"].tolist() == [548]


def test_weights_recover_parent_distribution():
    rng = np.random.default_rng(0)
    parent, sample = rng.uniform(0, 1, 200_000), rng.beta(2, 1, 50_000)
    w = weighting.compute_weights(sample, parent, (0, 1), bins=20, cap_percentile=None)
    hist, _ = np.histogram(sample, 10, (0, 1), weights=w, density=True)
    assert np.allclose(hist, 1, atol=0.05)


def test_weights_follow_input_order_and_edges():
    sample = np.array([0.9, 0.1, np.nan, -1.0, 1.0])
    parent = np.array([0.1, 0.9, 0.95, 1.0])
    w = weighting.compute_weights(sample, parent, (0, 1), bins=2, cap_percentile=None)
    assert np.allclose(w, [0.6, 0.4, 0, 0, 0.6])


def test_cap_limits_weights():
    sample = np.r_[np.linspace(0, 0.89, 500), 0.95]
    parent = np.linspace(0, 1, 5000)
    free = weighting.compute_weights(sample, parent, (0, 1), cap_percentile=None)
    capped = weighting.compute_weights(sample, parent, (0, 1), cap_percentile=95)
    assert np.ptp(capped[capped > 0]) < np.ptp(free[free > 0])
