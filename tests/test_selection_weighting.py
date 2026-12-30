import numpy as np
import pytest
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


def test_percentile_neighbours_break_ties_by_ident():
    # 50 galaxies tied at 1.0 fill the quantile position; IDENT is unrelated to row order.
    values = np.where(np.arange(100) < 50, 1.0, 2.0)
    ident = np.random.default_rng(1).permutation(1000)[:100]
    picked = selection.percentile_neighbours(values, ident, 0.25)  # sorted positions 24, 25, 26
    tied = np.flatnonzero(values == 1.0)
    assert picked.tolist() == tied[np.argsort(ident[tied])][24:27].tolist()
    # The same galaxies come back however the rows are ordered.
    shuffle = np.random.default_rng(2).permutation(100)
    again = selection.percentile_neighbours(values[shuffle], ident[shuffle], 0.25)
    assert ident[shuffle][again].tolist() == ident[picked].tolist()


def test_percentile_neighbours_rejects_inputs_that_would_break_the_contract():
    ident = np.arange(20)
    for values, q in [(np.arange(20.0), 0.0), (np.arange(20.0), 1.0), (np.arange(20.0), 0.95),
                      (np.r_[np.arange(19.0), np.nan], 0.5), (np.ma.masked_values(np.arange(20.0), 3.0), 0.5)]:
        with pytest.raises(ValueError):
            selection.percentile_neighbours(values, ident, q)
    for bad_ident, q in [(np.zeros(20), 0.5), (np.ma.masked_values(np.arange(20), 3), 0.5), (ident, np.inf)]:
        with pytest.raises(ValueError):
            selection.percentile_neighbours(np.arange(20.0), bad_ident, q)
    assert selection.percentile_neighbours(np.arange(20.0), ident, 0.5).tolist() == [9, 10, 11]


def test_asymmetry_ranges():
    assert weighting.RANGES["ASYMMETRY"] == weighting.ASYMMETRY_RANGE == (-0.02, 1.0)
    assert weighting.RANGES_V02["ASYMMETRY"] == (0.0, 0.1)
    assert {k: v for k, v in weighting.RANGES.items() if k != "ASYMMETRY"} == {
        k: v for k, v in weighting.RANGES_V02.items() if k != "ASYMMETRY"}
    rng = np.random.default_rng(3)
    parent = rng.uniform(-0.014, 0.96, 5000)
    sample = parent[::5]
    assert np.all(weighting.compute_weights(sample, parent, weighting.ASYMMETRY_RANGE) > 0)
    assert np.mean(weighting.compute_weights(sample, parent, weighting.ASYMMETRY_RANGE_V02) == 0) > 0.8


def test_training_file_variants():
    from gravlens_analysis import paths

    assert paths.training_file("training").parent == paths.PROCESSED_ASYM_EXTENDED
    assert paths.training_file("training", "v0.2") == paths.PROCESSED / "weighted_catalog_training.h5"
    with pytest.raises(ValueError):
        paths.training_file("training", "v0.1")
