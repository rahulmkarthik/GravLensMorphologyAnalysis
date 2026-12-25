import numpy as np
import pytest

from gravlens_analysis import cosmos2020


@pytest.mark.parametrize("key, offset", [
    (("Farmer", "lp"), -0.077), (("Classic", "lp"), -0.006),
    (("Farmer", "ez"), -0.196), (("Classic", "ez"), 0.0),
])
def test_offset_matches_catalog_and_code(key, offset):
    assert cosmos2020.correction_factor("CFHT_u", 0.0, *key) == pytest.approx(10 ** (-0.4 * offset))


def test_extinction_brightens():
    assert cosmos2020.correction_factor("UVISTA_Ks", 0.1) == pytest.approx(10 ** (0.4 * 0.0365))


def test_ab_magnitude():
    mag = cosmos2020.ab_magnitude([3630.78e6, 1.0, -1.0])
    assert mag[:2] == pytest.approx([0, 23.9], abs=1e-3) and np.isnan(mag[2])
