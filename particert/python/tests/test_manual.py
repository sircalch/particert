import math

import numpy as np
import pytest

from particert.manual import measure_lines, write


def _bar(width=30, size=160, blur=1.0, noise=4.0, seed=1):
    from scipy import ndimage as ndi

    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[:size * 4, :size * 4] / 4.0 - 0.375
    img = (np.abs(yy - size / 2) <= width / 2).astype(float).reshape(size, 4, size, 4).mean(axis=(1, 3))
    return ndi.gaussian_filter(60 + 140 * img, blur) + rng.normal(0, noise, img.shape), rng


def test_sloppy_lines_snap_to_the_edges(tmp_path):
    img, rng = _bar()
    lines = [(x + rng.normal(0, 3), 65 + rng.normal(0, 2.5), x + rng.normal(0, 3), 95 + rng.normal(0, 2.5))
             for x in np.linspace(20, 140, 35)]
    c = measure_lines(img, lines, 2.0)
    r = c["result"]
    assert r["certified"] and r["n"] == 35 and abs(r["mean_nm"] - 60) < 1.0 and r["sd_nm"] < 2.0, r
    assert abs(r["mean_nm"] - 60) <= r["expanded_uncertainty_nm"]
    write(c, str(tmp_path))
    assert (tmp_path / "measurements.csv").read_text().count("\n") == 36


def test_few_lines_are_not_certified_and_lines_without_edge_are_left_out():
    img, _ = _bar()
    c = measure_lines(img, [(80, 65, 80, 95), (10, 10, 40, 10)], 1.0)
    assert not c["result"]["certified"] and c["result"]["n"] == 1
    assert any("left out" in w or "not in the mean" in w for w in c["warnings"])
    with pytest.raises(ValueError):
        measure_lines(img, [(10, 10, 40, 10)], 1.0)
    with pytest.raises(ValueError):
        measure_lines(img, [(80, 65, 80, 95)])


def test_distance_without_snapping():
    c = measure_lines(np.zeros((50, 50)), [(0, 0, 30, 40)], 2.0, snap=False, across=False)
    assert math.isclose(c["result"]["mean_nm"], 100.0)


def test_lines_much_longer_than_a_thin_object():
    img, rng = _bar(width=7, blur=0.3, noise=0.0)
    lines = [(x, 80 - rng.uniform(5, 16), x + rng.normal(0, 2), 80 + rng.uniform(5, 16)) for x in range(20, 141, 4)]
    r = measure_lines(img, lines, 2.0)["result"]
    assert abs(r["mean_nm"] - 14) < 0.7 and r["sd_nm"] < 1.0, r
