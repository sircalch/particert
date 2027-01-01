"""Keeping what was measured must not change any result."""
import numpy as np
import pytest

pytest.importorskip("scipy")

from particert import manual as M
from particert.once import Once, forget


def _image():
    yy, xx = np.mgrid[:220, :260]
    rng = np.random.default_rng(5)
    a = 60 + rng.normal(0, 6, yy.shape)
    for x, y, r in ((60, 60, 20), (150, 70, 26), (70, 160, 30), (190, 160, 24)):
        a[(xx - x) ** 2 + (yy - y) ** 2 < r * r] += 90
    return a.astype(np.float32)


def _sizes(cert):
    return [(m["point"], m["value_nm"], m["outline"]) for m in cert["measurements"]], cert["warnings"]


def test_a_second_click_measures_the_same_as_from_scratch():
    a, points = _image(), [(60, 60), (150, 70), (70, 160), (190, 160)]
    for n in range(1, 5):  # as the app does: all the clicks again, plus one
        step = M.measure_areas(a, points[:n], 1.0)
    forget()
    assert _sizes(step) == _sizes(M.measure_areas(a, points, 1.0))


def test_another_image_or_edge_level_is_measured_anew():
    a = _image()
    first = M.measure_areas(a, [(60, 60)], 1.0)
    other = M.measure_areas(np.roll(a, 40, axis=1), [(100, 60)], 1.0)
    assert other["measurements"][0]["value_nm"] == pytest.approx(first["measurements"][0]["value_nm"], rel=0.01)
    low = M.measure_areas(a, [(60, 60)], 1.0, edge_level=0.3)["measurements"][0]["value_nm"]
    assert low >= first["measurements"][0]["value_nm"]
    assert M.measure_areas(a, [(60, 60)], 1.0)["measurements"] == first["measurements"]


def test_once_calls_each_function_once_per_image():
    calls = []

    def f(v):
        calls.append(v)
        return v

    assert [Once("one")(f, 1)(3), Once("one")(f, 1)(3), Once("one")(f, 2)(4)] == [3, 3, 4] and calls == [3, 4]
    assert Once("two")(f, 1)(5) == 5 and calls == [3, 4, 5]
    forget()


def _ring_path_plain(score):
    """The path written out step by step, to check the fast one against."""
    n, m = score.shape
    rows = np.concatenate([score] * 3)
    acc, back = rows[0].copy(), np.zeros((3 * n, m), int)
    for i in range(1, 3 * n):
        new = np.empty(m)
        for k in range(m):
            value, d = max(((acc[k - d] - 3.0 * abs(d), d) for d in M._STEPS if 0 <= k - d < m),
                           key=lambda c: c[0])
            new[k], back[i, k] = value + rows[i, k], d
        acc = new
    p, path = int(acc.argmax()), []
    for i in range(3 * n - 1, -1, -1):
        path.append(p)
        p -= back[i, p]
    return path[::-1][n:2 * n]


def test_ring_path_is_the_best_path():
    rng = np.random.default_rng(3)
    for k in range(6):
        score = rng.normal(0, 4, (20, 15))
        if k % 2:
            score = np.round(score)  # equal totals: the same one must be taken
        if k == 5:
            score[:, :4] = -1e9
        assert list(M._ring_path(score)) == _ring_path_plain(score)


def test_fast_mask_operations_equal_those_of_scipy():
    from scipy import ndimage as ndi

    from particert import masks as K

    rng = np.random.default_rng(4)
    for shape in ((1, 1), (1, 7), (2, 9), (3, 3), (30, 41), (90, 64)):
        for cut in (-0.3, 0.0, 0.3, 9.0):
            m = ndi.gaussian_filter(rng.normal(0, 3, shape), 1.5) > cut
            for n in (1, 2, 5, 11):
                assert (K.grow(m, n) == ndi.binary_dilation(m, iterations=n)).all()
                assert (K.shrink(m, n) == ndi.binary_erosion(m, iterations=n)).all()
            assert (K.fill(m) == ndi.binary_fill_holes(m)).all()
            v = rng.integers(0, 9, shape).astype(np.int32)
            assert (K.highest_near(v) == ndi.maximum_filter(v, 3)).all()
