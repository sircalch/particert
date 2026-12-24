"""Grains that touch with no background between them."""

import numpy as np
import pytest

pytest.importorskip("skimage")

from particert.grains import measure_grains  # noqa: E402


def _mosaic(n=4, cell=80):
    """n x n square grains of different grey with dark boundaries."""
    rng = np.random.default_rng(0)
    a = np.zeros((n * cell, n * cell))
    for i in range(n):
        for j in range(n):
            a[i * cell:(i + 1) * cell, j * cell:(j + 1) * cell] = 90 + 10 * ((3 * i + 5 * j) % 9)
    for k in range(1, n):
        a[k * cell - 1:k * cell + 1, :] = 30
        a[:, k * cell - 1:k * cell + 1] = 30
    return a + rng.normal(0, 2, a.shape)


def test_square_grains():
    cert = measure_grains(_mosaic(), [[120, 120], [200, 200], [130, 125], [10, 10]], 2.0, second=False)
    assert cert["segmenter"] == "grains"
    assert not cert["result"]["certified"]
    assert len(cert["measurements"]) == 2  # same grain once, edge grain left out
    want = 2 * np.sqrt(80 * 80 / np.pi) * 2.0
    for m in cert["measurements"]:
        assert m["value_nm"] == pytest.approx(want, rel=0.05)
    assert any("edge" in w or "cut" in w for w in cert["warnings"])
