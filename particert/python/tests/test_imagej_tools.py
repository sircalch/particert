"""Oval, freehand and threshold tools, as in ImageJ."""

import math

import numpy as np
import pytest

from particert.points import measure_points


def _values(cert):
    return {v["name"]: v["value"] for v in cert["values"]}


def test_oval_and_rotated_ellipse():
    v = _values(measure_points("oval", [[10, 20], [70, 60]], 2.0))
    assert v["width"] == 120 and v["height"] == 80
    assert v["area"] == pytest.approx(math.pi * 60 * 40)
    t = math.radians(30)
    at = lambda f: [100 + 50 * math.cos(f) * math.cos(t) - 20 * math.sin(f) * math.sin(t),
                    100 + 50 * math.cos(f) * math.sin(t) + 20 * math.sin(f) * math.cos(t)]
    v = _values(measure_points("ellipse", [at(0), at(math.pi), at(1.2)], 1.0))
    assert v["major axis"] == pytest.approx(100) and v["minor axis"] == pytest.approx(40)


def test_freehand_shaky_circle():
    rng = np.random.default_rng(1)
    f = np.linspace(0, 2 * math.pi, 400, endpoint=False)
    r = 50 + rng.normal(0, 0.7, f.size)
    cert = measure_points("freehand", np.column_stack([100 + r * np.cos(f), 100 + r * np.sin(f)]), 1.0)
    v = _values(cert)
    assert v["equivalent diameter"] == pytest.approx(100, rel=0.01)
    assert v["perimeter"] == pytest.approx(100 * math.pi, rel=0.03)
    u = {x["name"]: x["expanded_uncertainty"] for x in cert["values"]}
    assert u["equivalent diameter"] > 4  # one-pixel offset of the whole stroke


def _discs(touching=False):
    a = np.full((300, 300), 40.0)
    yy, xx = np.mgrid[:300, :300]
    centres = [(60, 60), (60, 200), (200, 60), (200, 200)]
    if touching:
        centres = [(150, 122), (150, 178)]
    for y, x in centres:
        a[(yy - y) ** 2 + (xx - x) ** 2 <= 30 ** 2] = 200
    return a + np.random.default_rng(0).normal(0, 3, a.shape)


def test_threshold_discs():
    pytest.importorskip("skimage")
    from particert.threshold import measure_threshold

    cert = measure_threshold(_discs(), 2.0)
    assert cert["threshold"]["bright_objects"] and len(cert["measurements"]) == 4
    assert cert["result"]["mean_nm"] == pytest.approx(120, rel=0.02)
    dark = measure_threshold(255 - _discs(), 2.0)
    assert not dark["threshold"]["bright_objects"] and len(dark["measurements"]) == 4


def test_threshold_says_when_it_takes_noise():
    from particert.threshold import measure_threshold

    from scipy import ndimage as ndi

    note = "looks like noise"
    rng = np.random.default_rng(2)
    noise = 100 + 20 * ndi.gaussian_filter(rng.normal(0, 1, (200, 200)), 2) / 0.14 + rng.normal(0, 25, (200, 200))
    assert any(note in w for w in measure_threshold(noise, 1.0, min_area_px=10)["warnings"])
    assert not any(note in w for w in measure_threshold(_discs(), 1.0)["warnings"])


def test_threshold_watershed_separates_touching_discs():
    pytest.importorskip("skimage")
    from particert.threshold import measure_threshold

    assert len(measure_threshold(_discs(True), 1.0)["measurements"]) == 1
    two = measure_threshold(_discs(True), 1.0, watershed=True)
    assert len(two["measurements"]) == 2
    assert two["result"]["mean_nm"] == pytest.approx(60, rel=0.03)
