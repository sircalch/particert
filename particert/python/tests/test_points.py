import math

import numpy as np
import pytest

from particert.points import measure_points


def _get(r, name):
    return next(v for v in r["values"] if v["name"] == name)


def test_distance_converts_pixels_exactly():
    r = measure_points("distance", [(10.5, 20.0), (13.5, 24.0)], 2.5, pixel_size_u=0.0, point_u_px=1.0)
    v = _get(r, "length")
    assert v["pixels"] == 5.0 and v["value"] == 12.5 and v["unit"] == "nm"
    # two independent points, 1 px each: u = sqrt(2) px, U = 2u
    assert v["expanded_uncertainty"] == pytest.approx(2 * math.sqrt(2) * 2.5, rel=1e-6)


def test_circle_from_points_on_a_full_rim():
    t = np.linspace(0, 2 * math.pi, 9)[:-1]
    pts = np.stack([100 + 40 * np.cos(t), 80 + 40 * np.sin(t)], axis=1)
    r = measure_points("circle", pts, 0.5)
    assert _get(r, "radius")["value"] == pytest.approx(20.0, rel=1e-9)
    assert _get(r, "diameter")["pixels"] == pytest.approx(80.0, rel=1e-9)
    assert r["centre"] == pytest.approx([100, 80])


def test_a_short_arc_gives_a_larger_uncertainty():
    def u(span):
        t = np.linspace(0, math.radians(span), 5)
        r = measure_points("circle", np.stack([40 * np.cos(t), 40 * np.sin(t)], axis=1), 1.0)
        assert r["arc_degrees"] == pytest.approx(span, abs=0.01)
        return _get(r, "radius")["expanded_uncertainty"]

    assert u(40) > 5 * u(180)


def test_polygon_area_and_perimeter_scale_with_the_square():
    r = measure_points("polygon", [(0, 0), (30, 0), (30, 40), (0, 40)], 2.0)
    assert _get(r, "area")["value"] == pytest.approx(4800.0) and _get(r, "area")["unit"] == "nm²"
    assert _get(r, "perimeter")["value"] == pytest.approx(280.0)


def test_angle_does_not_depend_on_the_scale():
    for px in (0.1, 50.0):
        assert _get(measure_points("angle", [(10, 0), (0, 0), (0, 7)], px), "angle")["value"] == pytest.approx(90.0)


def test_bad_input_is_refused():
    with pytest.raises(ValueError):
        measure_points("circle", [(0, 0), (1, 1), (2, 2)], 1.0)
    with pytest.raises(ValueError):
        measure_points("distance", [(0, 0)], 1.0)
    with pytest.raises(ValueError):
        measure_points("distance", [(0, 0), (1, 0)], 0)
