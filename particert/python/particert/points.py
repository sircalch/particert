"""Measurements on points the user places: nothing is moved or snapped.

Coordinates are continuous pixel coordinates of the analysed image (pixel i
spans i to i+1), so a distance in pixels is the plain distance between points.
The standard uncertainty of each value propagates the placement uncertainty of
every point (numerically) and the relative uncertainty of the pixel size.
"""

from __future__ import annotations

import math

import numpy as np

# kind: (fewest points, most points or None)
KINDS = {"distance": (2, 2), "path": (2, None), "circle": (3, None), "angle": (3, 3), "polygon": (3, None),
         "oval": (2, 2), "ellipse": (3, 3), "freehand": (3, None)}
DEFAULT_POINT_U = 1.0  # px, standard uncertainty of a hand-placed point
DEFAULT_PIXEL_U = 0.02


def _fit_circle(p):
    """Least-squares circle (geometric distances): centre x, y and radius."""
    c = p.mean(axis=0)
    q = p - c
    s = float(np.abs(q).max())
    if s == 0 or np.linalg.svd(q / s, compute_uv=False)[-1] < 1e-6:
        raise ValueError("the points are on a straight line: no circle passes through them")
    a = np.column_stack([2 * q, np.ones(len(q))])
    sol = np.linalg.lstsq(a, (q ** 2).sum(axis=1), rcond=None)[0]  # algebraic start
    cx, cy = sol[0], sol[1]
    r = math.sqrt(max(sol[2] + cx ** 2 + cy ** 2, 0.0))
    for _ in range(50):  # Gauss-Newton on the geometric residuals
        d = np.hypot(q[:, 0] - cx, q[:, 1] - cy)
        d[d == 0] = 1e-12
        j = np.column_stack([-(q[:, 0] - cx) / d, -(q[:, 1] - cy) / d, -np.ones(len(q))])
        step = np.linalg.lstsq(j, -(d - r), rcond=None)[0]
        cx, cy, r = cx + step[0], cy + step[1], r + step[2]
        if np.abs(step).max() < 1e-10:
            break
    return cx + c[0], cy + c[1], abs(r)


def _values(kind, p):
    """{name: (value in px, px^2 or degrees, dimension)}."""
    if kind in ("distance", "path"):
        return {"length": (float(np.hypot(*np.diff(p, axis=0).T).sum()), 1)}
    if kind == "circle":
        r = _fit_circle(p)[2]
        return {"radius": (r, 1), "diameter": (2 * r, 1)}
    if kind == "angle":
        a, b = p[0] - p[1], p[2] - p[1]
        if not np.any(a) or not np.any(b):
            raise ValueError("the three points of an angle must be different")
        return {"angle": (math.degrees(math.atan2(abs(a[0] * b[1] - a[1] * b[0]), float(a @ b))), 0)}
    if kind in ("oval", "ellipse"):
        if kind == "oval":  # two opposite corners of the box around it
            a, b = np.abs(p[1] - p[0]) / 2
        else:  # the two ends of one axis, then any point of the rim
            axis = p[1] - p[0]
            a = float(np.hypot(*axis)) / 2
            if a == 0:
                raise ValueError("the two ends of the axis must be different")
            t = axis / (2 * a)
            q = p[2] - (p[0] + p[1]) / 2
            along, across = float(q @ t) / a, abs(float(q[0] * t[1] - q[1] * t[0]))
            if abs(along) > 0.95 or across == 0:
                raise ValueError("put the third point on the side of the ellipse, away from the axis ends")
            b = across / math.sqrt(1 - along * along)
        if not (a > 0 and b > 0):
            raise ValueError("the oval has no width or no height")
        h = ((a - b) / (a + b)) ** 2
        sizes = ((("width", 2 * a), ("height", 2 * b)) if kind == "oval"
                 else (("major axis", 2 * max(a, b)), ("minor axis", 2 * min(a, b))))
        out = {n: (float(v), 1) for n, v in sizes}
        out.update({"area": (math.pi * a * b, 2),
                    "perimeter": (math.pi * (a + b) * (1 + 3 * h / (10 + math.sqrt(4 - 3 * h))), 1),
                    "equivalent diameter": (2 * math.sqrt(a * b), 1)})
        return out
    x, y = p[:, 0], p[:, 1]
    area = 0.5 * abs(float(x @ np.roll(y, -1) - y @ np.roll(x, -1)))
    return {"area": (area, 2), "perimeter": (float(np.hypot(*(np.roll(p, -1, axis=0) - p).T).sum()), 1),
            "equivalent diameter": (2 * math.sqrt(area / math.pi), 1)}


def _smooth_outline(p, step=2.0):
    """A hand-drawn outline resampled every ``step`` px and lightly averaged,
    so that the tremor of the hand does not lengthen it."""
    q = np.vstack([p, p[:1]])
    s = np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(q, axis=0).T))])
    n = max(int(s[-1] / step), 8)
    at = np.linspace(0, s[-1], n, endpoint=False)
    r = np.column_stack([np.interp(at, s, q[:, 0]), np.interp(at, s, q[:, 1])])
    return (np.roll(r, 1, axis=0) + 2 * r + np.roll(r, -1, axis=0)) / 4


def _lengthening(p, point_u_px, closed):
    """How many px a chain of hand-placed points is expected to be longer than
    the true one: placement errors add to every segment, never subtract on
    average. About point_u_px**2 / length per segment, so it only matters when
    many points are placed close together."""
    q = np.vstack([p, p[:1]]) if closed else p
    seg = np.hypot(*np.diff(q, axis=0).T)
    return float(np.sum(seg - np.sqrt(np.maximum(seg ** 2 - 2 * point_u_px ** 2, 0.0))))


def measure_points(kind, points, pixel_size_nm, *, point_u_px=DEFAULT_POINT_U,
                   pixel_size_u=DEFAULT_PIXEL_U) -> dict:
    """Value of one measurement from the user's points, in pixels and in nm.

    ``kind``: "distance" (2 points), "path" (length along the points), "circle"
    (radius and diameter from 3 or more points on an arc or rim), "angle"
    (degrees at the second of 3 points) or "polygon" (area, perimeter and
    equivalent diameter)."""
    if kind not in KINDS:
        raise ValueError("unknown kind of measurement")
    lo, hi = KINDS[kind]
    p = np.asarray(points, dtype=np.float64)
    if p.ndim != 2 or p.shape[1] != 2 or len(p) < lo or (hi and len(p) > hi) or not np.isfinite(p).all():
        raise ValueError(f"{kind} needs {lo}{'' if hi == lo else ' or more'} points")
    px = float(pixel_size_nm)
    if not px > 0:
        raise ValueError("pixel size unknown: set the scale first")
    base = _values(kind, p)
    if kind == "freehand":
        base = _values("polygon", p)
        base["perimeter"] = _values("polygon", _smooth_outline(p))["perimeter"]
    var = {k: 0.0 for k in base}
    h = 1e-3
    if kind == "freehand":
        # The points of one stroke are not independent: a hand that runs
        # inside or outside the edge does so for long stretches. The whole
        # outline is taken as offset by point_u_px.
        var = {"area": (base["perimeter"][0] * point_u_px) ** 2,
               "perimeter": (2 * math.pi * point_u_px) ** 2,
               "equivalent diameter": (2 * point_u_px) ** 2}
    for i in range(0 if kind == "freehand" else len(p)):
        for axis in (0, 1):
            up, down = p.copy(), p.copy()
            up[i, axis] += h
            down[i, axis] -= h
            a, b = _values(kind, up), _values(kind, down)
            for k in base:
                var[k] += ((a[k][0] - b[k][0]) / (2 * h) * point_u_px) ** 2
    longer = {}  # the freehand outline is smoothed before its length is taken
    if kind == "path" and len(p) > 2:
        longer["length"] = _lengthening(p, point_u_px, closed=False)
    elif kind == "polygon":
        longer["perimeter"] = _lengthening(p, point_u_px, closed=True)
    values = []
    for name, (v, dim) in base.items():
        unit = {0: "°", 1: "nm", 2: "nm²"}[dim]
        factor = px ** dim
        u = math.hypot(math.sqrt(var[name]) * factor, dim * pixel_size_u * v * factor)
        values.append({"name": name, "pixels": v, "value": v * factor, "unit": unit,
                       "expanded_uncertainty": 2 * u})
        if name in longer:  # a one-sided error: added whole, the value is not moved
            values[-1]["noise_lengthening"] = longer[name] * factor
            values[-1]["expanded_uncertainty"] += longer[name] * factor
    from .manual import _stamp

    out = {**_stamp(), "kind": kind, "points": p.tolist(), "pixel_size_nm": px, "point_uncertainty_px": point_u_px,
           "pixel_size_relative_uncertainty": pixel_size_u, "coverage_factor": 2.0, "values": values}
    if kind == "circle":
        cx, cy, r = _fit_circle(p)
        out["centre"] = [cx, cy]
        out["radius_px"] = r
        out["rms_residual_px"] = float(np.sqrt(np.mean((np.hypot(p[:, 0] - cx, p[:, 1] - cy) - r) ** 2)))
        ang = np.sort(np.arctan2(p[:, 1] - cy, p[:, 0] - cx))
        gaps = np.diff(np.concatenate([ang, [ang[0] + 2 * math.pi]]))
        out["arc_degrees"] = float(360 - math.degrees(gaps.max()))
    return out
