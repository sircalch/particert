"""Does the uncertainty of the points tool cover the true value?

Each trial draws a true shape of random size and orientation, places its points
with a Gaussian error of ``point_u_px`` (1 px) on each coordinate, which is what
the tool assumes, and asks whether the true value lies inside value +/- U. This
tests the propagation, not how well a person clicks.

Usage:  python points_coverage.py [trials]
"""

import math
import sys

import numpy as np

from particert.points import _values, measure_points


def turn(p, a):
    c, s = math.cos(a), math.sin(a)
    return p @ np.array([[c, s], [-s, c]])


def rim(r, deg, k):
    t = np.radians(np.linspace(0, deg, k, endpoint=deg < 360))
    return r * np.column_stack([np.cos(t), np.sin(t)])


def shapes(rng):
    """(case, kind, true points)."""
    a = rng.uniform(0, 2 * math.pi)
    for size in (10, 40, 200):
        yield f"distance {size} px", "distance", turn(np.array([[0, 0], [size, 0]], float), a) + 500
    for k in (3, 6, 12):
        for deg in (360, 180, 90, 45):
            yield f"circle r=40, {k} points over {deg} deg", "circle", turn(rim(40, deg, k), a) + 500
    for deg in (3, 20, 90, 160, 177):
        arm = rim(1, deg, 2)
        arm = np.array([[1, 0], [math.cos(math.radians(deg)), math.sin(math.radians(deg))]])
        yield f"angle {deg} deg, arms 60 px", "angle", turn(np.array([arm[0] * 60, [0, 0], arm[1] * 60]), a) + 500
    for r in (20, 100):
        for k in (6, 12, 30, 60):
            yield f"polygon r={r}, {k} points", "polygon", turn(rim(r, 360, k), a) + 500
    for k in (3, 10, 30):
        yield f"path 200 px, {k} points", "path", turn(np.column_stack([np.linspace(0, 200, k), np.zeros(k)]), a) + 500
    for r in (10, 50):
        yield f"oval {4 * r}x{2 * r} px", "oval", np.array([[0, 0], [4 * r, 2 * r]], float) + 500
        yield f"ellipse axes {4 * r}/{2 * r} px", "ellipse", turn(np.array([[-2 * r, 0], [2 * r, 0], [0, r]], float), a) + 500


def main(trials=2000):
    rng = np.random.default_rng(1)
    hit, ratio = {}, {}
    for _ in range(trials):
        for case, kind, true in shapes(rng):
            ref = _values(kind, true)
            try:
                got = measure_points(kind, (true + rng.normal(0, 1, true.shape)).tolist(), 1.0, pixel_size_u=0.0)
            except ValueError:
                continue
            for v in got["values"]:
                key = (case, v["name"])
                t = ref[v["name"]][0]
                hit.setdefault(key, []).append(abs(v["value"] - t) <= v["expanded_uncertainty"])
                ratio.setdefault(key, []).append((v["value"] - t) / t)
    for key, h in hit.items():
        print(f"{key[0]:36s} {key[1]:20s} covered {100 * np.mean(h):5.1f} %  median bias {100 * np.median(ratio[key]):+6.1f} %")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2000)
