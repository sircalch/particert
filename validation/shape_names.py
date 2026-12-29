"""Is the shape named right? One click on synthetic particles of known shape.

Spheres, squares, triangles, hexagons, ellipses, rods and stars, and spheres
with an inner part (core or hollow centre) of known diameter. Bright on dark
(SEM) or dark on bright (TEM), clean to noisy, small (12 to 24 px) and medium
(30 to 80 px) particles. "size right" is an equivalent diameter within 10 %.

Usage:  python shape_names.py bright|dark [images_per_case]
"""

import collections
import math
import re
import sys

import numpy as np
from scipy.ndimage import gaussian_filter

from particert.manual import measure_areas
from shape_click import star
import shape_study
from shape_study import BG, FG, SS, render_one

L = shape_study.L = 384  # a small image keeps each click fast

WORD = {"sphere": "sphere", "square": "cube", "triangle": "triangle", "hexagon": "hexagon", "ellipse": "ellipse",
        "rod": "rod", "star": "star", "core": "sphere"}


def disc(img, cx, cy, a, b, theta):
    """Add an ellipse of half axes a, b (coverage 0..1)."""
    x0, x1, y0, y1 = int(cx - a - 2), int(cx + a + 3), int(cy - a - 2), int(cy + a + 3)
    ys, xs = np.mgrid[y0 * SS:y1 * SS, x0 * SS:x1 * SS]
    x, y = (xs + .5) / SS - cx, (ys + .5) / SS - cy
    u, v = math.cos(theta) * x + math.sin(theta) * y, -math.sin(theta) * x + math.cos(theta) * y
    cov = ((u / a) ** 2 + (v / b) ** 2 <= 1).reshape(y1 - y0, SS, x1 - x0, SS).mean(axis=(1, 3))
    img[y0:y1, x0:x1] = np.maximum(img[y0:y1, x0:x1], cov)


def polygon_size(kind, d):
    """Side of a square, triangle or hexagon with equivalent diameter d."""
    area = math.pi * d * d / 4
    return math.sqrt(area / {"square": 1.0, "triangle": math.sqrt(3) / 4, "hexagon": 1.5 * math.sqrt(3)}[kind])


def image(rng, kind, small, noise, dark, n=4):
    img, truth, placed = np.zeros((L, L)), [], []
    for _ in range(400):
        if len(truth) == n:
            break
        d = rng.uniform(12, 24) if small else rng.uniform(30, 80)
        reach = d * 1.05
        cx, cy = rng.uniform(reach + 6, L - reach - 6, 2)
        if any(math.hypot(cx - a, cy - b) < reach + c + 6 for a, b, c in placed):
            continue
        placed.append((cx, cy, reach))
        one, theta, inner = np.zeros((L, L)), rng.uniform(0, math.pi), None
        if kind in ("sphere", "core"):
            disc(one, cx, cy, d / 2, d / 2, 0)
        elif kind == "ellipse":
            q = rng.uniform(1.3, 1.6)
            disc(one, cx, cy, d / 2 * math.sqrt(q), d / 2 / math.sqrt(q), theta)
        elif kind == "rod":
            w = d / 2.1
            render_one(one, "rod", cx, cy, (math.pi * d * d / 4 / w + (1 - math.pi / 4) * w, w), theta)
        elif kind == "star":
            star(one, cx, cy, d * .72, theta)
        else:
            render_one(one, kind, cx, cy, polygon_size(kind, d), theta)
        ecd = 2 * math.sqrt(one.sum() / math.pi)
        if kind == "core":
            inner = d * rng.uniform(.45, .65)
            hole = np.zeros((L, L))
            disc(hole, cx, cy, inner / 2, inner / 2, 0)
            one = one * .6 + .4 * hole if len(truth) % 2 else one - .4 * hole
        img = np.maximum(img, one)
        truth.append((cx, cy, ecd, inner))
    bg, fg = (200, 60) if dark else (BG, FG)
    a = gaussian_filter(bg + (fg - bg) * img, 1.0) + rng.normal(0, noise, img.shape)
    return np.clip(a, 0, 255).astype(np.uint8), truth


def main(mode, reps=3):
    print(f"--- {'dark on bright' if mode == 'dark' else 'bright on dark'}, contrast 140, blur 1 px")
    for small in (False, True):
        for kind in WORD:
            for noise in (5, 30, 60):
                rng = np.random.default_rng(7 + noise)
                n = right = named = marked = wrong_unmarked = 0
                other, inner = collections.Counter(), []
                for _ in range(reps):
                    a, truth = image(rng, kind, small, noise, mode == "dark")
                    for x, y, ecd, inn in truth:
                        n += 1
                        try:
                            c = measure_areas(a, [[x, y]], 1.0)
                        except ValueError:
                            other["refused"] += 1
                            continue
                        m = c["measurements"][0]
                        ok = abs(m["value_nm"] / ecd - 1) <= .1
                        mark = bool(m.get("check")) or any(re.match(r"object \d+:", s) for s in c["warnings"])
                        right += ok
                        marked += mark
                        wrong_unmarked += not ok and not mark
                        if WORD[kind] in m["shape"]:
                            named += 1
                        else:
                            other[m["shape"].split(" (")[0]] += 1
                        if inn:
                            inner.append(m["inner"]["diameter_nm"] / inn - 1 if "inner" in m else math.nan)
                line = (f"{'small ' if small else 'medium'} {kind:8s} noise {noise:2d}: n {n:2d}  size right {right:2d}  "
                        f"wrong unmarked {wrong_unmarked:2d}  marked {marked:2d}  named right {named:2d}")
                if inner:
                    e = np.array(inner)
                    line += f"  inner found {np.isfinite(e).sum()}, error {100 * np.nanmedian(e) if np.isfinite(e).any() else math.nan:+.0f} %"
                print(line + ("  " + ", ".join(f"{k} {v}" for k, v in other.most_common(3)) if other else ""), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 3)
