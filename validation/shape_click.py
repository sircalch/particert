"""One-click areas on synthetic rods and stars, clean to very noisy.

Each image holds non-touching particles of one shape with known area, and for
rods known length and width. Every particle is clicked at its centre. "right"
is an equivalent diameter within 10 % of the truth; "marked" is an object with
a note of its own on the certificate. What matters is the share of wrong
results that carry no mark.

Usage:  python shape_click.py [images_per_case]
"""

import math
import re
import sys

import numpy as np
from matplotlib.path import Path as Poly
from scipy.ndimage import gaussian_filter

from particert.manual import _shape_means, measure_areas
from shape_study import BG, FG, L, SS, render_one


def star(img, cx, cy, r_out, theta, arms=5):
    """Add a star (coverage 0..1) with inner radius 0.45 r_out."""
    t = theta + np.arange(2 * arms) * math.pi / arms
    r = np.where(np.arange(2 * arms) % 2, 0.45 * r_out, r_out)
    verts = np.column_stack([cx + r * np.cos(t), cy + r * np.sin(t)])
    x0, x1, y0, y1 = int(cx - r_out - 2), int(cx + r_out + 3), int(cy - r_out - 2), int(cy + r_out + 3)
    ys, xs = np.mgrid[y0 * SS:y1 * SS, x0 * SS:x1 * SS]
    inside = Poly(verts).contains_points(np.column_stack([(xs.ravel() + .5) / SS, (ys.ravel() + .5) / SS]))
    cov = inside.reshape(y1 - y0, SS, x1 - x0, SS).mean(axis=(1, 3))
    img[y0:y1, x0:x1] = np.maximum(img[y0:y1, x0:x1], cov)


def image(rng, shape, blur, noise, n=25):
    """(image, [(x, y, ecd, length or None, width or None)])."""
    img, placed, truth = np.zeros((L, L)), [], []
    for _ in range(3000):
        if len(truth) == n:
            break
        if shape == "star":
            r = rng.uniform(20, 45)
            size = None
        else:
            ln = rng.uniform(50, 90)
            w = ln / rng.uniform(3, 6) if shape == "rod" else ln / rng.uniform(7, 9)
            r, size = ln / 2, (ln, w)
        cx, cy = rng.uniform(r + 6, L - r - 6, 2)
        if any(math.hypot(cx - a, cy - b) < r + c + 6 for a, b, c in placed):
            continue
        placed.append((cx, cy, r))
        one = np.zeros((L, L))
        theta = rng.uniform(0, math.pi)
        if shape == "star":
            star(one, cx, cy, r, theta)
        else:
            render_one(one, "rod", cx, cy, size, theta)
        img = np.maximum(img, one)
        ecd = 2 * math.sqrt(one.sum() / math.pi)
        truth.append((cx, cy, ecd, *(size or (None, None))))
    a = gaussian_filter(BG + (FG - BG) * img, blur) + rng.normal(0, noise, img.shape)
    return np.clip(a, 0, 255).astype(np.uint8), truth


def main(reps=3):
    print("contrast 140 grey levels, blur 1 px; noise is the SD in grey levels")
    for shape in ("rod", "rod_thin", "star"):
        for noise in (5, 30, 60, 90):
            rng = np.random.default_rng(100 + noise)
            rows, refused, total, le, we, inside = [], 0, 0, [], [], []
            for _ in range(reps):
                a, truth = image(rng, shape, 1.0, noise)
                got = []
                for x, y, ecd, ln, w in truth:
                    total += 1
                    try:
                        c = measure_areas(a, [[x, y]], 1.0)
                    except ValueError:
                        refused += 1
                        continue
                    m = c["measurements"][0]
                    marked = bool(m.get("check")) or any(re.match(r"object \d+:", s) for s in c["warnings"])
                    rows.append((abs(m["value_nm"] / ecd - 1) <= .1, marked))
                    if ln and rows[-1][0]:
                        got.append((m, ln, w))
                        le.append(m["length_nm"] / ln - 1)
                        we.append(m["width_nm"] / w - 1)
                if len(got) >= 5:  # does mean +- U of the certificate hold the true mean?
                    s = _shape_means([dict(g[0], shape="rod") for g in got])["rod"]  # the images hold only rods
                    for name, i in (("length", 1), ("width", 2)):
                        true = np.mean([g[i] for g in got])
                        inside.append(abs(s[f"mean_{name}_nm"] - true) <= s[f"U_{name}_nm"])
            r = np.array(rows, bool).reshape(-1, 2)
            right, marked = r[:, 0], r[:, 1]
            line = (f"{shape:8s} noise {noise:2d}: n {total:3d}  refused {refused:3d}  right {right.sum():3d}  "
                    f"wrong unmarked {(~right & ~marked).sum():3d}  wrong marked {(~right & marked).sum():3d}  "
                    f"right marked {(right & marked).sum():3d}")
            if inside:
                line += f"  means within U {sum(inside)}/{len(inside)}"
            if le:
                line += f"  length {100 * np.median(le):+.1f} %  width {100 * np.median(we):+.1f} %"
            print(line, flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
