"""One-click areas and lines on very small round particles (quantum dots).

Discs of known diameter, 4 to 20 px, on a noisy background; each is clicked at
its centre and crossed by one hand-drawn line (ends off by up to 10 %).

Usage:  python dots_click.py [dots per case] [diameter ...]
"""

import math
import re
import sys

import numpy as np
from scipy.ndimage import gaussian_filter

from particert.manual import measure_areas, measure_lines

CONTRAST = 100.0


def image(rng, d, noise, n=9, step=48, ss=8):
    """n discs on a jittered grid: (image, centres)."""
    side = int(math.ceil(math.sqrt(n)))
    size = step * (side + 1)
    img, at = np.zeros((size, size)), []
    yy, xx = np.mgrid[:step * ss, :step * ss]
    for i in range(n):
        x0, y0 = step // 2 + step * (i % side), step // 2 + step * (i // side)
        cx, cy = step / 2 + rng.uniform(-3, 3, 2)
        disc = np.hypot((xx + .5) / ss - cx, (yy + .5) / ss - cy) <= d / 2
        img[y0:y0 + step, x0:x0 + step] = disc.reshape(step, ss, step, ss).mean(axis=(1, 3))
        at.append((x0 + cx - .5, y0 + cy - .5))
    a = 70 + CONTRAST * gaussian_filter(img, 1.0) + rng.normal(0, noise, img.shape)
    return np.clip(a, 0, 255).astype(np.uint8), at


def main(n=36, diameters=(4, 6, 8, 12, 20)):
    for d in diameters:
        for noise in (5, 15, 30):
            rng = np.random.default_rng(int(d * 100 + noise))
            res = {"click": [], "line": []}
            for _ in range(max(1, n // 9)):
                a, at = image(rng, d, noise)
                for x, y in at:
                    t, r = rng.uniform(0, math.pi), d / 2 * rng.uniform(.9, 1.1, 2)
                    ln = (x - r[0] * math.cos(t), y - r[0] * math.sin(t), x + r[1] * math.cos(t), y + r[1] * math.sin(t))
                    for how, call in (("click", lambda: measure_areas(a, [(x, y)], 1.0)), ("line", lambda: measure_lines(a, [ln], 1.0))):
                        try:
                            c = call()
                        except ValueError:
                            res[how].append(None)
                            continue
                        m = c["measurements"][0]
                        note = bool(m.get("check")) or any(re.match(r"object \d+:|the typical", w) for w in c["warnings"])
                        res[how].append((m["value_nm"] / d - 1, abs(m["value_nm"] - d) <= c["result"]["expanded_uncertainty_nm"], note))
            for how, rows in res.items():
                got = [r for r in rows if r]
                e = np.array([r[0] for r in got]) if got else np.array([np.nan])
                print(f"d {d:2d} px noise {noise:2d} {how:5s}: refused {len(rows) - len(got):2d}/{len(rows)}  bias {100 * np.median(e):+6.1f} %  "
                      f"within 10 % {sum(abs(r[0]) <= .1 for r in got):2d}  inside U {sum(r[1] for r in got):2d}  "
                      f"outside U and unmarked {sum(not r[1] and not r[2] for r in got):2d}", flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 36, [float(v) if "." in v else int(v) for v in sys.argv[2:]] or (4, 6, 8, 12, 20))
