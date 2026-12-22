"""One-click area measurement on synthetic shapes of known area: disks,
ellipses, squares and irregular blobs, blurred and noisy, bright or dark,
with a shading gradient; the click is in the middle or anywhere inside."""
import math
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "particert" / "python"))
from particert.manual import measure_areas  # noqa: E402

RES = Path(__file__).resolve().parent / "results"


def shape(kind, d, rng, size):
    """Anti-aliased coverage image of one shape of equivalent diameter about d."""
    yy, xx = np.mgrid[0:size * 4, 0:size * 4] / 4.0 - 0.375
    x, y = xx - size / 2, yy - size / 2
    a = rng.uniform(0, math.pi)
    u, v = x * math.cos(a) + y * math.sin(a), -x * math.sin(a) + y * math.cos(a)
    r = d / 2
    if kind == "disk":
        m = u * u + v * v <= r * r
    elif kind == "ellipse":
        m = (u / (r * 1.5)) ** 2 + (v / (r / 1.5)) ** 2 <= 1
    elif kind == "square":
        m = np.maximum(np.abs(u), np.abs(v)) <= r * math.sqrt(math.pi) / 2
    else:
        th = np.arctan2(v, u)
        rad = r * (1 + 0.15 * np.cos(3 * th + rng.uniform(0, 6)) + 0.1 * np.cos(5 * th + rng.uniform(0, 6)))
        m = np.hypot(u, v) <= rad
    cov = m.astype(float).reshape(size, 4, size, 4).mean(axis=(1, 3))
    return cov


def main():
    rng = np.random.default_rng(3)
    lines = ["diameter_px blur noise dark | diameter error: mean %, SD %, max % | U covers, found"]
    for d in (10, 20, 40, 80, 200):
        for blur, noise, dark in ((0.8, 4, False), (1.5, 10, False), (1.0, 8, True)):
            rel, cov_ok, total = [], [], 0
            for kind in ("disk", "ellipse", "square", "blob"):
                for _ in range(5):
                    size = int(d * 2.5) + 40
                    c = shape(kind, d, rng, size)
                    true = 2 * math.sqrt(c.sum() / math.pi)
                    img = 60 + 140 * ((1 - c) if dark else c) + np.linspace(-20, 20, size)[None, :]
                    img = ndi.gaussian_filter(img, blur) + rng.normal(0, noise, img.shape)
                    inner = np.argwhere(ndi.binary_erosion(c > 0.99, iterations=max(1, d // 8)))
                    y, x = inner[rng.integers(len(inner))]
                    if total % 2:  # half of the clicks exactly in the middle
                        y, x = np.argwhere(c > 0.99).mean(axis=0).round().astype(int)
                    total += 1
                    try:
                        r = measure_areas(img, [(x, y)], 1.0, pixel_size_u=0.0)
                    except ValueError:
                        continue
                    m = r["measurements"][0]
                    rel.append(m["value_nm"] / true - 1)
                    cov_ok.append(abs(m["value_nm"] - true) <= m["expanded_uncertainty_nm"])
            rel = 100 * np.array(rel)
            lines.append(f"{d:3d} {blur} {noise:3d} {int(dark)} | {rel.mean():+5.1f} {rel.std():4.1f} "
                         f"{np.abs(rel).max():5.1f} | {100 * np.mean(cov_ok):4.0f} % {len(rel)}/{total}")
            print(lines[-1], flush=True)
    (RES / "areas_study.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
