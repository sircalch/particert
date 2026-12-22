"""Manual measurement with edge snapping on synthetic bars of known width:
tilted bars, blur, noise, and a sloppy user (ends off by a few px and the
line not perpendicular). Compares snapped results with the raw clicks."""
import math
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "particert" / "python"))
from particert.manual import measure_lines  # noqa: E402

RES = Path(__file__).resolve().parent / "results"


def bar(width, angle, blur, noise, rng, dark=False, size=256):
    yy, xx = np.mgrid[0:size * 4, 0:size * 4] / 4.0 - 0.375
    nx, ny = -math.sin(angle), math.cos(angle)
    d = (xx - size / 2) * nx + (yy - size / 2) * ny
    img = (np.abs(d) <= width / 2).astype(float).reshape(size, 4, size, 4).mean(axis=(1, 3))
    img = 60 + 140 * (1 - img if dark else img)
    return ndi.gaussian_filter(img, blur) + rng.normal(0, noise, img.shape)


def clicks(width, angle, rng, n, size=256, slop=2.5, tilt=12.0, extra=0.0):
    ux, uy = math.cos(angle), math.sin(angle)
    out = []
    for _ in range(n):
        t = rng.uniform(-size * 0.3, size * 0.3)
        cx, cy = size / 2 + ux * t, size / 2 + uy * t
        a = angle + math.pi / 2 + math.radians(rng.uniform(-tilt, tilt))
        # extra: overshoot of each end, up to this many widths beyond the edge.
        h0 = width / 2 + rng.normal(0, slop) + rng.uniform(0, extra) * width
        h1 = width / 2 + rng.normal(0, slop) + rng.uniform(0, extra) * width
        out.append((cx - math.cos(a) * h0, cy - math.sin(a) * h0, cx + math.cos(a) * h1, cy + math.sin(a) * h1))
    return out


def main():
    rng = np.random.default_rng(5)
    lines = ["width_px overshoot(widths) blur noise dark | clicks only: bias %, SD % | snapped: bias %, SD %, U covers"]
    for w, extra in [(w, e) for e in (0.0, 2.0) for w in (8, 15, 30, 60)]:
        for blur, noise, dark in ((0.8, 4, False), (1.5, 10, False), (1.0, 8, True)):
            cov, b_s, s_s, b_c, s_c = [], [], [], [], []
            for rep in range(10):
                ang = rng.uniform(0, math.pi)
                img = bar(w, ang, blur, noise, rng, dark)
                ls = clicks(w, ang, rng, 30, extra=extra)
                s = measure_lines(img, ls, 1.0, pixel_size_u=0.0)
                c = measure_lines(img, ls, 1.0, pixel_size_u=0.0, snap=False)
                r = s["result"]
                cov.append(abs(r["mean_nm"] - w) <= r["expanded_uncertainty_nm"])
                b_s.append(r["mean_nm"] / w - 1)
                s_s.append(r["sd_nm"] / w)
                b_c.append(c["result"]["mean_nm"] / w - 1)
                s_c.append(c["result"]["sd_nm"] / w)
            lines.append(f"{w:4d} {int(extra)} {blur} {noise:3d} {int(dark)} | {100 * np.mean(b_c):+5.1f} {100 * np.mean(s_c):5.1f} | "
                         f"{100 * np.mean(b_s):+5.1f} {100 * np.mean(s_s):5.1f} {100 * np.mean(cov):4.0f} %")
            print(lines[-1], flush=True)
    (RES / "manual_study.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
