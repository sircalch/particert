"""Fibre mode on synthetic fibre mats with known diameters.

Curved fibres (quadratic Bezier, anti-aliased, later fibres on top) of
log-normal widths, blurred and with noise. Each measured fibre piece is
matched to the drawn fibre whose centreline is nearest to the piece centre;
the study reports the per-piece bias and whether mean +/- U covers the true
mean of the matched fibres.

Usage: python fibre_study.py [reps]   (writes results/fibre_study.txt/.csv)
"""
import csv
import math
import os
import sys
import tempfile
from pathlib import Path

import numpy as np
import tifffile
from scipy.ndimage import gaussian_filter

os.environ.setdefault("RAYON_NUM_THREADS", "2")
import particert  # noqa: E402

OUT = Path(__file__).parent / "results"
L = 512


def bezier(rng):
    p0 = rng.uniform(-40, L + 40, 2)
    ang = rng.uniform(0, math.pi)
    length = rng.uniform(0.6, 1.4) * L
    p2 = p0 + length * np.array([math.cos(ang), math.sin(ang)])
    p1 = (p0 + p2) / 2 + rng.normal(0, 0.15 * length, 2)
    t = np.linspace(0, 1, 400)[:, None]
    return (1 - t) ** 2 * p0 + 2 * (1 - t) * t * p1 + t ** 2 * p2


def render(fibres, blur, noise, rng):
    ss = 4
    img = np.full((L, L), 40.0)
    yy, xx = np.mgrid[:L * ss, :L * ss]
    xx = (xx + 0.5) / ss - 0.5
    yy = (yy + 0.5) / ss - 0.5
    for pts, wd, b in fibres:
        x0, y0 = np.floor(pts.min(0) - wd).astype(int)
        x1, y1 = np.ceil(pts.max(0) + wd).astype(int)
        x0, y0 = max(x0, 0), max(y0, 0)
        x1, y1 = min(x1, L - 1), min(y1, L - 1)
        if x1 <= x0 or y1 <= y0:
            continue
        sx = xx[y0 * ss:(y1 + 1) * ss, x0 * ss:(x1 + 1) * ss]
        sy = yy[y0 * ss:(y1 + 1) * ss, x0 * ss:(x1 + 1) * ss]
        d = np.full(sx.shape, np.inf)
        r = wd / 2 + 1
        for a, c in zip(pts[:-1], pts[1:]):
            # Only the sub-pixels near this short piece of the centreline.
            ax0 = max(int((min(a[0], c[0]) - r - x0) * ss), 0)
            ax1 = min(int((max(a[0], c[0]) + r - x0 + 1) * ss), sx.shape[1])
            ay0 = max(int((min(a[1], c[1]) - r - y0) * ss), 0)
            ay1 = min(int((max(a[1], c[1]) + r - y0 + 1) * ss), sx.shape[0])
            if ax1 <= ax0 or ay1 <= ay0:
                continue
            qx, qy = sx[ay0:ay1, ax0:ax1], sy[ay0:ay1, ax0:ax1]
            v = c - a
            l2 = v @ v
            t = np.clip(((qx - a[0]) * v[0] + (qy - a[1]) * v[1]) / l2, 0, 1)
            sub = d[ay0:ay1, ax0:ax1]
            np.minimum(sub, np.hypot(qx - a[0] - t * v[0], qy - a[1] - t * v[1]), out=sub)
        cov = (d <= wd / 2).reshape(y1 - y0 + 1, ss, x1 - x0 + 1, ss).mean((1, 3))
        sub = img[y0:y1 + 1, x0:x1 + 1]
        img[y0:y1 + 1, x0:x1 + 1] = sub * (1 - cov) + b * cov
    img = gaussian_filter(img, blur) + rng.normal(0, noise, img.shape)
    return np.clip(img, 0, 255).astype(np.uint8)


def nearest_width(fibres, x, y):
    best, wd = np.inf, None
    for pts, w, _ in fibres:
        d = np.hypot(pts[:, 0] - x, pts[:, 1] - y).min()
        if d < best:
            best, wd = d, w
    return wd, best


def main():
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    rng = np.random.default_rng(11)
    rows, lines = [], []
    for med in (4.0, 6.0, 10.0, 18.0):
        for blur, noise in ((0.8, 6.0), (1.5, 12.0)):
            covered, biases, mean_err, med_bias = 0, [], [], []
            for rep in range(reps):
                nf = int(np.clip(2600 / (med + 8), 25, 140))
                fibres = [(bezier(rng), float(med * math.exp(rng.normal(0, 0.25))), rng.uniform(150, 215))
                          for _ in range(nf)]
                with tempfile.TemporaryDirectory() as d:
                    tifffile.imwrite(Path(d) / "f.tif", render(fibres, blur, noise, rng))
                    res = particert.analyze(d, pixel_size_nm=1.0, fibres=True, bootstrap=300)
                c = res.certificate
                pieces = [r for r in csv.DictReader(res.particles_csv.splitlines()) if r["included"] == "true"]
                truth, meas = [], []
                for r in pieces:
                    wd, dist = nearest_width(fibres, float(r["x_px"]), float(r["y_px"]))
                    if dist <= 2:
                        truth.append(wd)
                        meas.append(float(r["diameter_nm"]))
                if len(meas) < 5:
                    continue
                t_mean = float(np.mean(truth))
                m, U = c["result"]["mean_diameter_nm"], c["result"]["expanded_uncertainty_nm"]
                biases.append(100 * (np.mean(meas) / t_mean - 1))
                med_bias.append(100 * (np.median(np.array(meas) / np.array(truth)) - 1))
                mean_err.append(100 * (m / t_mean - 1))
                covered += abs(m - t_mean) <= U
                rows.append({"median_px": med, "blur": blur, "noise": noise, "rep": rep, "n": len(meas),
                             "matched_frac": round(len(meas) / max(len(pieces), 1), 3),
                             "true_mean": round(t_mean, 3), "mean": round(m, 3), "U": round(U, 3),
                             "certified": c["result"]["certified"]})
            if not biases:
                continue
            line = (f"median {med:4.1f} px  blur {blur:.1f} noise {noise:4.1f}: bias {np.mean(biases):+5.1f} % "
                    f"(range {min(biases):+.1f} to {max(biases):+.1f}; per-piece median {np.mean(med_bias):+.1f} %), "
                    f"covered {covered}/{len(biases)}")
            print(line, flush=True)
            lines.append(line)
    OUT.mkdir(exist_ok=True)
    (OUT / "fibre_study.txt").write_text(
        "Fibre mode, synthetic mats (mean of measured pieces vs true widths of the matched fibres)\n"
        + "\n".join(lines) + "\n", encoding="utf-8")
    with open(OUT / "fibre_study.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
