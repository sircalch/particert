"""Shape measurands on synthetic images with known truth: rods (length,
width), cubes seen face-on (squares), triangular and hexagonal plates (edge
length).

Every sample: 3 images of non-touching particles whose size is drawn from a
lognormal population (known mean), rendered with anti-aliased edges,
Gaussian blur and noise as in coverage_test.py; rods are spherocylinders
(rounded caps, as real nanorods), length measured tip to tip. PartiCert is
run through the Python API and the shape summary of the included particles
is compared with the population means.

Step 1 (bias): python shape_study.py bias [reps]
  per shape: classification rate and median relative error of the means.
Step 2 (coverage): python shape_study.py coverage [reps]
  how often mean +- U of each shape measurand holds the population mean.
Rows go to results/shape_study_<step>.csv, a summary to the .txt.
"""

import csv
import math
import sys
import tempfile
from pathlib import Path

import numpy as np
import tifffile
from scipy.ndimage import gaussian_filter

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
L = 768
SS = 4
BG, FG = 50.0, 190.0
CAL_SD = 0.02

# name: kind, size parameters (median nm, gsd), pixel nm, particles per image
SHAPES = {
    "rod": dict(kind="rod", length=(60.0, 1.15), width=(15.0, 1.10), px=1.0, n=60),
    "rod_thin": dict(kind="rod", length=(80.0, 1.20), width=(10.0, 1.10), px=1.0, n=50),
    "square": dict(kind="square", edge=(40.0, 1.15), px=1.0, n=80),
    "triangle": dict(kind="triangle", edge=(50.0, 1.15), px=1.0, n=70),
    "hexagon": dict(kind="hexagon", edge=(25.0, 1.15), px=1.0, n=70),
}


def lognormal_mean(med, gsd):
    return med * math.exp(math.log(gsd) ** 2 / 2)


def polygon(kind, a):
    """Vertices (unit-free) of a regular polygon with edge a, centred."""
    m = {"square": 4, "triangle": 3, "hexagon": 6}[kind]
    rc = a / (2 * math.sin(math.pi / m))
    return [(rc * math.cos(2 * math.pi * i / m), rc * math.sin(2 * math.pi * i / m)) for i in range(m)]


def render_one(img, kind, cx, cy, size, theta):
    """Add one particle (coverage 0..1, supersampled) to img (in px)."""
    if kind == "rod":
        ln, w = size
        reach = ln / 2 + 2
    else:
        verts = polygon(kind, size)
        reach = max(math.hypot(*v) for v in verts) + 2
    x0, x1 = int(max(0, cx - reach)), int(min(L, cx + reach + 1))
    y0, y1 = int(max(0, cy - reach)), int(min(L, cy + reach + 1))
    if x1 <= x0 or y1 <= y0:
        return
    ys, xs = np.mgrid[y0 * SS:y1 * SS, x0 * SS:x1 * SS]
    x = (xs + 0.5) / SS - cx
    y = (ys + 0.5) / SS - cy
    c, s = math.cos(theta), math.sin(theta)
    u, v = c * x + s * y, -s * x + c * y
    if kind == "rod":
        h = max(ln - w, 0) / 2
        du = np.clip(np.abs(u) - h, 0, None)
        inside = du * du + v * v <= (w / 2) ** 2
    else:
        inside = np.ones_like(u, bool)
        n = len(verts)
        for i in range(n):
            (ax, ay), (bx, by) = verts[i], verts[(i + 1) % n]
            inside &= (bx - ax) * (v - ay) - (by - ay) * (u - ax) >= 0
    cov = inside.reshape(y1 - y0, SS, x1 - x0, SS).mean(axis=(1, 3))
    img[y0:y1, x0:x1] = np.maximum(img[y0:y1, x0:x1], cov)


def sample_images(rng, s, folder, n_img=3, blur=1.0, noise=10.0):
    """Writes n_img images; returns the true per-particle sizes (nm)."""
    truth = []
    for k in range(n_img):
        img = np.zeros((L, L))
        placed = []
        tries = 0
        while len(placed) < s["n"] and tries < 60 * s["n"]:
            tries += 1
            if s["kind"] == "rod":
                ln = rng.lognormal(math.log(s["length"][0]), math.log(s["length"][1]))
                w = rng.lognormal(math.log(s["width"][0]), math.log(s["width"][1]))
                w = min(w, 0.6 * ln)
                size, r = (ln / s["px"], w / s["px"]), ln / s["px"] / 2
            else:
                a = rng.lognormal(math.log(s["edge"][0]), math.log(s["edge"][1]))
                size = a / s["px"]
                r = max(math.hypot(*vv) for vv in polygon(s["kind"], size))
            cx, cy = rng.uniform(r + 3, L - r - 3, 2)
            if any(math.hypot(cx - px, cy - py) < r + pr + 4 for px, py, pr in placed):
                continue
            placed.append((cx, cy, r))
            render_one(img, s["kind"], cx, cy, size, rng.uniform(0, math.pi))
            truth.append((ln, w) if s["kind"] == "rod" else (a,))
        img = gaussian_filter(BG + (FG - BG) * img, blur) + rng.normal(0, noise, img.shape)
        tifffile.imwrite(folder / f"img{k}.tif", np.clip(img, 0, 255).astype(np.uint8))
    return truth


def analyse(folder, px, bootstrap):
    import particert
    from particert import shape

    res = particert.analyze(folder, pixel_size_nm=px, min_area_px=20, bootstrap=bootstrap)
    rows = [r for r in csv.DictReader(res.particles_csv.splitlines()) if r["included"] == "true"]
    return res, shape.summarize(rows)["summary"]


def bias(reps):
    out = []
    for name, s in SHAPES.items():
        for rep in range(reps):
            rng = np.random.default_rng(1000 * rep + hash(name) % 997)
            with tempfile.TemporaryDirectory() as d:
                truth = sample_images(rng, s, Path(d))
                _, S = analyse(d, s["px"], 200)
            cnt = S["counts"]
            n = sum(cnt.values()) or 1
            row = dict(shape=name, rep=rep, n=S["n"], class_rate=cnt.get(s["kind"], 0) / n,
                       counts=";".join(f"{k}:{v}" for k, v in sorted(cnt.items())))
            if s["kind"] == "rod":
                tl = np.mean([t[0] for t in truth])
                tw = np.mean([t[1] for t in truth])
                if "rod_length_nm" in S:
                    row.update(length_err=S["rod_length_nm"]["mean"] / tl - 1,
                               width_err=S["rod_width_nm"]["mean"] / tw - 1)
            else:
                ta = np.mean([t[0] for t in truth])
                e = S["edge_nm"].get(s["kind"])
                if e:
                    row.update(edge_err=e["mean"] / ta - 1)
            out.append(row)
            print(row, flush=True)
    keys = sorted({k for r in out for k in r})
    with open(OUT / "shape_study_bias.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(out)
    lines = ["Shape measurands, synthetic (sample means vs the true means of the drawn particles)"]
    for name in SHAPES:
        rs = [r for r in out if r["shape"] == name]
        parts = [f"{name:9s} class rate {100 * np.median([r['class_rate'] for r in rs]):5.1f} %"]
        for k in ("length_err", "width_err", "edge_err"):
            v = [r[k] for r in rs if k in r]
            if v:
                parts.append(f"{k[:-4]} {100 * np.median(v):+5.1f} %")
        lines.append("  " + "  ".join(parts))
    txt = "\n".join(lines)
    print(txt)
    (OUT / "shape_study_bias.txt").write_text(txt + "\n", encoding="utf-8")


if __name__ == "__main__":
    step = sys.argv[1]
    reps = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    {"bias": bias}[step](reps)
