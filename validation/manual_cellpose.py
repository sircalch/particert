"""Cellpose against the classic outline at each expert particle, and the
calibration of particert.cellpose_click.U_A/U_B on half of the images.

Usage (from validation/): python manual_cellpose.py WORKDIR
Sets and data as in manual_benchmark.py (BAM masks are CC BY-NC-ND: keep
WORKDIR local). HRTEM images over 1200 px are averaged down for Cellpose.
"""

import pickle
import sys
import warnings

import numpy as np

warnings.filterwarnings("ignore")
import torch
from skimage import draw

import particert.manual as M
from manual_benchmark import SETS, load_gray, sample
from particert import cellpose_click

torch.set_num_threads(2)
NAMES = {"bam": "BAM TiO2 SEM", "sem": "SEM nanoparticles (Zenodo)",
         "bbbc": "Fluorescence nuclei (BBBC039)", "pdc": "HRTEM Pd/C (nNPipe)"}


def pack(m):
    return None if m is None else np.packbits(m)


def unpack(b, shape):
    return None if b is None else np.unpackbits(b)[:shape[0] * shape[1]].reshape(shape).astype(bool)


def ecd(m):
    return 2 * np.sqrt(m.sum() / np.pi)


def cache(work):
    for short, name in NAMES.items():
        pairs = SETS[name]()
        order = np.random.default_rng(5).permutation(len(pairs))
        n = min(6 if short == "pdc" else 10, len(pairs) // 2)
        for split, idx in (("tune", order[:n]), ("val", order[n:2 * n])):
            items, rng = [], np.random.default_rng(13)
            for i in idx:
                path, get = pairs[i]
                a = np.asarray(load_gray(str(path))[0], float)
                lab = get()[:a.shape[0]]
                parts = sample(lab, a.shape[0], 6 if short == "pdc" else 8, rng)
                if not parts:
                    continue
                cp = cellpose_click._run(a)
                for p, _, (x, y) in parts:
                    truth = np.zeros(a.shape, bool)
                    truth[p.slice] = p.image
                    try:
                        res = M.measure_areas(str(path), [[x, y]], 1.0)
                    except ValueError:
                        res = None
                    mask = None
                    if res and res["measurements"]:
                        o = np.asarray(res["measurements"][0]["outline"], float)
                        mask = np.zeros(a.shape, bool)
                        rr, cc = draw.polygon(o[:, 1], o[:, 0], a.shape)
                        mask[rr, cc] = True
                        mask[o[:, 1].astype(int), o[:, 0].astype(int)] = True
                    items.append(dict(img=str(path), shape=a.shape, truth=pack(truth), mask=pack(mask),
                                      cp=pack(cp == cp[y, x]) if cp[y, x] else None))
            pickle.dump(items, open(f"{work}/cache_{short}_{split}.pkl", "wb"))
            print(short, split, len(items), flush=True)


def load(work, short, split):
    rows = []
    for r in pickle.load(open(f"{work}/cache_{short}_{split}.pkl", "rb")):
        t, m, c = (unpack(r[k], r["shape"]) for k in ("truth", "mask", "cp"))
        iou = {k: 0 if x is None else (x & t).sum() / (x | t).sum() for k, x in (("classic", m), ("cellpose", c))}
        rows.append(dict(img=r["img"], t=ecd(t), classic=None if m is None else ecd(m),
                         cellpose=None if c is None else ecd(c), iou=iou))
    return rows


def pick(r):
    return r["cellpose"] if r["cellpose"] is not None else r["classic"]


def images(rows):
    """(relative error of the image mean, disagreement D, signed error) per image."""
    by = {}
    for r in rows:
        by.setdefault(r["img"], []).append(r)
    out = []
    for v in by.values():
        g = [r for r in v if pick(r) is not None]
        if len(g) < 2:
            continue
        mean, true = np.mean([pick(r) for r in g]), np.mean([r["t"] for r in g])
        d = np.median([min(abs(r["classic"] / r["cellpose"] - 1), 1.0) if r["cellpose"] and r["classic"] else 1.0
                       for r in g])
        out.append((abs(mean - true) / mean, min(d, cellpose_click.D_CAP), (mean - true) / true))
    return out


def score(work, names):
    for split in ("tune", "val"):
        for short in names:
            rows = load(work, short, split)
            for key in ("classic", "cellpose", "combined"):
                val = pick if key == "combined" else (lambda r: r[key])
                g = [r for r in rows if val(r) is not None]
                err = np.median([abs(val(r) / r["t"] - 1) for r in g])
                right = np.mean([r["iou"]["cellpose" if key == "cellpose" or (key == "combined" and r["cellpose"])
                                          else "classic"] >= 0.5 for r in rows])
                print(f"{split:4s} {short:5s} {key:8s} found {100 * len(g) / len(rows):3.0f} %  "
                      f"median error {100 * err:5.1f} %  right {100 * right:3.0f} %")

    def width(d, a, b):
        return 2 * np.sqrt(0.02 ** 2 + a * a + (b * d) ** 2)

    def cover(data, a, b):
        return np.mean([e <= width(d, a, b) for e, d, _ in data])

    fit = [n for n in names if n != "pdc"]
    tune = [x for n in fit for x in images(load(work, n, "tune"))]
    best = min((np.median([width(d, a, b) for _, d, _ in tune]), a, b)
               for a in np.arange(0.01, 0.151, 0.005) for b in np.arange(0, 1.01, 0.05)
               if cover(tune, a, b) >= 0.95)
    _, a, b = best
    print(f"best a={a:.3f} b={b:.2f}; used a={cellpose_click.U_A} b={cellpose_click.U_B}")
    a, b = cellpose_click.U_A, cellpose_click.U_B
    for split in ("tune", "val"):
        for n in names:
            v = images(load(work, n, split))
            if v:
                print(f"{split:4s} {n:5s} inside U {100 * cover(v, a, b):3.0f} % of {len(v)} images, "
                      f"median U {100 * np.median([width(d, a, b) for _, d, _ in v]):.0f} %")


if __name__ == "__main__":
    work = sys.argv[1]
    if len(sys.argv) < 3:
        cache(work)
    score(work, list(NAMES))
