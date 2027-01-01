"""One-click areas next to an information strip that crosses the image. (particert.manual._strip)

SEM images of zenodo 23770920. Clicks on annotated objects within 60 px of the
strip (up to four per image), with the strip ignored ("before") and taken as a
border ("now"). Right: IoU 0.7 or more with the annotation shrunk 1.5 px.

Usage:  python strip_click.py even|odd PART PARTS OUT.pkl
        python strip_click.py summary OUT.pkl ...
"""

import pickle
import sys
import time

import numpy as np
from scipy import ndimage as ndi
from skimage import measure

import manual_benchmark as MB
import particert.cellpose_click as C
from particert.once import forget
import particert.manual as M
from particert.report import load_gray


def run(half, part, parts):
    rows, find = [], M._strip
    for k, (f, get) in enumerate(MB.sem_np()):
        if k % 2 != half or (k // 2) % parts != part:
            continue
        a = np.asarray(load_gray(str(f))[0], float)
        strip = find(a)
        lab = get()[:a.shape[0]]
        if strip is None or lab.shape != a.shape:
            rows.append({"image": k, "strip": False})
            continue
        y0, y1 = strip
        near = [q for q in measure.regionprops(lab) if q.area >= 150 and q.bbox[1] > 1 and q.bbox[3] < a.shape[1] - 1
                and q.bbox[0] > 1 and q.bbox[2] < a.shape[0] - 1 and q.bbox[2] > y0 - 60 and q.bbox[0] < y1 + 60]
        rng = np.random.default_rng(900 + k)
        for i in rng.permutation(len(near))[:4]:
            q = near[i]
            d = ndi.distance_transform_edt(np.pad(q.image, 1))[1:-1, 1:-1]
            ys, xs = np.nonzero(d >= 0.5 * d.max())
            j = rng.integers(len(ys))
            x, y = int(xs[j]) + q.bbox[1], int(ys[j]) + q.bbox[0]
            if y0 <= y < y1:
                continue
            true = np.zeros(a.shape, bool)
            true[q.slice] = d > 1.5
            row = {"image": k, "strip": True, "cut": q.bbox[2] >= y0 - 1 and q.bbox[0] <= y1 + 1}
            for name, use in (("before", lambda _: None), ("now", find)):
                M._strip = use
                forget()  # what was kept was measured with the other one
                t = time.time()
                try:
                    m = M.measure_areas(a, [[x, y]], 1.0)["measurements"][0]
                except ValueError:
                    row[name] = None
                else:
                    o = C._raster(m["outline"], a.shape)
                    row[name] = (bool((o & true).sum() >= 0.7 * (o | true).sum()), bool(m["check"]), bool(o[y0 + 4:y1 - 4].any()))
                row[name + " s"] = time.time() - t
            M._strip = find
            rows.append(row)
    return rows


def summary(files):
    rows = [r for f in files for r in pickle.load(open(f, "rb"))]
    print("images with a strip", len({r["image"] for r in rows if r["strip"]}), "; without", sum(not r["strip"] for r in rows))
    for cut, text in ((True, "objects cut off by the strip"), (False, "whole objects near it")):
        q = [r for r in rows if r["strip"] and r["cut"] == cut]
        for name in ("before", "now"):
            got = [r[name] for r in q if r[name]]
            print(f"{text}, {name}: {len(q)} clicks, {len(got)} measured, {sum(g[0] for g in got)} right, "
                  f"{sum(not g[0] and not g[1] for g in got)} wrong without a mark, {sum(g[2] for g in got)} outlines enter "
                  f"the strip, {np.mean([r[name + ' s'] for r in q]):.1f} s per click")


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary(sys.argv[2:])
    else:
        pickle.dump(run(("even", "odd").index(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])), open(sys.argv[4], "wb"))
