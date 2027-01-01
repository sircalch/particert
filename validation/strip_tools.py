"""Cellpose clicks, lines and the threshold next to an information strip. (particert.manual._strip)

SEM images of zenodo 23770920, as strip_click.py: annotated objects within 60 px
of the strip (up to four per image), with the strip ignored ("before") and taken
as a border ("now"). Lines go down the middle column of the annotated object
(shrunk 1.5 px), 3 px over at each end; right: within 10 %. Threshold: automatic
level; right: IoU 0.5 or more with the annotated object under its centre.
Cellpose is slow, so it only runs on images with an object cut off by the strip.

Usage:  python strip_tools.py cellpose|lines|threshold even|odd IMAGES PART PARTS OUT.pkl
        python strip_tools.py summary OUT.pkl ...
"""

import pickle
import sys

import numpy as np
from scipy import ndimage as ndi
from skimage import measure

import manual_benchmark as MB
import particert.cellpose_click as C
from particert.once import forget
import particert.manual as M
from particert.report import load_gray
from particert.threshold import measure_threshold


def run(tools, half, images, part, parts):
    rows, find = [], M._strip
    todo, done = [(k, q) for k, q in enumerate(MB.sem_np()) if k % 2 == half][part::parts], 0
    for k, (f, get) in todo:
        if done >= images:
            break
        a = np.asarray(load_gray(str(f))[0], float)
        strip = find(a)
        lab = get()[:a.shape[0]]
        if strip is None or lab.shape != a.shape:
            continue
        y0, y1 = strip
        near = [q for q in measure.regionprops(lab) if q.area >= 150 and q.bbox[1] > 1 and q.bbox[3] < a.shape[1] - 1
                and q.bbox[0] > 1 and q.bbox[2] < a.shape[0] - 1 and q.bbox[2] > y0 - 60 and q.bbox[0] < y1 + 60]
        clicks = []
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
            column = np.flatnonzero(true[:, x])
            clicks.append((x, y, true, q.bbox[2] >= y0 - 1 and q.bbox[0] <= y1 + 1, int(column[0]), int(column[-1])))
        if tools == "cellpose" and not any(c[3] for c in clicks):
            continue
        done += 1
        for name, use in (("before", lambda _: None), ("now", find)):
            M._strip = use
            forget()  # what was kept was measured with the other one
            C._CACHE.clear()  # the labels are kept by image, not by strip
            for x, y, true, cut, top, low in clicks:
                if tools == "cellpose":
                    try:
                        m = C.measure_areas_cellpose(a, [[x, y]], 1.0)["measurements"][0]
                    except ValueError:
                        got = None
                    else:
                        o = C._raster(m["outline"], a.shape)
                        got = bool((o & true).sum() >= 0.7 * (o | true).sum())
                    rows.append((k, name, "Cellpose clicks", cut, got))
                    continue
                if tools != "lines":
                    continue
                try:
                    v = M.measure_lines(a, [(x, top - 3, x, low + 3)], 1.0)["measurements"][0]["value_nm"]
                    got = abs(v / (low - top + 1) - 1) <= 0.1
                except ValueError:
                    got = None
                rows.append((k, name, "lines", cut, got))
            if tools != "threshold":
                continue
            try:
                ms = measure_threshold(a, 1.0)["measurements"]
            except ValueError:
                ms = []
            for m in ms:
                ys = [p[1] for p in m["outline"]]
                o = C._raster(m["outline"], a.shape)
                x, y = (int(round(np.mean([p[i] for p in m["outline"]]))) for i in (0, 1))
                true = lab == lab[y, x] if lab[y, x] else np.zeros(1, bool)
                good = true.any() and (o & true).sum() >= 0.5 * (o | true).sum()
                rows.append((k, name, "threshold objects", min(ys) <= y1 and max(ys) >= y0 - 1, bool(good)))
        M._strip = find
    return rows


def summary(files):
    rows = [r for f in files for r in pickle.load(open(f, "rb"))]
    print(len({r[0] for r in rows}), "images with a strip")
    for tool in ("Cellpose clicks", "lines", "threshold objects"):
        for cut in (True, False) if any(r[2] == tool for r in rows) else ():
            for name in ("before", "now"):
                q = [r[4] for r in rows if r[1:4] == (name, tool, cut)]
                print(f"{tool}, {'cut off by the strip' if cut else 'whole'}, {name}: {len(q)}, "
                      f"measured {sum(g is not None for g in q)}, right {sum(bool(g) for g in q)}")


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary(sys.argv[2:])
    else:
        n = [int(v) for v in sys.argv[3:6]]
        pickle.dump(run(sys.argv[1], ("even", "odd").index(sys.argv[2]), *n), open(sys.argv[6], "wb"))
