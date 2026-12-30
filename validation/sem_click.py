"""One classic click on the expert-verified SEM nanoparticles (zenodo 23770920).

Six clicks per image. Right: IoU 0.7 or more with the annotation, as drawn and
with it shrunk, because it is drawn outside the visible edge (see results/sem_click.txt).

Usage:  python sem_click.py even|odd PART PARTS OUT.pkl     (one part, about 1.5 min for a third)
        python sem_click.py summary OUT.pkl ...
"""

import pickle
import sys

import numpy as np
from scipy import ndimage as ndi
from skimage import measure

import manual_benchmark as MB
import particert.cellpose_click as C
import particert.manual as M
from particert.report import load_gray

SHRINK = (0, 1, 1.5, 2, 3)


def iou(a, b):
    return (a & b).sum() / max((a | b).sum(), 1)


def run(half, part, parts):
    rows = []
    for k, (f, get) in enumerate(MB.sem_np()):
        if k % 2 != half or (k // 2) % parts != part:
            continue
        arr = np.asarray(load_gray(str(f))[0], float)
        h, w = arr.shape
        lab = get()[:h]
        if lab.shape != arr.shape:
            continue
        rng = np.random.default_rng(500 + k)
        whole = [p for p in measure.regionprops(lab) if p.area >= 150 and p.bbox[0] > 1 and p.bbox[1] > 1
                 and p.bbox[2] < h - 1 and p.bbox[3] < w - 1]
        for i in rng.permutation(len(whole))[:6]:
            p = whole[i]
            d = ndi.distance_transform_edt(np.pad(p.image, 1))
            ys, xs = np.nonzero(d >= 0.5 * d.max())
            j = rng.integers(len(ys))
            x, y = int(xs[j]) - 1 + p.bbox[1], int(ys[j]) - 1 + p.bbox[0]
            row = {"image": f.name, "click": (x, y), "measured": False}
            rows.append(row)
            try:
                cert = M.measure_areas(arr, [[x, y]], 1.0)
            except ValueError:
                continue
            q = cert["measurements"][0]
            m = C._raster(q["outline"], arr.shape)
            inside = ndi.distance_transform_edt(np.pad(lab == p.label, 1))[1:-1, 1:-1]
            areas = [int((inside > s).sum()) for s in SHRINK]
            row.update(measured=True, marked=bool(q["check"]), cut=any(M.ISOLATED[:20] in v for v in cert["warnings"]),
                       iou=[float(iou(m, inside > s)) for s in SHRINK],
                       error=[q["value_nm"] / max(2 * np.sqrt(a / np.pi), 1) - 1 for a in areas])
    return rows


def summary(files):
    rows = [r for f in files for r in pickle.load(open(f, "rb"))]
    got = [r for r in rows if r["measured"]]
    print(f"{len(rows)} clicks, {len(got)} measured")
    for i, s in enumerate(SHRINK):
        ok = [r for r in got if r["iou"][i] >= 0.7]
        free = [r for r in got if not r["marked"]]
        cut = [r for r in got if r["cut"]]
        print(f"annotation shrunk {s} px: right {len(ok)}/{len(got)}; without a mark {sum(r['iou'][i] >= 0.7 for r in free)}"
              f"/{len(free)}; cut out of a group {sum(r['iou'][i] >= 0.7 for r in cut)}/{len(cut)}; "
              f"median diameter error of the right ones {100 * np.median([r['error'][i] for r in ok]):+.0f} %")


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary(sys.argv[2:])
    else:
        pickle.dump(run(("even", "odd").index(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])), open(sys.argv[4], "wb"))
