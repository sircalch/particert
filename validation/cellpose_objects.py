"""Cellpose clicks on annotated particles: right, wrong, and wrong without a mark.

Up to six annotated objects of 80 px or more (as in manual_benchmark.py) per
image, one click each. cellpose_background.py had no lower limit, and a tenth
of the BAM TiO2 annotations are slivers under 20 px at the rim of overlapping
particles, so its "wrong" outlines there were mostly not errors.
"a -> b": without and with the mark for a click at the edge of the outline it
returned (cellpose_click.near_edge). Same images and label cache as cellpose_background.py.

Usage:  python cellpose_objects.py emps|sem|tio2 FIRST-LAST PART PARTS WORKDIR OUT.pkl [BANKS_DIR]
        python cellpose_objects.py summary OUT.pkl ...
"""

import pickle
import sys
import warnings

import numpy as np
from scipy import ndimage as ndi

import cellpose_background as K
import particert.cellpose_click as C
import particert.manual as M

warnings.filterwarnings("ignore")
MIN_AREA, PER_IMAGE = 80, 6


def run(name, span, part, parts, work, root=None):
    first, last = map(int, span.split("-"))
    rows, edge, rule = [], [], C.near_edge

    def watch(*args):
        edge.append(rule(*args))
        return False

    C.near_edge = watch
    for n, (f, lab) in enumerate(K.pairs(name, last, root)):
        if n < first or n % parts != part:
            continue
        a = np.asarray(M._open(f, 1.0)[0], float)
        lab = lab[:a.shape[0], :a.shape[1]]
        if lab.shape != a.shape:
            continue
        rng = np.random.default_rng(1700 + n)
        cp = K.labels(M._without_strip(a)[1], f, work)
        inside = ndi.distance_transform_edt(lab > 0)
        size = np.bincount(lab.ravel())
        whole = [i for i, s in enumerate(ndi.find_objects(lab), 1) if s and size[i] >= MIN_AREA
                 and s[0].start > 2 and s[1].start > 2 and s[0].stop < a.shape[0] - 2 and s[1].stop < a.shape[1] - 2]
        for i in rng.permutation(whole)[:PER_IMAGE]:
            d = np.where(lab == i, inside, 0)
            ys, xs = np.nonzero(d >= 0.5 * d.max())
            j = rng.integers(len(ys))
            x, y = int(xs[j]), int(ys[j])
            row = {"set": name, "n": n, "file": f, "point": (x, y), "object": int(i), "cellpose": bool(cp[y, x]),
                   "found": False, "edge": False, "check": False, "iou": 0.0}
            edge.clear()
            try:
                m = C.measure_areas_cellpose(a, [[x, y]], 1.0, label_image=cp)["measurements"][0]
            except ValueError:
                pass
            else:
                o = C._raster(m["outline"], a.shape)
                row.update(found=True, edge=any(edge), check=bool(m["check"]), outline=m["outline"],
                           iou=float((o & (lab == i)).sum() / (o | (lab == i)).sum()))
            rows.append(row)
    C.near_edge = rule
    return rows


def summary(files):
    rows = [r for f in files for r in pickle.load(open(f, "rb"))]
    for name in dict.fromkeys(r["set"] for r in rows):
        q = [r for r in rows if r["set"] == name]
        right, wrong = [r for r in q if r["iou"] >= 0.5], [r for r in q if r["found"] and r["iou"] < 0.5]
        marks = [f"{sum(not r['check'] for r in v)} -> {sum(not (r['check'] or r['edge']) for r in v)}" for v in (right, wrong)]
        print(f"{K.NAMES[name]}: {len({r['n'] for r in q})} images, {len(q)} clicks\n"
              f"  right {len(right)}, of them without a mark {marks[0]}; wrong {len(wrong)}, without a mark {marks[1]}; "
              f"nothing returned {sum(not r['found'] for r in q)}")


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary(sys.argv[2:])
    else:
        import torch

        torch.set_num_threads(1)
        name, span, part, parts, work, out = sys.argv[1:7]
        pickle.dump(run(name, span, int(part), int(parts), work, *sys.argv[7:]), open(out, "wb"))
