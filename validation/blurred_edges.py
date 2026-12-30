"""Does the "blurred edge" mark of one-click areas tell wrong sizes from right ones? (particert.manual.BLUR)

Five clicks per image (six on SEM). Right: IoU 0.7 or more with the annotation
(on SEM shrunk 1.5 px, see results/sem_click.txt). Marked objects are also
measured at the outer edge, as the note advises, against the annotation as drawn.

Usage:  python blurred_edges.py BANKS_DIR SET FIRST IMAGES PART PARTS OUT.pkl   (SET "sem": FIRST 0 even images, 1 odd)
        python blurred_edges.py summary OUT.pkl ...
"""

import pickle
import sys

import numpy as np
from scipy import ndimage as ndi
from skimage import measure

import manual_benchmark as MB
import manual_coverage as MC
import particert.cellpose_click as C
import particert.manual as M
from group_marks import source
from particert.report import load_gray


def items(root, name, first, n, part, parts):
    if name != "sem":
        for k, (f, objs) in enumerate(source(root, name, n, first, np.random.default_rng(31))):
            if k % parts == part:
                yield k, f, objs
        return
    for k, (f, get) in enumerate(MB.sem_np()):
        if k % 2 == first and (k // 2) % parts == part:
            lab = get()
            props = [p for p in measure.regionprops(lab) if p.area >= 150]
            order = np.random.default_rng(500 + k).permutation(len(props))[:12]
            yield k, str(f), [lab == props[i].label for i in order]


def run(root, name, first, n, part, parts):
    rows = []
    for k, f, objs in items(root, name, first, n, part, parts):
        arr = np.asarray(load_gray(f)[0], float)
        h, w = arr.shape
        objs = [o[:h] for o in objs if o.shape[1] == w and o.shape[0] >= h]
        objs = [o for o in objs if o.sum() >= 150 and not (o[0].any() or o[-1].any() or o[:, 0].any() or o[:, -1].any())]
        rng = np.random.default_rng(1000 + k)
        for o in objs[:6] if name == "sem" else MC.pick(rng, objs, 5):
            d = ndi.distance_transform_edt(o)
            ys, xs = np.nonzero(d >= 0.5 * d.max())
            j = rng.integers(len(ys))
            point, size = [int(xs[j]), int(ys[j])], 2 * np.sqrt(o.sum() / np.pi)

            def at(level):
                try:
                    cert = M.measure_areas(arr, [point], 1.0, edge_level=level)
                except ValueError:
                    return None
                q = cert["measurements"][0]
                m = C._raster(q["outline"], arr.shape)
                true = d > (1.5 if name == "sem" and level == 0.5 else 0)
                return (m & true).sum() / max((m | true).sum(), 1) >= 0.7, q, any(M.BLURRED[:12] in s for s in cert["warnings"])

            got = at(0.5)
            if got is None:
                continue
            right, q, blurred = got
            outer = at(0.2) if blurred else None
            rows.append({"set": name, "right": bool(right), "marked": bool(q["check"]), "blurred": blurred,
                         "error": q["value_nm"] / size - 1, "outer error": outer[1]["value_nm"] / size - 1 if outer else np.nan})
    return rows


def summary(files):
    rows = [r for f in files for r in pickle.load(open(f, "rb"))]
    print("set: without other marks -> right / wrong; of those, given the new mark; median diameter error of the newly marked")
    for name in [*sorted({r["set"] for r in rows}), "all"]:
        q = [r for r in rows if name in (r["set"], "all") and (r["blurred"] or not r["marked"])]
        ok, bad = [r for r in q if r["right"]], [r for r in q if not r["right"]]
        new = [r for r in q if r["blurred"]]
        text = "" if not new else (f"; half height {100 * np.median([r['error'] for r in new]):+.0f} %, "
                                   f"outer edge {100 * np.nanmedian([r['outer error'] for r in new]):+.0f} %")
        print(f"{name}: {len(ok)} / {len(bad)}; marked {sum(r['blurred'] for r in ok)} / {sum(r['blurred'] for r in bad)}{text}")


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary(sys.argv[2:])
    else:
        a = sys.argv
        pickle.dump(run(a[1], a[2], *(int(v) for v in a[3:7])), open(a[7], "wb"))
