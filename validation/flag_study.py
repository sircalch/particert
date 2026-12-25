"""Which signals tell a wrong one-click outline from a right one?

For each clicked object of the public annotation, the outline of the classic and
of the Cellpose click are compared with the annotation (right: overlap IoU of
0.7 or more), and signals the tool could compute without the annotation are
recorded: the other method's outline, a second click elsewhere in the same
object, contrast, concavity, spread between edge levels.

Usage:  python flag_study.py BANKS_DIR OUT.pkl [images_per_bank]
The first half of the images of each bank is for choosing, the second half for
checking. Same banks as manual_coverage.py.
"""

import pickle
import sys
import warnings

import numpy as np
from scipy import ndimage as ndi

import particert.cellpose_click as C
import particert.manual as M
from manual_coverage import images, pick
from particert.report import load_gray

warnings.filterwarnings("ignore")


def iou(a, b):
    return float((a & b).sum() / max((a | b).sum(), 1))


def run(fn, f, pts):
    try:
        cert = fn(f, pts, 1.0)
    except ValueError:
        return {}
    return {tuple(m["point"]): m for m in cert["measurements"] if m.get("used", True)}


def main():
    root, out = sys.argv[1], sys.argv[2]
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 50
    rows = []
    for bank in ("emps", "afm_geometric", "afm_bacteria", "bbbc038"):
        rng = np.random.default_rng(23)
        for k, (f, objs) in enumerate(images(root, bank, rng, n)):
            raw = np.asarray(load_gray(f)[0], float)
            shape = raw.shape
            h = shape[0]
            cand = []
            for o in objs:
                if o.shape[1] != shape[1] or o.shape[0] < h:
                    continue
                o = o[:h]
                if o.sum() >= 150 and not (o[0].any() or o[-1].any() or o[:, 0].any() or o[:, -1].any()):
                    cand.append(o)
            if not cand:
                continue
            sel = pick(rng, cand, 6)
            pts = []
            for o in sel:
                d = ndi.distance_transform_edt(o)
                y, x = np.unravel_index(d.argmax(), o.shape)
                pts.append((int(x), int(y)))
            got = {"classic": run(M.measure_areas, f, [list(p) for p in pts]),
                   "cellpose": run(C.measure_areas_cellpose, f, [list(p) for p in pts])}
            masks = {name: {p: C._raster(q["outline"], shape) for p, q in g.items()} for name, g in got.items()}
            # A second click somewhere else inside what was found.
            for name, fn in (("classic", M.measure_areas), ("cellpose", C.measure_areas_cellpose)):
                second = {}
                for p, mask in masks[name].items():
                    d = ndi.distance_transform_edt(mask)
                    ys, xs = np.nonzero(d >= 0.4 * d.max())
                    far = np.hypot(xs - p[0], ys - p[1])
                    j = rng.choice(np.flatnonzero(far >= np.percentile(far, 70)))
                    second[p] = (int(xs[j]), int(ys[j]))
                for p, p2 in second.items():
                    q2 = run(fn, f, [list(p2)]).get(p2)
                    m1 = got[name][p]
                    m1["again"] = iou(masks[name][p], C._raster(q2["outline"], shape)) if q2 else 0.0
            for o, p in zip(sel, pts):
                for name, other in (("classic", "cellpose"), ("cellpose", "classic")):
                    q = got[name].get(p)
                    if q is None:
                        continue
                    mask = masks[name][p]
                    ys, xs = np.nonzero(mask)
                    box = (slice(max(ys.min() - 12, 0), ys.max() + 13), slice(max(xs.min() - 12, 0), xs.max() + 13))
                    rows.append({
                        "bank": bank, "method": name, "image": k, "half": int(k >= n // 2),
                        "iou": iou(mask, o), "error": abs(q["value_nm"] / (2 * np.sqrt(o.sum() / np.pi)) - 1),
                        "flag_now": bool(q["check"]),
                        "again": q["again"],
                        "other": iou(mask, masks[other][p]) if p in masks[other] else 0.0,
                        "stands": M._stand_out(mask[box], raw, (box[1].start, box[0].start)),
                        "solidity": M._solidity(mask[box]),
                        "spread": abs(q["low_nm"] - q["high_nm"]) / max(q["value_nm"], 1e-9),
                        "diameter_px": q["value_nm"],
                    })
            if k % 5 == 4:
                print(bank, k + 1, len(rows), flush=True)
                with open(out, "wb") as h_:
                    pickle.dump(rows, h_)
    with open(out, "wb") as h_:
        pickle.dump(rows, h_)
    print("done", len(rows))


if __name__ == "__main__":
    main()
