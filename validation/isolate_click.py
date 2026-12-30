"""Does one click on a group of touching particles give the clicked one? (particert.cluster)

Same clicks as group_marks.py, with the group left whole ("before") and with the
clicked particle cut out ("now"). Right: IoU 0.7 or more with the annotation.

Usage:  python isolate_click.py BANKS_DIR SET [images] [first image] [seed]
"""

import sys
import time

import numpy as np
from scipy import ndimage as ndi

import manual_coverage as MC
import particert.cellpose_click as C
import particert.cluster as K
import particert.manual as M
from group_marks import source
from particert.report import load_gray


def main():
    root, name = sys.argv[1], sys.argv[2]
    n, first, seed = (int(v) for v in (sys.argv[3:] + ["40", "40", "31"][len(sys.argv) - 3:]))
    keep = K.isolate
    count = dict.fromkeys(("clicks", "measured", "right before", "right now", "cut out", "cut out right",
                           "cut out that was right whole", "cut out right mean error %"), 0)
    slow, errors = [], []
    for k, (f, objs) in enumerate(source(root, name, n, first, np.random.default_rng(seed))):
        arr = np.asarray(load_gray(f)[0], float)
        h, w = arr.shape
        rng = np.random.default_rng(1000 + k)
        whole = [o[:h] for o in objs if o.shape[1] == w and o.shape[0] >= h]
        whole = [o for o in whole if o.sum() >= 150 and not (o[0].any() or o[-1].any() or o[:, 0].any() or o[:, -1].any())]
        for o in MC.pick(rng, whole, 5):
            d = ndi.distance_transform_edt(o)
            ys, xs = np.nonzero(d >= 0.5 * d.max())
            j = rng.integers(len(ys))
            point = [int(xs[j]), int(ys[j])]
            count["clicks"] += 1

            def right():
                cert = M.measure_areas(arr, [point], 1.0)
                q = cert["measurements"][0]
                m = C._raster(q["outline"], arr.shape)
                return (m & o).sum() >= 0.7 * (m | o).sum(), cert["warnings"], q["value_nm"]

            K.isolate = lambda *a: None
            try:
                before, notes, _ = right()
            except ValueError:
                continue
            finally:
                K.isolate = keep
            count["measured"] += 1
            count["right before"] += int(before)
            now = before
            if any(M.NOTCHES in s for s in notes):
                t = time.time()
                now, notes, size = right()
                slow.append(time.time() - t)
                if any(M.ISOLATED in s for s in notes):
                    count["cut out"] += 1
                    count["cut out right"] += int(now)
                    count["cut out that was right whole"] += int(before)
                    if now:
                        errors.append(abs(size / (2 * np.sqrt(o.sum() / np.pi)) - 1))
            count["right now"] += int(now)
    count["cut out right mean error %"] = round(100 * float(np.mean(errors)), 1) if errors else None
    print(name, count, f"seconds per click on a group {np.median(slow):.2f}" if slow else "", flush=True)


if __name__ == "__main__":
    main()
