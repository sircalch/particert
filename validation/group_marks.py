"""Are several touching particles outlined as one marked? (manual._second_notch)

One click per annotated object, anywhere in its inner half. An outline is right
with IoU 0.7 or more; it is a group when it covers most of two or more annotated
objects. "Before" is without the two-notch rule.

Usage:  python group_marks.py BANKS_DIR SET [images] [first image] [seed]
SET: emps, afm_geometric, afm_bacteria, bbbc038 (see manual_coverage.py) or the
start of a name in manual_benchmark.SETS. The rule was chosen on the first 40
images of the four banks (and 24 SEM, 16 nuclei, 10 BAM); the check uses the
next 40 of the banks (first image 40).
"""

import sys
import warnings

import numpy as np
from scipy import ndimage as ndi
from skimage import measure

import manual_benchmark as MB
import manual_coverage as MC
import particert.cellpose_click as C
from particert.once import forget
import particert.manual as M
from particert.report import load_gray

warnings.filterwarnings("ignore")


def source(root, name, n, first, rng):
    if name in ("emps", "afm_geometric", "afm_bacteria", "bbbc038"):
        for k, item in enumerate(MC.images(root, name, rng, first + n)):
            if k >= first:
                yield item
        return
    pairs = MB.SETS[next(k for k in MB.SETS if k.startswith(name))]()
    for i in sorted(rng.permutation(len(pairs))[first:first + n]):
        lab = pairs[i][1]()
        props = [p for p in measure.regionprops(lab) if p.area >= 150]
        yield str(pairs[i][0]), [lab == props[j].label for j in rng.permutation(len(props))[:12]]


def main():
    root, name = sys.argv[1], sys.argv[2]
    n, first, seed = (int(v) for v in (sys.argv[3:] + ["40", "40", "31"][len(sys.argv) - 3:]))
    count = dict.fromkeys(("measured", "unmarked before", "right before", "groups before",
                           "unmarked now", "right now", "groups now"), 0)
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
            marks = []
            for limit in (float("inf"), KEEP):
                M.TWO_NOTCHES = limit
                forget()  # what was kept was measured with the other one
                try:
                    q = M.measure_areas(arr, [point], 1.0)["measurements"][0]
                except ValueError:
                    break
                marks.append(q["check"])
            if len(marks) < 2:
                continue
            m = C._raster(q["outline"], arr.shape)
            right = (m & o).sum() >= 0.7 * (m | o).sum()
            group = not right and sum((m & p).sum() > 0.5 * p.sum() for p in whole) > 1
            count["measured"] += 1
            for when, marked in zip(("before", "now"), marks):
                if not marked:
                    count[f"unmarked {when}"] += 1
                    count[f"right {when}"] += int(right)
                    count[f"groups {when}"] += int(group)
    print(name, count)


KEEP = M.TWO_NOTCHES

if __name__ == "__main__":
    main()
