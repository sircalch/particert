"""Automatic threshold on images with an information strip: level taken with and
without the strip, and the "looks like noise" note. (particert.threshold)

First 30 even and 30 odd SEM images of zenodo 23770920. A true particle is found
when an object has IoU 0.5 or more with its annotation. Per image: annotated;
objects and particles found with the strip left in, with the strip out but the
level of the whole image, and with both out (as in the program); share of object
pixels that stay on their side of the level after smoothing (threshold.STEADY).

Usage:  python threshold_level.py even|odd > OUT.txt
"""

import sys

import numpy as np

import manual_benchmark as MB
import particert.manual as M
import particert.threshold as T
from particert.report import load_gray


def main(half):
    total = np.zeros(7, int)
    for k, (f, get) in enumerate(MB.sem_np()):
        if k % 2 != half or k // 2 >= 30:
            continue
        a = np.asarray(load_gray(str(f))[0], float)
        strip, lab = M._strip(a), get()[:a.shape[0]]
        if strip is None or lab.shape != a.shape:
            continue
        lab = np.unique(lab, return_inverse=True)[1].reshape(a.shape)
        size = np.bincount(lab.ravel())
        g = T.to_8bit(a)
        rest = np.delete(g, np.s_[strip[0]:strip[1]], axis=0)
        row = [len(size) - 1]
        for level, seen, out in ((T.auto_level(g), g, None), (T.auto_level(g), rest, strip), (T.auto_level(rest), rest, strip)):
            bright = bool((seen > level).mean() <= 0.5)
            objects, keep, _ = T._objects(g, level, bright, 20, 0, 0.0, True, True, False, out)
            area, m, found = np.bincount(objects.ravel()), np.isin(objects, keep), 0
            if keep:
                n = lab.max() + 1
                pair, common = np.unique(objects[m].astype(np.int64) * n + lab[m], return_counts=True)
                o, t = pair // n, pair % n
                found = int((common[t > 0] / (area[o] + size[t] - common)[t > 0] >= 0.5).sum())
            row += [len(keep), found]
        smooth = M._smooth(M._without_strip(g)[1])
        steady = ((smooth > level) == bright)[m].mean() if m.any() else 1.0
        total += row
        print(k, *row, f"{steady:.2f}", "noise" if steady < T.STEADY else "", flush=True)
    print("total", *total)


if __name__ == "__main__":
    main(("even", "odd").index(sys.argv[1]))
