"""Cellpose clicks on the background of SEM images.

Up to three annotated objects and six background points (over 8 px from any
annotation) per image. Each click is measured once: "a -> b" counts what has no
mark without and with the one for gaps between particles (cellpose_click.is_gap).
Images are shuffled with a fixed seed; positions FIRST to LAST are used (0-24 set
the gap mark). Right: IoU 0.5 or more, as in manual_benchmark.txt. Cellpose label
images are kept in WORKDIR (BAM: keep local).

Usage:  python cellpose_background.py emps|sem|tio2 FIRST-LAST PART PARTS WORKDIR OUT.pkl [BANKS_DIR]
        python cellpose_background.py summary OUT.pkl ...
"""

import hashlib
import pickle
import sys
import warnings
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

import manual_benchmark as MB
import particert.cellpose_click as C
import particert.manual as M
from manual_coverage import images as images_of

warnings.filterwarnings("ignore")
NAMES = {"emps": "EMPS, SEM and TEM", "sem": "SEM nanoparticles (Zenodo)", "tio2": "BAM TiO2 SEM"}


def pairs(name, last, root):
    """(path, annotated objects as a label image) of the first LAST images."""
    if name == "emps":
        for f, objs in images_of(root, "emps", np.random.default_rng(91), last):
            lab = np.zeros(objs[0].shape, np.int32)
            for k, o in enumerate(objs, 1):
                lab[o] = k
            yield f, lab
    else:
        all_ = MB.SETS[NAMES[name]]()
        for i in np.random.default_rng(91).permutation(len(all_))[:last]:
            yield str(all_[i][0]), np.asarray(all_[i][1]())


def labels(a, path, work):
    f = Path(work) / (hashlib.sha1(str(path).encode()).hexdigest()[:16] + ".npz")
    if not f.exists():
        np.savez_compressed(f, lab=C._run(a))
    return np.load(f)["lab"]


def run(name, span, part, parts, work, root=None):
    first, last = map(int, span.split("-"))
    rows, verdict, rule = [], [], C.is_gap

    def watch(*args):
        verdict.append(rule(*args))
        return False

    C.is_gap = watch
    for n, (f, lab) in enumerate(pairs(name, last, root)):
        if n < first or n % parts != part:
            continue
        a = np.asarray(M._open(f, 1.0)[0], float)
        lab = lab[:a.shape[0], :a.shape[1]]
        if lab.shape != a.shape:
            continue
        rng = np.random.default_rng(700 + n)
        cp = labels(M._without_strip(a)[1], f, work)
        inside, free = ndi.distance_transform_edt(lab > 0), ndi.distance_transform_edt(lab == 0) > 8
        free[:10] = free[-10:] = False
        free[:, :10] = free[:, -10:] = False
        whole = [i for i, s in enumerate(ndi.find_objects(lab), 1) if s and s[0].start > 2 and s[1].start > 2
                 and s[0].stop < a.shape[0] - 2 and s[1].stop < a.shape[1] - 2]
        points = []
        for i in rng.permutation(whole)[:3]:
            d = np.where(lab == i, inside, 0)
            ys, xs = np.nonzero(d >= 0.5 * d.max())
            j = rng.integers(len(ys))
            points.append((int(xs[j]), int(ys[j]), int(i)))
        ys, xs = np.nonzero(free)
        for j in rng.integers(len(ys), size=6) if len(ys) else []:
            points.append((int(xs[j]), int(ys[j]), 0))
        for x, y, i in points:
            row = {"set": name, "n": n, "file": f, "point": (x, y), "object": i, "cellpose": bool(cp[y, x]), "found": False,
                   "gap": False, "check": False, "iou": 0.0}
            verdict.clear()
            try:
                m = C.measure_areas_cellpose(a, [[x, y]], 1.0, label_image=cp)["measurements"][0]
            except ValueError:
                pass
            else:
                o = C._raster(m["outline"], a.shape)
                row.update(found=True, gap=any(verdict), check=bool(m["check"]), outline=m["outline"])
                if i:
                    row["iou"] = float((o & (lab == i)).sum() / (o | (lab == i)).sum())
            rows.append(row)
    C.is_gap = rule
    return rows


def summary(files):
    rows = [r for f in files for r in pickle.load(open(f, "rb"))]
    for name in dict.fromkeys(r["set"] for r in rows):
        q = [r for r in rows if r["set"] == name]
        on, off = [r for r in q if r["object"]], [r for r in q if not r["object"]]
        got = [r for r in off if r["found"]]
        marks = [(sum(not r["check"] for r in v), sum(not (r["check"] or r["gap"]) for r in v))
                 for v in ([r for r in on if r["iou"] >= 0.5], [r for r in on if r["found"] and r["iou"] < 0.5], got)]
        print(f"{NAMES[name]}: {len({r['n'] for r in q})} images\n"
              f"  clicks on objects {len(on)}: right {sum(r['iou'] >= 0.5 for r in on)}, of them without a mark "
              f"{marks[0][0]} -> {marks[0][1]}; wrong {sum(r['found'] and r['iou'] < 0.5 for r in on)}, "
              f"without a mark {marks[1][0]} -> {marks[1][1]}\n"
              f"  clicks on background {len(off)}: returned {len(got)}, without a mark {marks[2][0]} -> {marks[2][1]}")


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary(sys.argv[2:])
    else:
        import torch

        torch.set_num_threads(2)
        name, span, part, parts, work, out = sys.argv[1:7]
        pickle.dump(run(name, span, int(part), int(parts), work, *sys.argv[7:]), open(out, "wb"))
