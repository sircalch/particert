"""Clicks on things drawn on the image: scale bars, letters, label boxes. (particert.drawn)

Images: EMPS, published electron micrographs (github.com/by256/emps; not in
this repository). drawn_marks.txt holds boxes drawn by eye around the marks of
images 0-74 (set "a") and 75-124 (set "b"), in pixels: L letters, B bar, X
label box. The rule was set on the even images of "a", and the limits of the
letters were tightened once after looking at the particles refused in its odd
images; "b" was marked and measured only after that.

    python drawn_click.py marks EMPS a|b PART PARTS OUT.pkl   clicks on marks and particles, rule off and on
    python drawn_click.py particles EMPS SET PART PARTS SEED  the rule alone on clicks inside annotated particles
    python drawn_click.py summary OUT.pkl ...
SET: emps or the start of a name in manual_benchmark.SETS. EMPS: its folder.
"""

import collections
import pickle
import sys
import time
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from skimage import measure

import manual_benchmark as MB
import particert.cellpose_click as C
import particert.manual as M
from particert.report import load_gray

CLICKS = {"L": 3, "B": 2, "X": 2}


def emps(root):
    files = sorted(str(f) for f in Path(root).rglob("*.png") if f.parent.name == "images")
    return [(f, lambda f=f: measure.label(np.asarray(Image.open(f.replace("images", "masks"))) > 0, connectivity=1))
            for f in files]


def inside(q, rng, n, depth):
    """Points well inside an annotated particle."""
    d = ndi.distance_transform_edt(np.pad(q.image, 1))[1:-1, 1:-1]
    ys, xs = np.nonzero(d >= depth * d.max())
    return [(int(xs[j]) + q.bbox[1], int(ys[j]) + q.bbox[0]) for j in rng.choice(len(ys), min(n, len(ys)), replace=False)]


def on_mark(a, kind, box, rng):
    x0, y0, x1, y1 = box
    v = a[y0:y1, x0:x1]
    if v.shape[0] < 3:  # removed with the data bar when the file is read
        return []
    if kind == "X":
        ink = v >= np.percentile(a, 99.9) - 8
    else:
        d = np.abs(v - np.median(np.concatenate([v[0], v[-1], v[:, 0], v[:, -1]])))
        ink = d > 0.7 * np.percentile(d, 98)
        if kind == "B":
            ink[ink.sum(axis=1) < 0.5 * ink.sum(axis=1).max()] = False
    ys, xs = np.nonzero(ink)
    return [(int(xs[j]) + x0, int(ys[j]) + y0) for j in rng.choice(len(ys), min(len(ys), CLICKS[kind]), replace=False)]


def marks(root, which, part, parts):
    pairs, rows, rule = emps(root), [], M._drawn
    for line in (Path(__file__).parent / "drawn_marks.txt").read_text().splitlines():
        words = line.split()
        if line.startswith("#") or words[0] != which or int(words[1]) % parts != part:
            continue
        k = int(words[1])
        a = np.asarray(load_gray(pairs[k][0])[0], float)
        lab = pairs[k][1]()[:a.shape[0]]
        rng = np.random.default_rng(k + 700)
        points = [(kind, p, 0) for kind, box in zip(words[2::2], words[3::2])
                  for p in on_mark(a, kind, [int(c) for c in box.split(",")], rng)]
        props = [q for q in measure.regionprops(lab) if q.area >= 100]
        points += [("P", inside(props[i], rng, 1, 0.5)[0], props[i].label) for i in rng.permutation(len(props))[:6]]
        for kind, p, label in points:
            row = {"image": k, "kind": kind, "point": p}
            for name, use in (("off", lambda *_: None), ("on", rule)):
                M._drawn, row[name] = use, None
                try:
                    m = M.measure_areas(a, [p], 1.0)["measurements"][0]
                except ValueError:
                    continue
                o, true = C._raster(m["outline"], a.shape), lab == label
                row[name] = (bool(m["check"]), bool(label and (o & true).sum() >= 0.7 * (o | true).sum()))
            M._drawn = rule
            rows.append(row)
    return rows


def particles(root, name, part, parts, seed):
    pairs = emps(root) if name == "emps" else MB.SETS[next(k for k in MB.SETS if k.startswith(name))]()
    found, n, spent = collections.Counter(), 0, 0.0
    for k, (f, get) in enumerate(pairs):
        if k % parts != part:
            continue
        a = M._without_strip(np.asarray(load_gray(str(f))[0], float))[1]
        lab = get()[:a.shape[0]]
        if lab.shape != a.shape:
            continue
        rng = np.random.default_rng(k + seed)
        props = [q for q in measure.regionprops(lab) if q.area >= 60]
        for i in rng.permutation(len(props))[:12]:
            for p in inside(props[i], rng, 2, 0.3):
                t = time.time()
                got = M._drawn(a, *p)
                spent, n = spent + time.time() - t, n + 1
                found[got] += 1
                if got:
                    print("  ", k, p, got)
    print(name, n, "clicks", dict(found), f"{1000 * spent / max(n, 1):.0f} ms per click")


def summary(files):
    rows = [r for f in files for r in pickle.load(open(f, "rb"))]
    print(len({r["image"] for r in rows}), "images")
    for kind, text in (("L", "letters"), ("B", "scale bars"), ("X", "label boxes"), ("P", "particles")):
        q = [r for r in rows if r["kind"] == kind]
        for name in ("off", "on"):
            got = [r[name] for r in q if r[name]]
            print(f"{text}, rule {name}: {len(q)} clicks, {len(got)} measured, {sum(not c for c, _ in got)} without a mark"
                  + (f", {sum(v for _, v in got)} right" if kind == "P" else ""))


if __name__ == "__main__":
    job, rest = sys.argv[1], sys.argv[2:]
    if job == "summary":
        summary(rest)
    elif job == "marks":
        pickle.dump(marks(rest[0], rest[1], int(rest[2]), int(rest[3])), open(rest[4], "wb"))
    else:
        particles(rest[0], rest[1], *(int(v) for v in rest[2:5]))
