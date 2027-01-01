"""Several clicked particles inside one Cellpose object: divided between the clicks.

Every annotated particle of 80 px or more gets one click in its inner half. The
groups whose clicks fall in one Cellpose object are measured with the full tool,
"a -> b" without and with cellpose_click.share. Control: two clicks at random in
the inner half of one particle that has a Cellpose object to itself (up to eight per
image), which should stay one. Same images and label cache as cellpose_background.py.

Usage:  python cellpose_share.py emps|sem|tio2 FIRST-LAST PART PARTS WORKDIR OUT.pkl [BANKS_DIR]
        python cellpose_share.py summary OUT.pkl ...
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
RULE = C.share


def whole(a, masks, points):
    """As before: the object is not divided."""
    return {p: points[0] for p in points}, {}, None


def inner(lab, i, box, rng, n):
    win = tuple(slice(max(s.start - 1, 0), s.stop + 1) for s in box)
    d = ndi.distance_transform_edt(np.pad(lab[win] == i, 1))[1:-1, 1:-1]
    ys, xs = np.nonzero(d >= 0.5 * d.max())
    return [(int(xs[j]) + win[1].start, int(ys[j]) + win[0].start) for j in rng.integers(len(ys), size=n)]


def measure(a, points, cp, rule):
    C.share = rule
    try:
        return C.measure_areas_cellpose(a, points, 1.0, label_image=cp)["measurements"]
    except ValueError:
        return []
    finally:
        C.share = RULE


def overlap(meas, point, truth):
    m = next((m for m in meas if tuple(m["point"]) == point), None)
    if m is None:
        return None
    o = C._raster(m["outline"], truth.shape)
    return float((o & truth).sum() / (o | truth).sum()), 2 * float(np.sqrt(truth.sum() / np.pi)), m["value_nm"], bool(m["check"])


def run(name, span, part, parts, work, root=None):
    first, last = map(int, span.split("-"))
    rows = []
    for n, (f, lab) in enumerate(K.pairs(name, last, root)):
        if n < first or n % parts != part:
            continue
        a = np.asarray(M._open(f, 1.0)[0], float)
        lab = lab[:a.shape[0], :a.shape[1]]
        if lab.shape != a.shape:
            continue
        rng = np.random.default_rng(2700 + n)
        cp = K.labels(M._without_strip(a)[1], f, work)
        size, groups, n_clicks = np.bincount(lab.ravel()), {}, 0
        for i, box in enumerate(ndi.find_objects(lab), 1):
            if box and size[i] >= 80:
                (x, y), = inner(lab, i, box, rng, 1)
                n_clicks += 1
                if cp[y, x]:
                    groups.setdefault(int(cp[y, x]), []).append((x, y, i))
        rows.append({"set": name, "n": n, "clicks": n_clicks})
        for g in groups.values():
            if len(g) > 1:
                pts = [(x, y) for x, y, _ in g]
                before, after = (measure(a, [list(p) for p in pts], cp, r) for r in (whole, RULE))
                rows.append({"set": name, "n": n, "group": [(overlap(before, (x, y), lab == i), overlap(after, (x, y), lab == i))
                                                            for x, y, i in g]})
        alone = [g[0][2] for g in groups.values() if len(g) == 1]
        boxes = ndi.find_objects(lab)
        for i in rng.permutation(alone)[:8]:
            pts = inner(lab, i, boxes[i - 1], rng, 2)
            if pts[0] != pts[1] and cp[pts[0][::-1]] and cp[pts[0][::-1]] == cp[pts[1][::-1]]:
                rows.append({"set": name, "n": n, "twice": [len(measure(a, [list(p) for p in pts], cp, r)) for r in (whole, RULE)]})
    return rows


def summary(files):
    rows = [r for f in files for r in pickle.load(open(f, "rb"))]
    for name in dict.fromkeys(r["set"] for r in rows):
        q = [r for r in rows if r["set"] == name]
        each = [p for r in q if "group" in r for p in r["group"]]
        twice = [r["twice"] for r in q if "twice" in r and min(r["twice"]) > 0]
        n_clicks = sum(r.get("clicks", 0) for r in q)
        out = []
        for k in (0, 1):
            got = [p[k] for p in each if p[k]]
            out.append((len(got), sum(g[0] >= 0.5 for g in got), sum(g[0] < 0.5 and not g[3] for g in got),
                        100 * np.median([abs(g[2] / g[1] - 1) for g in got]) if got else 0))
        (g0, r0, w0, e0), (g1, r1, w1, e1) = out
        print(f"{K.NAMES[name]}: {len({r['n'] for r in q})} images, {n_clicks} particles, {len(each)} of them in "
              f"{sum('group' in r for r in q)} shared objects\n"
              f"  measured {g0} -> {g1}; right {r0} -> {r1}; wrong {g0 - r0} -> {g1 - r1}, without a mark {w0} -> {w1}; "
              f"median diameter error {e0:.0f} -> {e1:.0f} %\n"
              f"  one particle clicked twice: {len(twice)}, taken for two {sum(t[0] > 1 for t in twice)} -> {sum(t[1] > 1 for t in twice)}")


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary(sys.argv[2:])
    else:
        import torch

        torch.set_num_threads(1)
        name, span, part, parts, work, out = sys.argv[1:7]
        pickle.dump(run(name, span, int(part), int(parts), work, *sys.argv[7:]), open(out, "wb"))
