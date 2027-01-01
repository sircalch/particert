"""Time of one-click areas, and whether two versions of the package give the same.

python click_speed.py run SET OUT.pkl [IMAGES]   with the package of PYTHONPATH
python click_speed.py compare OLD.pkl NEW.pkl

SET is part of a name in manual_benchmark.SETS. On each image: five clicks in
annotated particles and two anywhere, sent as the app does (1, then 4, then all
7). The annotated masks take the place of the Cellpose run. Processor time.
"""
import pickle
import sys
import time

import numpy as np


def run(name, out, images=4):
    import manual_benchmark as B
    import particert.cellpose_click as C
    import particert.manual as M

    key = next(k for k in B.SETS if name in k)
    pairs = list(B.SETS[key]())
    pairs = pairs[1::max(1, len(pairs) // (2 * images))][:2 * images:2]
    rng = np.random.default_rng(5)
    rows = []
    for i, (path, get) in enumerate(pairs):
        a, g = np.asarray(B.load_gray(str(path))[0], float), np.asarray(get())
        if g.shape[1] != a.shape[1]:
            continue
        n = min(len(a), len(g))
        labels = np.zeros(a.shape, np.int32)
        labels[:n] = g[:n]
        points = [s[2] for s in B.sample(g[:n], n, 5, rng)]
        points += [(int(rng.integers(a.shape[1])), int(rng.integers(n))) for _ in range(2)]
        for tool in ("cellpose", "classic"):
            for clicks in (points[:1], points[:4], points):
                start = time.process_time()
                try:
                    got = C.measure_areas_cellpose(a, clicks, 1.0, label_image=labels) if tool == "cellpose" \
                        else M.measure_areas(a, clicks, 1.0)
                    got = {k: got[k] for k in ("measurements", "warnings", "left_out", "result")}
                except ValueError as e:
                    got = str(e)
                rows.append((key, i, tool, len(clicks), time.process_time() - start, got))
    with open(out, "wb") as h:
        pickle.dump(rows, h)


def same(a, b):
    if isinstance(a, dict):
        return isinstance(b, dict) and a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, (list, tuple)):
        return len(a) == len(b) and all(map(same, a, b))
    if isinstance(a, float):
        return a == b or a != a and b != b or abs(a - b) <= 1e-9 * max(abs(a), abs(b))
    return a == b


def compare(old, new):
    with open(old, "rb") as f, open(new, "rb") as g:
        old, new = pickle.load(f), pickle.load(g)
    assert [r[:4] for r in old] == [r[:4] for r in new]
    print(f"{old[0][0]}: {len(old)} measurements, {sum(not same(p[5], q[5]) for p, q in zip(old, new))} different")
    for tool in ("cellpose", "classic"):
        for n in sorted({r[3] for r in old}):
            t = [np.median([r[4] for r in rows if r[2] == tool and r[3] == n]) for rows in (old, new)]
            print(f"  {tool:9}{n} clicks  {t[0]:6.2f} -> {t[1]:5.2f} s")


if __name__ == "__main__":
    if sys.argv[1] == "run":
        run(sys.argv[2], sys.argv[3], *map(int, sys.argv[4:]))
    else:
        compare(*sys.argv[2:4])
