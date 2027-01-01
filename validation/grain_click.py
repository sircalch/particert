"""One-click areas on noisy images: outlines that are only grain or support.
(particert.background.is_grain and is_other_tone)

Up to four annotated objects and four background points (over 20 px from any
annotation) per image (KIND "more": six and twelve, other places). Each click is
measured once, "a -> b -> c": without the rules; with the grain rule as it was
until 2026-12-31 (limit 4.5); with both rules as they are now. Right: IoU 0.7 or more. The banks
emps, afm_geometric and afm_bacteria (manual_coverage.py) are read from BANKS_DIR.

Usage:  python grain_click.py SET HALF IMAGES PART PARTS OUT.pkl [BANKS_DIR]
        (IMAGES: a number, or FIRST-LAST of the shuffled half; "+" before it: more clicks)
        python grain_click.py summary OUT.pkl ...
"""

import pickle
import sys

import numpy as np
from scipy import ndimage as ndi

import manual_benchmark as MB
import particert.background as B
import particert.cellpose_click as C
import particert.manual as M
from manual_coverage import images as images_of

NAMES = {"pd_c": "HRTEM Pd/C (nNPipe)", "au_ge": "HRTEM Au/Ge (nNPipe)", "sem": "SEM nanoparticles (Zenodo)",
         "tio2": "BAM TiO2 SEM", "nuclei": "Fluorescence nuclei (BBBC039)"}


def bank(root, name, n):
    """n images of a bank as (path, function that gives the label image)."""
    def label(objects):
        out = np.zeros(objects[0].shape, np.int32) if objects else np.zeros((1, 1), np.int32)
        for k, o in enumerate(objects, 1):
            out[o] = k
        return out

    return [(f, lambda o=o: label(o)) for f, o in images_of(root, name, np.random.default_rng(77), n)]


def run(name, half, images, part, parts, root=None):
    more, images = images.startswith("+"), images.lstrip("+")
    n_on, n_off, seed = (6, 12, 9000) if more else (4, 4, 1000)
    first, _, last = images.rpartition("-")
    first, last = int(first or 0), int(last)
    pairs = bank(root, name, 2 * last) if root else MB.SETS[NAMES[name]]()
    rows, verdict, rule, tone_rule, limit = [], [], B.is_grain, B.is_other_tone, B.CLEAR

    def watch(*args):
        B.CLEAR = 4.5
        old = rule(*args)
        B.CLEAR = limit
        verdict.append((old, rule(*args)))
        return False

    def watch_tone(*args):
        verdict.append((False, tone_rule(*args)))
        return False

    B.is_grain, B.is_other_tone = watch, watch_tone
    middle = len(pairs) // 2
    pool = range(middle) if half == 0 else range(middle, len(pairs))
    for k in map(int, np.random.default_rng(50 + half).permutation(pool)[first:last][part::parts]):
        a, lab = np.asarray(M._open(str(pairs[k][0]), 1.0)[0], float), pairs[k][1]()
        lab = lab[:a.shape[0], :a.shape[1]]
        if lab.shape != a.shape:
            continue
        rng = np.random.default_rng(seed + k)
        inside, outside = ndi.distance_transform_edt(lab > 0), ndi.distance_transform_edt(lab == 0)
        whole = [i for i, s in enumerate(ndi.find_objects(lab), 1) if s and s[0].start > 2 and s[1].start > 2
                 and s[0].stop < a.shape[0] - 2 and s[1].stop < a.shape[1] - 2]
        points = []
        for i in rng.permutation(whole)[:n_on]:
            d = np.where(lab == i, inside, 0)
            ys, xs = np.nonzero(d >= 0.5 * d.max())
            j = rng.integers(len(ys))
            points.append((int(xs[j]), int(ys[j]), int(i)))
        ys, xs = np.nonzero(outside > 20)
        for j in rng.integers(len(ys), size=n_off) if len(ys) else []:
            points.append((int(xs[j]), int(ys[j]), 0))
        for x, y, i in points:
            verdict.clear()
            row = {"set": name, "image": k, "object": i > 0, "found": False, "old": False, "grain": False, "iou": 0.0}
            try:
                m = M.measure_areas(a, [[x, y]], 1.0)["measurements"][0]
            except ValueError:
                pass
            else:
                o = C._raster(m["outline"], a.shape)
                row.update(found=True, old=any(v[0] for v in verdict), grain=any(v[1] for v in verdict), noisy=bool(verdict), check=bool(m["check"]))
                if i:
                    row["iou"] = float((o & (lab == i)).sum() / (o | (lab == i)).sum())
            rows.append(row)
    B.is_grain, B.is_other_tone = rule, tone_rule
    return rows


def summary(files):
    rows = [r for f in files for r in pickle.load(open(f, "rb"))]
    for name in dict.fromkeys(r["set"] for r in rows):
        q = [r for r in rows if r["set"] == name]
        on, off = [r for r in q if r["object"]], [r for r in q if not r["object"]]

        def three(v):
            return " -> ".join(str(sum(not r.get(k, False) for r in v)) for k in ("none", "old", "grain"))

        print(f"{NAMES.get(name, name)}: {len({r['image'] for r in q})} images, {len({r['image'] for r in q if r.get('noisy')})} noisy\n"
              f"  clicks on objects {len(on)}: right {three([r for r in on if r['iou'] >= 0.7])}, "
              f"wrong {three([r for r in on if r['found'] and r['iou'] < 0.7])}\n"
              f"  clicks on background {len(off)}: returned {three([r for r in off if r['found']])}, without a mark "
              f"{three([r for r in off if r['found'] and not r['check']])}")


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary(sys.argv[2:])
    else:
        pickle.dump(run(sys.argv[1], int(sys.argv[2]), sys.argv[3], *map(int, sys.argv[4:6]), *sys.argv[7:]), open(sys.argv[6], "wb"))
