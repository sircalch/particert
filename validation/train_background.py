"""Fit particert/background.json: does a click give an object or the background?

Clicks 8 points away from every annotated object and up to 3 annotated objects
per image, measures them with the rejection switched off, and fits a logistic
model to what comes back. The threshold loses 0.3 % of the right outlines of the
images used to fit (out of fold). Reported on the other half of the images.

Usage:  python train_background.py BANKS_DIR CACHE.pkl [OUT.json]   (needs scikit-learn)
"""

import json
import os
import pickle
import sys
import warnings

import numpy as np
from scipy import ndimage as ndi
from sklearn.linear_model import LogisticRegression

import particert.background as B
import particert.cellpose_click as C
import particert.chooser as H
import particert.manual as M
from manual_coverage import images, pick
from particert.report import load_gray

warnings.filterwarnings("ignore")
BANKS = ("emps", "afm_geometric", "afm_bacteria", "bbbc038")


def collect(root):
    keep, B.is_background = B.is_background, lambda row: False
    rows = []
    for bank in BANKS:
        rng = np.random.default_rng(21)
        for k, (f, objs) in enumerate(images(root, bank, rng, 40)):
            arr = np.asarray(load_gray(f)[0], float)
            shape = arr.shape
            objs = [o[:shape[0]] for o in objs if o.shape[1] == shape[1] and o.shape[0] >= shape[0]]
            if not objs:
                continue
            union = np.any(objs, axis=0)
            free = ndi.distance_transform_edt(~union) > 8
            free[:10] = free[-10:] = False
            free[:, :10] = free[:, -10:] = False
            ys, xs = np.nonzero(free)
            clicks = [(int(xs[j]), int(ys[j]), None) for j in rng.integers(len(ys), size=8)] if len(ys) else []
            whole = [o for o in objs if o.sum() >= 150 and not (o[0].any() or o[-1].any() or o[:, 0].any() or o[:, -1].any())]
            for o in pick(rng, whole, 3):
                d = ndi.distance_transform_edt(o)
                y, x = np.unravel_index(d.argmax(), shape)
                clicks.append((int(x), int(y), o))
            a = M._smooth(arr)
            gm = H.gradient(a)
            stats = B.image_stats(arr, gm)
            for x, y, o in clicks:
                row = {"bank": bank, "image": k, "background": o is None, "got": False, "right": False}
                try:
                    mask = C._raster(M.measure_areas(arr, [[x, y]], 1.0)["measurements"][0]["outline"], shape)
                    row.update(got=True, right=o is not None and (mask & o).sum() >= 0.5 * (mask | o).sum(),
                               x=B.features(arr, a, gm, stats, x, y, mask, (0, 0)))
                except ValueError:
                    pass
                rows.append(row)
        print(bank, flush=True)
    B.is_background = keep
    return rows


def fit(x, y):
    mean, scale = x.mean(axis=0), x.std(axis=0) + 1e-9
    return mean, scale, LogisticRegression(C=0.3, max_iter=5000).fit((x - mean) / scale, y)


def score(model, x):
    mean, scale, m = model
    return m.predict_proba((x - mean) / scale)[:, 1]


def threshold(x, y):
    """Out-of-fold score below which 0.3 % of the right outlines fall."""
    p = np.empty(len(y))
    fold = np.arange(len(y)) % 4
    for k in range(4):
        p[fold == k] = score(fit(x[fold != k], y[fold != k]), x[fold == k])
    return float(np.quantile(p[y == 1], 0.003))


def main():
    root, cache = sys.argv[1], sys.argv[2]
    out = sys.argv[3] if len(sys.argv) > 3 else os.path.join(os.path.dirname(B.__file__), "background.json")
    if os.path.exists(cache):
        with open(cache, "rb") as h:
            rows = pickle.load(h)
    else:
        rows = collect(root)
        with open(cache, "wb") as h:
            pickle.dump(rows, h)
    got = [r for r in rows if r["got"] and (r["background"] or r["right"])]
    x = np.array([r["x"] for r in got])
    y = np.array([0 if r["background"] else 1 for r in got])
    half = np.array([r["image"] % 2 for r in got])
    for k in (0, 1):
        tr, te = half == k, half != k
        keep = score(fit(x[tr], y[tr]), x[te]) >= threshold(x[tr], y[tr])
        clicks = sum(r["background"] and r["image"] % 2 != k for r in rows)
        print(f"fit on half {k}, other half: background clicks returning something {int((y[te] == 0).sum())}/{clicks} "
              f"-> {int(keep[y[te] == 0].sum())}/{clicks}; right outlines lost {100 * np.mean(~keep[y[te] == 1]):.1f} %")
    mean, scale, m = fit(x, y)
    with open(out, "w", encoding="utf-8", newline="\n") as h:
        json.dump({"features": B.NAMES, "mean": mean.tolist(), "scale": scale.tolist(), "weights": m.coef_[0].tolist(),
                   "intercept": float(m.intercept_[0]), "threshold": threshold(x, y)}, h, indent=1)


if __name__ == "__main__":
    main()
