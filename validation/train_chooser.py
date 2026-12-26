"""Train the outline chooser (particert/chooser.py) and check it on other images.

For separate annotated objects, the one-click outline and the candidate
outlines are computed for a click at the object's centre and for a click
elsewhere inside it. The model learns, on the first half of the images, which
candidate overlaps the annotation (IoU 0.75 or more); the second half, and each
bank left out in turn, are used to check it. Needs scikit-learn.

Usage:  python train_chooser.py BANKS_DIR CACHE.pkl [OUT.json]
Banks: emps, afm_geometric, afm_bacteria, bbbc038 (see manual_coverage.py).
"""

import json
import os
import pickle
import sys
import warnings

import numpy as np
from scipy import ndimage as ndi

import particert.cellpose_click as C
import particert.chooser as H
import particert.manual as M
from manual_coverage import images, pick
from particert.report import load_gray

warnings.filterwarnings("ignore")
BANKS = ("emps", "afm_bacteria", "bbbc038", "afm_geometric")


def iou(a, b):
    return float((a & b).sum() / max((a | b).sum(), 1))


def collect(root, cache):
    rows = []
    for bank in BANKS:
        rng = np.random.default_rng(23)
        for k, (f, objs) in enumerate(images(root, bank, rng, 50)):
            raw = np.asarray(load_gray(f)[0], float)
            shape = raw.shape
            whole = [o[:shape[0]] for o in objs if o.shape[1] == shape[1] and o.shape[0] >= shape[0]]
            whole = [o for o in whole if o.sum() >= 150
                     and not (o[0].any() or o[-1].any() or o[:, 0].any() or o[:, -1].any())]
            if not whole:
                continue
            count = sum(o.astype(int) for o in whole)
            alone = [o for o in whole if not (ndi.binary_dilation(o, iterations=2) & (count - o > 0)).any()]
            if not alone:
                continue
            a = M._smooth(raw)
            gm = H.gradient(a)
            for o in pick(rng, alone, 6):
                d = ndi.distance_transform_edt(o)
                centre = np.unravel_index(d.argmax(), o.shape)
                ys, xs = np.nonzero(d >= 0.35 * d.max())
                j = rng.integers(len(ys))
                for where, (y, x) in (("centre", centre), ("elsewhere", (ys[j], xs[j]))):
                    x, y = int(x), int(y)
                    try:
                        q = M.measure_areas(f, [[x, y]], 1.0, choose=False)["measurements"][0]
                    except ValueError:
                        continue  # nothing found: the chooser is not asked
                    mask = C._raster(q["outline"], shape)
                    cands = H.candidates(a, gm, x, y)
                    if not cands:
                        rows.append(dict(bank=bank, half=int(k >= 25), where=where, cur=iou(mask, o), x=None))
                        continue
                    feats, agree = H.features(cands, mask, (0, 0), q["check"])
                    truth = []
                    for c in cands:
                        x0, y0 = c["off"]
                        h, w = c["mask"].shape
                        part = o[y0:y0 + h, x0:x0 + w]
                        both = (part & c["mask"]).sum()
                        truth.append(both / max(c["n"] + o.sum() - both, 1))
                    rows.append(dict(bank=bank, half=int(k >= 25), where=where, cur=iou(mask, o), x=feats,
                                     agree=agree, iou=np.array(truth)))
            if k % 10 == 9:
                print(bank, k + 1, len(rows), flush=True)
    with open(cache, "wb") as h:
        pickle.dump(rows, h)
    return rows


def fit(rows, banks):
    from sklearn.ensemble import HistGradientBoostingClassifier

    train = [r for r in rows if r["half"] == 0 and r["x"] is not None and r["bank"] in banks]
    x = np.vstack([r["x"] for r in train])
    y = np.concatenate([r["iou"] >= 0.75 for r in train])
    return HistGradientBoostingClassifier(max_depth=3, learning_rate=0.05, max_iter=100, min_samples_leaf=200,
                                          early_stopping=False, random_state=0).fit(x, y)


def export(model):
    trees = []
    for (p,) in model._predictors:
        n = p.nodes
        leaf = n["is_leaf"].astype(bool)
        trees.append([[-1 if stop else int(f) for f, stop in zip(n["feature_idx"], leaf)],
                      [0.0 if stop else float(t) for t, stop in zip(n["num_threshold"], leaf)],
                      [int(v) for v in n["left"]], [int(v) for v in n["right"]],
                      [round(float(v), 6) if stop else 0.0 for v, stop in zip(n["value"], leaf)]])
    return {"baseline": float(np.ravel(model._baseline_prediction)[0]), "trees": trees}


def chosen(r, score):
    """IoU of the outline that would be shown (the rule of chooser.better)."""
    if r["x"] is None:
        return r["cur"]
    p = score(r["x"])
    j = int(p.argmax())
    near = r["agree"] > 0.9
    if r["agree"][j] > H.SAME or p[j] <= (p[near].max() if near.any() else 0.3):
        return r["cur"]
    return r["iou"][j]


def report(rows, score, label):
    for where in ("centre", "elsewhere"):
        text = []
        for bank in BANKS:
            g = [r for r in rows if r["bank"] == bank and r["half"] == 1 and r["where"] == where]
            if g:
                before = np.mean([r["cur"] >= 0.7 for r in g])
                after = np.mean([chosen(r, score) >= 0.7 for r in g]) if score else before
                text.append(f"{bank}={before:.2f}->{after:.2f} (n={len(g)})")
        print(f"{label:24s} click {where:9s} " + " ".join(text))


def main():
    root, cache = sys.argv[1], sys.argv[2]
    out = sys.argv[3] if len(sys.argv) > 3 else os.path.join(os.path.dirname(H.__file__), "chooser.json")
    if os.path.exists(cache):
        with open(cache, "rb") as h:
            rows = pickle.load(h)
    else:
        rows = collect(root, cache)
    model = fit(rows, BANKS)
    with open(out, "w", encoding="utf-8") as h:
        json.dump(export(model), h, separators=(",", ":"))
    H._model = None
    test = next(r for r in rows if r["x"] is not None)["x"]
    if out == os.path.join(os.path.dirname(H.__file__), "chooser.json"):
        assert np.allclose(H.score(test), model.predict_proba(test)[:, 1], atol=1e-4), "export differs"
    report(rows, lambda x: model.predict_proba(x)[:, 1], "second half")
    for left in BANKS[:3]:
        m = fit(rows, [b for b in BANKS if b != left])
        report([r for r in rows if r["bank"] == left], lambda x: m.predict_proba(x)[:, 1], f"never saw {left}")


if __name__ == "__main__":
    main()
