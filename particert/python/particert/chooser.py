"""A second look at the outline of one isolated object.

Several outlines are proposed around the click (thresholds at different levels
and window sizes, bright or dark object) and a small boosted-tree model scores
each one from what is visible in the image: edge gradient along the outline,
concavity, contrast, size, and agreement with the other outlines. The model
(chooser.json) is trained by validation/train_chooser.py on public annotated
images; evaluating it needs only numpy."""

import json
import math
import os

import numpy as np
from scipy import ndimage as ndi

RADII = (24, 48, 96, 192)
LEVELS = np.linspace(0.15, 0.85, 15)
# An outline that overlaps the current one more than this (IoU) is left alone:
# the difference is only where the edge is drawn, not what the object is.
SAME = 0.75
_model = None


def gradient(a):
    """Gradient magnitude of the smoothed image, per pixel."""
    return np.hypot(ndi.sobel(a, 0), ndi.sobel(a, 1)) / 8


def candidates(a, gm, x, y):
    """Outlines holding the click: threshold components that close inside a
    window around it. ``a`` is the smoothed image, ``gm`` its gradient."""
    from .manual import _solidity

    out = []
    h, w = a.shape
    if not (0 <= x < w and 0 <= y < h):
        return out
    seen = set()
    for r in RADII:
        y0, x0 = max(y - r, 0), max(x - r, 0)
        win, g = a[y0:y + r + 1, x0:x + r + 1], gm[y0:y + r + 1, x0:x + r + 1]
        cy, cx = y - y0, x - x0
        v = float(np.median(win[max(cy - 2, 0):cy + 3, max(cx - 2, 0):cx + 3]))
        lo, hi = np.percentile(win, (2, 98))
        spread = float(hi - lo) + 1e-9
        for sign, far in ((1, lo), (-1, hi)):
            if sign * (v - far) <= 0.05 * (hi - lo):
                continue
            for i, f in enumerate(LEVELS):
                lab, _ = ndi.label(sign * (win - (far + f * (v - far))) > 0)
                k = lab[cy, cx]
                if not k:
                    continue
                m = lab == k
                if m[0].any() or m[-1].any() or m[:, 0].any() or m[:, -1].any():
                    continue  # does not close inside the window
                box = ndi.find_objects(m.astype(np.int8))[0]
                pad = tuple(slice(max(s.start - 8, 0), min(s.stop + 8, m.shape[j])) for j, s in enumerate(box))
                part = ndi.binary_fill_holes(m[pad])
                n = int(part.sum())
                if n < 60:
                    continue
                off = (x0 + pad[1].start, y0 + pad[0].start)
                key = (off, part.shape, n)
                if key in seen:  # the same outline from a larger window
                    continue
                seen.add(key)
                edge = part & ~ndi.binary_erosion(part)
                ring = ndi.binary_dilation(part, iterations=6) & ~ndi.binary_dilation(part, iterations=1)
                values, grads = win[pad], g[pad]
                out.append({
                    "mask": part, "off": off, "n": n, "family": (r, sign), "level": i,
                    "grad": float(grads[edge].mean()) / spread,
                    "grad10": float(np.percentile(grads[edge], 20)) / spread,
                    "solid": float(_solidity(part)),
                    "contrast": float(sign * (np.median(values[part]) - np.median(values[ring]))) / spread
                    if ring.any() else 0.0,
                })
    return out


def _overlap(mask, off, other, other_off):
    """Intersection over union of two masks placed in the same image."""
    x0, y0 = max(off[0], other_off[0]), max(off[1], other_off[1])
    x1 = min(off[0] + mask.shape[1], other_off[0] + other.shape[1])
    y1 = min(off[1] + mask.shape[0], other_off[1] + other.shape[0])
    both = 0
    if x1 > x0 and y1 > y0:
        both = int((mask[y0 - off[1]:y1 - off[1], x0 - off[0]:x1 - off[0]]
                    & other[y0 - other_off[1]:y1 - other_off[1], x0 - other_off[0]:x1 - other_off[0]]).sum())
    return both / max(int(mask.sum()) + int(other.sum()) - both, 1)


def features(cands, current, current_off, notched):
    """One row per candidate, given the outline already found (``current``)."""
    n = np.array([c["n"] for c in cands], dtype=float)
    agree = np.array([_overlap(c["mask"], c["off"], current, current_off) for c in cands])
    grad = np.array([c["grad"] for c in cands])
    best = agree.argmax()
    usual = n[best] if agree[best] > 0.6 else float(np.median(n))
    rank = grad.argsort().argsort() / max(len(grad) - 1, 1)
    top = grad.max() + 1e-9
    rows = []
    for i, c in enumerate(cands):
        stable = int(((np.abs(np.log(n / n[i])) < 0.1) & (np.abs(agree - agree[i]) < 0.05)).sum()) - 1
        rows.append([c["grad"] / top, c["grad10"] / top, c["solid"], min(max(c["contrast"], -1.0), 1.0),
                     math.log(n[i]) / 10, agree[i], agree[i] ** 4, math.log1p(stable) / 3, c["grad"],
                     c["solid"] ** 6, math.log(n[i] / usual), rank[i], c["grad10"] / (c["grad"] + 1e-9),
                     float(notched)])
    return np.array(rows), agree


def score(rows):
    """Probability that each candidate is the object."""
    global _model
    if _model is None:
        with open(os.path.join(os.path.dirname(__file__), "chooser.json"), encoding="utf-8") as h:
            _model = json.load(h)
    total = np.full(len(rows), _model["baseline"])
    for tree in _model["trees"]:
        feature, threshold, left, right, value = (np.asarray(v) for v in tree)
        node = np.zeros(len(rows), dtype=int)
        while True:
            inner = np.flatnonzero(feature[node] >= 0)
            if not inner.size:
                break
            at = node[inner]
            node[inner] = np.where(rows[inner, feature[at]] <= threshold[at], left[at], right[at])
        total += value[node]
    return 1 / (1 + np.exp(-total))


def better(a, gm, x, y, current, current_off, notched, cands=None):
    """(mask, looser, tighter, offset) of an outline the model prefers to
    ``current``, or None to keep ``current``."""
    cands = candidates(a, gm, x, y) if cands is None else cands
    if not cands:
        return None
    rows, agree = features(cands, current, current_off, notched)
    p = score(rows)
    j = int(p.argmax())
    near = agree > 0.9  # candidates that are the current outline
    if agree[j] > SAME or p[j] <= (p[near].max() if near.any() else 0.3):
        return None
    c = cands[j]
    # The neighbouring levels of the same family give the edge uncertainty.
    around = {d["level"]: d for d in cands if d["family"] == c["family"]}
    h, w = c["mask"].shape

    def placed(d):
        if d is None:
            return c["mask"]
        out = np.zeros((h, w), bool)
        dx, dy = d["off"][0] - c["off"][0], d["off"][1] - c["off"][1]
        sub = d["mask"][max(-dy, 0):h - dy, max(-dx, 0):w - dx]
        out[max(dy, 0):max(dy, 0) + sub.shape[0], max(dx, 0):max(dx, 0) + sub.shape[1]] = sub
        return out

    looser = placed(around.get(c["level"] - 1)) | c["mask"]
    tighter = placed(around.get(c["level"] + 1)) & c["mask"]
    return c["mask"], looser, tighter, c["off"]
