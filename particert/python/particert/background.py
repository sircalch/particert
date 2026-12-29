"""Is what one click outlined an object, or noise or a gap in the background?

A small logistic model on how sharp the edge is along the outline (against the
edges of the whole image), the contrast, the concavity and whether a plain
threshold finds the same outline. Fitted by validation/train_background.py
(background.json) on clicks on annotated public images."""

import json
import math
import os

import numpy as np
from scipy import ndimage as ndi

from . import chooser

# Median gradient over the grey range above which an image is too noisy for the
# model to tell a faint particle from background: it then only marks. Clean SEM,
# AFM and fluorescence images stay below 0.03-0.06, grainy HRTEM is 0.04-0.09.
NOISY = 0.04

# Longest side, in pixels, that still fits in the windows of the candidates when
# the click is not at the centre.
LARGE = 280

NAMES = ("sharp_share", "edge_strength", "contrast", "solidity", "stand_out", "threshold_agreement")
_model = None


def image_stats(arr, gm):
    """Numbers of the whole image the features are relative to."""
    lo, hi = np.percentile(arr, (2, 98))
    return float(np.percentile(gm, 95)), float(np.median(gm)), float(hi - lo) + 1e-9


def features(arr, a, gm, stats, x, y, mask, off, cands=None):
    """One row for the outline ``mask`` placed at ``off``, found by a click at (x, y)."""
    from .manual import CONCAVE, _solidity, _stand_out

    strong, usual, spread = stats
    mask = np.pad(mask, 12)
    y0, x0 = off[1] - 12, off[0] - 12
    crop = (slice(max(y0, 0), y0 + mask.shape[0]), slice(max(x0, 0), x0 + mask.shape[1]))
    values = a[crop]
    mask = mask[max(-y0, 0):, max(-x0, 0):][:values.shape[0], :values.shape[1]]
    off = (max(x0, 0), max(y0, 0))
    edge = gm[crop][mask & ~ndi.binary_erosion(mask)]
    ring = ndi.binary_dilation(mask, iterations=8) & ~ndi.binary_dilation(mask, iterations=2)
    inside = float(np.median(values[mask]))
    around = float(np.median(values[ring])) if ring.any() else inside
    solid = _solidity(mask)
    agreement = 0.0
    cands = chooser.candidates(a, gm, x, y) if cands is None else cands
    if cands:
        agreement = float(chooser.features(cands, mask, off, solid < CONCAVE)[1].max())
    ys, xs = np.nonzero(mask)
    size = max(np.ptp(ys), np.ptp(xs)) + 1
    if size > LARGE:
        agreement = max(agreement, _agreement_reduced(a, x, y, mask, off, math.ceil(size / LARGE)))
    stands = _stand_out(mask, np.asarray(arr[crop], dtype=float), (0, 0))
    return [float((edge > strong).mean()), math.log1p(min(float(np.median(edge)) / (usual + 1e-9), 100.0)),
            abs(inside - around) / spread, solid, math.log1p(min(stands, 50.0)), agreement]


def _agreement_reduced(a, x, y, mask, off, b):
    """Threshold agreement of an object too large for the windows of the
    candidates, on the image reduced ``b`` times."""
    r = (chooser.RADII[-1] + 8) * b
    y0, x0 = max(y - r, 0) // b * b, max(x - r, 0) // b * b
    view = a[y0:y + r + 1, x0:x + r + 1]
    h, w = view.shape[0] // b, view.shape[1] // b
    full = np.zeros(view.shape, bool)
    ys, xs = np.nonzero(mask)
    ys, xs = ys + off[1] - y0, xs + off[0] - x0
    keep = (ys >= 0) & (xs >= 0) & (ys < view.shape[0]) & (xs < view.shape[1])
    full[ys[keep], xs[keep]] = True

    def reduce(v):
        return v[:h * b, :w * b].reshape(h, b, w, b).mean(axis=(1, 3))

    small, part = reduce(view), reduce(full.astype(float)) > 0.5
    cands = chooser.candidates(small, chooser.gradient(small), (x - x0) // b, (y - y0) // b)
    return max((chooser._overlap(c["mask"], c["off"], part, (0, 0)) for c in cands), default=0.0)


def noisy(stats) -> bool:
    return stats[1] / stats[2] > NOISY


def is_background(row) -> bool:
    global _model
    if _model is None:
        with open(os.path.join(os.path.dirname(__file__), "background.json"), encoding="utf-8") as h:
            _model = json.load(h)
    z = (np.asarray(row) - _model["mean"]) / _model["scale"]
    score = 1 / (1 + math.exp(-(float(z @ _model["weights"]) + _model["intercept"])))
    return score < _model["threshold"]
