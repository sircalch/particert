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


def above_noise(a, mask, off, places=600) -> float:
    """How far the contrast of ``mask`` (inside against the ring around it) is from
    what the same shape gives at random places of the image, in robust standard
    deviations. Grain in the support gives 0 to 4; a particle seen by eye, more."""
    ys, xs = np.nonzero(mask)
    r = math.sqrt(len(ys) / math.pi)
    b = max(1, int(r / 6))  # averaged down, so that the radius is at least 6 px
    grow = max(2, round(0.6 * r / b))
    pad = (grow + 1) * b
    y0, x0 = ys.min() + off[1] - pad, xs.min() + off[0] - pad
    shape = np.zeros([(int(np.ptp(v)) + 1 + 2 * pad + b - 1) // b * b for v in (ys, xs)])
    shape[ys - ys.min() + pad, xs - xs.min() + pad] = 1
    h, w = shape.shape[0] // b, shape.shape[1] // b

    def reduced(v):
        return v[:v.shape[0] // b * b, :v.shape[1] // b * b].reshape(v.shape[0] // b, b, -1, b).mean(axis=(1, 3))

    inside = reduced(shape) > 0.5
    ring = ndi.binary_dilation(inside, iterations=grow) & ~ndi.binary_dilation(inside)
    if not inside.any() or not ring.any():
        return 0.0
    small = reduced(a)
    here_y, here_x = round(y0 / b), round(x0 / b)
    if small.shape[0] < h or small.shape[1] < w:
        return math.inf  # as large as the image: nothing to compare with
    # Places where the shape and its ring do not touch the object itself.
    ys, xs = np.indices((small.shape[0] - h + 1, small.shape[1] - w + 1))
    free = (np.abs(ys - here_y) >= h - grow) | (np.abs(xs - here_x) >= w - grow)
    ys, xs = ys[free], xs[free]
    if len(ys) < places:
        return math.inf

    def contrast(y, x):
        """Without the part that lies outside the image."""
        cut = slice(max(-y, 0), small.shape[0] - y), slice(max(-x, 0), small.shape[1] - x)
        view = small[max(y, 0):y + h, max(x, 0):x + w]
        return view[inside[cut]].mean() - view[ring[cut]].mean()

    here = contrast(here_y, here_x)
    pick = np.random.default_rng(0).integers(len(ys), size=places)
    other = np.array([contrast(y, x) for y, x in zip(ys[pick], xs[pick])])
    usual = float(np.median(other))
    return float(abs(here - usual) / (1.4826 * np.median(np.abs(other - usual)) + 1e-9))


def grain_size(a) -> float:
    """Width in pixels of the grain of the image: the diameter at which its
    autocorrelation has fallen to a half (median of 25 windows of 64 px)."""
    n = 64
    if min(a.shape) < n:
        return 0.0
    yy, xx = np.indices((n, n)) - n // 2
    radius = np.rint(np.hypot(yy, xx)).astype(int)
    count = np.bincount(radius.ravel())
    widths = []
    for y in np.linspace(0, a.shape[0] - n, 5).astype(int):
        for x in np.linspace(0, a.shape[1] - n, 5).astype(int):
            w = a[y:y + n, x:x + n]
            w = w - ndi.gaussian_filter(w, 8)
            c = np.fft.fftshift(np.fft.ifft2(np.abs(np.fft.fft2(w)) ** 2).real)
            c = np.bincount(radius.ravel(), c.ravel()) / count
            if c[0] > 0:
                k = int(np.argmax(c < 0.5 * c[0]))
                widths.append(2 * (k - (0.5 * c[0] - c[k]) / (c[k - 1] - c[k])) if k else 2.0 * n)
    return float(np.median(widths)) if widths else 0.0


def above_surroundings(a, mask, off) -> float:
    """Contrast of ``mask`` against the ring around it, in robust standard
    deviations of the pixels of that ring. A speck of grain is made of the same
    values as its ring; a small particle on a crowded image is not."""
    pad = max(4, round(0.6 * math.sqrt(mask.sum() / math.pi))) + 2
    mask = np.pad(mask, pad)
    y0, x0 = off[1] - pad, off[0] - pad
    view = a[max(y0, 0):y0 + mask.shape[0], max(x0, 0):x0 + mask.shape[1]]
    mask = mask[max(-y0, 0):, max(-x0, 0):][:view.shape[0], :view.shape[1]]
    ring = view[ndi.binary_dilation(mask, iterations=pad - 1) & ~ndi.binary_dilation(mask, iterations=2)]
    if not mask.any() or not ring.size:
        return 0.0
    usual = float(np.median(ring))
    return float(abs(np.median(view[mask]) - usual) / (1.4826 * np.median(np.abs(ring - usual)) + 1e-9))


# On a noisy image an outline is grain, not an object, when its contrast is not
# clear of the noise or it is only a few grains wide, unless it is plainly unlike
# the pixels around it. Set on half of the nNPipe HRTEM images and on synthetic
# dots, checked on the other half (validation/results/grain_click.txt).
CLEAR, GRAINS, PLAIN = 5.0, 6.0, 4.0


def is_grain(a, mask, off, grain) -> bool:
    if above_surroundings(a, mask, off) >= PLAIN:
        return False
    return 2 * math.sqrt(mask.sum() / math.pi) < GRAINS * grain or above_noise(a, mask, off) < CLEAR


# One tone of particle: the spots of the other tone are at most this share as strong.
# Noise alone gives 0.99-1.03, HRTEM of dark particles 0.55-0.77, bright particles over 1 / 0.85.
ONE_TONE = 0.85
# Share of the image side from which an outline may be the support and not a particle.
WIDE = 0.4


def tone(a, inside=None) -> float:
    """Are the particles of the image light or dark? How far the lightest spots
    rise over the usual level, against how far the darkest fall below it, for
    spots of about 1, 2 and 4 % of the image side (geometric mean). Below 1:
    dark particles. ``inside``: only look there."""
    logs = []
    for share in (100, 50, 25):
        size = max(a.shape) / share
        b = max(1, int(size / 8))
        h, w = a.shape[0] // b, a.shape[1] // b

        def reduced(v):
            return v[:h * b, :w * b].reshape(h, b, w, b).mean(axis=(1, 3))

        small = reduced(a)
        spots = ndi.gaussian_filter(small, size / 3 / b) - ndi.gaussian_filter(small, size / b)
        if inside is not None:
            spots = spots[ndi.binary_erosion(reduced(inside.astype(float)) > 0.99, iterations=max(1, int(size / b)))]
        if spots.size < 500:
            return 1.0
        low, usual, high = np.percentile(spots, (0.5, 50, 99.5))
        if high <= usual or low >= usual:
            return 1.0
        logs.append(math.log((high - usual) / (usual - low)))
    return math.exp(float(np.mean(logs)))


def is_other_tone(a, mask, off, image_tone) -> bool:
    """On a noisy image whose particles are all dark (or all light), an outline of
    the opposite tone is a piece of background, unless it is plainly unlike the
    pixels around it; and a very wide one that holds such particles is the support."""
    wide = 2 * math.sqrt(mask.sum() / math.pi) > WIDE * min(a.shape)
    if wide:
        full = np.zeros(a.shape, dtype=bool)
        full[off[1]:off[1] + mask.shape[0], off[0]:off[0] + mask.shape[1]] = mask
        return not ONE_TONE < tone(a, full) < 1 / ONE_TONE
    if ONE_TONE < image_tone < 1 / ONE_TONE or above_surroundings(a, mask, off) >= PLAIN:
        return False
    pad = max(4, round(0.6 * math.sqrt(mask.sum() / math.pi))) + 2
    mask = np.pad(mask, pad)
    y0, x0 = off[1] - pad, off[0] - pad
    view = a[max(y0, 0):y0 + mask.shape[0], max(x0, 0):x0 + mask.shape[1]]
    mask = mask[max(-y0, 0):, max(-x0, 0):][:view.shape[0], :view.shape[1]]
    ring = ndi.binary_dilation(mask, iterations=pad - 1) & ~ndi.binary_dilation(mask)
    if not mask.any() or not ring.any():
        return False
    return (view[mask].mean() > view[ring].mean()) == (image_tone < 1)


def is_background(row) -> bool:
    global _model
    if _model is None:
        with open(os.path.join(os.path.dirname(__file__), "background.json"), encoding="utf-8") as h:
            _model = json.load(h)
    z = (np.asarray(row) - _model["mean"]) / _model["scale"]
    score = 1 / (1 + math.exp(-(float(z @ _model["weights"]) + _model["intercept"])))
    return score < _model["threshold"]
