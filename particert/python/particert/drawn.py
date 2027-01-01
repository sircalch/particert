"""Is the clicked thing a mark drawn on the image (scale bar, letters, label box)?

Marks added by the microscope or by an image editor have one flat tone at the
end of the grey range and a shape no particle has: a straight horizontal bar,
letters on a common line, or a box with text. Clear cases are refused; a lone
shape that only looks like a letter is marked. Set on published figures
(EMPS), see validation/results/drawn_click.txt."""

import numpy as np
from scipy import ndimage as ndi

from .masks import fill, grow

# Distance to the white (or black) end of the range, as a share of the range.
AT_END, FLAT, TIGHT = 0.12, 0.06, 0.15
LEVELS = (0.15, 0.06, 0.02)
STEP = 0.15  # least distance of the surroundings from the tone of the mark
BAR_LENGTH, BAR_SHAPE, STRAIGHT = 15, 4, 0.75
# Letters: at most this share of the image, this thin for their size, strokes
# this many times longer than wide, and this hollow (area / convex hull).
TEXT_SIZE, THIN, LONG, HOLLOW = 0.2, 0.45, 5.0, 0.8


def _bar(d, x, y):
    """Straight horizontal bar of flat tone through (x, y): "bar", "maybe" or None."""
    best = None
    for level in LEVELS:  # the strictest one cuts it from noise and letters that touch it
        got = _bar_at(d, x, y, level)
        if got == "bar":
            return got
        best = best or got
    return best


def _bar_at(d, x, y, level):
    at = d[y] < level
    if not at[x]:
        return None
    off = np.flatnonzero(~at)
    i = np.searchsorted(off, x)
    x0 = off[i - 1] + 1 if i else 0
    x1 = off[i] if i < len(off) else len(at)
    n = x1 - x0
    if n < max(BAR_LENGTH, 0.02 * d.shape[1]):
        return None
    reach = n // 2 + 1
    top = max(y - reach, 0)
    part = d[top:y + reach + 1, x0:x1] < level
    row = y - top
    shares, close, thick = [], [], -1
    for side in (part[row::-1], part[row:]):
        if side.all(axis=0).mean() > 0.5:  # runs to the border of the image, or is not thin
            return None
        v = np.argmin(np.vstack([side, np.zeros((1, n), bool)]), axis=0)
        usual = np.bincount(v).argmax()
        shares.append(float((v == usual).mean()))
        close.append(float((np.abs(v - usual) <= 1).mean()))
        thick += usual
    if float((d[y, x0:x1] < FLAT).mean()) < 0.8 or n < 2 * thick:
        return None
    if n >= BAR_SHAPE * thick and max(shares) >= STRAIGHT and min(shares) >= 0.5:
        return "bar"
    if min(shares) >= 0.85 or n >= 8 * thick and min(close) >= 0.95:
        return "maybe"  # short, or not quite level
    return None


def _solid(mask):
    from .manual import _solidity

    return _solidity(mask)


def _box(d, x, y):
    """Filled upright rectangle of flat tone with something written inside."""
    lab, _ = ndi.label(d < FLAT)
    k = lab[y, x]
    if not k:
        return False
    s = ndi.find_objects((lab == k).astype(np.int32))[0]
    part = lab[s] == k
    h, w = part.shape
    if min(h, w) < 10 or h * w > 0.1 * d.size:
        return False
    full = fill(part)
    holes = full & ~part
    return bool(full.mean() >= 0.95 and holes.mean() >= 0.02 and (d[s][holes] > 0.5).any())


def _stroke(part):
    """(looks like a thin stroke, its length in widths)."""
    r = float(ndi.distance_transform_edt(np.pad(part, 1)).max())
    return 2 * r - 1 <= max(THIN * max(part.shape), 2), part.sum() / (2 * r - 0.5) ** 2


def _core(d, part, level):
    """(the middle of the strokes is near the end of the range, and has one tone).
    Grain and shaded edges do not; blurred letters only meet the first."""
    depth = ndi.distance_transform_edt(np.pad(part, 1))[1:-1, 1:-1]
    core = d[depth >= min(2, depth.max())]
    near = float(np.median(core)) < 0.5 * level
    return near, near and float((np.abs(core - np.median(core)) < FLAT).mean()) >= 0.6


def _clean(d, s, part, level):
    """(share of the pixels two away from the shape that are already background,
    how far from the end of the range its middle goes, against its edge). Letters
    give 0.9-1 and 0-0.2; saturated particles, with shaded rims, 0.5-0.9 and 0.3-0.8."""
    pad = 4
    y0, x0 = max(s[0].start - pad, 0), max(s[1].start - pad, 0)
    view = d[y0:s[0].stop + pad, x0:s[1].stop + pad]
    full = np.zeros(view.shape, bool)
    full[s[0].start - y0:s[0].stop - y0, s[1].start - x0:s[1].stop - x0] = part
    out, depth = ndi.distance_transform_edt(~full), ndi.distance_transform_edt(full)
    ring = view[(out >= 2) & (out <= 3.2)]
    core = view[depth >= min(2, depth.max())]
    return float((ring > 1.5 * level).mean()) if ring.size else 0.0, float(np.percentile(core, 90)) / level


DRAWN = ("the point is on something drawn on the image (scale bar, letters or a label), not on a particle; if it is one, "
         "outline it with points")
MAYBE = "it looks like a letter or a bar drawn on the image; check that it is a particle"


def span(a):
    """(lowest and highest grey value, it has greys between them)."""
    low, high = float(a.min()), float(a.max())
    middle = (a > low + FLAT * (high - low)) & (a < high - FLAT * (high - low))
    return low, high, high > low and bool(middle.mean() >= 0.05)


def kind(a, x, y, ends=None):
    """"bar", "text", "box", "maybe" (looks like a lone letter) or None.
    ``ends``: span(a), if known."""
    low, high, greys = ends or span(a)
    h, w = a.shape
    # Already black and white: every object has one flat tone.
    if not greys or not (0 <= x < w and 0 <= y < h):
        return None
    found = None
    for end in (high, low):
        near = np.s_[max(y - 1, 0):y + 2, max(x - 1, 0):x + 2]
        if (np.abs(a[near] - end) / (high - low)).min() > AT_END:
            continue
        d = np.abs(a - end) / (high - low)
        i, j = np.unravel_index(np.argmin(d[near]), d[near].shape)
        cy, cx = i + near[0].start, j + near[1].start
        bar = _bar(d, cx, cy)
        if bar == "bar":
            return bar
        if _box(d, cx, cy):
            return "box"
        around = d[max(y - 40, 0):y + 41, max(x - 40, 0):x + 41]
        around = around[around > TIGHT]
        if around.size < 50 or np.median(around) < STEP:
            found = found or bar
            continue
        got = _letter(a, d, cx, cy, 0.5 * float(np.median(around)), (high + low) - end)
        if got == "text":
            return got
        found = found or bar or got
    return found


def _sharp(clean, tone):
    return clean >= 0.75 and tone <= 0.2 or clean >= 0.93 and tone <= 0.35


def _letter(a, d, x, y, level, other_end):
    h, w = d.shape
    lab, _ = ndi.label(d < level, np.ones((3, 3)))
    k = lab[y, x]
    if not k:
        return None
    places = ndi.find_objects(lab)
    s = places[k - 1]
    part = lab[s] == k
    ph, pw = part.shape
    if ph < 5 or ph > TEXT_SIZE * h or pw > 1.5 * TEXT_SIZE * w:
        return None
    thin, length = _stroke(part)
    near, flat = _core(d[s], part, level)
    if not thin or not near:
        return None
    solid = _solid(part)
    hollow = length >= LONG and solid < HOLLOW or length >= LONG / 2 and solid < 0.65
    # Others of the same line: same foot or same head, close by, also thin.
    mates, bent, sure = 0, hollow, False
    for n, q in enumerate(places, 1):
        if n == k or q is None:
            continue
        qh, qw = q[0].stop - q[0].start, q[1].stop - q[1].start
        big = max(ph, qh)
        if not 0.5 * ph <= qh <= 2 * ph or qw > 3 * big:
            continue
        gap = max(q[1].start - s[1].stop, s[1].start - q[1].stop)
        line = min(abs(q[0].stop - s[0].stop), abs(q[0].start - s[0].start),
                   abs(q[0].stop + q[0].start - s[0].stop - s[0].start) / 2)
        if gap > 1.6 * big or line > max(1, 0.08 * big) or gap < 0:
            continue
        other = lab[q] == n
        t, l = _stroke(other)
        near, one_tone = _core(d[q], other, level)
        if t and near and one_tone:
            mates += 1
            sure = sure or _sharp(*_clean(d, q, other, level))
            bent = bent or (l >= LONG and _solid(other) < HOLLOW)
    clean, tone = _clean(d, s, part, level)
    if mates and bent and (flat and _sharp(clean, tone) or sure and clean >= 0.8 and tone <= 0.9):
        return "text"  # a blurred letter counts when one beside it is sharp
    if not flat or not (hollow or mates and bent) or clean < 0.92 or tone > (0.55 if mates and bent else 0.35):
        return None
    # Alone, but inside a label box.
    ring = grow(np.pad(part, 4), 4) & ~grow(np.pad(part, 4), 2)
    ys, xs = np.nonzero(ring)
    ys, xs = ys + s[0].start - 4, xs + s[1].start - 4
    keep = (ys >= 0) & (xs >= 0) & (ys < h) & (xs < w)
    far = np.abs(a - other_end) / (abs(float(a.max()) - float(a.min())))
    ys, xs = ys[keep], xs[keep]
    if len(ys):
        i = int(np.argmin(far[ys, xs]))
        if far[ys[i], xs[i]] < FLAT and _box(far, xs[i], ys[i]):
            return "text"
    return "maybe"
