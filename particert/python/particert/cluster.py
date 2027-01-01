"""The clicked particle of a group of touching ones outlined together.

The group is divided in five ways (by its shape, by its brighter core, by the
seams and valleys of the grey level between particles, and by the grey level
itself), first whole and then in smaller and smaller windows around the click,
because the particle can be much smaller than the group. No way is reliable
alone, so a particle is taken out only when at least two of them give the same
rounded piece; otherwise the group is left as it is.
Chosen on annotated public images (validation/results/isolate_click.txt)."""

import math

import numpy as np
from scipy import ndimage as ndi

from .masks import fill, grow, highest_near, shrink

WAYS = ("shape", "core", "seam", "valley", "grey")
SADDLE = 0.88  # two summits are two particles if the pass between them is lower than this
# What a single particle looks like; a cut leaves small corners. Pixels alone
# lower the solidity of a small piece, so it may be this much lower over its diameter.
SOLID, PIXELS, NOTCH = 0.90, 0.5, 0.08
SCALES = (1.0, 0.6, 0.36, 0.22, 0.13, 0.08)  # size looked for, as a share of the group
SMALLEST = 12  # not looked for below this size, px
SMALL_PIECE = 0.6  # a piece smaller than this share of the size looked for is a fragment
SAME = 0.80  # overlap of two ways that agree
WHOLE = 0.85  # a piece larger than this share of the group is the group
REST = 0.55  # the rest is another particle if a disc of this share of the piece's radius fits in it
LEAST = 10  # smallest piece taken out, px across
NOISY = 0.12  # noise over contrast from which smaller windows only find grain ...
SAME_NOISY = 0.85  # ... and the ways must agree more, without the allowance for pixels
LINE = 0.05  # step of the grey level that counts as a line between two particles
SIDE = 250  # longest side of the copy that is divided


def _background(m, a):
    """Grey level around the whole group."""
    ring = grow(m, 4) & ~grow(m)
    return float(np.median(a[ring])) if ring.any() else float(a.min())


def _relative(m, a, around):
    """Grey level: 0 around the group, 1 inside."""
    core = shrink(m, 2)
    step = float(np.median(a[core if core.any() else m])) - around
    return (a - around) / (step if abs(step) > 1e-9 else 1e-9)


def _relief(way, m, v, size):
    """A surface with one summit per particle."""
    def depth(part):
        return ndi.gaussian_filter(ndi.distance_transform_edt(part), 0.02 * size) * m

    if way == "shape":
        return depth(m)
    if way == "core":
        return depth(m & (ndi.gaussian_filter(v, max(0.7, 0.015 * size)) > 0.55))
    s = max(1.0, 0.03 * size)
    if way == "grey":
        return ndi.gaussian_filter(v, s) * m
    if way == "seam":
        g = ndi.gaussian_filter(v, max(1.0, 0.02 * size))
        gap = ndi.grey_closing(g, size=max(5, int(0.25 * size) | 1)) - g > 0.12
    else:
        yy, xy, xx = (ndi.gaussian_filter(v, s, order=o) for o in ((2, 0), (1, 1), (0, 2)))
        gap = ((yy + xx) / 2 + np.sqrt(((yy - xx) / 2) ** 2 + xy ** 2)) * s * s > 0.02
    gap &= m
    lab, k = ndi.label(gap, np.ones((3, 3)))
    if k:
        gap &= (np.bincount(lab.ravel()) >= 0.15 * size)[lab]
    return depth(m & ~gap)


def _climb(f, p):
    while True:
        y0, x0 = max(0, p[0] - 2), max(0, p[1] - 2)
        near = f[y0:p[0] + 3, x0:p[1] + 3]
        if near.max() <= f[p]:
            return p
        i = np.unravel_index(int(near.argmax()), near.shape)
        p = (y0 + int(i[0]), x0 + int(i[1]))


def _summits(f, m, p):
    """The clicked summit first, then those with a real pass to all others."""
    peaks = np.argwhere((ndi.maximum_filter(f, size=5) == f) & (f > 0.25 * f[p]) & m)
    peaks = peaks[np.argsort(-f[tuple(peaks.T)], kind="stable")]
    levels = np.linspace(0.05, 1, 60) * f.max()
    labs = {}

    def connected(i):
        if i not in labs:
            labs[i] = ndi.label(f > levels[i])[0]
        return labs[i]

    taken = []
    for q in [p] + [tuple(int(c) for c in q) for q in peaks]:
        for t in taken:
            saddle = 0.0
            for i, level in enumerate(levels):
                if not (f[q] > level and f[t] > level) or q != t and connected(i)[q] != connected(i)[t]:
                    break
                saddle = level
            if saddle >= SADDLE * min(f[q], f[t]):
                break
        else:
            taken.append(q)
            if len(taken) > 60:
                break
    return taken


def _flood(f, m, seeds):
    """Each summit takes the slopes that lead down from it."""
    lab = np.zeros(f.shape, np.int32)
    for i, q in enumerate(seeds, 1):
        lab[q] = i
    for t in np.linspace(float(f.max()), 0, 40):
        open_ = m & (f >= t)
        while True:
            near = highest_near(lab)
            new = open_ & (lab == 0) & (near > 0)
            if not new.any():
                break
            lab[new] = near[new]
    return lab


def _piece(way, m, v, size, click):
    f = _relief(way, m, v, size)
    p = _climb(f, click)
    if f[p] <= 0:
        return None
    seeds = _summits(f, m, p)
    if len(seeds) < 2:
        return None
    part = (_flood(f, m, seeds) == 1) & m
    lab, k = ndi.label(ndi.binary_opening(part, iterations=max(1, int(0.02 * size))))
    if k:
        part = lab == (lab[p] or 1 + int(np.argmax(np.bincount(lab.ravel())[1:])))
    return fill(part)


def _window(main, a, off, cx, cy, reach):
    """The group and the image around the click, reduced to SIDE at most:
    (group, grey level, click, reduction, corner in ``main``)."""
    h, w = main.shape
    y0, y1, x0, x1 = 0, h, 0, w
    if reach:
        y0, y1, x0, x1 = max(0, cy - reach), min(h, cy + reach + 1), max(0, cx - reach), min(w, cx + reach + 1)
    b = max(1, math.ceil(max(y1 - y0, x1 - x0) / SIDE))
    n = 6 * b
    tall, wide = (math.ceil((s + 2 * n) / b) * b for s in (y1 - y0, x1 - x0))
    full = np.zeros((tall, wide), bool)
    full[n:n + y1 - y0, n:n + x1 - x0] = main[y0:y1, x0:x1]
    iy = np.clip(np.arange(tall) + off[1] + y0 - n, 0, a.shape[0] - 1)
    ix = np.clip(np.arange(wide) + off[0] + x0 - n, 0, a.shape[1] - 1)

    def reduce(v):
        return v.reshape(tall // b, b, wide // b, b).mean(axis=(1, 3))

    m, view = reduce(full.astype(float)) > 0.5, reduce(a[np.ix_(iy, ix)].astype(float))
    click = ((cy - y0 + n) // b, (cx - x0 + n) // b)
    if not m[click]:
        return None
    lab, _ = ndi.label(m)
    # Sides where the window cuts the group, as rows and columns of the copy.
    sides = [s for s, cut in (((n // b, slice(None)), y0 > 0), (((n + y1 - y0 - 1) // b, slice(None)), y1 < h),
                              ((slice(None), n // b), x0 > 0), ((slice(None), (n + x1 - x0 - 1) // b), x1 < w)) if cut]
    return lab == lab[click], view, click, b, (y0 - n, x0 - n), sides


def _overlap(p, q):
    """Overlap of two (mask, row, column) pieces."""
    (p, py, px), (q, qy, qx) = p, q
    y0, x0 = max(py, qy), max(px, qx)
    y1, x1 = min(py + p.shape[0], qy + q.shape[0]), min(px + p.shape[1], qx + q.shape[1])
    if y1 <= y0 or x1 <= x0:
        return 0.0
    both = int((p[y0 - py:y1 - py, x0 - px:x1 - px] & q[y0 - qy:y1 - qy, x0 - qx:x1 - qx]).sum())
    return both / (int(p.sum()) + int(q.sum()) - both)


def _noise(main, a, off):
    """Pixel noise inside the group over its contrast with the background."""
    view = a[off[1]:off[1] + main.shape[0], off[0]:off[0] + main.shape[1]].astype(float)
    steps = np.diff(view, axis=1)[main[:, 1:] & main[:, :-1]]
    if not steps.size:
        return 0.0
    noise = 1.4826 * float(np.median(np.abs(steps - np.median(steps)))) / math.sqrt(2)
    around = _background(np.pad(main, 6), np.pad(view, 6, mode="edge"))
    return noise / max(abs(float(np.median(view[main])) - around), 1e-9)


def _bounded(main, a, off, piece):
    """True if something separates the piece from the rest: a neck narrower than
    the neighbour, or a line of another grey level. The centre of a star has
    neither, and what is left around it is too thin to be another particle."""
    ys, xs = np.nonzero(main)
    box = (slice(ys.min(), ys.max() + 1), slice(xs.min(), xs.max() + 1))
    view = np.pad(a[off[1]:off[1] + main.shape[0], off[0]:off[0] + main.shape[1]][box], 6, mode="edge")
    main, piece = np.pad(main[box], 6), np.pad(piece[box], 6)
    radius = math.sqrt(piece.sum() / math.pi)
    away = ndi.distance_transform_edt(~piece)
    rest = main & (away > 2)
    depth = ndi.distance_transform_edt(rest)
    if depth.max() < REST * radius:
        return False
    around = _background(main, view)
    half = max(1, round(0.08 * radius)) + 1  # of the band where a line is looked for
    band = main & (away <= half) & (ndi.distance_transform_edt(piece) <= half)
    lab, k = ndi.label(main & (away > 1))
    for i in range(1, k + 1):
        other = lab == i
        if other.sum() < 0.05 * piece.sum():
            continue
        contact = other & (away <= 2.5)
        if contact.sum() / 1.5 < 2 * ndi.distance_transform_edt(other).max():
            return True
        near = ndi.distance_transform_edt(~contact)
        line = band & (near <= half + 1)
        faces = (piece | other) & ~line & (near <= 0.5 * radius + half + 1)
        if line.any() and faces.any():
            level = float(np.median(view[faces]))
            if (level - float(np.median(view[line]))) / (level - around or 1e-9) > LINE:
                return True
    return False


def isolate(main, a, off, x, y):
    """Mask (same frame as ``main``) of the particle at (x, y) of the image
    ``a``, cut from the group ``main`` placed at ``off``; None if unsure."""
    from .manual import _second_notch, _solidity

    cx, cy = x - off[0], y - off[1]
    if not (0 <= cy < main.shape[0] and 0 <= cx < main.shape[1]) or not main[cy, cx]:
        return None
    area = int(main.sum())
    group = 2 * math.sqrt(area / math.pi)
    around = None
    pieces = []  # (way, (mask, row, column) in the full image)
    noisy = _noise(main, a, off) >= NOISY
    alike, spare = (SAME_NOISY, 0.0) if noisy else (SAME, PIXELS)
    for scale in SCALES[:1] if noisy else SCALES:
        size = scale * group
        if scale < 1 and size < SMALLEST:
            break
        got = _window(main, a, off, cx, cy, None if scale == 1 else int(1.6 * size))
        if got is None:
            continue
        m, view, click, b, (y0, x0), sides = got
        if around is None:  # from the whole group: in a window its neighbours would count as background
            around = _background(m, view)
        v = _relative(m, view, around)
        for way in WAYS:
            part = _piece(way, m, v, 2 * math.sqrt(m.sum() / math.pi) if scale == 1 else size / b, click)
            if part is None or not part[click] or any(part[s].any() for s in sides):
                continue
            width = 2 * math.sqrt(part.sum() / math.pi)
            if width * b < SMALL_PIECE * size and scale < 1:
                continue
            if _solidity(part) + spare / width < SOLID or _second_notch(part) > NOTCH:
                continue
            if b > 1:
                # Every pixel of the group goes with the nearest point of the reduced copy.
                jy, jx = ndi.distance_transform_edt(~m, return_distances=False, return_indices=True)
                near = grow(part, 2)
                part = np.kron(part[jy, jx] & near, np.ones((b, b), bool))
                part = ndi.median_filter(part, 2 * b + 1)
            ys, xs = np.nonzero(part)
            ys, xs = ys + y0, xs + x0
            keep = (ys >= 0) & (xs >= 0) & (ys < main.shape[0]) & (xs < main.shape[1])
            ys, xs = ys[keep], xs[keep]
            if not ys.size:
                continue
            top, left = int(ys.min()), int(xs.min())
            piece = np.zeros((int(ys.max()) - top + 1, int(xs.max()) - left + 1), bool)
            piece[ys - top, xs - left] = True
            piece = fill(piece & main[top:top + piece.shape[0], left:left + piece.shape[1]])
            if math.pi / 4 * LEAST ** 2 <= piece.sum() < WHOLE * area:
                pieces.append((way, (piece, top, left)))
    best, rank = None, None
    for _, piece in pieces:
        same = [(way, share) for way, share in ((way, _overlap(piece, other)) for way, other in pieces) if share >= alike]
        # The one closest to the rest; close agreement counts much more than loose.
        score = sum(share ** 8 for _, share in same)
        if len({way for way, _ in same}) >= 2 and (rank is None or score > rank):
            best, rank = piece, score
    if best is None:
        return None
    piece, top, left = best
    out = np.zeros(main.shape, bool)
    out[top:top + piece.shape[0], left:left + piece.shape[1]] = piece
    out &= main
    return out if _bounded(main, a, off, out) else None
