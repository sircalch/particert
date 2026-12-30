"""The clicked particle of a group of touching ones outlined together.

The group is divided in five ways (by its shape, by its brighter core, by the
seams and valleys of the grey level between particles, and by the grey level
itself). None is reliable alone, so a particle is taken out only when at least
two of them give the same rounded piece; otherwise the group is left as it is.
Chosen on annotated public images (validation/results/isolate_click.txt)."""

import math

import numpy as np
from scipy import ndimage as ndi

WAYS = ("shape", "core", "seam", "valley", "grey")
SADDLE = 0.88  # two summits are two particles if the pass between them is lower than this
SOLID, NOTCH = 0.90, 0.08  # what a single particle looks like; a cut leaves small corners
SAME = 0.85  # overlap of two ways that agree
WHOLE = 0.85  # a piece larger than this share of the group is the group
SIDE = 250  # longest side of the copy that is divided


def _relative(m, a):
    """Grey level: 0 around the group, 1 inside."""
    core = ndi.binary_erosion(m, iterations=2)
    ring = ndi.binary_dilation(m, iterations=4) & ~ndi.binary_dilation(m)
    inside = float(np.median(a[core if core.any() else m]))
    around = float(np.median(a[ring])) if ring.any() else float(a.min())
    step = inside - around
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
    labs = [ndi.label(f > t)[0] for t in levels]
    taken = []
    for q in [p] + [tuple(int(c) for c in q) for q in peaks]:
        for t in taken:
            saddle = 0.0
            for level, lab in zip(levels, labs):
                if not lab[q] or lab[q] != lab[t]:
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
            near = ndi.maximum_filter(lab, 3)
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
    return ndi.binary_fill_holes(part)


def isolate(main, a, off, x, y):
    """Mask (same frame as ``main``) of the particle at (x, y) of the image
    ``a``, cut from the group ``main`` placed at ``off``; None if unsure."""
    from .manual import _second_notch, _solidity

    b = max(1, math.ceil(max(main.shape) / SIDE))
    n = 6 * b
    h, w = (math.ceil((s + 2 * n) / b) * b for s in main.shape)
    full = np.zeros((h, w), bool)
    full[n:n + main.shape[0], n:n + main.shape[1]] = main
    iy = np.clip(np.arange(h) + off[1] - n, 0, a.shape[0] - 1)
    ix = np.clip(np.arange(w) + off[0] - n, 0, a.shape[1] - 1)

    def reduce(v):
        return v.reshape(h // b, b, w // b, b).mean(axis=(1, 3))

    m, view = reduce(full.astype(float)) > 0.5, reduce(a[np.ix_(iy, ix)].astype(float))
    click = ((y - off[1] + n) // b, (x - off[0] + n) // b)
    if not (0 <= click[0] < m.shape[0] and 0 <= click[1] < m.shape[1]) or not m[click]:
        return None
    size = 2 * math.sqrt(m.sum() / math.pi)
    v = _relative(m, view)
    pieces = []
    for way in WAYS:
        part = _piece(way, m, v, size, click)
        if part is not None and 0 < part.sum() < WHOLE * m.sum() and part[click] and _second_notch(part) <= NOTCH:
            solid = _solidity(part)
            if solid >= SOLID:
                pieces.append((solid, part))

    def overlap(p, q):
        return (p & q).sum() / (p | q).sum()

    votes = [sum(overlap(p, q) >= SAME for _, q in pieces) for _, p in pieces]
    if not votes or max(votes) < 2:
        return None
    best = pieces[max(range(len(pieces)), key=lambda i: (votes[i], pieces[i][0]))][1]
    if b > 1:
        # Every pixel of the group goes with the nearest point of the reduced copy.
        jy, jx = ndi.distance_transform_edt(~m, return_distances=False, return_indices=True)
        best = np.kron(best[jy, jx], np.ones((b, b), bool)) & full
        best = ndi.binary_fill_holes(ndi.median_filter(best, 2 * b + 1) & full)
    return (best & full)[n:n + main.shape[0], n:n + main.shape[1]]
