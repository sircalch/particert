"""Panels of a composite figure (several micrographs in one image, as in
journal figures): found by recursive cuts along uniform gutters (rows or
columns of nearly constant grey value that span the whole block).

``find_panels(a)`` returns rectangles [x0, y0, x1, y1) (end exclusive) in
reading order; a single rectangle (the trimmed image) when the image is
not a composite.
"""

from __future__ import annotations

import numpy as np

# A row/column is a gutter when its grey-value spread is below this fraction
# of the image's range.
GUTTER_TOL = 0.04
# Gutters must be at least this many pixels wide to separate panels.
MIN_GUTTER = 3
# Panels must be at least this fraction of the figure along both axes.
MIN_PANEL = 0.15


def _uniform(a: np.ndarray, axis: int, tol: float) -> np.ndarray:
    """Per row (axis=1) or column (axis=0): spread below tol."""
    return (a.max(axis=axis) - a.min(axis=axis)) <= tol


def _runs(flags: np.ndarray):
    """(start, end) of runs of False (content) in a boolean array."""
    out, start = [], None
    for i, f in enumerate(flags):
        if not f and start is None:
            start = i
        elif f and start is not None:
            out.append((start, i))
            start = None
    if start is not None:
        out.append((start, len(flags)))
    return out


def _split(a, x0, y0, x1, y1, tol, min_w, min_h, depth, out):
    blk = a[y0:y1, x0:x1]
    rows = _uniform(blk, 1, tol)
    cols = _uniform(blk, 0, tol)
    # Trim uniform margins.
    r_idx, c_idx = np.flatnonzero(~rows), np.flatnonzero(~cols)
    if r_idx.size == 0 or c_idx.size == 0:
        return
    y0, y1 = y0 + r_idx[0], y0 + r_idx[-1] + 1
    x0, x1 = x0 + c_idx[0], x0 + c_idx[-1] + 1
    blk = a[y0:y1, x0:x1]
    if depth > 0:
        for axis in (1, 0):  # first try horizontal gutters (rows), then columns
            flags = _uniform(blk, axis, tol)
            # Gutters narrower than MIN_GUTTER do not split.
            runs = _runs(flags)
            merged = []
            for s, e in runs:
                if merged and s - merged[-1][1] < MIN_GUTTER:
                    merged[-1] = (merged[-1][0], e)
                else:
                    merged.append((s, e))
            min_len = min_h if axis == 1 else min_w
            pieces = [(s, e) for s, e in merged if e - s >= min_len]
            if len(pieces) >= 2:
                for s, e in pieces:
                    if axis == 1:
                        _split(a, x0, y0 + s, x1, y0 + e, tol, min_w, min_h, depth - 1, out)
                    else:
                        _split(a, x0 + s, y0, x0 + e, y1, tol, min_w, min_h, depth - 1, out)
                return
    out.append([int(x0), int(y0), int(x1), int(y1)])


def find_panels(a: np.ndarray, depth: int = 4) -> list[list[int]]:
    a = np.asarray(a, dtype=np.float32)
    h, w = a.shape
    rng = float(a.max() - a.min())
    if rng <= 0:
        return [[0, 0, w, h]]
    out: list[list[int]] = []
    _split(a, 0, 0, w, h, GUTTER_TOL * rng, max(16, int(MIN_PANEL * w)), max(16, int(MIN_PANEL * h)), depth, out)
    if not out:
        return [[0, 0, w, h]]
    # Reading order: by row band, then left to right.
    out.sort(key=lambda r: (round(r[1] / max(1, h * MIN_PANEL)), r[0]))
    return out
