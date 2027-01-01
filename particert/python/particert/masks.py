"""The mask operations of scipy.ndimage used most, faster on large windows.

Same results as ``binary_dilation``, ``binary_erosion``, ``binary_fill_holes``
(cross-shaped neighbourhood, nothing outside the array) and ``maximum_filter``
of 3 x 3 (tests/test_once.py).
"""

from __future__ import annotations

import numpy as np


def grow(mask, n=1):
    """``mask`` and the pixels within ``n`` steps of it."""
    if n > 8:  # scipy only visits the front
        from scipy import ndimage as ndi

        return ndi.binary_dilation(mask, iterations=n)
    for _ in range(n):
        out = mask.copy()
        out[1:] |= mask[:-1]
        out[:-1] |= mask[1:]
        out[:, 1:] |= mask[:, :-1]
        out[:, :-1] |= mask[:, 1:]
        mask = out
    return mask


def shrink(mask, n=1):
    """``mask`` without the pixels within ``n`` steps of its edge."""
    for _ in range(n):
        out = np.zeros_like(mask)
        if min(mask.shape) > 2:
            inner = mask[1:-1, 1:-1] & mask[:-2, 1:-1]
            inner &= mask[2:, 1:-1]
            inner &= mask[1:-1, :-2]
            inner &= mask[1:-1, 2:]
            out[1:-1, 1:-1] = inner
        mask = out
    return mask


def fill(mask):
    """``mask`` with its holes filled."""
    from scipy import ndimage as ndi

    lab, k = ndi.label(~mask)
    outside = np.zeros(k + 1, dtype=bool)
    for side in (lab[0], lab[-1], lab[:, 0], lab[:, -1]):
        outside[side] = True
    outside[0] = False
    return ~outside[lab]


def highest_near(a):
    """Highest value of the 3 x 3 pixels around each one."""
    rows = a.copy()
    np.maximum(rows[1:], a[:-1], out=rows[1:])
    np.maximum(rows[:-1], a[1:], out=rows[:-1])
    out = rows.copy()
    np.maximum(out[:, 1:], rows[:, :-1], out=out[:, 1:])
    np.maximum(out[:, :-1], rows[:, 1:], out=out[:, :-1])
    return out
