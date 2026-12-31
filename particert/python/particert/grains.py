"""Grains that touch each other with no background (ceramics, films, metals).

There is no background to find an edge against. One click per grain; three
estimates are made of the clicked grain (a watershed on the grey gradient plus
the dark grooves, and Cellpose at a fixed and at an automatic size) and the one
that agrees most with the other two is kept. A grain on which no two agree is
flagged. Without Cellpose only the watershed is used. Validated on three
materials (validation/results/manual_benchmark.txt); look at the outlines.
"""

from __future__ import annotations

import math
import threading

import numpy as np

from . import manual as M

MAX_SIDE = 1200
SIGMA, GROOVES, WEIGHT, DEPTH = 2.0, (1, 2), 1.5, 0.375
# Model uncertainty of the mean, relative (fitted on the 8 tuning images).
U_MODEL = 0.15
AGREE = 0.7
_CACHE: dict = {}
_LOCK = threading.Lock()


def labels(a: np.ndarray, key: str | None = None) -> np.ndarray:
    """Label image of the grains in ``a``; every pixel belongs to one grain."""
    with _LOCK:
        if key is None or key not in _CACHE:
            out = _run(np.asarray(a, dtype=np.float64))
            if key is None:
                return out
            while len(_CACHE) >= 4:
                _CACHE.pop(next(iter(_CACHE)))
            _CACHE[key] = out
        return _CACHE[key]


def _run(a: np.ndarray) -> np.ndarray:
    from scipy import ndimage as ndi
    from skimage import filters, measure, morphology, segmentation

    s = max(1, math.ceil(max(a.shape) / MAX_SIDE))
    h, w = a.shape[0] // s, a.shape[1] // s
    small = a[:h * s, :w * s].reshape(h, s, w, s).mean(axis=(1, 3))
    smooth = ndi.gaussian_filter(small, SIGMA)
    grad = filters.sobel(smooth)
    groove = filters.sato(smooth, sigmas=GROOVES, black_ridges=True)
    f = (grad / max(np.percentile(grad, 95), 1e-12)
         + WEIGHT * groove / max(np.percentile(groove, 95), 1e-12))
    lab = segmentation.watershed(f, measure.label(morphology.h_minima(f, DEPTH)))
    big = np.kron(lab, np.ones((s, s), dtype=np.int32)).astype(np.int32)
    return np.pad(big, ((0, a.shape[0] - h * s), (0, a.shape[1] - w * s)), mode="edge")


def _cellpose_labels(a: np.ndarray, key: str):
    """(label image at a fixed grain-like size, label image at Cellpose's own
    size), or None without Cellpose."""
    import importlib.util

    if importlib.util.find_spec("cellpose") is None:
        return None
    from . import cellpose_click as C

    with _LOCK:
        if ("cp", key) not in _CACHE:
            from .cellpose_seg import _model

            lab = _model(C.MODEL).eval(a.astype(np.float32), diameter=40, channels=[0, 0],
                                       flow_threshold=0.8, cellprob_threshold=-2)[0]
            _CACHE[("cp", key)] = np.asarray(lab)
        fixed = _CACHE[("cp", key)]
    return fixed, C.labels(a, key)


def _iou(p, q) -> float:
    return float((p & q).sum()) / max(int((p | q).sum()), 1)


def _candidates(lab, cp, a, x, y) -> list:
    """Full-size masks of the grain under (x, y), one per method that has one."""
    from scipy import ndimage as ndi

    from .cellpose_click import refine

    def filled(L, k):
        rows, cols = ndi.find_objects((L == k).astype(np.uint8))[0]
        out = np.zeros(L.shape, dtype=bool)
        out[rows, cols] = ndi.binary_fill_holes(L[rows, cols] == k)
        return out

    found = [filled(lab, int(lab[y, x]))]
    if cp is not None:
        fixed, own = cp
        if fixed[y, x]:
            found.append(filled(fixed, int(fixed[y, x])))
        if own[y, x]:
            sub, (c0, r0) = refine(a, own, int(own[y, x]), 0.5)
            out = np.zeros(lab.shape, dtype=bool)
            out[r0:r0 + sub.shape[0], c0:c0 + sub.shape[1]] = sub
            found.append(out)
    return found


def measure_grains(image, points, pixel_size_nm=None, *, pixel_size_u=M.DEFAULT_PIXEL_U, second=True, **_) -> dict:
    """Equivalent diameter of the clicked grains."""
    from scipy import ndimage as ndi

    arr, px, name, sha, from_file = M._open(image, pixel_size_nm)
    if not points:
        raise ValueError("no points to measure")
    strip, raw = M._without_strip(np.asarray(arr, dtype=np.float64))
    a = M._smooth(raw)
    d = np.abs(np.diff(raw, axis=1))
    noise = float(1.4826 * np.median(d) / math.sqrt(2)) if d.size else 0.0
    lab = labels(raw, sha)
    cp = _cellpose_labels(raw, sha) if second else None
    meas, warnings, left_out, taken = [], [], [], []
    for p in points:
        x, y = int(round(float(p[0]))), int(round(float(p[1])))
        if not (0 <= y < lab.shape[0] and 0 <= x < lab.shape[1]):
            left_out.append({"point": [x, y], "reason": "point outside the image"})
            continue
        if strip and strip[0] <= y < strip[1]:
            left_out.append({"point": [x, y], "reason": M.IN_STRIP})
            warnings.append(f"point ({x}, {y}): {M.IN_STRIP}; left out")
            continue
        found = _candidates(lab, cp, a, x, y)
        # the estimate closest to the others (a missing one agrees with nothing)
        agree = [sum(_iou(m, q) for j, q in enumerate(found) if j != i) for i, m in enumerate(found)]
        # an estimate that runs into the image edge gives way to one that does not
        inner = [i for i, m in enumerate(found) if not M._cut(m, (0, 0), lab.shape, strip)]
        best = max(inner or range(len(found)), key=agree.__getitem__)
        full = found[best]
        same = next((i for i, m in enumerate(taken) if _iou(full, m) > 0.5), None)
        if same is not None:
            warnings.append(f"point ({x}, {y}): same object as number {same + 1}; counted once")
            continue
        rows, cols = ndi.find_objects(full.astype(np.uint8))[0]
        if rows.start <= 0 or cols.start <= 0 or rows.stop >= lab.shape[0] or cols.stop >= lab.shape[1]:
            left_out.append({"point": [x, y], "reason": M.CUT})
            warnings.append(f"point ({x}, {y}): {M.CUT}; left out")
            continue
        if M._cut(full, (0, 0), lab.shape, strip):
            left_out.append({"point": [x, y], "reason": M.BY_STRIP})
            warnings.append(f"point ({x}, {y}): {M.BY_STRIP}; left out")
            continue
        r0, c0 = rows.start - 1, cols.start - 1
        mask = full[r0:rows.stop + 1, c0:cols.stop + 1]
        m = M._measure_mask(mask, ndi.binary_dilation(mask), ndi.binary_erosion(mask), (c0, r0),
                            a, noise, px, pixel_size_u, False, [x, y])
        m["shape"] = "grain"  # grains are often not convex, so no notch test
        m["check"] = cp is not None and max((_iou(full, q) for j, q in enumerate(found) if j != best),
                                            default=0.0) < AGREE
        if m["check"]:
            warnings.append(f"object {len(meas) + 1}: the methods disagree on this grain; check its outline")
        taken.append(full)
        meas.append(m)
    if not meas:
        raise ValueError("no whole grain under the points (grains cut by the image edge are not measured)")
    warnings.append("grain mode: boundaries are estimated and about 1 grain in 4 was wrong in validation; "
                    "look at every outline and redo the bad ones with points (polygon). Not for particles on a background")
    mean = float(np.mean([m["value_nm"] for m in meas]))
    extra_term = ("segmentation", "B", U_MODEL * mean, "boundary estimation between touching grains", math.inf)
    cert = M._certificate(meas, warnings, len(points), what="equivalent diameter", px=px, name=name, sha=sha,
                          edge_level=0.5, pixel_size_u=pixel_size_u, from_file=from_file,
                          extra={"mode": "areas", "segmenter": "grains", "shapes": M._shape_means(meas, pixel_size_u),
                                 "left_out": left_out},
                          rep_basis="pixel counting along the outline", rep_type="B", extra_terms=[extra_term])
    # Estimated boundaries are never certified, whatever the number of grains.
    cert["result"]["certified"] = False
    cert["result"]["statement"] = "not certified: grain boundaries are estimated"
    return cert
