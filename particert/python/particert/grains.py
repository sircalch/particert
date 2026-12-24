"""Grains that touch each other with no background (ceramics, films, metals).

There is no background to find an edge against, so grains are separated along
their boundaries: a watershed on the grey gradient plus the dark grooves
between grains. One click per grain. Parameters were chosen on 8 SEM images of
perovskite films and checked on others
(validation/results/manual_benchmark.txt); outlines must be looked at.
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


def _second_opinion(a: np.ndarray, key: str):
    """Cellpose label image at a fixed grain-like size, or None without Cellpose.
    Where it agrees with the watershed (IoU >= AGREE), 93 % of grains were right
    in validation; where not, 51 %."""
    import importlib.util

    if importlib.util.find_spec("cellpose") is None:
        return None
    with _LOCK:
        if ("cp", key) not in _CACHE:
            from .cellpose_click import MODEL
            from .cellpose_seg import _model

            lab = _model(MODEL).eval(a.astype(np.float32), diameter=40, channels=[0, 0],
                                     flow_threshold=0.8, cellprob_threshold=-2)[0]
            _CACHE[("cp", key)] = np.asarray(lab)
        return _CACHE[("cp", key)]


def measure_grains(image, points, pixel_size_nm=None, *, pixel_size_u=M.DEFAULT_PIXEL_U, second=True, **_) -> dict:
    """Equivalent diameter of the clicked grains."""
    from scipy import ndimage as ndi

    arr, px, name, sha, from_file = M._open(image, pixel_size_nm)
    if not points:
        raise ValueError("no points to measure")
    raw = np.asarray(arr, dtype=np.float64)
    a = M._smooth(raw)
    d = np.abs(np.diff(raw, axis=1))
    noise = float(1.4826 * np.median(d) / math.sqrt(2)) if d.size else 0.0
    lab = labels(raw, sha)
    other = _second_opinion(raw, sha) if second else None
    boxes = ndi.find_objects(lab)
    meas, warnings, left_out, seen = [], [], [], {}
    for p in points:
        x, y = int(round(float(p[0]))), int(round(float(p[1])))
        if not (0 <= y < lab.shape[0] and 0 <= x < lab.shape[1]):
            left_out.append({"point": [x, y], "reason": "point outside the image"})
            continue
        k = int(lab[y, x])
        if k in seen:
            warnings.append(f"point ({x}, {y}): same object as number {seen[k]}; counted once")
            continue
        rows, cols = boxes[k - 1]
        if rows.start <= 0 or cols.start <= 0 or rows.stop >= lab.shape[0] or cols.stop >= lab.shape[1]:
            left_out.append({"point": [x, y], "reason": M.CUT})
            warnings.append(f"point ({x}, {y}): {M.CUT}; left out")
            continue
        r0, c0 = rows.start - 1, cols.start - 1
        mask = ndi.binary_fill_holes(lab[r0:rows.stop + 1, c0:cols.stop + 1] == k)
        m = M._measure_mask(mask, ndi.binary_dilation(mask), ndi.binary_erosion(mask), (c0, r0),
                            a, noise, px, pixel_size_u, False, [x, y])
        m["check"] = False  # grains are often not convex, so no notch test
        m["shape"] = "grain"
        if other is not None:
            k2 = int(other[y, x])
            whole = lab == k
            twin = other == k2 if k2 else np.zeros(lab.shape, dtype=bool)
            if (whole & twin).sum() < AGREE * (whole | twin).sum():
                m["check"] = True
                warnings.append(f"object {len(meas) + 1}: two methods disagree on this grain; check its outline")
        seen[k] = len(meas) + 1
        meas.append(m)
    if not meas:
        raise ValueError("no whole grain under the points (grains cut by the image edge are not measured)")
    warnings.append("grain mode: boundaries are estimated and about 1 grain in 3 was wrong in validation; "
                    "look at every outline and redo the bad ones with points (polygon). Not for particles on a background")
    mean = float(np.mean([m["value_nm"] for m in meas]))
    extra_term = ("segmentation", "B", U_MODEL * mean, "boundary estimation between touching grains", math.inf)
    cert = M._certificate(meas, warnings, len(points), what="equivalent diameter", px=px, name=name, sha=sha,
                          edge_level=0.5, pixel_size_u=pixel_size_u, from_file=from_file,
                          extra={"mode": "areas", "segmenter": "grains", "shapes": M._shape_means(meas),
                                 "left_out": left_out},
                          rep_basis="pixel counting along the outline", rep_type="B", extra_terms=[extra_term])
    # Estimated boundaries are never certified, whatever the number of grains.
    cert["result"]["certified"] = False
    cert["result"]["statement"] = "not certified: grain boundaries are estimated"
    return cert
