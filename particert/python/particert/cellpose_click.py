"""Manual areas with Cellpose: one click per particle, also inside clusters.

Cellpose (cyto3) labels the whole image once; each clicked point takes the
particle it falls in. Points Cellpose leaves empty are measured by the classic
method. Against expert masks on held-out images the combination was within
1.6-9 % in the median diameter (validation/results/manual_benchmark.txt).
Requires ``pip install particert[cellpose]``.
"""

from __future__ import annotations

import math
import threading

import numpy as np

from . import manual as M

MODEL = "cyto3"
MAX_SIDE = 1200  # larger images are averaged down before Cellpose, for speed
# Model uncertainty of the segmentation, relative: sqrt(A^2 + (B*D)^2), where D
# is the median disagreement between Cellpose and the classic outline (capped).
# A and B were fitted so that expert means of 29 images lay inside mean +- U in
# 97 %; on 29 other images: nuclei 100 %, TiO2 90 %, SEM nanoparticles 78 %.
U_A, U_B, D_CAP = 0.065, 0.30, 0.5
_CACHE: dict = {}
_MODEL = []
_LOCK = threading.Lock()  # the page may ask twice while the first run is busy


def labels(a: np.ndarray, key: str) -> np.ndarray:
    """Cellpose label image of ``a`` (same size), cached by ``key``."""
    with _LOCK:
        if key not in _CACHE:
            out = _run(a)
            while len(_CACHE) >= 4:
                _CACHE.pop(next(iter(_CACHE)))
            _CACHE[key] = out
        return _CACHE[key]


def _run(a: np.ndarray) -> np.ndarray:
    from .cellpose_seg import _model

    if not _MODEL:
        _MODEL.append(_model(MODEL))
    s = max(1, math.ceil(max(a.shape) / MAX_SIDE))
    h, w = a.shape[0] // s, a.shape[1] // s
    small = a[:h * s, :w * s].reshape(h, s, w, s).mean(axis=(1, 3))
    lab = _MODEL[0].eval(small.astype(np.float32), diameter=None, channels=[0, 0])[0]
    out = np.zeros(a.shape, dtype=np.int32)
    out[:h * s, :w * s] = np.kron(lab, np.ones((s, s), dtype=np.int32))
    return out


def _inside(poly, x, y) -> bool:
    hit = False
    for (x0, y0), (x1, y1) in zip(poly, poly[1:] + poly[:1]):
        if (y0 > y) != (y1 > y) and x < x0 + (y - y0) * (x1 - x0) / (y1 - y0):
            hit = not hit
    return hit


def measure_areas_cellpose(image, points, pixel_size_nm=None, *, shape="auto",
                           pixel_size_u=M.DEFAULT_PIXEL_U, label_image=None) -> dict:
    """As :func:`particert.manual.measure_areas`, separating particles with
    Cellpose. ``label_image`` replaces the Cellpose run (for tests)."""
    from scipy import ndimage as ndi

    arr, px, name, sha, from_file = M._open(image, pixel_size_nm)
    if not points:
        raise ValueError("no points to measure")
    raw = np.asarray(arr, dtype=np.float64)
    a = M._smooth(raw)
    d = np.abs(np.diff(raw, axis=1))
    noise = float(1.4826 * np.median(d) / math.sqrt(2)) if d.size else 0.0
    lab = np.asarray(label_image) if label_image is not None else labels(raw, sha)
    try:  # the classic outlines: fallback, and the second opinion for U
        classic = M.measure_areas(image, points, pixel_size_nm, shape=shape, pixel_size_u=pixel_size_u)
    except ValueError:
        classic = {"measurements": [], "left_out": []}

    boxes = ndi.find_objects(lab)
    meas, warnings, left_out, seen, disagreement = [], [], [], {}, []
    n_cp = 0
    for p in points:
        x, y = int(round(float(p[0]))), int(round(float(p[1])))
        if not (0 <= y < lab.shape[0] and 0 <= x < lab.shape[1]):
            left_out.append({"point": [x, y], "reason": "point outside the image"})
            continue
        other = next((m for m in classic["measurements"] if m["point"] == [x, y] or _inside(m["outline"], x, y)), None)
        k = int(lab[y, x])
        if k:
            if k in seen:
                warnings.append(f"point ({x}, {y}): same object as number {seen[k]}; counted once")
                continue
            rows, cols = boxes[k - 1]
            if rows.start <= 0 or cols.start <= 0 or rows.stop >= lab.shape[0] or cols.stop >= lab.shape[1]:
                left_out.append({"point": [x, y], "reason": M.CUT})
                warnings.append(f"point ({x}, {y}): {M.CUT}; left out")
                continue
            r0, c0 = max(rows.start - 2, 0), max(cols.start - 2, 0)
            mask = ndi.binary_fill_holes(lab[r0:rows.stop + 2, c0:cols.stop + 2] == k)
            small = ndi.binary_erosion(mask)
            m = M._measure_mask(mask, ndi.binary_dilation(mask), small if small.any() else mask, (c0, r0),
                                a, noise, px, pixel_size_u, False, [x, y])
            if m["check"]:
                warnings.append(f"object {len(meas) + 1}: {M.NOTCHES}")
            seen[k] = len(meas) + 1
            n_cp += 1
            disagreement.append(min(abs(other["value_nm"] / m["value_nm"] - 1), 1.0) if other else 1.0)
        elif other is not None and other not in meas:
            m = dict(other, px=other["value_nm"] / px)
            disagreement.append(1.0)
        else:
            if other is None:
                left_out.append({"point": [x, y], "reason": "no particle found at this point"})
                warnings.append(f"point ({x}, {y}): no particle found at this point; left out")
            continue
        meas.append(m)
    if not meas:
        raise ValueError("no object found under the points; click inside objects with a clear edge")
    dis = min(float(np.median(disagreement)), D_CAP)
    u_rel = math.hypot(U_A, U_B * dis)
    warnings.append(f"{n_cp} of {len(meas)} objects were outlined with Cellpose, {len(meas) - n_cp} with the classic method")
    if dis > 0.15:
        warnings.append(f"the two methods differ by {100 * dis:.0f} % in the typical object (usual in clusters): check the outlines")
    if n_cp < len(meas) / 2:
        warnings.append("Cellpose did not recognise most of the clicked objects: on such images (noisy HRTEM) the sizes "
                        "are unreliable and the stated uncertainty is too small; outline them with points (polygon)")
    mean = float(np.mean([m["value_nm"] for m in meas]))
    extra_term = ("segmentation", "B", u_rel * mean,
                  f"model {100 * U_A:.1f} % and {U_B:.2f} x disagreement with the classic outline", math.inf)
    shapes = M._shape_means(meas)
    return M._certificate(meas, warnings, len(points), what="equivalent diameter", px=px, name=name, sha=sha,
                          edge_level=0.5, pixel_size_u=pixel_size_u, from_file=from_file,
                          extra={"mode": "areas", "segmenter": "cellpose", "shapes": shapes, "left_out": left_out},
                          rep_basis="pixel counting along the outline", rep_type="B", extra_terms=[extra_term])
