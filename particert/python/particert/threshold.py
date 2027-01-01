"""Threshold and particle analysis, as ImageJ's Threshold + Analyze Particles.

Grey values are taken on a 0-255 scale between the darkest and brightest
pixel (as ImageJ's 8-bit conversion). The user picks the level, whether the
objects are the bright or the dark side, and which objects to keep.
"""

from __future__ import annotations

import math

import numpy as np

from . import manual as M

STEP = 5.0  # grey levels: how much another user might set the level apart
MAX_OBJECTS = 2000
# Speckle comes and goes when the image is smoothed a little: below this share of
# object pixels still on their side of the level, the objects are mostly noise.
# Set on 30 SEM images, checked on 30 others (validation/results/threshold_level.txt).
STEADY = 0.86


def to_8bit(a: np.ndarray) -> np.ndarray:
    lo, hi = float(a.min()), float(a.max())
    if not hi > lo:
        raise ValueError("the image has a single grey value: nothing to threshold")
    return (a - lo) * (255.0 / (hi - lo))


def auto_level(g: np.ndarray) -> float:
    """Otsu's level on the 0-255 image."""
    hist = np.bincount(np.clip(np.rint(g), 0, 255).astype(np.int64).ravel(), minlength=256).astype(float)
    w = np.cumsum(hist)
    m = np.cumsum(hist * np.arange(256))
    n, total = w[-1], m[-1]
    with np.errstate(divide="ignore", invalid="ignore"):
        between = (total * w - n * m) ** 2 / (w * (n - w))
    return float(np.nanargmax(np.where(np.isfinite(between), between, np.nan))) + 0.5


def _split(mask):
    """Cut touching convex objects apart (ImageJ: Binary > Watershed)."""
    from scipy import ndimage as ndi
    from skimage import morphology, segmentation

    dist = ndi.distance_transform_edt(mask)
    seeds = morphology.h_maxima(dist, 1.0) if dist.max() > 1 else mask
    markers = ndi.label(seeds, structure=np.ones((3, 3)))[0]
    lab = segmentation.watershed(-dist, markers, mask=mask, watershed_line=True)
    return lab > 0


def _objects(g, level, bright, min_area, max_area, min_circ, exclude_edges, fill_holes, split, strip=None, drawn=None):
    """(label image, numbers of the kept objects, their mask)."""
    from scipy import ndimage as ndi

    mask = g > level if bright else g <= level
    if strip:  # neither the strip nor its text is an object
        mask[strip[0]:strip[1]] = False
    if drawn is not None:
        mask &= ~drawn
    if fill_holes:
        mask = ndi.binary_fill_holes(mask)
    if split:
        mask = _split(mask)
    lab, n = ndi.label(mask, structure=None if split else np.ones((3, 3)))
    if not n:
        return lab, [], mask
    area = np.bincount(lab.ravel(), minlength=n + 1)
    boxes = ndi.find_objects(lab)
    keep = []
    for k in range(1, n + 1):
        if area[k] < min_area or (max_area and area[k] > max_area):
            continue
        rows, cols = boxes[k - 1]
        if exclude_edges and (rows.start <= 0 or cols.start <= 0 or rows.stop >= g.shape[0] or cols.stop >= g.shape[1]):
            continue
        if exclude_edges and strip and M._cut(lab[rows, cols] == k, (cols.start, rows.start), g.shape, strip):
            continue
        if min_circ > 0:
            m = np.pad(lab[rows, cols] == k, 1)
            if _circularity(m) < min_circ:
                continue
        keep.append(k)
    return lab, keep, mask


def _marks(raw, g, lab, keep, bright):
    """(mask of the scale bars, letters and labels among the objects, objects that may be one)."""
    from scipy import ndimage as ndi

    from .drawn import AT_END, FLAT, kind

    far = (255.0 - g if bright else g) / 255.0  # from the end of the scale
    boxes = ndi.find_objects(lab)
    drawn, maybe = [], set()
    for k in keep:
        part = lab[boxes[k - 1]] == k
        v = np.where(part, far[boxes[k - 1]], np.inf)
        if v.min() > AT_END or (v[part] < FLAT).mean() < 0.05:  # quick: most particles end here
            continue
        flat = np.argwhere(v <= v.min() + 0.01)
        y, x = flat[len(flat) // 2]
        got = kind(raw, int(x) + boxes[k - 1][1].start, int(y) + boxes[k - 1][0].start)
        if got == "maybe":
            maybe.add(k)
        elif got:
            drawn.append(k)
    return (ndi.binary_dilation(np.isin(lab, drawn), iterations=2) if drawn else None), len(drawn), maybe


def _circularity(m) -> float:
    """4 pi area / perimeter^2, at most 1."""
    from skimage import measure

    p = measure.perimeter(m)
    return min(1.0, 4 * math.pi * float(m.sum()) / (p * p)) if p > 0 else 1.0


def measure_threshold(image, pixel_size_nm=None, *, level=None, bright=None, min_area_px=20, max_area_px=0,
                      min_circularity=0.0, exclude_edges=True, fill_holes=True, watershed=False,
                      pixel_size_u=M.DEFAULT_PIXEL_U) -> dict:
    """Equivalent diameter of every object on one side of a grey level.

    ``level`` None: Otsu. ``bright`` None: the objects are the side that covers
    less of the image."""
    from scipy import ndimage as ndi

    arr, px, name, sha, from_file = M._open(image, pixel_size_nm)
    raw = np.asarray(arr, dtype=np.float64)
    g = to_8bit(raw)
    strip = M._strip(raw)
    seen = np.delete(g, np.s_[strip[0]:strip[1]], axis=0) if strip else g
    level = auto_level(seen) if level is None else float(level)
    if bright is None:
        bright = bool((seen > level).mean() <= 0.5)
    args = (bright, max(int(min_area_px), 4), int(max_area_px or 0), float(min_circularity), exclude_edges,
            fill_holes, watershed, strip)
    lab, keep, mask = _objects(g, level, *args)
    if not keep:
        raise ValueError("no object at this threshold: move the level or lower the smallest area")
    if len(keep) > MAX_OBJECTS:
        raise ValueError(f"{len(keep)} objects: raise the smallest area (or check bright/dark)")
    clean = M._without_strip(raw)[1]
    drawn, n_drawn, maybe = _marks(clean, g, lab, keep, bright)
    if n_drawn:
        args += (drawn,)
        lab, keep, mask = _objects(g, level, *args)
        if not keep:
            raise ValueError("only letters or a scale bar at this threshold: move the level")
        maybe = _marks(clean, g, lab, keep, bright)[2] if maybe else maybe
    a = M._smooth(clean)
    d = np.abs(np.diff(raw, axis=1))
    noise = float(1.4826 * np.median(d) / math.sqrt(2)) if d.size else 0.0
    boxes = ndi.find_objects(lab)
    meas, warnings = [], []
    for k in keep:
        rows, cols = boxes[k - 1]
        r0, c0 = max(rows.start - 2, 0), max(cols.start - 2, 0)
        m_ = lab[r0:rows.stop + 2, c0:cols.stop + 2] == k
        ys, xs = np.nonzero(m_)
        i = len(ys) // 2
        m = M._measure_mask(m_, ndi.binary_dilation(m_), ndi.binary_erosion(m_), (c0, r0), a, noise, px,
                            pixel_size_u, False, [int(xs[i]) + c0, int(ys[i]) + r0])
        m["check"] = k in maybe
        meas.append(m)
    if n_drawn:
        warnings.append(f"{n_drawn} scale bars, letters or labels drawn on the image were left out")
    if maybe:
        warnings.append(f"{len(maybe)} objects look like a letter or a bar drawn on the image; check that they are particles")
    mean = float(np.mean([m["value_nm"] for m in meas]))

    def mean_px(lv):
        lab2, keep2, _ = _objects(g, lv, *args)
        if not keep2:
            return None
        area = np.bincount(lab2.ravel())
        return float(np.mean(2 * np.sqrt(area[keep2] / math.pi)))

    here = mean_px(level)
    change = [abs(v - here) for v in (mean_px(level - STEP), mean_px(level + STEP)) if v is not None]
    u_level = (max(change) if change else here) * px / math.sqrt(3)
    if u_level > 0.05 * mean:
        warnings.append("the mean size changes a lot with the threshold level: check the outlines")
    lo, hi = float(raw.min()), float(raw.max())
    smooth = (a - lo) * (255.0 / (hi - lo))
    objects = np.isin(lab, keep)
    if ((smooth > level) == bright)[objects].mean() < STEADY:
        warnings.append("most of what this level takes looks like noise or texture, not particles: move the level, raise "
                        "the smallest area or measure by clicks")
    frac = float(mask.mean())
    if frac > 0.6:
        warnings.append(f"the objects cover {100 * frac:.0f} % of the image: check bright/dark")
    term = ("threshold_level", "B", u_level, f"level moved by +/-{STEP:.0f} grey levels (rectangular)", math.inf)
    cert = M._certificate(meas, warnings, len(meas), what="equivalent diameter", px=px, name=name, sha=sha,
                          edge_level=0.5, pixel_size_u=pixel_size_u, from_file=from_file,
                          extra={"mode": "areas", "segmenter": "threshold", "shapes": M._shape_means(meas, pixel_size_u),
                                 "left_out": [],
                                 "threshold": {"level": level, "bright_objects": bright, "min_area_px": args[1],
                                               "max_area_px": args[2], "min_circularity": args[3],
                                               "exclude_edges": bool(exclude_edges), "fill_holes": bool(fill_holes),
                                               "watershed": bool(watershed), "covered_fraction": frac}},
                          rep_basis="pixel counting of the thresholded object", rep_type="B", extra_terms=[term])
    return cert
