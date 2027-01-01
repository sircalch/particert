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
from .masks import fill, grow, shrink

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


def _box(lab, k):
    """Rows and columns of object ``k``."""
    own = lab == k
    return tuple(slice(int(at[0]), int(at[-1]) + 1) for at in (np.flatnonzero(own.any(axis=i)) for i in (1, 0)))


def refine(a: np.ndarray, lab: np.ndarray, k: int, level: float = 0.5, passes: int = 3, box=None):
    """Put the boundary of Cellpose object ``k`` where the grey value crosses
    ``level`` between the object and the background around it, pixel by pixel
    (Cellpose outlines run 1-3 px wide of the edge). Boundaries shared with
    other objects stay Cellpose's. Returns (mask, (x0, y0)) of the crop.
    ``box``: rows and columns of the object, if known."""
    from scipy import ndimage as ndi

    rows, cols = box or _box(lab, k)
    area = int((lab[rows, cols] == k).sum())
    r = math.sqrt(area / math.pi)
    band = int(min(max(round(0.25 * r), 3), 10))
    r0, c0 = max(rows.start - band - 4, 0), max(cols.start - band - 4, 0)
    win = (slice(r0, rows.stop + band + 4), slice(c0, cols.stop + band + 4))
    sub, own, near = a[win], lab[win] == k, lab[win]
    other = (near > 0) & ~own
    core = shrink(own, max(1, min(band, int(r / 2))))
    outer = grow(own, band)
    ring = grow(own, band + 3) & ~grow(own, 2) & (near == 0)
    rim = own & ~core
    if ring.sum() < 8 or rim.sum() < 4:
        return fill(own), (c0, r0)
    bg = float(np.median(sub[ring]))
    top = float(np.percentile(sub[rim], 70 if np.median(sub[rim]) >= bg else 30))
    if abs(top - bg) < 1e-6:
        return fill(own), (c0, r0)
    beyond = (sub - (bg + level * (top - bg))) * np.sign(top - bg) > 0
    new = core | (outer & ~other & beyond)
    comp, n = ndi.label(new)
    if n > 1:
        sizes = np.bincount(comp[core], minlength=n + 1) if core.any() else np.bincount(comp.ravel())
        sizes[0] = 0
        new = comp == int(sizes.argmax())
    new = fill(new)
    # A much too wide outline needs another pass from the tighter one.
    if passes > 1 and 16 <= new.sum() < 0.9 * area:
        lab2 = lab[win].copy()
        lab2[own & ~new] = 0
        lab2[new] = k
        m2, (x0, y0) = refine(sub, lab2, k, level, passes - 1)
        return m2, (x0 + c0, y0 + r0)
    if not 0.4 * area <= new.sum() <= 1.6 * area:  # no clear edge: keep Cellpose's
        new = fill(own)
    return new, (c0, r0)


def cut_of_body(a: np.ndarray, part: np.ndarray, whole: np.ndarray, noise: float) -> str | None:
    """"single" if Cellpose's ``part`` is a piece cut out of ``whole`` (the classic
    outline) where nothing separates them: no seam in the grey values along the
    cut and no notch in the outline where it ends. Rods, stars and irregular
    particles are cut this way; touching particles show a seam or a neck.
    "notched" if there is no seam but a notch: one click cannot tell an
    irregular particle from two touching ones. None otherwise."""
    from scipy.spatial import ConvexHull

    if whole.sum() < 1.25 * part.sum() or (part & whole).sum() < 0.8 * part.sum():
        return None
    edge_whole = whole & ~shrink(whole)
    cut = part & ~shrink(part) & shrink(whole, 2)
    if cut.sum() < 4:
        return None
    core = shrink(part, 3)
    if core.sum() < 10:
        return None
    inside = float(np.median(a[core]))
    ring = grow(whole, 6) & ~grow(whole, 2)
    contrast = abs(inside - float(np.median(a[ring]))) if ring.any() else 0.0
    if np.percentile(np.abs(a[cut] - inside), 75) > 0.15 * contrast + 2 * noise:
        return None  # a seam: they are different particles
    ys, xs = np.nonzero(edge_whole)
    hull = ConvexHull(np.column_stack([xs, ys]))
    ends = edge_whole & grow(cut, 4)
    ey, ex = np.nonzero(ends)
    if not len(ex):
        return "single"
    # Depth of those outline pixels below the convex hull (a neck is deep).
    depth = -(np.column_stack([ex, ey]) @ hull.equations[:, :2].T + hull.equations[:, 2]).max(axis=1)
    return "single" if depth.max() < 0.07 * 2 * math.sqrt(part.sum() / math.pi) else "notched"


def contrast(a: np.ndarray, lab: np.ndarray, k=True, box=None) -> float:
    """Median grey value of object ``k`` of ``lab`` (or of a mask) minus that of
    the ring around it."""

    rows, cols = box or _box(lab, k)
    win = (slice(max(rows.start - 8, 0), rows.stop + 8), slice(max(cols.start - 8, 0), cols.stop + 8))
    m, sub = lab[win] == k, a[win]
    ring = grow(m, 7) & ~grow(m, 2)
    return float(np.median(sub[m]) - np.median(sub[ring])) if ring.any() else 0.0


#: A classic fallback object needs this share of the contrast of the objects
#: Cellpose recognised, with the same sign (validation: real particles p1 0.38).
MIN_CONTRAST = 0.3


#: A gap: share of its surroundings that are other objects, at least; and its
#: grey value as a share of the way from the ground to the particles, at most.
SURROUNDED, GROUND_LIKE = 0.75, 0.45


def is_gap(a: np.ndarray, lab: np.ndarray, k: int, usual: float, ground: float, body: float, box=None) -> bool:
    """Is Cellpose object ``k`` the gap between touching particles? Then other
    objects surround it, it stands below them by most of the usual contrast of
    a particle (``usual``), and its grey value is nearer to the unlabelled
    ``ground`` than to the particles (``body``). Looks at the whole Cellpose region:
    its refined outline is smaller. (validation/results/cellpose_background.txt)"""

    if not usual or body == ground:
        return False
    rows, cols = box or _box(lab, k)
    win = (slice(max(rows.start - 8, 0), rows.stop + 8), slice(max(cols.start - 8, 0), cols.stop + 8))
    sub, near = a[win], lab[win]
    own = near == k
    ring = grow(own, 6) & ~own
    others = ring & (near > 0)
    if others.sum() < SURROUNDED * max(ring.sum(), 1):
        return False
    grey = float(np.median(sub[own]))
    return ((grey - float(np.median(sub[others]))) / usual < -0.7
            and (grey - ground) / (body - ground) < GROUND_LIKE)


def _raster(outline, shape) -> np.ndarray:
    from PIL import Image, ImageDraw

    im = Image.new("1", (shape[1], shape[0]), 0)
    pts = [(float(x), float(y)) for x, y in outline]
    ImageDraw.Draw(im).polygon(pts * 2 if len(pts) < 2 else pts, outline=1, fill=1)  # one pixel has one point
    return np.asarray(im, dtype=bool)


def _inside(poly, x, y) -> bool:
    hit = False
    for (x0, y0), (x1, y1) in zip(poly, poly[1:] + poly[:1]):
        if (y0 > y) != (y1 > y) and x < x0 + (y - y0) * (x1 - x0) / (y1 - y0):
            hit = not hit
    return hit


#: A click this near the edge of the returned outline (share of the depth of its
#: deepest point) may have been meant for a smaller particle beside or behind it.
NEAR_EDGE = 0.35


def near_edge(outline, x: int, y: int) -> bool:
    """Is the clicked point near the edge of ``outline``, or outside it? Cellpose
    joins a partly hidden particle to the one that covers it, and the click then
    lies in a corner of the joint outline. (validation/results/cellpose_objects.txt)"""
    from scipy import ndimage as ndi

    p = np.asarray(outline, dtype=float)
    x0, y0 = np.floor(p.min(axis=0)).astype(int) - 1
    x1, y1 = np.ceil(p.max(axis=0)).astype(int) + 2
    depth = ndi.distance_transform_edt(_raster(p - (x0, y0), (y1 - y0, x1 - x0)))
    if depth.max() < 4:  # too small to tell
        return False
    return not (x0 <= x < x1 and y0 <= y < y1) or bool(depth[y - y0, x - x0] < NEAR_EDGE * depth.max())


#: Two clicks in one Cellpose object are two particles if they are at least this
#: far apart, in radii of a circle with the area each would have; an edge
#: between them makes a pixel up to 1 + EDGE_COST times farther.
APART, EDGE_COST = 0.7, 20.0


def share(a: np.ndarray, masks, points):
    """Divide one Cellpose object among the clicks in it: each pixel goes to the
    click with the cheapest path to it, where crossing an edge is expensive.
    ``masks``: [(mask, offset)], the object and its looser and tighter outlines.
    Returns (owner of each point, {owner: masks of its part}, offset); points too
    close together have the same owner. (validation/results/cellpose_share.txt)"""
    from scipy import ndimage as ndi
    from scipy import sparse
    from scipy.sparse.csgraph import dijkstra

    x0, y0 = (min(off[i] for _, off in masks) for i in (0, 1))
    x1, y1 = (max(off[i] + m.shape[1 - i] for m, off in masks) for i in (0, 1))
    full = []
    for m, (c, r) in masks:
        f = np.zeros((y1 - y0, x1 - x0), dtype=bool)
        f[r - y0:r - y0 + m.shape[0], c - x0:c - x0 + m.shape[1]] = m
        full.append(f)
    m = full[0]
    limit = APART * math.sqrt(m.sum() / math.pi) * math.sqrt(2 / len(points))
    owner = {}
    for p in points:
        near = [q for q in dict.fromkeys(owner.values()) if math.dist(p, q) < limit]
        owner[p] = min(near, key=lambda q: math.dist(p, q)) if near else p
    seeds = list(dict.fromkeys(owner.values()))
    if len(seeds) < 2:
        return owner, {}, (x0, y0)
    slope = ndi.gaussian_gradient_magnitude(a[y0:y1, x0:x1], 1.0)
    cost = 1 + EDGE_COST * slope / max(float(np.percentile(slope[m], 95)), 1e-9)
    number = np.full(m.shape, -1)
    number[m] = np.arange(int(m.sum()))
    h, w = m.shape
    rows, cols, steps = [], [], []
    for dy, dx, far in ((0, 1, 1.0), (1, 0, 1.0), (1, 1, math.sqrt(2)), (1, -1, math.sqrt(2))):
        one = np.s_[:h - dy, max(0, -dx):w - max(dx, 0)]
        two = np.s_[dy:, max(dx, 0):w - max(0, -dx)]
        ok = (number[one] >= 0) & (number[two] >= 0)
        rows.append(number[one][ok])
        cols.append(number[two][ok])
        steps.append((far * (cost[one] + cost[two]) / 2)[ok])
    n = int(m.sum())
    graph = sparse.csr_matrix((np.concatenate(steps), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
    ys, xs = np.nonzero(m)
    start = [int(np.argmin((xs + x0 - x) ** 2 + (ys + y0 - y) ** 2)) for x, y in seeds]
    part = np.zeros(m.shape, dtype=np.int32)
    part[m] = dijkstra(graph, directed=False, indices=start).argmin(axis=0) + 1
    if np.bincount(part[m], minlength=len(seeds) + 1)[1:].min() < 20:
        return {p: points[0] for p in points}, {}, (x0, y0)
    iy, ix = ndi.distance_transform_edt(part == 0, return_distances=False, return_indices=True)
    part = part[iy, ix]  # the looser outline takes the nearest part
    return owner, {q: [f & (part == i) for f in full] for i, q in enumerate(seeds, 1)}, (x0, y0)


def _usual(a, lab):
    """What a particle looks like in this image: (boxes of the objects, usual
    contrast, grey value of the objects, grey value of the rest)."""
    from scipy import ndimage as ndi

    boxes = ndi.find_objects(lab)
    some = [(k, b) for k, b in enumerate(boxes, 1) if b is not None][:40]
    usual = float(np.median([contrast(a, lab, k, b) for k, b in some])) if some else 0.0
    body = float(np.median([np.median(a[b][lab[b] == k]) for k, b in some])) if some else 0.0
    rest = a[lab == 0]
    return boxes, usual, body, float(np.median(rest)) if rest.size else body


def measure_areas_cellpose(image, points, pixel_size_nm=None, *, shape="auto",
                           pixel_size_u=M.DEFAULT_PIXEL_U, edge_level=0.5, label_image=None) -> dict:
    """As :func:`particert.manual.measure_areas`, separating particles with
    Cellpose. ``label_image`` replaces the Cellpose run (for tests)."""
    arr, px, name, sha, from_file = M._open(image, pixel_size_nm)
    if not points:
        raise ValueError("no points to measure")
    once = M.Once(sha, arr.size)
    strip, raw, a, noise = once(M._prepared, whole=True)(np.asarray(arr, dtype=np.float64))
    lab = np.asarray(label_image) if label_image is not None else labels(raw, sha)
    try:  # the classic outlines: fallback, and the second opinion for U
        classic = M.measure_areas(image, points, pixel_size_nm, shape=shape, pixel_size_u=pixel_size_u, choose=False,
                                  edge_level=edge_level)
    except ValueError:
        classic = {"measurements": [], "left_out": []}

    meas, warnings, left_out, seen, disagreement = [], [], [], {}, []
    n_cp = 0
    boxes, usual, body, ground = (once(_usual) if label_image is None else _usual)(a, lab)
    clicks, shared = {}, {}  # the points in each Cellpose object, and its parts
    for p in points:
        x, y = int(round(float(p[0]))), int(round(float(p[1])))
        if 0 <= y < lab.shape[0] and 0 <= x < lab.shape[1] and not (strip and strip[0] <= y < strip[1]):
            if (x, y) not in clicks.setdefault(int(lab[y, x]), []):
                clicks[int(lab[y, x])].append((x, y))
    for p in points:
        x, y = int(round(float(p[0]))), int(round(float(p[1])))
        if not (0 <= y < lab.shape[0] and 0 <= x < lab.shape[1]):
            left_out.append({"point": [x, y], "reason": "point outside the image"})
            continue
        if strip and strip[0] <= y < strip[1]:
            left_out.append({"point": [x, y], "reason": M.IN_STRIP})
            warnings.append(f"point ({x}, {y}): {M.IN_STRIP}; left out")
            continue
        mark = once(M._drawn, x, y)(raw, x, y, once(M.span)(raw))
        if mark and mark != "maybe":
            left_out.append({"point": [x, y], "reason": M.DRAWN})
            warnings.append(f"point ({x}, {y}): {M.DRAWN}; left out")
            continue
        other = next((m for m in classic["measurements"] if m["point"] == [x, y] or _inside(m["outline"], x, y)), None)
        k = int(lab[y, x])
        if k and other is not None:
            mask, (c0, r0) = refine(a, lab, k, edge_level, box=boxes[k - 1])
            # Both outlines in a window with room for the ring around them.
            p = np.asarray(other["outline"], dtype=float)
            wx0, wy0 = (max(0, min(o, int(v)) - 9) for o, v in zip((c0, r0), p.min(axis=0)))
            wx1, wy1 = (min(s, max(o + n, int(v) + 2) + 9) for s, o, n, v in
                        zip(lab.shape[::-1], (c0, r0), mask.shape[::-1], p.max(axis=0)))
            part = np.zeros((wy1 - wy0, wx1 - wx0), dtype=bool)
            part[r0 - wy0:r0 - wy0 + mask.shape[0], c0 - wx0:c0 - wx0 + mask.shape[1]] = mask
            cut = cut_of_body(a[wy0:wy1, wx0:wx1], part, _raster(p - (wx0, wy0), part.shape), noise)
            if cut == "single":
                k = 0  # keep the whole object
            elif cut == "notched":
                warnings.append(f"point ({x}, {y}): only a part of a uniform region was taken; if it is one irregular particle "
                                "(star, dendrite, amorphous), untick the Cellpose separation")
        if k:
            if len(clicks[k]) > 1 and k not in shared:
                shared[k] = share(a, [(mm, oo) for mm, oo in (refine(a, lab, k, edge_level + d, box=boxes[k - 1]) for d in (0, -0.15, 0.15))],
                                  clicks[k])
            owner, parts, corner = shared.get(k, ({}, {}, None))
            who = owner.get((x, y), (x, y)) if parts else None
            if (k, who) in seen:
                warnings.append(f"point ({x}, {y}): same object as number {seen[k, who]}; counted once")
                continue
            rows, cols = boxes[k - 1]
            if rows.start <= 0 or cols.start <= 0 or rows.stop >= lab.shape[0] or cols.stop >= lab.shape[1]:
                left_out.append({"point": [x, y], "reason": M.CUT})
                warnings.append(f"point ({x}, {y}): {M.CUT}; left out")
                continue
            mask, off = refine(a, lab, k, edge_level, box=boxes[k - 1])
            if M._cut(mask, off, lab.shape, strip) and not M._cut(mask, off, lab.shape):
                left_out.append({"point": [x, y], "reason": M.BY_STRIP})
                warnings.append(f"point ({x}, {y}): {M.BY_STRIP}; left out")
                continue
            if parts:
                (mask, looser, tighter), off = parts[who], corner
            else:
                looser, tighter = (refine(a, lab, k, edge_level + d, box=boxes[k - 1])[0] for d in (-0.15, 0.15))
            m = M._measure_mask(mask, looser, tighter, off, a, noise, px, pixel_size_u, False, [x, y])
            if m["check"]:
                warnings.append(f"object {len(meas) + 1}: {M.NOTCHES}")
            if parts:
                m["check"] = True
                warnings.append(f"object {len(meas) + 1}: Cellpose joined it to another clicked particle; they were "
                                "divided between the clicks; check the line between them, or click once if it is one particle")
            elif is_gap(a, lab, k, usual, ground, body, boxes[k - 1]):  # marked, not left out: 2 of 11 were real particles
                m["check"] = True
                warnings.append(f"object {len(meas) + 1}: it may be the gap between other particles, not a particle "
                                "(as dark or as light as the background, with particles around it); check it")
            seen[k, who] = len(meas) + 1
            n_cp += 1
            disagreement.append(min(abs(other["value_nm"] / m["value_nm"] - 1), 1.0) if other else 1.0)
        elif (other is not None and usual
              and contrast(a, _raster(other["outline"], lab.shape)) / usual < MIN_CONTRAST):
            left_out.append({"point": [x, y], "reason": "no particle found at this point"})
            warnings.append(f"point ({x}, {y}): this looks like background (a gap or a faint patch), not like the "
                            "other particles; left out. Outline it with points if it is one")
            continue
        elif other is not None and other not in meas:
            m = dict(other, px=other["value_nm"] / px)
            disagreement.append(1.0)
        else:
            if any(q["point"] == [x, y] and q["reason"] == M.BY_STRIP for q in classic["left_out"]):
                left_out.append({"point": [x, y], "reason": M.BY_STRIP})
                warnings.append(f"point ({x}, {y}): {M.BY_STRIP}; left out")
            elif other is None:
                left_out.append({"point": [x, y], "reason": "no particle found at this point"})
                warnings.append(f"point ({x}, {y}): no particle found at this point; left out")
            continue
        if not (k and parts) and near_edge(m["outline"], x, y):
            m["check"] = True
            warnings.append(f"object {len(meas) + 1}: the click is at the edge of this outline; if you meant a smaller "
                            "particle beside or behind it, outline that one with points; if not, click nearer the centre")
        if mark:
            m["check"] = True
            if not any(w == f"object {len(meas) + 1}: {M.MAYBE}" for w in warnings):
                warnings.append(f"object {len(meas) + 1}: {M.MAYBE}")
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
    shapes = M._shape_means(meas, pixel_size_u)
    return M._certificate(meas, warnings, len(points), what="equivalent diameter", px=px, name=name, sha=sha,
                          edge_level=edge_level, pixel_size_u=pixel_size_u, from_file=from_file,
                          extra={"mode": "areas", "segmenter": "cellpose", "shapes": shapes, "left_out": left_out},
                          rep_basis="pixel counting along the outline", rep_type="B", extra_terms=[extra_term])
