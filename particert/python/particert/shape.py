"""Shape of measured particles from their projected area and Feret
diameters: a class (round, square, triangle, hexagon, rod, irregular) and,
for faceted particles, the edge length.

Two numbers place a convex outline:

* width ratio  w = Feret min / Feret max
* roundness    r = (ECD / Feret max)^2 = 4 A / (pi Feret_max^2)   (ISO 9276-6)

Ideal values (w, r): disc (1, 1); square (0.707, 0.637); equilateral
triangle (0.866, 0.551); regular hexagon (0.866, 0.827). A particle takes
the nearest ideal class if it is close enough, a rod if w < 0.6, otherwise
"irregular". The edge length comes from the area (robust to corner
rounding and pixel steps): square sqrt(A), triangle sqrt(4 A / sqrt 3),
hexagon sqrt(2 A / (3 sqrt 3)).

Rods: length = Feret max; width from the area and the length with
rounded (spherocylinder) ends, A = W L - (1 - pi/4) W^2. The area averages
out edge noise, which inflates the minimum Feret on blurred thin rods
(synthetic rods 10 px wide, blur 1.8 px: Feret min +15 %, area width
+7.5 %). Flat ends (A = W L) would give a smaller width; the difference is
an uncertainty term (end shape).

Uncertainty (summarize with the certificate): for the mean rod length,
width and aspect ratio and the mean edge length of each faceted class, a
budget built from the certificate's ECD budget (see ``budget``).
"""

from __future__ import annotations

import math

IDEAL = {
    "round": (1.0, 1.0),
    "square": (1 / math.sqrt(2), 4 / (2 * math.pi)),
    "triangle": (math.sqrt(3) / 2, math.sqrt(3) / math.pi),
    "hexagon": (math.sqrt(3) / 2, 3 * math.sqrt(3) / (2 * math.pi)),
}
# Maximum distance in (w, r) to an ideal shape.
MAX_DIST = 0.09
# The pixel grid (and blur) moves small outlines away from their ideal
# point, differently for each shape: measured (w, r) ~ ideal - (a, b) / D
# with D the ECD in pixels. (a, b) fitted on synthetic particles of each
# class, D 10-70 px, random orientation, blur 1 px (residual SD ~0.025).
# With the pixel size known, each ideal point is moved before comparing.
PIXEL_SHIFT = {"round": (1.04, 1.37), "square": (-1.23, -1.54),
               "triangle": (0.27, -1.62), "hexagon": (-0.41, -0.36)}
# Below this ECD in pixels the outline cannot tell the classes apart
# (synthetic: 1-88 % correct at 8 px, 61-98 % at 12 px, >= 88 % from 18 px):
# such particles are "unresolved".
MIN_SHAPE_PX = 12.0
ROD_W = 0.6


def classify(ecd: float, fmax: float, fmin: float, max_dist: float = MAX_DIST,
             rod_w: float = ROD_W, ecd_px: float | None = None) -> tuple[str, float | None]:
    """(shape class, edge length in the units of the inputs or None).
    ecd_px: the ECD in pixels, for the pixel-grid shift of the ideal points."""
    inv = 1.0 / ecd_px if ecd_px and ecd_px > 0 else 0.0
    if ecd_px and 0 < ecd_px < MIN_SHAPE_PX:
        return "unresolved", None
    if not (fmax > 0 and ecd > 0):
        return "irregular", None
    w = fmin / fmax
    r = (ecd / fmax) ** 2
    best, dist = None, 9.0
    for k, (wi, ri) in IDEAL.items():
        aw, ar = PIXEL_SHIFT[k]
        d = math.hypot(w - (wi - aw * inv), r - (ri - ar * inv))
        if d < dist:
            best, dist = k, d
    area = math.pi * ecd * ecd / 4
    if dist <= max_dist:
        edge = {"round": None,
                "square": math.sqrt(area),
                "triangle": math.sqrt(4 * area / math.sqrt(3)),
                "hexagon": math.sqrt(2 * area / (3 * math.sqrt(3)))}[best]
        return best, edge
    if w < rod_w:
        return "rod", None
    return "irregular", None


CAP = 1 - math.pi / 4


def rod_width(area: float, length: float, ends: str = "round") -> float:
    """Width of a rod of the given area and tip-to-tip length: rounded
    (spherocylinder) or flat ends."""
    if length <= 0:
        return 0.0
    if ends == "flat":
        return area / length
    disc = length * length - 4 * CAP * area
    return (length - math.sqrt(max(disc, 0.0))) / (2 * CAP)


def _stats(xs):
    xs = sorted(xs)
    n = len(xs)
    if not n:
        return None
    m = sum(xs) / n
    sd = math.sqrt(sum((x - m) ** 2 for x in xs) / (n - 1)) if n > 1 else 0.0
    q = lambda t: xs[min(n - 1, int(round(t * (n - 1))))]  # noqa: E731
    return {"n": n, "mean": m, "sd": sd, "p10": q(0.1), "median": q(0.5), "p90": q(0.9)}


def summarize(rows, certificate: dict | None = None) -> dict:
    """Shape summary of the included particles. rows: dicts with ecd_nm,
    feret_max_nm, feret_min_nm, aspect_ratio. With the certificate the
    summary gains an "uncertainty" entry (see ``budget``)."""
    px = {i.get("file"): float(i.get("pixel_size_nm") or 0)
          for i in (certificate or {}).get("inputs") or []}
    per = []
    for r in rows:
        ecd, fmax, fmin = float(r["ecd_nm"]), float(r["feret_max_nm"]), float(r["feret_min_nm"])
        p_nm = px.get(r.get("image"))
        epx = ecd / p_nm if p_nm else None
        s, e = classify(ecd, fmax, fmin, ecd_px=epx)
        q = {"shape": s, "edge": e, "ecd": ecd, "fmax": fmax, "fmin": fmin, "ecd_px": epx,
             "ar": float(r["aspect_ratio"]), "round": (ecd / fmax) ** 2 if fmax > 0 else 0.0}
        if s == "rod":
            q["width"] = rod_width(math.pi * ecd * ecd / 4, fmax)
        per.append(q)
    counts = {}
    for p in per:
        counts[p["shape"]] = counts.get(p["shape"], 0) + 1
    dominant = max(counts, key=counts.get) if counts else None
    out = {"n": len(per), "counts": counts, "dominant": dominant,
           "aspect_ratio": _stats([p["ar"] for p in per]),
           "roundness": _stats([p["round"] for p in per]),
           "edge_nm": {k: _stats([p["edge"] for p in per if p["shape"] == k])
                       for k in ("square", "triangle", "hexagon") if counts.get(k)}}
    rods = [p for p in per if p["shape"] == "rod"]
    if rods:
        out["rod_length_nm"] = _stats([p["fmax"] for p in rods])
        out["rod_width_nm"] = _stats([p["width"] for p in rods])
        out["rod_aspect_ratio"] = _stats([p["fmax"] / p["width"] for p in rods if p["width"] > 0])
    if certificate is not None:
        out["uncertainty"] = budget(per, certificate)
    return {"summary": out, "particles": per}


# --- Uncertainty of the shape measurands ---------------------------------
#
# Each measurand X (a mean over the particles of one class) gets:
#   sampling        sd / sqrt(n), Type A, n - 1 degrees of freedom
#   calibration     relative pixel-size uncertainty x mean (cancels in the
#                   aspect ratio)
#   edge terms      the certificate's edge-placement terms (edge criterion,
#                   blur correction, segmentation, external masks ...) move
#                   the outline by delta = u_ECD / 2; X moves by
#                   factor x delta: length and width 2, square edge 2,
#                   triangle edge 2 sqrt 3, hexagon edge 2 / sqrt 3 (from
#                   the area), aspect ratio AR * 2 (1/W - 1/L)
#   population      selection, splitting, touching, border, small faint
#                   objects, support threshold: relative, as on the mean ECD
#   digitisation    rod length (Feret max): +-DIG_PX px rectangular; the rod
#                   width (from the area) inherits it through the length
#   end_shape       rod width and aspect ratio: rounded vs flat ends,
#                   the full difference as half-width, rectangular
#   classification  class thresholds moved (MAX_DIST 0.07 / 0.11, ROD_W
#                   0.55 / 0.65): half the spread of the class mean,
#                   rectangular
# combined in quadrature, k from Welch-Satterthwaite (95 %).
DIG_PX = 0.5
MIN_N = 5
EDGE_FACTOR = {"rod_length_nm": 2.0, "rod_width_nm": 2.0, "edge_nm:square": 2.0,
               "edge_nm:triangle": 2.0 * math.sqrt(3), "edge_nm:hexagon": 2.0 / math.sqrt(3)}
POPULATION = {"sampling", "calibration", "diameter_definition", "particle_splitting",
              "selection_bias", "touching_particles", "border_exclusion",
              "small_faint_objects", "support_threshold"}
RELATIVE = POPULATION - {"sampling", "calibration", "diameter_definition"}


def _t95(nu: float) -> float:
    """Two-sided 95 % Student t quantile (Cornish-Fisher expansion)."""
    z = 1.959964
    if not math.isfinite(nu) or nu > 1e6:
        return z
    nu = max(nu, 1.0)
    return z + (z**3 + z) / (4 * nu) + (5 * z**5 + 16 * z**3 + 3 * z) / (96 * nu**2) \
        + (3 * z**7 + 19 * z**5 + 17 * z**3 - 15 * z) / (384 * nu**3)


def _values(per, key, max_dist=MAX_DIST, rod_w=ROD_W, ends="round"):
    """Per-particle values of measurand key under the given class thresholds."""
    xs, ls, ws = [], [], []
    for p in per:
        s, e = classify(p["ecd"], p["fmax"], p["fmin"], max_dist, rod_w, p.get("ecd_px"))
        if key.startswith("edge_nm:"):
            if s == key[8:]:
                xs.append(e)
        elif s == "rod":
            wd = rod_width(math.pi * p["ecd"] ** 2 / 4, p["fmax"], ends)
            if wd <= 0:
                continue
            ls.append(p["fmax"])
            ws.append(wd)
            xs.append({"rod_length_nm": p["fmax"], "rod_width_nm": wd,
                       "rod_aspect_ratio": p["fmax"] / wd}[key])
    return xs, ls, ws


def budget(per, certificate: dict) -> dict:
    """Uncertainty of each shape measurand present (see the comment above)."""
    terms_ecd = certificate.get("uncertainty_budget") or []
    res = certificate.get("result") or {}
    m_ecd = res.get("mean_ecd_nm")
    par = certificate.get("parameters") or {}
    cal = float(par.get("calibration_relative_u") or 0.0)
    pxs = sorted(float(i["pixel_size_nm"]) for i in certificate.get("inputs") or [] if i.get("pixel_size_nm"))
    px = pxs[len(pxs) // 2] if pxs else None
    edge_u = [(t["source"], float(t["u_nm"])) for t in terms_ecd
              if t.get("source") not in POPULATION and t.get("u_nm") is not None]
    pop_rel = [(t["source"], float(t["u_nm"]) / m_ecd) for t in terms_ecd
               if t.get("source") in RELATIVE and t.get("u_nm") is not None and m_ecd]
    keys = ["rod_length_nm", "rod_width_nm", "rod_aspect_ratio",
            "edge_nm:square", "edge_nm:triangle", "edge_nm:hexagon"]
    out = {}
    for key in keys:
        xs, ls, ws = _values(per, key)
        if not xs:
            continue
        n = len(xs)
        if n < MIN_N:
            out[key] = {"n": n, "mean": sum(xs) / n, "U": None,
                        "note": f"fewer than {MIN_N} particles: no uncertainty"}
            continue
        m = sum(xs) / n
        sd = math.sqrt(sum((x - m) ** 2 for x in xs) / (n - 1))
        terms = [("sampling", sd / math.sqrt(n))]
        if key == "rod_aspect_ratio":
            L, W = sum(ls) / n, sum(ws) / n
            for src, u in edge_u:
                terms.append((src, m * abs(2 * (u / 2) * (1 / W - 1 / L))))
            if px:
                terms.append(("digitisation", m * DIG_PX * px / math.sqrt(3) * math.hypot(1 / L, 1 / W)))
        else:
            terms.append(("calibration", cal * m))
            f = EDGE_FACTOR[key]
            for src, u in edge_u:
                terms.append((src, f * u / 2))
            if px and key == "rod_length_nm":
                terms.append(("digitisation", DIG_PX * px / math.sqrt(3)))
            if px and key == "rod_width_nm":
                # Width from the area: the length's digitisation propagates
                # through dW/dL = -W / (L - 2 (1 - pi/4) W).
                L, W = sum(ls) / n, m
                terms.append(("digitisation", DIG_PX * px / math.sqrt(3) * W / max(L - 2 * CAP * W, 1e-9)))
        for src, r in pop_rel:
            terms.append((src, r * m))
        if key in ("rod_width_nm", "rod_aspect_ratio"):
            flat = _values(per, key, ends="flat")[0]
            if flat:
                terms.append(("end_shape", abs(sum(flat) / len(flat) - m) / math.sqrt(3)))
        alt = []
        for md, rw in ((0.07, ROD_W), (0.11, ROD_W), (MAX_DIST, 0.55), (MAX_DIST, 0.65)):
            v = _values(per, key, md, rw)[0]
            if v:
                alt.append(sum(v) / len(v))
        if alt:
            lo, hi = min(alt + [m]), max(alt + [m])
            terms.append(("classification", (hi - lo) / 2 / math.sqrt(3)))
        uc = math.sqrt(sum(u * u for _, u in terms))
        ua = terms[0][1]
        nu = (uc**4 / (ua**4 / (n - 1))) if ua > 0 else float("inf")
        k = _t95(nu)
        out[key] = {"n": n, "mean": m, "u_c": uc, "k": k, "U": k * uc, "dof": nu,
                    "terms": [{"source": s, "u": u} for s, u in terms]}
    return out
