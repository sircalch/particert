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

These descriptors are not covered by the uncertainty budget.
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
ROD_W = 0.6


def classify(ecd: float, fmax: float, fmin: float) -> tuple[str, float | None]:
    """(shape class, edge length in the units of the inputs or None)."""
    if not (fmax > 0 and ecd > 0):
        return "irregular", None
    w = fmin / fmax
    r = (ecd / fmax) ** 2
    best, dist = None, 9.0
    for k, (wi, ri) in IDEAL.items():
        d = math.hypot(w - wi, r - ri)
        if d < dist:
            best, dist = k, d
    area = math.pi * ecd * ecd / 4
    if dist <= MAX_DIST:
        edge = {"round": None,
                "square": math.sqrt(area),
                "triangle": math.sqrt(4 * area / math.sqrt(3)),
                "hexagon": math.sqrt(2 * area / (3 * math.sqrt(3)))}[best]
        return best, edge
    if w < ROD_W:
        return "rod", None
    return "irregular", None


def _stats(xs):
    xs = sorted(xs)
    n = len(xs)
    if not n:
        return None
    m = sum(xs) / n
    sd = math.sqrt(sum((x - m) ** 2 for x in xs) / (n - 1)) if n > 1 else 0.0
    q = lambda t: xs[min(n - 1, int(round(t * (n - 1))))]  # noqa: E731
    return {"n": n, "mean": m, "sd": sd, "p10": q(0.1), "median": q(0.5), "p90": q(0.9)}


def summarize(rows) -> dict:
    """Shape summary of the included particles. rows: dicts with ecd_nm,
    feret_max_nm, feret_min_nm, aspect_ratio."""
    per = []
    for r in rows:
        ecd, fmax, fmin = float(r["ecd_nm"]), float(r["feret_max_nm"]), float(r["feret_min_nm"])
        s, e = classify(ecd, fmax, fmin)
        per.append({"shape": s, "edge": e, "ecd": ecd, "fmax": fmax, "fmin": fmin,
                    "ar": float(r["aspect_ratio"]), "round": (ecd / fmax) ** 2 if fmax > 0 else 0.0})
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
        out["rod_width_nm"] = _stats([p["fmin"] for p in rods])
    return {"summary": out, "particles": per}
