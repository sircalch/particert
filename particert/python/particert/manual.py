"""Measure by hand, with the edge found by the computer.

For anything the automatic modes do not cover (film thickness, pores, rods,
plates, grains, coatings, odd shapes): the user draws a line across what
they want to measure and each end is snapped to the edge where the grey
level crosses a fraction (default 50 %) of the local contrast, so the result
does not depend on how precisely the ends were clicked. With ``across=True``
(a width, diameter or thickness) the direction is also corrected: the
shortest chord through the middle of the line, within +/-20 degrees.

The mean of the measurements comes with an uncertainty budget (GUM):
sampling, pixel-size calibration, edge definition and repeatability.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os

import numpy as np

from .drawn import DRAWN, MAYBE, span
from .drawn import kind as _drawn
from .masks import fill, grow, shrink
from .once import Once

STEP = 0.25  # profile sampling step, px
DEFAULT_PIXEL_U = 0.02  # relative standard uncertainty of the pixel size
MIN_CERTIFIED = 30
# A rounded outline is accepted when its edge step is clear of the noise, or
# large for the image (grainy images). Background clicks give 1.5-1.7 and 0.2.
RAY_CONTRAST = 3.0
RAY_SHARE = 0.6
_T95 = {1: 12.71, 2: 4.30, 3: 3.18, 4: 2.78, 5: 2.57, 6: 2.45, 7: 2.36, 8: 2.31, 9: 2.26, 10: 2.23,
        12: 2.18, 15: 2.13, 20: 2.09, 30: 2.04, 50: 2.01}


def _k(nu: float) -> float:
    """Coverage factor for about 95 % (Student t, rounded down to the table)."""
    if not math.isfinite(nu) or nu >= 100:
        return 2.0
    keys = [n for n in _T95 if n <= max(1.0, nu)]
    return max(2.0, _T95[max(keys)])


def _smooth(a: np.ndarray, sigma: float = 0.7) -> np.ndarray:
    r = int(3 * sigma + 0.5)
    g = np.exp(-0.5 * (np.arange(-r, r + 1) / sigma) ** 2)
    g /= g.sum()
    for axis in (0, 1):
        pad = [(r, r) if i == axis else (0, 0) for i in range(2)]
        p = np.pad(a, pad, mode="edge")
        n = a.shape[axis]
        a = sum(w * (p[j:j + n] if axis == 0 else p[:, j:j + n]) for j, w in enumerate(g))
    return a


def _sample(a: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    h, w = a.shape
    x = np.clip(x, 0, w - 1.0001)
    y = np.clip(y, 0, h - 1.0001)
    ix, iy = x.astype(int), y.astype(int)
    fx, fy = x - ix, y - iy
    return ((1 - fy) * ((1 - fx) * a[iy, ix] + fx * a[iy, ix + 1])
            + fy * ((1 - fx) * a[iy + 1, ix] + fx * a[iy + 1, ix + 1]))


SEARCH = 0.25  # each edge is looked for this far from the drawn end, as a share of the line


def _edges(a, x0, y0, x1, y1, fracs, noise):
    """Edge positions (px along the line, from the first end) at each fraction,
    for the line (x0, y0)-(x1, y1); None when no clear edge is found.

    Each end is searched near where it was drawn (the steepest step that leaves
    the object, favouring the nearer one) and takes its object and background
    levels right next to it. So shading, texture and uneven background inside
    or across the object do not move the edge inwards."""
    length = math.hypot(x1 - x0, y1 - y0)
    if length < 4.0:
        return None
    ux, uy = (x1 - x0) / length, (y1 - y0) / length
    win = max(10.0, SEARCH * length)
    reach = max(4.0, 0.15 * length)
    t = np.arange(-win - reach - 2, length + win + reach + 2 + STEP / 2, STEP)
    s = _sample(a, x0 + ux * t, y0 + uy * t)
    inner = s[(t >= 0.25 * length) & (t <= 0.75 * length)]
    outer = s[(t < -win) | (t > length + win)]  # beyond a sloppy end
    v = s if np.median(inner) >= np.median(outer) else -s
    slope = np.gradient(v)
    ends = []
    for end, sign in ((0.0, -1), (length, +1)):
        near = np.abs(t - end) <= win
        step = -sign * slope[near] * np.exp(-0.5 * ((t[near] - end) / max(3.0, 0.12 * length)) ** 2)
        i = int(np.argmax(step))
        if step[i] <= 0:
            return None
        edge = t[near][i]
        inside = v[(-sign * (t - edge) >= 0.5) & (-sign * (t - edge) <= reach)]
        outside = v[(sign * (t - edge) >= 0.5) & (sign * (t - edge) <= reach)]
        fg, bg = np.percentile(inside, 75), np.percentile(outside, 25)
        if fg - bg < max(3.0 * noise, 1e-9):  # not an edge, only noise
            return None
        ends.append((edge, sign, fg, bg))
    out = []
    for f in fracs:
        pos = []
        for edge, sign, fg, bg in ends:
            level = bg + f * (fg - bg)
            # Downward crossings going outwards; keep the one nearest the steepest step.
            a_, b_ = (v[:-1], v[1:]) if sign > 0 else (v[1:], v[:-1])
            ta, tb = (t[:-1], t[1:]) if sign > 0 else (t[1:], t[:-1])
            hit = np.flatnonzero((a_ >= level) & (b_ < level))
            if not hit.size:
                return None
            tc = ta[hit] + (a_[hit] - level) / (a_[hit] - b_[hit]) * (tb[hit] - ta[hit])
            best = tc[np.argmin(np.abs(tc - edge))]
            if abs(best - edge) > reach:
                return None
            pos.append(float(best))
        if pos[1] - pos[0] <= 0.5:
            return None
        out.append(tuple(pos))
    return out


def _open(image, pixel_size_nm):
    """(array, pixel size nm, name, sha256, size came from the file)."""
    if isinstance(image, (str, os.PathLike)):
        from .report import load_gray

        path = os.fspath(image)
        arr, meta_px = load_gray(path)
        name = os.path.basename(path)
        with open(path, "rb") as f:
            sha = hashlib.sha256(f.read()).hexdigest()
    else:
        arr, meta_px, name = np.asarray(image, dtype=np.float32), None, "array"
        sha = hashlib.sha256(arr.tobytes()).hexdigest()
    px = float(pixel_size_nm) if pixel_size_nm else meta_px
    if not px:
        raise ValueError("pixel size unknown: give pixel_size_nm or use a file that stores it")
    return arr, px, name, sha, not pixel_size_nm


def _rotate(x0, y0, x1, y1, angle):
    cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
    c, s = math.cos(angle), math.sin(angle)
    dx, dy = (x1 - x0) / 2, (y1 - y0) / 2
    rx, ry = c * dx - s * dy, s * dx + c * dy
    return cx - rx, cy - ry, cx + rx, cy + ry


def _best_direction(a, line, noise):
    """Shortest chord through the middle of the line within +/-20 degrees."""
    best = None
    for deg in range(-20, 21, 2):
        cand = _rotate(*line, math.radians(deg))
        e = _edges(a, *cand, [0.5], noise)
        if e is not None:
            w = e[0][1] - e[0][0]
            if best is None or w < best[0]:
                best = (w, cand)
    return best[1] if best else line


# A snapped end further than this from the drawn one (share of the line, or
# DRIFT px on small objects) is not what the user meant: inner detail or a neighbour.
MATCH = 0.2
DRIFT = 10.0
FAR = "far from the drawn ends"


def _measure_one(a, line, frac, noise, across):
    drawn = math.hypot(line[2] - line[0], line[3] - line[1])
    if across:
        line = _best_direction(a, line, noise)
    fr = [frac, max(0.05, frac - 0.15), min(0.95, frac + 0.15)]
    length = math.hypot(line[2] - line[0], line[3] - line[1])
    e = _edges(a, *line, fr, noise)
    if e is None:
        return None, line, length
    widths = [p1 - p0 for p0, p1 in e]
    if max(abs(e[0][0]), abs(e[0][1] - drawn)) > max(DRIFT, MATCH * drawn):
        return FAR, line, length
    ux, uy = (line[2] - line[0]) / length, (line[3] - line[1]) / length
    p0, p1 = e[0]
    snapped = (line[0] + ux * p0, line[1] + uy * p0, line[0] + ux * p1, line[1] + uy * p1)
    # Repeatability: the same edge found from lines shifted by +/-1 px sideways.
    rep = [widths[0]]
    for d in (-1.0, 1.0):
        shifted = (line[0] - uy * d, line[1] + ux * d, line[2] - uy * d, line[3] + ux * d)
        e2 = _edges(a, *shifted, [frac], noise)
        if e2 is not None:
            rep.append(e2[0][1] - e2[0][0])
    u_rep = float(np.std(rep, ddof=1)) if len(rep) > 1 else 0.5
    return {"width": widths[0], "low": widths[1], "high": widths[2], "u_rep": max(u_rep, 0.1)}, snapped, widths[0]


# A line has a soft edge when its width changes by more than this share of itself
# between the edge taken at 35 % and at 65 % of the contrast. On dome-shaped
# objects (bacteria, AFM) the half-height width was 14 % short of the outline drawn
# by annotators; all those images are over the limit (validation/results/soft_edges.txt).
SOFT_EDGE = 0.10
SOFT = ("soft edges: the width depends a lot on where on the edge it is taken. On dome-shaped objects (such as "
        "bacteria in AFM) lines at half height came out about 14 % shorter than the outline a person draws; if you "
        "mean the base or outer rim, choose the outer edge (edge level 0.2) and check the drawn ends")

# Shares of unmarked lines off by more than 10 %: validation/results/soft_edges.txt.
UNMARKED_LINE = ("a snapped line without a note can still be wrong: on annotated public images 1 in 12 to 1 in 3 were "
                 "more than 10 % off, and on TEM images they came out 6 to 9 % short; check the drawn ends")


def measure_lines(image, lines, pixel_size_nm=None, *, across=True, snap=True, edge_level=0.5,
                  pixel_size_u=DEFAULT_PIXEL_U, what="width") -> dict:
    """Measure the lines drawn on an image.

    ``image``: path or 2-D array. ``lines``: (x0, y0, x1, y1) in pixels of
    the analysed image. ``across``: the lines cross a width/diameter/
    thickness, so their direction is corrected too (set False for lengths
    or centre distances). Returns a certificate dict with ``result``,
    ``uncertainty_budget``, ``measurements`` and ``warnings``."""
    arr, px, name, sha, from_file = _open(image, pixel_size_nm)
    if not lines:
        raise ValueError("no lines to measure")
    raw = np.asarray(arr, dtype=np.float64)
    a = _smooth(raw)
    d = np.abs(np.diff(raw, axis=1))  # noise of the unsmoothed image
    noise = float(1.4826 * np.median(d) / math.sqrt(2)) if d.size else 0.0

    meas, warnings = [], []
    not_found = far = cut = 0
    strip = _strip(raw) if snap else None
    for line in lines:
        line = tuple(float(v) for v in line)
        m, seg, length = _measure_one(a, line, edge_level, noise, across) if snap else (None, line, None)
        # An end on the strip is the edge of the strip, not of the object; smoothing
        # puts that edge up to 2 px before it.
        if strip and any(strip[0] - 2.5 <= y <= strip[1] + 1.5 for y in ((line if m is None or m is FAR else seg)[k] for k in (1, 3))):
            m = None
            cut += 1
        if m is FAR:
            far += 1
        if m is None or m is FAR:
            length = math.hypot(line[2] - line[0], line[3] - line[1])
            seg = line
            m = {"width": length, "low": length, "high": length, "u_rep": math.sqrt(2.0)}  # +/-1 px per click
            snapped = False
            if snap:  # counts both kinds: none of them enters the mean
                not_found += 1
        else:
            snapped = True
        u_px = m["u_rep"] * px
        u1 = math.hypot(math.hypot(u_px, pixel_size_u * m["width"] * px), abs(m["high"] - m["low"]) * px / (2 * math.sqrt(3)))
        meas.append({"used": snapped or not snap, "line": [round(v, 2) for v in seg], "value_nm": m["width"] * px, "low_nm": m["low"] * px,
                     "high_nm": m["high"] * px, "u_rep_nm": u_px, "expanded_uncertainty_nm": 2 * u1,
                     "edges_found": snapped, "px": m["width"]})

    if cut:
        warnings.append(f"{cut} of {len(meas)} lines end on the information strip, which cuts the object off, and are not in the mean")
    if not_found - far - cut:
        warnings.append(f"{not_found - far - cut} of {len(meas)} lines had no clear edge at both ends and are not in the mean")
    if far:
        warnings.append(f"{far} of {len(meas)} lines: the edges found did not match the ends drawn (inner detail or a "
                        "neighbour) and are not in the mean; draw from edge to edge, or untick edge snapping to keep your ends")
    if not snap:
        warnings.append("edges not snapped: the result depends on where each end was clicked")
    if not any(m["used"] for m in meas):
        raise ValueError("no line has a clear edge at both ends that matches the line drawn; "
                         "draw from edge to edge or measure with snap=False")
    soft = [abs(q["high_nm"] - q["low_nm"]) / q["value_nm"] for q in meas if q["used"]]
    if snap and edge_level >= 0.5 and float(np.median(soft)) > SOFT_EDGE:
        warnings.append(SOFT)
    if snap:
        warnings.append(UNMARKED_LINE)
    return _certificate(meas, warnings, len(meas), what=what, px=px, name=name, sha=sha, edge_level=edge_level,
                        pixel_size_u=pixel_size_u, from_file=from_file, extra={"mode": "manual", "across": across, "snap": snap},
                        rep_basis="edge found again 1 px to each side" if snap else "+/-1 px per click",
                        rep_type="A" if snap else "B", unit_name="lines",
                        extra_terms=[("outline", "B", U_OUTLINE * float(np.mean([q["value_nm"] for q in meas if q["used"]])),
                                      f"{100 * U_OUTLINE:.0f} %: which boundary is the object, where the edges are soft "
                                      "or shaded", math.inf)] if snap else ())


# Version of schema/manual_certificate.schema.json (and of the dict measure_points
# returns, schema/points.schema.json). See docs/stability.md.
SCHEMA_VERSION = "1.0"


def _stamp() -> dict:
    from . import __version__

    return {"tool": "PartiCert", "version": __version__, "schema_version": SCHEMA_VERSION}


def _certificate(meas, warnings, n_given, *, what, px, name, sha, edge_level, pixel_size_u, from_file, extra,
                 rep_basis, rep_type, unit_name="objects", extra_terms=()):
    """Mean of the used measurements with its uncertainty budget."""
    used = [m for m in meas if m["used"]]
    v = np.array([m["value_nm"] for m in used])
    n = len(v)
    mean = float(v.mean())
    sd = float(v.std(ddof=1)) if n > 1 else 0.0
    u_s = sd / math.sqrt(n)
    u_cal = pixel_size_u * mean
    lo = float(np.mean([m["low_nm"] for m in used]))
    hi = float(np.mean([m["high_nm"] for m in used]))
    u_edge = abs(hi - lo) / (2 * math.sqrt(3))
    u_rep = float(math.sqrt(np.mean([m["u_rep_nm"] ** 2 for m in used]) / n))
    terms = [("sampling", "A", u_s, f"SD of the {n} measurements / sqrt(n)", n - 1),
             ("calibration", "B", u_cal, f"relative pixel-size uncertainty {100 * pixel_size_u:.1f} %", math.inf),
             ("edge_definition", "B", u_edge, f"edge at {round(100 * (edge_level - 0.15))}-{round(100 * (edge_level + 0.15))} % of the local contrast instead of {round(100 * edge_level)} %", math.inf),
             ("repeatability", rep_type, u_rep, rep_basis, math.inf), *extra_terms]
    uc = math.sqrt(sum(t[2] ** 2 for t in terms))
    nu = uc ** 4 / (u_s ** 4 / (n - 1)) if n > 1 and u_s > 0 else math.inf
    k = _k(nu)
    big_u = k * uc
    certified = n >= MIN_CERTIFIED
    unit = f"{mean:.1f} nm ± {big_u:.1f} nm (U, k = {k:.2f}); N = {n} {unit_name}"
    statement = (f"Mean {what} = {unit}" if certified else
                 f"NOT CERTIFIED (only {n} measurements; {MIN_CERTIFIED} or more for a certified mean). Mean {what} = {unit}")
    med_px = float(np.median([m["px"] for m in used]))
    if med_px < 6:
        warnings.append(f"the typical {what} is only {med_px:.1f} px: use higher magnification")
    if from_file:
        warnings.append("pixel size taken from the file metadata")
    for m in meas:
        m.pop("px")
    budget = [{"source": s, "type": ty, "u_nm": u, "contribution_percent": 100 * (u / uc) ** 2 if uc else 0.0, "basis": b}
              for s, ty, u, b, _ in terms]
    return {**_stamp(), **extra, "what": what, "image": name, "sha256": sha,
            "pixel_size_nm": px, "edge_level": edge_level,
            "result": {"mean_nm": mean, "sd_nm": sd, "median_nm": float(np.median(v)), "n": n,
                       "combined_standard_uncertainty_nm": uc, "coverage_factor": k,
                       "expanded_uncertainty_nm": big_u, "certified": certified, "statement": statement},
            "uncertainty_budget": budget, "measurements": meas, "warnings": warnings}


def write(cert: dict, out_dir: str) -> str:
    """certificate.json and measurements.csv in ``out_dir``."""
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "certificate.json"), "w", encoding="utf-8") as f:
        json.dump(cert, f, indent=1, ensure_ascii=False)
    with open(os.path.join(out_dir, "measurements.csv"), "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        if cert["mode"] == "areas":
            w.writerow(["number", "x_px", "y_px", "equivalent_diameter_nm", "expanded_uncertainty_nm", "area_nm2",
                        "feret_max_nm", "feret_min_nm", "shape", "length_nm", "width_nm", "inner_diameter_nm", "wall_nm"])
            for i, m in enumerate(cert["measurements"], 1):
                w.writerow([i, *m["point"], f"{m['value_nm']:.3f}", f"{m['expanded_uncertainty_nm']:.3f}",
                            f"{m['area_nm2']:.3f}", f"{m['feret_max_nm']:.3f}", f"{m['feret_min_nm']:.3f}", m["shape"],
                            f"{m['length_nm']:.3f}", f"{m['width_nm']:.3f}",
                            *([f"{m['inner']['diameter_nm']:.3f}", f"{m['inner']['wall_nm']:.3f}"] if "inner" in m else ["", ""])])
        else:
            w.writerow(["number", "x0_px", "y0_px", "x1_px", "y1_px", "value_nm", "expanded_uncertainty_nm", "edges_found", "in_mean"])
            for i, m in enumerate(cert["measurements"], 1):
                w.writerow([i, *m["line"], f"{m['value_nm']:.3f}", f"{m['expanded_uncertainty_nm']:.3f}", m["edges_found"], m["used"]])
    return os.path.join(out_dir, "certificate.json")


def report_html(cert: dict, image_path: str) -> str:
    """One-page HTML report: overlay, histogram, budget and table."""
    import html

    from .report import _png_b64, display8, load_gray

    a, _ = load_gray(os.fspath(image_path))
    h, w = a.shape
    r = cert["result"]
    esc = html.escape
    lw = max(1.0, w / 800)
    svg = [f'<svg viewBox="0 0 {w} {h}" style="max-width:100%;height:auto">'
           f'<image href="data:image/png;base64,{_png_b64(display8(a))}" width="{w}" height="{h}"/>']
    for i, m in enumerate(cert["measurements"], 1):
        if cert["mode"] == "areas":
            pts = " ".join(f"{x},{y}" for x, y in m["outline"])
            svg.append(f'<polygon points="{pts}" fill="none" stroke="#ffd400" stroke-width="{lw:.1f}">'
                       f'<title>{i}: {m["value_nm"]:.1f} nm</title></polygon>'
                       f'<text x="{m["point"][0]}" y="{m["point"][1]}" fill="#00c7ff" font-size="{10 * lw:.0f}">{i}</text>')
            continue
        x0, y0, x1, y1 = m["line"]
        col = "#ffd400" if m["used"] else "#ff4040"
        svg.append(f'<line x1="{x0}" y1="{y0}" x2="{x1}" y2="{y1}" stroke="{col}" stroke-width="{lw:.1f}">'
                   f'<title>{i}: {m["value_nm"]:.1f} nm</title></line>')
        if len(cert["measurements"]) <= 60:
            svg.append(f'<text x="{x1 + 2}" y="{y1}" fill="{col}" font-size="{10 * lw:.0f}">{i}</text>')
    svg.append("</svg>")
    values = [m["value_nm"] for m in cert["measurements"] if m["used"]]
    hist = ""
    if len(values) >= 5:
        cnt, edges = np.histogram(values, bins=min(25, max(5, int(math.sqrt(len(values)) * 2))))
        bw = 600 / len(cnt)
        bars = "".join(f'<rect x="{i * bw + 30:.1f}" y="{130 - 120 * c / max(cnt):.1f}" width="{bw - 2:.1f}" '
                       f'height="{120 * c / max(cnt):.1f}" fill="#4a6fa5"/>' for i, c in enumerate(cnt))
        hist = (f'<h2>Distribution</h2><svg viewBox="0 0 660 160" style="max-width:660px;width:100%">{bars}'
                f'<text x="30" y="150" font-size="12">{edges[0]:.0f}</text>'
                f'<text x="630" y="150" font-size="12" text-anchor="end">{edges[-1]:.0f} nm</text></svg>')
    budget = "".join(f'<tr><td>{esc(t["source"].replace("_", " "))}</td><td>{t["type"]}</td><td>{t["u_nm"]:.3g}</td>'
                     f'<td>{t["contribution_percent"]:.0f} %</td><td>{esc(t["basis"])}</td></tr>'
                     for t in cert["uncertainty_budget"])
    areas = cert["mode"] == "areas"
    by_shape = "".join(f'<tr><td>{esc(k)}</td><td>{s["n"]}</td><td>{s["mean_length_nm"]:.1f} ± {s["U_length_nm"]:.1f}</td>'
                       f'<td>{s["mean_width_nm"]:.1f} ± {s["U_width_nm"]:.1f}</td></tr>'
                       for k, s in cert.get("shapes", {}).items())
    if by_shape:
        by_shape = ('<h2>By shape (mean ± U, k = 2)</h2><table><tr><th>Shape</th><th>N</th><th>Length (nm)</th>'
                    f'<th>Width (nm)</th></tr>{by_shape}</table>')
    cols = "<th>Diameter (nm)</th><th>U (nm)</th><th>Area (nm²)</th><th>Shape</th><th>Length × width (nm)</th><th>Inside: diameter / wall (nm)</th>" if areas else "<th>nm</th><th>U (nm)</th><th>In mean</th>"
    how = ("objects picked by the user and outlined by PartiCert (equivalent circle diameter)" if areas else
           "lines drawn by the user, ends snapped to the edge by PartiCert" + (" (direction corrected)" if cert["across"] else ""))
    rows = "".join(f'<tr><td>{i}</td><td>{m["value_nm"]:.1f}</td><td>±{m["expanded_uncertainty_nm"]:.1f}</td>'
                   + (f'<td>{m["area_nm2"]:.4g}</td><td>{m["shape"]}</td><td>{m["length_nm"]:.1f} × {m["width_nm"]:.1f}</td>'
                      + (f'<td>{m["inner"]["diameter_nm"]:.1f} / {m["inner"]["wall_nm"]:.1f} ({m["inner"]["tone"]})</td></tr>'
                         if "inner" in m else "<td>-</td></tr>") if areas else
                      f'<td>{"yes" if m["used"] else "no edge: left out"}</td></tr>')
                   for i, m in enumerate(cert["measurements"], 1))
    warns = "".join(f"<li>{esc(x)}</li>" for x in cert["warnings"])
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><title>PartiCert manual measurement</title>
<style>body{{font:14px system-ui,sans-serif;max-width:900px;margin:2em auto;padding:0 1em;color:#1c2430}}
table{{border-collapse:collapse}}td,th{{border:1px solid #ccd;padding:3px 8px;text-align:left;vertical-align:top}}
.big{{font-size:17px;font-weight:600}}</style></head><body>
<h1>Manual measurement report</h1>
<p>{esc(cert["image"])} · {cert["pixel_size_nm"]:.4g} nm/px · {how}</p>
<p class="big">{esc(r["statement"])}</p>
<p>Median {r["median_nm"]:.1f} nm · SD {r["sd_nm"]:.1f} nm</p>
{f'<ul>{warns}</ul>' if warns else ''}
{''.join(svg)}
{by_shape}
{hist}
<h2>Uncertainty budget</h2><table><tr><th>Source</th><th>Type</th><th>u (nm)</th><th>Share</th><th>Basis</th></tr>{budget}</table>
<h2>Measurements</h2><table><tr><th>#</th>{cols}</tr>{rows}</table>
</body></html>"""


# -- areas: one click inside an object ----------------------------------------

def _mean_around(a, x, y, r=2):
    h, w = a.shape
    return float(np.median(a[max(0, y - r):min(h, y + r + 1), max(0, x - r):min(w, x + r + 1)]))


def _region(crop, seed, level, bright):
    """Connected region on the seed's side of ``level``, holes filled: (mask,
    window of ``crop`` it is given in, with room around it for a ring)."""
    from scipy import ndimage as ndi

    mask = crop >= level if bright else crop <= level
    lab, _ = ndi.label(mask)
    k = lab[seed]
    if not k:
        return None
    own = lab == k
    window = []
    for axis in (1, 0):
        at = np.flatnonzero(own.any(axis=axis))
        window.append(slice(max(int(at[0]) - 8, 0), int(at[-1]) + 9))
    window = tuple(window)
    return fill(own[window]), window


def _all_of(region, shape):
    """The mask of a region in the whole crop."""
    full = np.zeros(shape, dtype=bool)
    full[region[1]] = region[0]
    return full


def _outline_one(a, x, y, frac, noise):
    """(masks at the three edge levels, offset) of the object at (x, y), or a
    reason why it cannot be outlined."""

    h, w = a.shape
    if not (0 <= x < w and 0 <= y < h):
        return "outside the image"
    half = 32
    while True:
        y0, y1 = max(0, y - half), min(h, y + half + 1)
        x0, x1 = max(0, x - half), min(w, x + half + 1)
        crop = a[y0:y1, x0:x1]
        seed = (y - y0, x - x0)
        fg = _mean_around(a, x, y)
        result = None
        tails = dict(zip((5, 30, 70, 95), np.percentile(crop, (5, 30, 70, 95))))
        # Two first guesses of the background: the extreme of the window and a
        # value nearer its middle, for windows that also hold a black data bar.
        for bright, pct in ((True, 5), (False, 95), (True, 30), (False, 70)):
            if pct in (30, 70) and result is not None and result[0][0]:
                continue  # the first guess already closed around the point
            tail = tails[pct]
            contrast = fg - tail if bright else tail - fg
            if contrast < max(3.0 * noise, 1e-9):
                continue
            # Refine both levels from the region itself: core of the object and
            # a ring just outside it.
            obj, bg = fg, float(tail)
            reg = None
            for _ in range(3):
                reg = _region(crop, seed, bg + 0.5 * (obj - bg), bright)
                if reg is None:
                    break
                own, window = reg
                near = crop[window]
                core = shrink(own, 2)
                inner = grow(own, 2)
                ring = grow(inner, 5) & ~inner
                obj = float(np.median(near[core if core.any() else own]))
                if ring.any():
                    side = near[ring]
                    side = side[side < bg + 0.5 * (obj - bg)] if bright else side[side > bg + 0.5 * (obj - bg)]
                    if side.size:
                        bg = float(np.median(side))
            if reg is None or (obj - bg if bright else bg - obj) < max(3.0 * noise, 1e-9):
                continue
            regs = [_region(crop, seed, bg + f * (obj - bg), bright)
                    for f in (frac, max(0.05, frac - 0.15), min(0.95, frac + 0.15))]
            if any(r is None for r in regs):
                continue
            regs = [_all_of(r, crop.shape) for r in regs]
            big = regs[1]
            closed = not ((y0 > 0 and big[0].any()) or (y1 < h and big[-1].any())
                          or (x0 > 0 and big[:, 0].any()) or (x1 < w and big[:, -1].any())
                          or (y0 == 0 and big[0].any()) or (y1 == h and big[-1].any())
                          or (x0 == 0 and big[:, 0].any()) or (x1 == w and big[:, -1].any()))
            strength = (closed, abs(obj - bg))
            if result is None or strength > result[0]:
                result = (strength, regs)
        if result is None:
            if half < max(h, w):  # the window may lie wholly inside a large object
                half *= 2
                continue
            return "no object with a clear edge at this point"
        big = result[1][1]  # lowest level, largest region
        touches = ((y0 > 0 and big[0].any()) or (y1 < h and big[-1].any())
                   or (x0 > 0 and big[:, 0].any()) or (x1 < w and big[:, -1].any()))
        if not touches:
            break
        if half >= max(h, w):
            break
        half *= 2
    main = result[1][0]
    if main.sum() > 0.6 * h * w:
        return "the point is on the background"
    return result[1], (x0, y0)


def _neighbours(a, main, off, clicked=()):
    """One point inside each piece that the dark (or bright) seams leave of a
    region, so that a single click is enough to cut it from its neighbours.

    Only for regions that are clearly a group (a ragged outline), so that the
    texture of a single object does not cut it; pieces holding a clicked point
    already have their seed."""
    from scipy import ndimage as ndi
    from scipy.spatial import ConvexHull

    iy, ix = np.nonzero(main)
    if iy.size < 400:
        return []
    corners = np.concatenate([np.stack([ix + dx, iy + dy], axis=1) for dx in (-.5, .5) for dy in (-.5, .5)])
    if iy.size / ConvexHull(corners).volume >= 0.9:
        return []

    crop = a[off[1]:off[1] + main.shape[0], off[0]:off[0] + main.shape[1]]
    ring = grow(main, 6) & ~grow(main, 2)
    if not ring.any():
        return []
    fg, bg = float(np.median(crop[main])), float(np.median(crop[ring]))
    if fg == bg:
        return []
    toward = (fg - crop) / (fg - bg)
    # Seams: thinner than 15 px and darker than the faces around them (brighter
    # between dark objects).
    flat = ndi.grey_closing(crop, size=15) if fg > bg else ndi.grey_opening(crop, size=15)
    seam = (flat - crop) / (fg - bg)
    lab, k = ndi.label(shrink(main & (toward < 0.5) & (seam < 0.15), 5))
    if k < 2:
        return []
    sizes = np.bincount(lab.ravel())[1:]
    dist = ndi.distance_transform_edt(lab > 0)
    keep = [i + 1 for i in range(k) if sizes[i] >= max(100.0, 0.05 * main.sum())]
    if len(keep) < 2:
        return []
    taken = set()
    for x, y in clicked:
        px_, py_ = x - off[0], y - off[1]
        near = lab[max(0, py_ - 6):py_ + 7, max(0, px_ - 6):px_ + 7]
        taken.update(int(v) for v in np.unique(near) if v)
    keep = [i for i in keep if i not in taken]
    return [(int(x) + off[0], int(y) + off[1]) for y, x in ndi.maximum_position(dist, lab, keep)] if keep else []


def _split(a, main, off, seeds):
    """Cut one region holding several clicked points into the touching objects.

    Each point seeds a watershed on the gradient; two parts are kept apart only
    where the image shows a boundary (a line of background tone between them, or
    a narrow neck), so two clicks on one object still give one object.
    Returns [(point numbers, mask)]."""
    from scipy import ndimage as ndi

    ys, xs = np.nonzero(main)
    y0, y1 = max(0, ys.min() - 8), min(main.shape[0], ys.max() + 9)
    x0, x1 = max(0, xs.min() - 8), min(main.shape[1], xs.max() + 9)
    m = main[y0:y1, x0:x1]
    crop = a[off[1] + y0:off[1] + y1, off[0] + x0:off[0] + x1]
    markers = np.zeros(m.shape, dtype=np.int32)
    local = []
    for k, (i, sx, sy) in enumerate(seeds, 1):
        ly, lx = sy - off[1] - y0, sx - off[0] - x0
        local.append((ly, lx))
        yy, xx = np.ogrid[:m.shape[0], :m.shape[1]]
        markers[((yy - ly) ** 2 + (xx - lx) ** 2 <= 9) & m] = k
    markers[~grow(m)] = -1  # the background competes too
    grad = ndi.gaussian_gradient_magnitude(crop, 1.5)
    grad = (grad / max(float(grad.max()), 1e-9) * 65535).astype(np.uint16)
    lab = ndi.watershed_ift(grad, markers)
    lab = np.where(m & (lab > 0), lab, 0)
    # The outer rim the background flooded goes back to the nearest object, so
    # the outer edge stays where the region put it.
    iy, ix = ndi.distance_transform_edt(lab == 0, return_distances=False, return_indices=True)
    lab = np.where(m, lab[iy, ix], 0)
    ring = grow(m, 6) & ~grow(m, 2)
    fg = float(np.median(crop[m]))
    bg = float(np.median(crop[ring])) if ring.any() else float(np.median(crop[~m])) if (~m).any() else fg
    sign = 1.0 if fg >= bg else -1.0
    contrast = max(abs(fg - bg), 1e-9)
    # How far towards the background the darkest (or brightest) pixel nearby goes.
    toward = sign * (fg - (ndi.minimum_filter if sign > 0 else ndi.maximum_filter)(crop, 5)) / contrast
    n = len(seeds)
    group = list(range(n + 1))
    # Overlapping objects show no line, only a narrowing between their centres.
    inside = ndi.distance_transform_edt(m)

    def summit(p):
        """Climb from a clicked point to the middle of the object it is on."""
        while True:
            ya, xa = max(0, p[0] - 2), max(0, p[1] - 2)
            win = inside[ya:p[0] + 3, xa:p[1] + 3]
            if not win.size or win.max() <= inside[p]:
                return p
            dy, dx = np.unravel_index(int(np.argmax(win)), win.shape)
            p = (ya + int(dy), xa + int(dx))

    def narrows(i, j):
        if seeds[i - 1][0] < 0 or seeds[j - 1][0] < 0:  # only between the user's own clicks
            return None
        p, q = local[i - 1], local[j - 1]
        if not (0 <= p[0] < m.shape[0] and 0 <= p[1] < m.shape[1] and 0 <= q[0] < m.shape[0] and 0 <= q[1] < m.shape[1]):
            return None
        p, q = summit(p), summit(q)
        ys_ = np.linspace(p[0], q[0], 100).round().astype(int)
        xs_ = np.linspace(p[1], q[1], 100).round().astype(int)
        path = inside[ys_, xs_]
        low = float(path.min())
        return (p, q) if 0 < low < 0.9 * min(inside[p], inside[q]) else None

    def root(k):
        while group[k] != k:
            k = group[k]
        return k

    grown = {k: grow(lab == k) for k in range(1, n + 1)}
    areas = {k: int((lab == k).sum()) for k in range(1, n + 1)}
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            border = grown[i] & (lab == j)
            length = int(border.sum())
            if not length:
                continue
            smaller = 2 * math.sqrt(max(min(areas[i], areas[j]), 1) / math.pi)
            line = float(np.median(toward[border])) >= 0.2
            neck = length < 0.6 * smaller
            if (line or neck) and min(areas[i], areas[j]) >= 50:
                continue
            peaks = narrows(i, j)
            if peaks:
                pair = (lab == i) | (lab == j)
                # Cut along the line through the two points where circles of
                # these centres and radii would cross.
                gy, gx = np.indices(m.shape)
                power = [(gy - p[0]) ** 2 + (gx - p[1]) ** 2 - inside[p] ** 2 for p in peaks]
                lab = np.where(pair, np.where(power[1] < power[0], j, i), lab)
            else:
                group[root(j)] = root(i)
    out = []
    for r in sorted({root(k) for k in range(1, n + 1)}):
        members = [k for k in range(1, n + 1) if root(k) == r]
        part = fill(np.isin(lab, members))
        # Trim the slivers the cut leaves along the seams.
        opened, _ = ndi.label(ndi.binary_opening(part, iterations=2))
        ly, lx = local[members[0] - 1]
        if 0 <= ly < opened.shape[0] and 0 <= lx < opened.shape[1] and opened[ly, lx]:
            part = opened == opened[ly, lx]
        full = np.zeros(main.shape, dtype=bool)
        full[y0:y1, x0:x1] = part
        out.append(([seeds[k - 1][0] for k in members], full))
    return out


CUT = "the outline runs to the image border (object cut off, or no closed edge at this point)"


BY_STRIP = "the object is cut off by the information strip"
IN_STRIP = "the point is on the information strip"


def _strip(a):
    """Rows (first, last + 1) of a white strip with dark text that crosses the
    image, or was left at its bottom (most bars there are removed when the file
    is read); None if there is none."""
    h, w = a.shape
    low, high = float(a.min()), float(a.max())
    if high <= low or h < 40:
        return None
    white = (a >= high - 0.06 * (high - low)).mean(axis=1)
    dark = (a <= low + 0.35 * (high - low)).mean(axis=1)
    best, first, last = (0, 0), None, 0
    for y in np.flatnonzero(white >= 0.6):
        if first is None or y - last > 4:  # up to three rows of dense text in between
            first = y
        last = y
        if last + 1 - first > best[1] - best[0]:
            best = (int(first), int(last) + 1)
    y0, y1 = best
    if not 12 <= y1 - y0 <= h / 4 or y0 < 8:
        return None
    outside = np.concatenate([white[y0 - 4:y0 - 1], white[y1 + 1:y1 + 4]])
    if outside.max() > 0.4 or white[y0:y1].mean() < 0.8 or dark[y0 + 4:y1 - 4].max() < 0.03:
        return None
    return y0 - 1, min(h, y1 + 1)  # with the blurred row of its edges


def _without_strip(raw):
    """(strip, image with it painted as background): its white would join the
    objects beside it."""
    strip = _strip(raw)
    if strip:
        raw = raw.copy()
        raw[strip[0]:strip[1]] = np.median(np.delete(raw, np.s_[strip[0]:strip[1]], axis=0))
    return strip, raw


def _prepared(raw):
    """(strip, image without it, the same smoothed, noise of its pixels)."""
    strip, raw = _without_strip(raw)
    d = np.abs(np.diff(raw, axis=1))
    return strip, raw, _smooth(raw), float(1.4826 * np.median(d) / math.sqrt(2)) if d.size else 0.0


def _cut(mask, off, shape, strip=None):
    """Whether a mask placed at ``off`` reaches the border of the image or the
    information strip."""
    ys, xs = np.nonzero(mask)
    if strip and ys.size and ((ys + off[1] >= strip[0] - 1) & (ys + off[1] <= strip[1])).any():
        return True
    return bool(ys.size) and bool(xs.min() + off[0] <= 0 or ys.min() + off[1] <= 0
                                  or xs.max() + off[0] >= shape[1] - 1 or ys.max() + off[1] >= shape[0] - 1)


def _outward(a, masks, off, frac):
    """Each object of ``masks`` extended to the grey level ``frac`` of its own
    contrast (towards the faint outer ramp) without entering a neighbour."""
    from scipy import ndimage as ndi

    h, w = masks[0].shape
    crop = a[off[1]:off[1] + h, off[0]:off[0] + w]
    every = np.logical_or.reduce(masks)
    ring = grow(every, 14) & ~grow(every, 7)
    out = []
    for mask in masks:
        core = shrink(mask, 3)
        obj = float(np.median(crop[core if core.any() else mask]))
        bg = float(np.median(crop[ring])) if ring.any() else obj
        level = bg + frac * (obj - bg)
        beyond = crop >= level if obj >= bg else crop <= level
        out.append(ndi.binary_dilation(mask, iterations=8, mask=mask | (beyond & ~every)))
    return out


# -- rounded objects: the edge found along rays from the click ----------------
# For grainy images or objects lying on a textured background, where growing a
# region from the click leaks or fails.

_STEPS = (-2, -1, 0, 1, 2)


def _ring_path(score):
    """Radius index per angle: the closed, smooth path of largest total score."""
    n, m = score.shape
    # Best total of a path that ends at each radius, three turns in a row. Two
    # columns on each side stand for the radii that do not exist.
    acc = np.full((3 * n, m + 4), -np.inf)
    acc[0, 2:-2] = score[0]
    best, one = np.empty(m), np.empty(m)
    for i in range(1, 3 * n):
        last = acc[i - 1]
        np.maximum(last[:-4], last[4:], out=best)  # two steps away
        best -= 3.0
        np.maximum(last[1:-3], last[3:-1], out=one)
        np.maximum(best, one, out=best)
        best -= 3.0
        np.maximum(best, last[2:-2], out=best)
        np.add(best, score[i % n], out=acc[i, 2:-2])
    path = np.zeros(3 * n, dtype=int)
    p = path[-1] = int(acc[-1, 2:-2].argmax())
    for i in range(3 * n - 1, 0, -1):
        near = acc[i - 1, p:p + 5].tolist()  # radii p - 2 to p + 2
        p -= max(_STEPS, key=lambda d: near[2 - d] - 3.0 * abs(d))  # the first of equals
        path[i - 1] = p
    return path[n:2 * n]


def _rays(a, x, y, rmax, sign, n=90, band=4):
    """Outline around (x, y) within ``rmax``: centre, angles, radius and edge
    contrast per angle, and the profiles (angle x radius)."""
    from scipy import ndimage as ndi

    r = np.arange(0, rmax + band + 1.0)
    th = np.linspace(0, 2 * math.pi, n, endpoint=False)
    cx, cy = float(x), float(y)
    k = np.arange(3, int(rmax))
    lo = np.maximum(0, k - band)
    for it in range(3):
        prof = sign * ndi.map_coordinates(a, [cy + np.outer(np.sin(th), r), cx + np.outer(np.cos(th), r)],
                                          order=1, mode="nearest")
        c = np.concatenate([np.zeros((n, 1)), np.cumsum(prof, axis=1)], axis=1)
        score = (c[:, k] - c[:, lo]) / (k - lo) - (c[:, k + band] - c[:, k]) / band
        idx = _ring_path(score)
        if it == 2:  # trim what sticks out (a fibre, a small neighbour)
            med = np.median(k[idx])
            allowed = (k >= 0.7 * med) & (k <= 1.15 * med)
            idx = _ring_path(np.where(allowed[None, :], score, -1e9))
        rad = k[idx].astype(float)
        cx_new, cy_new = cx + float(np.mean(rad * np.cos(th))), cy + float(np.mean(rad * np.sin(th)))
        if it < 2:
            cx, cy = cx_new, cy_new
    return cx, cy, th, rad, score[np.arange(n), idx], prof


def _blurred(a):
    from scipy import ndimage as ndi

    b = ndi.gaussian_filter(a, 1.2)
    return b, float(b.std())


def _round_one(a, x, y, frac, noise, blurred=None):
    """Like _outline_one for a roughly round object."""
    from PIL import Image, ImageDraw

    h, w = a.shape
    if not (0 <= x < w and 0 <= y < h):
        return "outside the image"
    b, spread = blurred or _blurred(a)
    limit = min(400, max(h, w) // 2)
    best, rmax = None, 16
    while True:
        for sign in (1.0, -1.0):
            res = _rays(b, x, y, rmax, sign)
            strength = float(np.median(res[4]))
            inside_window = np.percentile(res[3], 90) < 0.9 * rmax
            if inside_window and (best is None or strength > 1.1 * best[0]):
                best = (strength, res, sign)
        if rmax >= limit:
            break
        rmax = min(limit, rmax * 2)
    if best is None:
        return "no rounded object found at this point"
    strength, (cx, cy, th, rad, sc, prof), sign = best
    weak = strength < RAY_CONTRAST * noise and strength < RAY_SHARE * spread
    if strength < max(noise, 1e-9) or weak or np.mean(sc > 0.3 * strength) < 0.75:
        return "no closed edge around this point"
    # Sub-pixel edge and its width from the profiles lined up at the edge.
    off = np.arange(-8, 9)
    cols = np.clip(rad[:, None].astype(int) + off[None, :], 0, prof.shape[1] - 1)
    edge = np.median(prof[np.arange(len(rad))[:, None], cols], axis=0)
    inner, outer = np.median(edge[:5]), np.median(edge[-5:])
    shifts = []
    for f in (frac, max(0.05, frac - 0.15), min(0.95, frac + 0.15)):
        level = outer + f * (inner - outer)
        hit = np.flatnonzero((edge[:-1] >= level) & (edge[1:] < level))
        if not hit.size:
            return "no closed edge around this point"
        i = hit[np.argmin(np.abs(off[hit]))]
        shifts.append(off[i] + (edge[i] - level) / (edge[i] - edge[i + 1]) - 0.5)
    masks = []
    pad = int(rad.max() + 12)
    x0, y0 = max(0, int(cx) - pad), max(0, int(cy) - pad)
    size = (min(w, int(cx) + pad) - x0, min(h, int(cy) + pad) - y0)
    for s in shifts:
        rr = np.maximum(rad + s, 1.0)
        pts = list(zip((cx - x0 + rr * np.cos(th)) * 4 + 2, (cy - y0 + rr * np.sin(th)) * 4 + 2))
        im = Image.new("L", (size[0] * 4, size[1] * 4), 0)
        ImageDraw.Draw(im).polygon(pts, fill=1)
        masks.append(np.asarray(im)[2::4, 2::4] > 0)
    if (x0 == 0 and masks[0][:, 0].any()) or (y0 == 0 and masks[0][0].any()) \
            or (x0 + size[0] == w and masks[0][:, -1].any()) or (y0 + size[1] == h and masks[0][-1].any()):
        return "the object is cut by the image border"
    return masks, (x0, y0), float(rad.std() / rad.mean())


# -- scale bar ----------------------------------------------------------------

def scale_bar(image, x0, y0, x1, y1) -> dict:
    """Exact length, in pixels, of a horizontal scale bar roughly traced from
    (x0, y0) to (x1, y1): each end is moved to the outermost pixel of the bar.
    ``image`` must include the data bar."""
    a = np.asarray(image, dtype=np.float64)
    h, w = a.shape
    xa, xb = sorted((int(round(x0)), int(round(x1))))
    ym = int(round((y0 + y1) / 2))
    reach = max(10, int(0.1 * (xb - xa)))
    if not (0 <= ym < h) or xb - xa < 5:
        raise ValueError("trace along the scale bar from one end to the other")
    rows = range(max(0, ym - 6), min(h, ym + 7))
    around = a[max(0, ym - 25):min(h, ym + 26), max(0, xa - reach):min(w, xb + reach + 1)]
    base = float(np.median(around))
    seg = a[rows.start:rows.stop, max(0, xa):min(w, xb + 1)]
    found = []
    for colour in (float(np.percentile(seg, 98)), float(np.percentile(seg, 2))):
        if abs(colour - base) < 40:
            continue
        match = np.abs(a[rows.start:rows.stop] - colour) < 0.4 * abs(colour - base)
        cover = match[:, max(0, xa):min(w, xb + 1)].sum(axis=1)
        i = int(cover.argmax())
        if cover[i] < 0.25 * (xb - xa):
            continue
        row, ends = match[i], []
        for x, out in ((xa, -1), (xb, 1)):
            near = np.flatnonzero(row[max(0, x - reach):min(w, x + reach + 1)]) + max(0, x - reach)
            if not near.size:
                break
            k = int(near[np.argmin(np.abs(near - x))])
            while 0 <= k + out < w and row[k + out]:
                k += out
            ends.append(k)
        if len(ends) == 2:
            found.append((int(cover[i]), ends, rows.start + i))
    if not found:
        raise ValueError("no scale bar found along that line")
    found.sort(key=lambda f: -f[0])
    _, ends, yb = found[0]
    if len(found) == 2:
        # A bar inside a box of the opposite tone: keep the bar, not the box.
        short, long_ = sorted(found, key=lambda f: f[1][1] - f[1][0])
        if (long_[1][0] <= short[1][0] and short[1][1] <= long_[1][1]
                and short[1][1] - short[1][0] >= 0.6 * (long_[1][1] - long_[1][0])):
            _, ends, yb = short
    return {"length_px": ends[1] - ends[0] + 1, "x0": ends[0], "x1": ends[1], "y": yb}


# -- shape of an outlined object ------------------------------------------------

def _rect(points):
    """Length and width (px) of the smallest rectangle around outline pixels."""
    best = None
    for th in np.linspace(0, math.pi / 2, 90, endpoint=False):
        u = points @ np.array([math.cos(th), math.sin(th)])
        v = points @ np.array([-math.sin(th), math.cos(th)])
        a, b = u.max() - u.min() + 1.0, v.max() - v.min() + 1.0
        if best is None or a * b < best[0]:
            best = (a * b, max(a, b), min(a, b))
    return best[1], best[2]


def _thin_rod(mask) -> bool:
    """A straight, smooth rod a few pixels wide. Its half-height outline is right,
    and the other candidates of the chooser only fatten it (16 to 20 % on synthetic
    rods 6 to 8 px wide, validation/results/shape_click.txt)."""
    length, width = _rect(np.array(_contour(mask, (0, 0)), dtype=float))
    return width < 14 and length >= 3 * width and _solidity(mask) >= 0.8


_TH = (np.arange(72) + 0.5) / 72 * 2 * math.pi - math.pi


def _low(radius):
    """Radius per angle without the detail finer than 8 waves around the
    outline: that is noise and pixel steps, not shape."""
    f = np.fft.rfft(radius)
    f[9:] = 0
    return np.fft.irfft(f, len(radius))


def _ideal_shapes() -> list:
    """(name, radius per angle) of ideal outlines, for equal areas."""
    c, s = np.maximum(np.abs(np.cos(_TH)), 1e-9), np.maximum(np.abs(np.sin(_TH)), 1e-9)
    out = [("sphere / disc", np.ones(72))]
    for name, k in (("hexagon or faceted", 6), ("triangle", 3)):
        apothem = 1 / math.sqrt(k / math.pi * math.tan(math.pi / k))
        out.append((name, apothem / np.cos((_TH + math.pi) % (2 * math.pi / k) - math.pi / k)))
    for q in (1.0, 1.1, 1.2, 1.35, 1.5, 1.7):
        side = math.sqrt(math.pi) / 2
        name = "cube / square" if q < 1.25 else "rectangle"
        out.append((name, np.minimum(side * math.sqrt(q) / c, side / math.sqrt(q) / s)))
    for q in (1.2, 1.3, 1.4, 1.5, 1.6, 1.75):
        out.append(("ellipse / oval", 1 / np.sqrt(c * c / q + s * s * q)))
    return [(name, _low(r)) for name, r in out]


_IDEAL = _ideal_shapes()


def _closest_shape(mask):
    """(name, misfit, allowed misfit) of the ideal shape closest to a mask.

    The outline is compared as a whole, at every rotation, so a rough outline
    does not hide the shape as it does in a corner or a convexity test. The
    misfit is the rms difference of the radius, relative to the mean radius."""
    from scipy import ndimage as ndi

    ys, xs = np.nonzero(mask)
    cy, cx, r0 = ys.mean(), xs.mean(), math.sqrt(ys.size / math.pi)
    r = np.arange(0, np.hypot(ys - cy, xs - cx).max() + 2, 0.25)
    inside = ndi.map_coordinates(mask.astype(float), [cy + np.outer(np.sin(_TH), r), cx + np.outer(np.cos(_TH), r)],
                                 order=1)
    rad = _low((inside >= 0.5).sum(axis=1) * 0.25 / r0)
    f = np.fft.fft(rad)
    best = {}
    for name, ideal in _IDEAL:
        match = np.fft.ifft(f * np.conj(np.fft.fft(ideal))).real.max()
        misfit = math.sqrt(max(0.0, float(rad @ rad + ideal @ ideal - 2 * match) / rad.size))
        best[name] = min(misfit, best.get(name, math.inf))
    name = min(best, key=best.get)
    if name == "hexagon or faceted" and best["sphere / disc"] - best[name] < 0.006:
        name = "sphere / disc"  # facets that cannot be told from roughness
    return name, best[name], 0.05 + 0.4 / r0


def _along(mask):
    """Position of each pixel along the longest axis, from the middle, and half
    the length."""
    ys, xs = np.nonzero(mask)
    pts = np.stack([xs - xs.mean(), ys - ys.mean()], axis=1)
    u = pts @ np.linalg.eigh(np.cov(pts.T))[1][:, 1]
    return np.abs(u - (u.max() + u.min()) / 2), (u.max() - u.min()) / 2


def _inside(mask, off, whole, whole_off) -> bool:
    """Is ``mask`` a part of the clearly larger ``whole``?"""
    ys, xs = np.nonzero(mask)
    ys, xs = ys + off[1] - whole_off[1], xs + off[0] - whole_off[0]
    ok = (ys >= 0) & (xs >= 0) & (ys < whole.shape[0]) & (xs < whole.shape[1])
    return whole.sum() > 1.2 * len(ys) and whole[ys[ok], xs[ok]].sum() > 0.95 * len(ys)


def _middle_width(mask) -> float:
    """Mean width over the middle 40 % of an elongated mask, in pixels."""
    u, half = _along(mask)
    reach = 0.4 * half
    return np.count_nonzero(u < reach) / (2 * reach)


def _taper(mask) -> float:
    """Width towards the ends of an elongated mask over its width in the
    middle: 1 for a straight rod, about 0.8 for an oval."""
    u, half = _along(mask)
    u = u / half
    middle, ends = np.count_nonzero(u < 0.2) / 0.2, np.count_nonzero((u > 0.5) & (u < 0.65)) / 0.15
    return ends / max(middle, 1e-9)


def _describe(mask, edge, crop, noise, px, rays=False) -> dict:
    """Shape class, length and width, and what is inside."""
    from scipy import ndimage as ndi
    from scipy.spatial import ConvexHull

    pts = np.array(edge, dtype=float)
    area = float(mask.sum())
    length, width = _rect(pts)
    corners = np.concatenate([pts + np.array(d) for d in ((-.5, -.5), (.5, -.5), (-.5, .5), (.5, .5))])
    solidity = min(1.0, area / ConvexHull(corners).volume)
    filled = min(1.0, area / (length * width))
    long = length >= 1.8 * width
    oval = long and filled > 0.65 and solidity > 0.85 and _taper(mask) < 0.9
    if long and filled > 0.65 and not oval:
        # A straight rod: the mean width of its middle part averages out the pixel
        # staircase and a rough edge, which only widen the rectangle, and does not
        # depend on the shape of the ends.
        width = min(width, _middle_width(mask))
    ys, xs = np.nonzero(mask)
    th = np.arctan2(ys - ys.mean(), xs - xs.mean())
    reach = np.zeros(72)
    np.maximum.at(reach, ((th + math.pi) / (2 * math.pi) * 72).astype(int) % 72, np.hypot(ys - ys.mean(), xs - xs.mean()))
    reach = ndi.uniform_filter1d(reach, 3, mode="wrap")
    peaks = int(np.sum((reach > np.roll(reach, 1)) & (reach >= np.roll(reach, -1)) & (reach > 1.1 * np.median(reach))))
    aspect = length / width
    closest, misfit, allowed = _closest_shape(mask)
    if width < 10:
        kind = "too small to tell (under 10 px)"
    elif aspect < 1.8 and solidity >= 0.8 and misfit <= allowed:
        kind = closest
    elif solidity < 0.85:
        kind = "star or branched" if peaks >= 4 and aspect < 1.6 else "irregular / amorphous"
    elif oval:
        kind = "ellipse / oval"
    elif aspect >= 1.8:
        kind = "rod" if filled > 0.7 else "elongated, irregular"
    else:
        kind = "irregular / amorphous"
    out = {"shape": kind, "length_nm": length * px, "width_nm": width * px, "aspect_ratio": aspect,
           "solidity": solidity}

    # What is inside: a part with a clearly different grey level that does not
    # reach the edge (hollow centre, core of a core-shell particle).
    core = shrink(mask, 3)
    vals = crop[core]
    if vals.size < 60 or np.ptp(vals) < 20.0:
        return out
    hist, bins = np.histogram(vals, 128)
    mid = (bins[:-1] + bins[1:]) / 2
    n1 = np.cumsum(hist)
    s1 = np.cumsum(hist * mid)
    n2 = n1[-1] - n1
    with np.errstate(invalid="ignore", divide="ignore"):
        between = n1 * n2 * (s1 / n1 - (s1[-1] - s1) / n2) ** 2
    cut = mid[int(np.nanargmax(between))]
    if not (vals > cut).any() or not (vals <= cut).any():
        return out
    step = abs(vals[vals > cut].mean() - vals[vals <= cut].mean())
    if step < max(2.0 * noise, 20.0):
        return out
    rim = core & ~shrink(core, 2)
    for side in (crop > cut, crop <= cut):
        lab, k = ndi.label(ndi.binary_opening(side & core, iterations=1))
        if not k:
            continue
        big = 1 + int(np.argmax(np.bincount(lab.ravel())[1:]))
        inner = fill(lab == big)
        frac = inner.sum() / area
        if not 0.06 <= frac <= 0.8 or (inner & rim).sum() > 0.05 * rim.sum():
            continue
        iy, ix = np.nonzero(inner & ~shrink(inner))
        il, iw = _rect(np.stack([ix, iy], axis=1).astype(float))
        if inner.sum() / (il * iw) < 0.55:
            continue
        out["inner"] = {"diameter_nm": 2 * math.sqrt(inner.sum() / math.pi) * px, "width_nm": iw * px,
                        "length_nm": il * px, "wall_nm": (width - iw) / 2 * px,
                        "tone": "brighter" if side[inner].all() and crop[inner].mean() > cut else "darker"}
        break
    return out


def _contour(mask, off):
    """Outline of a mask as one ordered list of boundary pixels (x, y)."""
    ys, xs = np.nonzero(mask)
    y, x = int(ys[0]), int(xs[0])
    dirs = [(-1, 0), (-1, 1), (0, 1), (1, 1), (1, 0), (1, -1), (0, -1), (-1, -1)]
    h, w = mask.shape
    path, start, d = [(x, y)], (y, x), 6
    for _ in range(4 * mask.size):
        for i in range(8):
            k = (d + 1 + i) % 8
            ny, nx = y + dirs[k][0], x + dirs[k][1]
            if 0 <= ny < h and 0 <= nx < w and mask[ny, nx]:
                y, x, d = ny, nx, (k + 4) % 8
                break
        else:
            break
        if (y, x) == start:
            break
        path.append((x, y))
    return [[int(px_ + off[0]), int(py_ + off[1])] for px_, py_ in path]


# On real micrographs, outlines below this solidity were wrong (mostly a whole
# cluster taken as one particle) in 85 to 100 % of cases.
CONCAVE = 0.88
# An outline is marked when its diameter changes by more than this share between
# the looser and the tighter edge (validation/results/blurred_edges.txt).
BLUR = 0.18
BLURRED = ("blurred edge: its size depends a lot on where on the edge it is taken (here, at half height); if the halo "
           "around it is part of the particle, choose the outer edge (edge level 0.2)")
SECOND = "found on a second attempt and its edge is blurred; check that the outline follows it"


ROUNDED = ("outlined as a rounded object, but it does not look round (corners may have been cut); check it on the "
           "image or outline it yourself with points (polygon)")

LAYER = ("there is a fainter layer around the outline (shell, coating or halo). If it is part of the particle, "
         "outline the whole with the oval or with points (polygon)")


def _layer(mask, raw, off) -> bool:
    """True if a fainter layer with an outer edge of its own surrounds the
    outline: outside the edge the grey level stays at a plateau and then drops."""
    from scipy import ndimage as ndi

    reach = int(min(40, max(12, 1.2 * math.sqrt(mask.sum() / math.pi)))) + 8
    m = np.pad(mask, reach)
    y0, x0 = off[1] - reach, off[0] - reach
    view = raw[max(y0, 0):y0 + m.shape[0], max(x0, 0):x0 + m.shape[1]]
    m = m[max(-y0, 0):, max(-x0, 0):][:view.shape[0], :view.shape[1]]
    d = np.ceil(ndi.distance_transform_edt(~m)).astype(int)
    if (d > 0).sum() < 50:
        return False
    ring = np.array([np.median(view[d == k]) if np.count_nonzero(d == k) > 8 else np.nan for k in range(1, reach + 1)])
    ring = ring[~np.isnan(ring)]
    core = view[m & ~shrink(m, 6) & shrink(m, 2)]
    if ring.size < 14 or core.size < 8:
        return False
    far = float(np.median(ring[-5:]))
    step = float(np.median(core)) - far
    if abs(step) < 1e-6:
        return False
    rel = (ring - far) / step  # 1 inside, 0 far away
    for k in range(6, ring.size - 5):  # the drop from ring k - 1 to ring k + 2
        flat = rel[2:k]
        drop = flat[-3:].mean() - rel[k + 2]
        if flat.mean() > 0.12 and drop > 0.6 * flat.mean() and flat.max() - flat.min() < 0.35 * flat.mean() \
                and np.abs(rel[k + 2:]).max() < 0.4 * flat.mean():
            return True
    return False


def _solidity(mask) -> float:
    """Area of a mask over the area of its convex hull."""
    from scipy.spatial import ConvexHull

    size = int(np.count_nonzero(mask))
    if size < 3:
        return 1.0
    # Only the first and last pixel of each row can be on the hull.
    ys = np.flatnonzero(mask.any(axis=1))
    left = mask[ys].argmax(axis=1) - 0.5
    right = mask.shape[1] - mask[ys][:, ::-1].argmax(axis=1) - 0.5
    corners = np.concatenate([np.stack([xs, ys + dy], axis=1) for xs in (left, right) for dy in (-0.5, 0.5)])
    return float(size / ConvexHull(corners).volume)  # .volume is the area in 2-D


# Depth of the second deepest notch of an outline, as a share of its diameter,
# from which it is taken for several touching particles. A group of round
# particles can fill its convex hull well (four in a square: 0.9) but always has
# two notches or more; one irregular particle seldom has two this deep.
TWO_NOTCHES = 0.06


def _second_notch(mask) -> float:
    """Depth of the second deepest notch over the equivalent diameter."""
    from scipy import ndimage as ndi
    from scipy.spatial import ConvexHull

    b = max(1, math.ceil(max(mask.shape) / 250))  # large outlines on a reduced copy
    if b > 1:
        h, w = (math.ceil(n / b) * b for n in mask.shape)
        full = np.zeros((h, w))
        full[:mask.shape[0], :mask.shape[1]] = mask
        mask = full.reshape(h // b, b, w // b, b).mean(axis=(1, 3)) > 0.5
    size = 2 * math.sqrt(np.count_nonzero(mask) / math.pi)
    if size < 8:  # too few pixels to have a shape
        return 0.0
    # Pixel steps are not notches.
    m = ndi.gaussian_filter(np.pad(mask, 4).astype(float), max(0.7, 0.02 * size)) > 0.5
    ys, xs = np.nonzero(m)
    if ys.size < 20:
        return 0.0
    corners = np.concatenate([np.stack([xs + dx, ys + dy], axis=1) for dx in (-.5, .5) for dy in (-.5, .5)])
    gy, gx = np.indices(m.shape)
    # Distance inside the hull: to its nearest side.
    depth = np.min([-(nx * gx + ny * gy + c) for nx, ny, c in ConvexHull(corners).equations], axis=0)
    lab, k = ndi.label((depth > 0) & ~m)
    return float(np.sort(ndi.maximum(depth, lab, range(1, k + 1)))[-2] / size) if k > 1 else 0.0


def _holds(mask: np.ndarray, x: int, y: int, reach: int = 3) -> bool:
    """True if (x, y) lies in ``mask`` or within ``reach`` pixels of it."""
    return bool(mask[max(y - reach, 0):y + reach + 1, max(x - reach, 0):x + reach + 1].any())


NOTCHES = ("the outline has deep notches, so it is probably several touching particles; click each one, "
           "or outline it yourself with points (polygon). Fine if it is one irregular particle")


ISOLATED = ("cut from a group of touching particles; check that the outline follows the one you clicked")


# How far the body or rim of an outline differs from the ring around it, in
# spreads of the ring. Below MIN_STAND_OUT it is taken for noise (23 % of
# background clicks, none of 310 correct particles); below FAINT it is only
# marked, because higher cut-offs lose real particles on grainy HRTEM.
MIN_STAND_OUT, FAINT = 0.6, 1.5


def _stand_out(mask, raw, off) -> float:
    """Contrast of the outline placed at ``off`` against the ring around it."""

    pad = 9
    m = np.pad(mask, pad)
    y0, x0 = off[1] - pad, off[0] - pad
    view = raw[max(y0, 0):y0 + m.shape[0], max(x0, 0):x0 + m.shape[1]]
    m = m[max(-y0, 0):, max(-x0, 0):][:view.shape[0], :view.shape[1]]
    ring = grow(m, 8) & ~grow(m, 2)
    if not m.any() or not ring.any():
        return math.inf
    around = view[ring]
    mid = float(np.median(around))
    spread = 1.4826 * float(np.median(np.abs(around - mid))) + 1e-6
    rim = m & ~shrink(m, 2)
    return max(abs(float(np.median(view[part])) - mid) for part in (m, rim)) / spread


def _measure_mask(main, lo, hi, off, a, noise, px, pixel_size_u, rays, point) -> dict:
    """The measurement of one object from its mask (and a looser and a tighter
    one, for the edge uncertainty), placed at ``off`` in the image ``a``."""
    area_px = int(main.sum())
    ecd = 2 * math.sqrt(area_px / math.pi)
    # Larger region (lower level) and smaller region (higher level).
    ecd_lo, ecd_hi = (2 * math.sqrt(int(r.sum()) / math.pi) for r in (lo, hi))
    u_rep = 0.5 / math.sqrt(max(ecd, 1.0))  # pixel counting on the outline
    u1 = math.sqrt((u_rep * px) ** 2 + (pixel_size_u * ecd * px) ** 2 + ((ecd_lo - ecd_hi) * px) ** 2 / 12)
    theta = np.linspace(0, math.pi, 90, endpoint=False)
    edge = _contour(main, off)
    proj = np.array(edge, dtype=float) @ np.stack([np.cos(theta), np.sin(theta)])
    feret = proj.max(axis=0) - proj.min(axis=0) + 1.0
    return {"check": _solidity(main) < CONCAVE or _second_notch(main) > TWO_NOTCHES, "point": point, "value_nm": ecd * px,
            "low_nm": ecd_lo * px, "high_nm": ecd_hi * px,
            "u_rep_nm": u_rep * px, "expanded_uncertainty_nm": 2 * u1, "area_nm2": area_px * px * px,
            "feret_max_nm": float(feret.max()) * px, "feret_min_nm": float(feret.min()) * px,
            "outline": edge, "edges_found": True, "used": True, "px": ecd,
            **_describe(main, edge, a[off[1]:off[1] + main.shape[0], off[0]:off[0] + main.shape[1]],
                        noise * 0.4, px, rays)}


def _shape_means(meas, pixel_size_u=None) -> dict:
    """Mean length and width of each shape, each with its expanded uncertainty
    (k = 2): scatter between objects, pixel size, where the edge is taken (the
    same shift of the boundary as in the diameter) and which boundary is the
    object (U_OUTLINE)."""
    pixel_size_u = DEFAULT_PIXEL_U if pixel_size_u is None else pixel_size_u
    groups = {}
    for m in meas:
        groups.setdefault(m["shape"], []).append(m)
    shapes = {}
    for shape, g in groups.items():
        n = len(g)
        edge = float(np.mean([abs(m["low_nm"] - m["high_nm"]) for m in g])) / math.sqrt(12)
        s = shapes[shape] = {"n": n}
        for name in ("length", "width"):
            v = np.array([m[f"{name}_nm"] for m in g])
            mean = float(v.mean())
            scatter = float(v.std(ddof=1)) / math.sqrt(n) if n > 1 else 0.0
            s[f"mean_{name}_nm"] = mean
            s[f"U_{name}_nm"] = 2 * math.sqrt(scatter ** 2 + edge ** 2 + (pixel_size_u * mean) ** 2
                                             + (U_OUTLINE * mean) ** 2)
    return shapes


# Standard uncertainty of a one-click outline found without a second opinion,
# or of snapped line edges, as a share of the size: what 95 % coverage of annotated public images
# needs when the edge is right (validation/manual_coverage.py, line_coverage.py).
U_OUTLINE = 0.07
# No signal found tells most wrong outlines of this method from right ones
# (validation/flag_study.py), so the certificate says how often they are wrong.
UNMARKED = ("an outline without a mark can still be wrong: on annotated public images about 1 in 7 was (1 in 4 "
            "to 1 in 5 on SEM, bacteria and cell images); check every outline on the image")


class _Candidates:
    """The candidates of chooser.py for a click, worked out when first needed."""

    def __init__(self, *click):
        self.click, self.found = click, None

    def get(self):
        from .chooser import candidates

        if self.found is None:
            self.found = candidates(*self.click)
        return self.found


def _better(a, gm, x, y, main, off, cands):
    from .chooser import better

    return better(a, gm, x, y, main, off, _solidity(main) < CONCAVE, cands.get())


def _features(raw, a, gm, stats, x, y, mask, off, cands):
    from .background import features

    return features(raw, a, gm, stats, x, y, mask, off, cands.get() if cands else None)


def _key(mask, off):
    """An outline as part of a key."""
    return off, mask.shape, hashlib.sha256(np.packbits(mask)).digest()


def measure_areas(image, points, pixel_size_nm=None, *, shape="auto", edge_level=0.5,
                  pixel_size_u=DEFAULT_PIXEL_U, choose=True) -> dict:
    """Area and equivalent circle diameter of the object under each point.

    ``points``: (x, y) in pixels of the analysed image, one inside each object.
    The object is grown from the point up to the edge (``edge_level`` of the
    local contrast, sub-pixel by counting at that level) and holes are filled.
    Of touching objects outlined together, the clicked one is cut out when it
    can be told from the others (particert.cluster); otherwise the group is marked.

    ``shape``: "any" grows the region from the point; "round" looks for the
    edge along rays (for grainy images or a textured background; convex,
    roughly round objects only); "auto" uses "any" and, where that fails,
    "round".

    ``choose``: for an object that was not separated from a neighbour, compare
    the outline with other candidates and keep the one that looks most like a
    particle (particert.chooser); only at the half-height edge."""
    arr, px, name, sha, from_file = _open(image, pixel_size_nm)
    if not points:
        raise ValueError("no points to measure")
    raw = np.asarray(arr, dtype=np.float64)
    untouched = raw
    once = Once(sha, raw.size)
    strip, raw, a, noise = once(_prepared, whole=True)(raw)

    def rounded(x, y):
        return once(_round_one, x, y, edge_level)(a, x, y, edge_level, noise, once(_blurred, whole=True)(a))

    seg_level = max(0.5, edge_level)
    found, warnings = [], []
    gm = stats = grain = image_tone = None
    lone = set()  # points that may be on a letter (drawn.kind)
    second = set()  # points outlined on the second attempt (chooser.first)

    def again(x, y, reason):
        """A second attempt at a point where no outline closed, or the reason."""
        if not (choose and edge_level == 0.5 and shape == "auto"):
            return reason
        from . import chooser

        got = once(chooser.first, x, y)(a, x, y)
        if got is None or _solidity(got[0]) < CONCAVE:
            return reason
        second.add((x, y))
        return got[:3], got[3]

    for p in points:
        x, y = int(round(float(p[0]))), int(round(float(p[1])))
        rays = shape == "round"
        if strip and strip[0] <= y < strip[1]:
            found.append((x, y, rays, IN_STRIP))
            continue
        mark = once(_drawn, x, y)(raw, x, y, once(span)(raw))
        if mark == "maybe":
            lone.add((x, y))
        elif mark:
            found.append((x, y, rays, DRAWN))
            continue
        # A click inside a region already grown is the same region: reuse it.
        same = None if rays else next(
            (f for f in found if not f[2] and not isinstance(f[3], str)
             and 0 <= y - f[3][1][1] < f[3][0][0].shape[0] and 0 <= x - f[3][1][0] < f[3][0][0].shape[1]
             and f[3][0][0][y - f[3][1][1], x - f[3][1][0]]), None)
        if same is not None:
            found.append((x, y, False, same[3]))
            continue
        res = rounded(x, y) if rays else once(_outline_one, x, y, seg_level)(a, x, y, seg_level, noise)
        if isinstance(res, str) and shape == "auto":
            res2 = rounded(x, y)
            if not isinstance(res2, str):
                res, rays = res2, True
            else:
                res = again(x, y, res)
        found.append((x, y, rays, res))

    # Group the points by the region they fall in, largest regions first, and
    # cut each shared region into its touching objects.
    def holds(i, j):
        regs, off = found[i][3][0], found[i][3][1]
        sx, sy = found[j][0] - off[0], found[j][1] - off[1]
        return 0 <= sy < regs[0].shape[0] and 0 <= sx < regs[0].shape[1] and bool(regs[0][sy, sx])

    # A region reaching the border is kept only when it holds several clicks: a
    # group in which one object is cut off must not lose the others.
    for i, (x, y, rays, res) in enumerate(found):
        if rays or isinstance(res, str) or not _cut(res[0][0], res[1], a.shape):
            continue
        if any(j != i and holds(i, j) for j in range(len(found))) or _neighbours(a, res[0][0], res[1]):
            continue
        other = rounded(x, y) if shape == "auto" else CUT
        if isinstance(other, str):
            found[i] = (x, y, False, again(x, y, CUT))
        else:
            found[i] = (x, y, True, other)

    ok = [i for i, f in enumerate(found) if not isinstance(f[3], str)]
    ok.sort(key=lambda i: (found[i][2], -int(found[i][3][0][0].sum()), i))
    objects, done, split = [], set(), 0
    divided = set()  # objects cut from a region shared with a neighbour
    for i in ok:
        if i in done:
            continue
        x, y, rays, res = found[i]
        regs, off = res[0], res[1]
        mates = [i] + [j for j in range(len(found)) if j != i and j not in done and holds(i, j)]
        done.update(mates)
        parts = []
        if not rays:
            # The user's points, plus one in each neighbour they did not click.
            seeds = [(j, found[j][0], found[j][1]) for j in mates]
            extra = _neighbours(a, regs[0], off, [(found[j][0], found[j][1]) for j in mates]) \
                if _cut(regs[0], off, a.shape) else []
            seeds += [(-1 - n, sx, sy) for n, (sx, sy) in enumerate(extra)]
            if len(seeds) > 1:
                parts = _split(a, regs[0], off, seeds)
        if len(parts) < 2:
            objects.append((min(mates), rays, res, regs, off, sorted(mates)))
            continue
        parts = [([j for j in members if j >= 0], mask) for members, mask in parts]
        parts = [(members, mask) for members, mask in parts if members and mask.any()]
        split += 1
        from scipy import ndimage as ndi
        lab = np.zeros(regs[0].shape, dtype=np.int32)
        for k, (_, mask) in enumerate(parts, 1):
            lab[mask] = k
        # Each part takes its share of the looser and tighter regions.
        iy, ix = ndi.distance_transform_edt(lab == 0, return_distances=False, return_indices=True)
        near = lab[iy, ix]
        for k, (members, mask) in enumerate(parts, 1):
            three = [mask, regs[1] & (near == k), regs[2] & mask]
            objects.append((members[0], rays, res, three, off, members))
            divided.add(members[0])
    left_out = []

    def leave(j, reason):
        left_out.append({"point": [found[j][0], found[j][1]], "reason": reason})
        warnings.append(f"point ({found[j][0]}, {found[j][1]}): {reason}; left out")

    for i, f in enumerate(found):
        if i not in done:
            leave(i, f[3])
    objects.sort(key=lambda o: o[0])
    whole = []
    for o in objects:
        if not o[1] and _cut(o[3][0], o[4], a.shape):
            for j in o[5]:
                leave(j, CUT)
        else:
            whole.append(o)
    objects = whole

    # Outer edge: grow all objects together, so none takes a neighbour's pixels.
    grown = {}
    if edge_level < seg_level:
        groups = {}
        for n, o in enumerate(objects):
            if not o[1]:
                groups.setdefault((o[4], o[3][0].shape), []).append(n)
        for (off_, _), group in groups.items():
            masks = [objects[n][3][0] for n in group]
            for f, slot in ((edge_level, 0), (max(0.05, edge_level - 0.1), 1), (edge_level + 0.15, 2)):
                for n, mask in zip(group, _outward(a, masks, off_, f)):
                    grown.setdefault(n, [None] * 3)[slot] = mask

    meas, by_rays = [], []
    from .chooser import _overlap

    kept = []
    for number, (first, rays, res, regs, off, members) in enumerate(objects, 1):
        x, y = found[first][0], found[first][1]
        for j in members:
            if j != first:
                warnings.append(f"point ({found[j][0]}, {found[j][1]}): same object as number {number}; counted once")
        main, lo, hi = grown.get(number - 1, regs)
        # The looser outline stays next to its object: through a thin seam it
        # would otherwise take in touching objects.
        from scipy import ndimage as ndi

        lo = lo & grow(main, 8)
        told = len(warnings)
        if rays and res[2] > 0.12:
            warnings.append(f"object {number}: irregular outline for a round object; check it on the image")
        elif rays and (lambda c: c[1] > c[2])(_closest_shape(main)):
            warnings.append(f"object {number}: {ROUNDED}")
        by_rays.append(rays)
        if not _holds(main, x - off[0], y - off[1]):
            warnings.append(f"point ({x}, {y}): the outline found does not contain the click; left out")
            left_out.append({"point": [x, y], "reason": "no particle found at this point"})
            by_rays.pop()
            continue
        chosen = cands = None
        if (choose and edge_level == 0.5 and shape != "round" and len(members) == 1 and first not in divided
                and not _thin_rod(main)):
            from .chooser import gradient

            if gm is None:
                gm = once(gradient, whole=True)(a)
            cands = _Candidates(a, gm, x, y)
            chosen = once(_better, x, y, *_key(main, off))(a, gm, x, y, main, off, cands)
            if chosen:
                main, lo, hi, off = chosen
        stands = _stand_out(main, raw, off)
        empty, doubtful, other_tone = stands < MIN_STAND_OUT, False, False
        soft = (x, y) in second  # unless its edge turns out to be sharp
        # Objects cut from a shared region have edges no threshold reproduces.
        if not empty and edge_level == 0.5 and len(members) == 1 and first not in divided:
            from . import background, chooser

            if gm is None:
                gm = once(chooser.gradient, whole=True)(a)
            if stats is None:
                # With the strip: the limits were set on whole images.
                stats = once(background.image_stats)(untouched, chooser.gradient(_smooth(untouched)) if strip else gm)
            row = once(_features, x, y, *_key(main, off))(raw, a, gm, stats, x, y, main, off, cands)
            empty = background.is_background(row)
            soft = soft and row[0] < 0.3
            part = 0.1 <= row[0] < 0.7 and not empty and not background.noisy(stats)
            if (empty or row[0] < 0.1 or part) and (x, y) not in second:
                # The outline follows no sharp edge: it may be one zone of an object
                # that is not even inside. Look for the whole object.
                other = again(x, y, None)
                if other and _holds(other[0][0], x - other[1][0], y - other[1][1]):
                    row2 = once(_features, x, y, *_key(other[0][0], other[1]))(raw, a, gm, stats, x, y, other[0][0], other[1], cands)
                    better_edge = row2[0] > row[0] + 0.1 and not background.is_background(row2)
                    if part:  # sharp on one side only: replaced by a whole that is sharp all round
                        better_edge = better_edge and row2[0] >= 0.7 and _inside(main, off, other[0][0], other[1])
                    if better_edge:
                        (main, lo, hi), off = other
                        rays, empty, chosen = False, False, True
                        by_rays[-1], soft = False, row2[0] < 0.3
                        del warnings[told:]
                        stands = _stand_out(main, raw, off)
                    else:
                        second.discard((x, y))
            # On a very noisy image it loses real particles: mark, do not remove.
            # An outline of the second attempt is weaker evidence: it is removed.
            keep = background.noisy(stats) and (x, y) not in second
            doubtful, empty = empty and keep, empty and not keep
            if not empty and background.noisy(stats):
                grain = once(background.grain_size)(a) if grain is None else grain
                empty = background.is_grain(a, main, off, grain)
                if not empty:
                    image_tone = once(background.tone)(a) if image_tone is None else image_tone
                    empty = other_tone = background.is_other_tone(a, main, off, image_tone)
        if empty:
            warnings.append(f"point ({x}, {y}): what was outlined is the support or a patch of it, lighter or darker the "
                            "opposite way to the particles of this image; left out. If you want to measure it, outline "
                            "it with points" if other_tone else
                            f"point ({x}, {y}): what was outlined barely differs from its surroundings (noise or "
                            "background); left out. If it is a particle, outline it with points")
            left_out.append({"point": [x, y], "reason": "no particle found at this point"})
            by_rays.pop()
            continue
        cut_out = False
        if choose and edge_level == 0.5 and shape != "round" and len(members) == 1 and first not in divided \
                and _second_notch(main) > TWO_NOTCHES and not _thin_rod(main):  # a ragged edge is not a group
            from .cluster import isolate

            part = once(isolate, x, y, *_key(main, off))(main, a, off, x, y)
            if part is not None:
                # The looser outline may not enter the particles that were cut off.
                lo = part | (lo & ~main & grow(part, 8))
                main, hi, cut_out = part, hi & part, True
        if strip and _cut(main, off, a.shape, strip) and not _cut(main, off, a.shape):
            warnings.append(f"point ({x}, {y}): {BY_STRIP}; left out")
            left_out.append({"point": [x, y], "reason": BY_STRIP})
            by_rays.pop()
            continue
        twin = next((k for k, (part, o) in enumerate(kept, 1) if _overlap(main, off, part, o) > 0.5), 0)
        if twin:
            warnings.append(f"point ({x}, {y}): same object as number {twin}; counted once")
            by_rays.pop()
            continue
        kept.append((main, off))
        m = _measure_mask(main, lo, hi, off, a, noise, px, pixel_size_u, rays, [x, y])
        if cut_out:
            m["check"] = True
            warnings.append(f"object {number}: {ISOLATED}")
        elif m["check"]:
            warnings.append(f"object {number}: {NOTCHES}")
        elif _layer(main, raw, off):
            m["check"] = True
            warnings.append(f"object {number}: {LAYER}")
        elif edge_level == 0.5 and not soft and abs(m["low_nm"] - m["high_nm"]) > BLUR * m["value_nm"]:
            m["check"] = True
            warnings.append(f"object {number}: {BLURRED}")
        if doubtful:
            m["check"] = True
            warnings.append(f"object {number}: may be background noise (noisy image); check that it is a particle")
        elif soft:
            m["check"] = True
            warnings.append(f"object {number}: {SECOND}")
        elif stands < FAINT:
            m["check"] = True
            warnings.append(f"object {number}: faint against its surroundings; check that it is a particle and "
                            "not noise")
        if (x, y) in lone:
            m["check"] = True
            warnings.append(f"object {number}: {MAYBE}")
        meas.append(m)
        if number - 1 in grown and not chosen:  # the shape is named on the half-height outline
            meas[-1]["shape"] = _describe(regs[0], _contour(regs[0], off), a[off[1]:off[1] + regs[0].shape[0],
                                          off[0]:off[0] + regs[0].shape[1]], noise * 0.4, px, rays)["shape"]
    if not meas:
        raise ValueError("no object found under the points; click inside objects with a clear edge")
    if split:
        warnings.append("touching objects were separated at the line between them; check their outlines")
    if shape == "auto" and any(by_rays):
        warnings.append(f"{sum(by_rays)} of {len(meas)} objects were outlined as rounded shapes (grainy image or textured background)")
    shapes = _shape_means(meas, pixel_size_u)
    if len(shapes) > 1:
        warnings.append("objects of different shapes are in the same mean; measure each kind on its own")
    warnings.append(UNMARKED)
    return _certificate(meas, warnings, len(points), what="equivalent diameter", px=px, name=name, sha=sha,
                        edge_level=edge_level, pixel_size_u=pixel_size_u, from_file=from_file,
                        extra={"mode": "areas", "shapes": shapes, "left_out": left_out}, rep_basis="pixel counting along the outline", rep_type="B",
                        extra_terms=[("outline", "B", U_OUTLINE * float(np.mean([m["value_nm"] for m in meas])),
                                      f"{100 * U_OUTLINE:.0f} %: which boundary is the object (assumes the outline shown is right)",
                                      math.inf)])
