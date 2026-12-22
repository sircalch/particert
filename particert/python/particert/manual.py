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

STEP = 0.25  # profile sampling step, px
DEFAULT_PIXEL_U = 0.02  # relative standard uncertainty of the pixel size
MIN_CERTIFIED = 30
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
        a = sum(w * np.take(p, np.arange(j, j + a.shape[axis]), axis=axis) for j, w in enumerate(g))
    return a


def _sample(a: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    h, w = a.shape
    x = np.clip(x, 0, w - 1.0001)
    y = np.clip(y, 0, h - 1.0001)
    ix, iy = x.astype(int), y.astype(int)
    fx, fy = x - ix, y - iy
    return ((1 - fy) * ((1 - fx) * a[iy, ix] + fx * a[iy, ix + 1])
            + fy * ((1 - fx) * a[iy + 1, ix] + fx * a[iy + 1, ix + 1]))


def _edges(a, x0, y0, x1, y1, fracs, noise):
    """Edge positions (px along the line, from the first end) at each fraction,
    for the line (x0, y0)-(x1, y1); None when no clear edge is found."""
    length = math.hypot(x1 - x0, y1 - y0)
    if length < 1.0:
        return None
    ux, uy = (x1 - x0) / length, (y1 - y0) / length
    win = max(8.0, 0.5 * length)
    t = np.arange(-win - 3, length + win + 3 + STEP / 2, STEP)
    s = _sample(a, x0 + ux * t, y0 + uy * t)
    inner = s[(t >= 0.3 * length) & (t <= 0.7 * length)]
    outer = s[(t < -win / 2) | (t > length + win / 2)]  # beyond a sloppy end
    bright = np.median(inner) >= np.median(outer)
    v = s if bright else -s
    # Object and background levels. A first guess from the clicked line (the
    # object may fill only a small part of it), then measured again from the
    # edges found: inside the chord and just beyond each end.
    body = v[(t >= 0) & (t <= length)]
    top = np.percentile(body, 95)
    ends = []
    for end, sign in ((0.0, -1), (length, +1)):
        out_w = v[(sign * (t - end) >= -0.2 * length) & (sign * (t - end) <= win + 3)]
        bg = np.percentile(out_w, 10)
        if top - bg < max(3.0 * noise, 1e-9):
            return None
        ends.append((end, sign, top, bg))
    # The object is the bright run nearest the middle of the line.
    half = (top + max(e[3] for e in ends)) / 2
    idx = np.flatnonzero((v >= half) & (t >= 0) & (t <= length))
    if not idx.size:
        return None
    runs = np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1)
    run = min(runs, key=lambda r: 0.0 if t[r[0]] <= length / 2 <= t[r[-1]] else
              min(abs(t[r[0]] - length / 2), abs(t[r[-1]] - length / 2)))
    i0, i1 = run[0], run[-1]
    while i0 > 0 and v[i0 - 1] >= half:
        i0 -= 1
    while i1 < v.size - 1 and v[i1 + 1] >= half:
        i1 += 1
    t0, t1 = t[i0], t[i1]
    w = t1 - t0
    core = v[(t >= t0 + 0.2 * w) & (t <= t1 - 0.2 * w)]
    fg = np.median(core) if core.size else top
    reach = max(5.0, 0.5 * w)
    levels = []
    for edge, sign, (_, _, _, bg0) in zip((t0, t1), (-1, +1), ends):
        near = v[(sign * (t - edge) >= 2.0) & (sign * (t - edge) <= reach)]
        near = near[near < half]
        bg = np.median(near) if near.size else bg0
        if fg - bg < max(3.0 * noise, 1e-9):  # not an edge, only noise
            return None
        levels.append((edge, sign, fg, bg))
    out = []
    for f in fracs:
        pos = []
        for edge, sign, fg_, bg in levels:
            level = bg + f * (fg_ - bg)
            # Downward crossings going outwards; keep the one nearest the run end.
            a_, b_ = (v[:-1], v[1:]) if sign > 0 else (v[1:], v[:-1])
            ta, tb = (t[:-1], t[1:]) if sign > 0 else (t[1:], t[:-1])
            hit = np.flatnonzero((a_ >= level) & (b_ < level))
            if not hit.size:
                return None
            tc = ta[hit] + (a_[hit] - level) / (a_[hit] - b_[hit]) * (tb[hit] - ta[hit])
            best = tc[np.argmin(np.abs(tc - edge))]
            if abs(best - edge) > max(4.0, 0.3 * w):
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


def _measure_one(a, line, frac, noise, across):
    if across:
        line = _best_direction(a, line, noise)
    fr = [frac, max(0.05, frac - 0.15), min(0.95, frac + 0.15)]
    e = _edges(a, *line, fr, noise)
    length = math.hypot(line[2] - line[0], line[3] - line[1])
    if e is None:
        return None, line, length
    widths = [p1 - p0 for p0, p1 in e]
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
    not_found = 0
    for line in lines:
        line = tuple(float(v) for v in line)
        m, seg, length = _measure_one(a, line, edge_level, noise, across) if snap else (None, line, None)
        if m is None:
            length = math.hypot(line[2] - line[0], line[3] - line[1])
            seg = line
            m = {"width": length, "low": length, "high": length, "u_rep": math.sqrt(2.0)}  # +/-1 px per click
            snapped = False
            if snap:
                not_found += 1
        else:
            snapped = True
        u_px = m["u_rep"] * px
        u1 = math.hypot(math.hypot(u_px, pixel_size_u * m["width"] * px), abs(m["high"] - m["low"]) * px / (2 * math.sqrt(3)))
        meas.append({"used": snapped or not snap, "line": [round(v, 2) for v in seg], "value_nm": m["width"] * px, "low_nm": m["low"] * px,
                     "high_nm": m["high"] * px, "u_rep_nm": u_px, "expanded_uncertainty_nm": 2 * u1,
                     "edges_found": snapped, "px": m["width"]})

    if not_found:
        warnings.append(f"{not_found} of {len(meas)} lines had no clear edge at both ends and are not in the mean")
    if not snap:
        warnings.append("edges not snapped: the result depends on where each end was clicked")
    if not any(m["used"] for m in meas):
        raise ValueError("no line has a clear edge at both ends; draw across the edges or measure with snap=False")
    return _certificate(meas, warnings, len(meas), what=what, px=px, name=name, sha=sha, edge_level=edge_level,
                        pixel_size_u=pixel_size_u, from_file=from_file, extra={"mode": "manual", "across": across, "snap": snap},
                        rep_basis="edge found again 1 px to each side" if snap else "+/-1 px per click",
                        rep_type="A" if snap else "B", unit_name="lines")


def _certificate(meas, warnings, n_given, *, what, px, name, sha, edge_level, pixel_size_u, from_file, extra,
                 rep_basis, rep_type, unit_name="objects"):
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
             ("repeatability", rep_type, u_rep, rep_basis, math.inf)]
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
    return {"tool": "PartiCert", **extra, "what": what, "image": name, "sha256": sha,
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
                        "feret_max_nm", "feret_min_nm"])
            for i, m in enumerate(cert["measurements"], 1):
                w.writerow([i, *m["point"], f"{m['value_nm']:.3f}", f"{m['expanded_uncertainty_nm']:.3f}",
                            f"{m['area_nm2']:.3f}", f"{m['feret_max_nm']:.3f}", f"{m['feret_min_nm']:.3f}"])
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
    cols = "<th>Diameter (nm)</th><th>U (nm)</th><th>Area (nm²)</th><th>Feret max / min (nm)</th>" if areas else "<th>nm</th><th>U (nm)</th><th>In mean</th>"
    how = ("objects picked by the user and outlined by PartiCert (equivalent circle diameter)" if areas else
           "lines drawn by the user, ends snapped to the edge by PartiCert" + (" (direction corrected)" if cert["across"] else ""))
    rows = "".join(f'<tr><td>{i}</td><td>{m["value_nm"]:.1f}</td><td>±{m["expanded_uncertainty_nm"]:.1f}</td>'
                   + (f'<td>{m["area_nm2"]:.4g}</td><td>{m["feret_max_nm"]:.1f} / {m["feret_min_nm"]:.1f}</td></tr>' if areas else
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
{hist}
<h2>Uncertainty budget</h2><table><tr><th>Source</th><th>Type</th><th>u (nm)</th><th>Share</th><th>Basis</th></tr>{budget}</table>
<h2>Measurements</h2><table><tr><th>#</th>{cols}</tr>{rows}</table>
</body></html>"""


# -- areas: one click inside an object ----------------------------------------

def _mean_around(a, x, y, r=2):
    h, w = a.shape
    return float(np.median(a[max(0, y - r):min(h, y + r + 1), max(0, x - r):min(w, x + r + 1)]))


def _region(crop, seed, level, bright):
    """Connected region on the seed's side of ``level``, holes filled."""
    from scipy import ndimage as ndi

    mask = crop >= level if bright else crop <= level
    lab, _ = ndi.label(mask)
    k = lab[seed]
    return ndi.binary_fill_holes(lab == k) if k else None


def _outline_one(a, x, y, frac, noise):
    """(masks at the three edge levels, offset) of the object at (x, y), or a
    reason why it cannot be outlined."""
    from scipy import ndimage as ndi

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
        for bright in (True, False):
            tail = np.percentile(crop, 5 if bright else 95)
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
                core = ndi.binary_erosion(reg, iterations=2)
                ring = ndi.binary_dilation(reg, iterations=7) & ~ndi.binary_dilation(reg, iterations=2)
                obj = float(np.median(crop[core if core.any() else reg]))
                if ring.any():
                    side = crop[ring]
                    side = side[side < bg + 0.5 * (obj - bg)] if bright else side[side > bg + 0.5 * (obj - bg)]
                    if side.size:
                        bg = float(np.median(side))
            if reg is None or (obj - bg if bright else bg - obj) < max(3.0 * noise, 1e-9):
                continue
            regs = [_region(crop, seed, bg + f * (obj - bg), bright)
                    for f in (frac, max(0.05, frac - 0.15), min(0.95, frac + 0.15))]
            if any(r is None for r in regs):
                continue
            strength = abs(obj - bg)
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
    if main[0].any() and y0 == 0 or main[-1].any() and y1 == h or main[:, 0].any() and x0 == 0 or main[:, -1].any() and x1 == w:
        return "the object is cut by the image border"
    if main.sum() > 0.6 * h * w:
        return "the point is on the background"
    return result[1], (x0, y0)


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


def measure_areas(image, points, pixel_size_nm=None, *, edge_level=0.5, pixel_size_u=DEFAULT_PIXEL_U) -> dict:
    """Area and equivalent circle diameter of the object under each point.

    ``points``: (x, y) in pixels of the analysed image, one inside each object.
    The object is grown from the point up to the edge (``edge_level`` of the
    local contrast, sub-pixel by counting at that level) and holes are filled.
    Objects that touch each other are outlined together."""
    arr, px, name, sha, from_file = _open(image, pixel_size_nm)
    if not points:
        raise ValueError("no points to measure")
    raw = np.asarray(arr, dtype=np.float64)
    a = _smooth(raw)
    d = np.abs(np.diff(raw, axis=1))
    noise = float(1.4826 * np.median(d) / math.sqrt(2)) if d.size else 0.0

    meas, warnings, seen = [], [], []
    for p in points:
        x, y = int(round(float(p[0]))), int(round(float(p[1])))
        res = _outline_one(a, x, y, edge_level, noise)
        if isinstance(res, str):
            warnings.append(f"point ({x}, {y}): {res}; left out")
            continue
        regs, off = res
        main, lo, hi = regs
        inside = [i for i, (sx, sy) in enumerate(seen, 1)
                  if 0 <= sy - off[1] < main.shape[0] and 0 <= sx - off[0] < main.shape[1]
                  and main[sy - off[1], sx - off[0]]]
        if inside:
            warnings.append(f"point ({x}, {y}): same object as number {inside[0]}; counted once")
            continue
        seen.append((x, y))
        area_px = int(main.sum())
        ecd = 2 * math.sqrt(area_px / math.pi)
        # Larger region (lower level) and smaller region (higher level).
        ecd_lo, ecd_hi = (2 * math.sqrt(int(r.sum()) / math.pi) for r in (lo, hi))
        u_rep = 0.5 / math.sqrt(max(ecd, 1.0))  # pixel counting on the outline
        u1 = math.sqrt((u_rep * px) ** 2 + (pixel_size_u * ecd * px) ** 2 + ((ecd_lo - ecd_hi) * px) ** 2 / 12)
        ys, xs = np.nonzero(main)
        theta = np.linspace(0, math.pi, 90, endpoint=False)
        edge = _contour(main, off)
        pts = np.array(edge, dtype=float)
        proj = pts @ np.stack([np.cos(theta), np.sin(theta)])
        feret = proj.max(axis=0) - proj.min(axis=0) + 1.0
        meas.append({"point": [x, y], "value_nm": ecd * px, "low_nm": ecd_lo * px, "high_nm": ecd_hi * px,
                     "u_rep_nm": u_rep * px, "expanded_uncertainty_nm": 2 * u1, "area_nm2": area_px * px * px,
                     "feret_max_nm": float(feret.max()) * px, "feret_min_nm": float(feret.min()) * px,
                     "outline": edge, "edges_found": True, "used": True, "px": ecd})
    if not meas:
        raise ValueError("no object found under the points; click inside objects with a clear edge")
    return _certificate(meas, warnings, len(points), what="equivalent diameter", px=px, name=name, sha=sha,
                        edge_level=edge_level, pixel_size_u=pixel_size_u, from_file=from_file,
                        extra={"mode": "areas"}, rep_basis="pixel counting along the outline", rep_type="B")
