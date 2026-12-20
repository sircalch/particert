"""HTML report for a fibre-mode run (certificate with ``"mode": "fibres"``).

One self-contained file: the traffic light, the result, each image with the
centrelines found and the fibre pieces measured (hover a point for its
diameter), the diameter histogram and the uncertainty budget.
"""

from __future__ import annotations

import csv
import html
import json
import os

from .trust import trust

_CSS = """
:root{--ink:#111;--mute:#555;--rule:#000;--hair:#ccc}
body{font:14px/1.45 Georgia,'Times New Roman',serif;color:var(--ink);max-width:980px;margin:24px auto;padding:0 18px}
h1{font-size:20px;margin:0 0 4px}h2{font-size:15px;margin:26px 0 8px}
.res{font-size:18px;font-weight:bold;margin:10px 0 8px}
table{width:100%;border-collapse:collapse}
.grid th,.grid td{padding:4px 6px 4px 0;text-align:left;vertical-align:top}
.grid thead th{border-top:1px solid var(--rule);border-bottom:1px solid var(--rule)}
.grid tbody tr:last-child td{border-bottom:1px solid var(--rule)}
.grid .n{text-align:right;white-space:nowrap;font-variant-numeric:tabular-nums}
.basis,.note,.todo,figcaption,.key{color:var(--mute);font-size:12px}
.trust{margin:14px 0 0;border:1px solid var(--rule);padding:10px 14px}
.trust .head{font-weight:bold;margin-bottom:6px}
.trust table td{padding:4px 8px 4px 0;vertical-align:top}
.tl{white-space:nowrap;font-weight:bold}
.tl i{display:inline-block;width:10px;height:10px;border-radius:50%;margin-right:5px;vertical-align:-1px;background:var(--c)}
.tl.ok{--c:#1a7f37}.tl.caution{--c:#9a6700}.tl.problem{--c:#b42318}
figure{margin:14px 0 0;position:relative}
svg.img{width:100%;height:auto;display:block;border:1px solid var(--hair)}
svg.img circle{cursor:pointer}
#tip{position:fixed;pointer-events:none;background:#fff;border:1px solid #000;padding:3px 7px;font-size:12px;display:none}
ul.w li{margin:2px 0}
"""


def _png_overlay(path, inp, out_dir):
    """Grey image (as analysed) with the centrelines drawn, base64 PNG."""
    import numpy as np
    from PIL import Image

    from .report import _png_b64, display8, load_gray

    stem = os.path.splitext(inp["file"])[0]
    lab_path = os.path.join(out_dir, f"{stem}_labels.tif")
    if not os.path.exists(lab_path):
        raise FileNotFoundError(f"{lab_path} not found: run analyze(..., save_masks=True) before report()")
    cl = np.asarray(Image.open(lab_path)) > 0
    h, w = cl.shape
    a, _ = load_gray(path)
    x0, y0 = ((inp.get("region") or {}).get("crop") or [0, 0])[:2]
    g = np.asarray(display8(a[y0:y0 + h, x0:x0 + w]).convert("RGB")).astype(float) * 0.8
    g[cl] = (70, 140, 255)
    return _png_b64(Image.fromarray(g.clip(0, 255).astype("uint8"))), w, h


def _histogram(d, mean, U):
    """SVG histogram of the diameters with the mean and mean ± U."""
    import numpy as np

    d = np.asarray(d, float)
    if d.size == 0:
        return ""
    lo, hi = float(np.percentile(d, 0.5)), float(np.percentile(d, 99.5))
    if hi <= lo:
        hi = lo + 1
    nb = int(min(40, max(8, np.sqrt(d.size) * 1.5)))
    cnt, edges = np.histogram(d.clip(lo, hi), bins=nb, range=(lo, hi))
    W, H, L, B, T = 640, 220, 44, 30, 10
    x = lambda v: L + (v - lo) / (hi - lo) * (W - L - 10)
    y = lambda c: H - B - c / max(cnt.max(), 1) * (H - B - T)
    bars = "".join(
        f'<rect x="{x(edges[i]) + 1:.1f}" y="{y(c):.1f}" width="{max(x(edges[i + 1]) - x(edges[i]) - 2, 1):.1f}" '
        f'height="{H - B - y(c):.1f}" fill="#4a6fa5" rx="1"><title>{edges[i]:.3g}–{edges[i + 1]:.3g} nm: {c}</title></rect>'
        for i, c in enumerate(cnt))
    fmt = (lambda v: f"{v:.0f}") if hi - lo >= 20 else (lambda v: f"{v:.3g}")
    ticks = "".join(
        f'<text x="{x(v):.1f}" y="{H - B + 16}" font-size="11" text-anchor="middle" fill="#555">{fmt(v)}</text>'
        f'<line x1="{x(v):.1f}" x2="{x(v):.1f}" y1="{H - B}" y2="{H - B + 4}" stroke="#555"/>'
        for v in np.linspace(lo, hi, 6))
    band = ""
    if U == U and U > 0:
        band = (f'<rect x="{x(max(mean - U, lo)):.1f}" y="{T}" width="{x(min(mean + U, hi)) - x(max(mean - U, lo)):.1f}" '
                f'height="{H - B - T}" fill="#000" opacity="0.08"/>')
    mline = (f'<line x1="{x(mean):.1f}" x2="{x(mean):.1f}" y1="{T}" y2="{H - B}" stroke="#000" stroke-width="2"/>'
             f'<text x="{x(mean) + 4:.1f}" y="{T + 10}" font-size="11">mean</text>') if lo <= mean <= hi else ""
    return (f'<svg viewBox="0 0 {W} {H}" width="100%" style="max-width:680px;display:block" role="img" aria-label="Fibre diameter histogram">'
            f'{band}{bars}{mline}<line x1="{L}" x2="{W - 10}" y1="{H - B}" y2="{H - B}" stroke="#000"/>{ticks}'
            f'<text x="{(W + L) / 2:.0f}" y="{H - 2}" font-size="11" text-anchor="middle">fibre diameter (nm)</text>'
            f'<text x="12" y="{(H - B) / 2:.0f}" font-size="11" text-anchor="middle" transform="rotate(-90 12 {(H - B) / 2:.0f})">pieces</text></svg>')


def fibre_report(out_dir, images, html_path=None, title=None) -> str:
    from .report import _find_images

    out_dir = os.fspath(out_dir)
    if isinstance(images, (str, os.PathLike)):
        images = [images]
    with open(os.path.join(out_dir, "certificate.json"), encoding="utf-8") as f:
        cert = json.load(f)
    with open(os.path.join(out_dir, "fibres.csv"), encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    available = _find_images(images)
    R = cert["result"]
    m, U = R.get("mean_diameter_nm"), R.get("expanded_uncertainty_nm")
    esc = html.escape
    tr = trust(cert)
    sym = {"ok": "OK", "caution": "Caution", "problem": "Problem"}
    trust_html = (f'<div class="trust"><div class="head">Can I trust this result? — {esc(tr["headline"]["en"])}</div><table>'
                  + "".join(f'<tr><td class="tl {i["level"]}"><i></i>{sym[i["level"]]}</td><td><b>{esc(i["q"]["en"])}</b> '
                            f'{esc(i["a"]["en"])}' + (f'<div class="todo">What to do: {esc(i["todo"]["en"])}</div>' if i.get("todo") else "")
                            + "</td></tr>" for i in tr["items"]) + "</table></div>")
    figs = []
    for inp in cert["inputs"]:
        name = inp["file"]
        if name not in available:
            raise FileNotFoundError(f"original image {name} not found among {list(images)}")
        png, w, h = _png_overlay(available[name], inp, out_dir)
        pts = []
        for r in rows:
            if r["image"] != name:
                continue
            ok = r["included"] == "true"
            label = (f'{float(r["diameter_nm"]):.1f} nm ({float(r["width_px"]):.1f} px), {r["n_profiles"]} profiles'
                     if ok else (f'{float(r["width_px"]):.1f} px, far wider than the rest: two fibres side by side? (left out)'
                                 if r.get("excluded") == "side_by_side" else
                                 f'thinner than the blur ({float(r["width_px"]):.1f} px): not measured'))
            pts.append(f'<circle cx="{float(r["x_px"]):.1f}" cy="{float(r["y_px"]):.1f}" r="{max(3, w / 160):.1f}" '
                       f'fill="{"#ffcc00" if ok else "#ff4040"}" stroke="#000" stroke-width="1" data-t="{esc(label)}"/>')
        figs.append(
            f'<figure><svg class="img" viewBox="0 0 {w} {h}"><image href="data:image/png;base64,{png}" width="{w}" height="{h}"/>'
            f'{"".join(pts)}</svg><figcaption>{esc(name)} — blue: fibre centrelines found; yellow: fibre pieces measured '
            f'(hover for the diameter); red: left out (thinner than the blur, or two fibres side by side). {inp.get("fibre_pieces", 0)} pieces long enough, '
            f'{inp.get("fibre_pieces_not_measured", 0)} without clear edges. Scale: {esc(str(inp.get("scale_source", "")))}.'
            f'</figcaption></figure>')
    diam = [float(r["diameter_nm"]) for r in rows if r["included"] == "true" and r["diameter_nm"]]
    D = cert.get("distribution_nm") or {}
    budget = "".join(
        f'<tr><td>{esc(t["source"].replace("_", " "))}</td><td>{t["type"]}</td><td class="n">{t["u_nm"]:.3g}</td>'
        f'<td class="n">{t["contribution_percent"]:.0f} %</td><td class="basis">{esc(t["basis"])}</td></tr>'
        for t in cert.get("uncertainty_budget", []))
    warns = "".join(f"<li>{esc(x)}</li>" for x in cert.get("warnings", []))
    doc = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>{esc(title or 'PartiCert fibre report')}</title>
<style>{_CSS}</style></head><body>
<h1>{esc(title or 'Fibre diameter report')}</h1>
<div class="note">PartiCert {esc(cert.get('version', ''))}, fibre mode · {esc(cert.get('measurand', ''))}</div>
{trust_html}
<h2>Result</h2><div class="res">{esc(R.get('statement', ''))}</div>
<div class="note">Distribution of the pieces: median {D.get('median', float('nan')):.1f} nm, SD {D.get('sd', float('nan')):.1f} nm,
D10 {D.get('d10', float('nan')):.1f} nm, D90 {D.get('d90', float('nan')):.1f} nm. Each piece is a fibre between two crossings;
a long fibre gives several pieces.</div>
{_histogram(diam, m if m is not None else float('nan'), U if U is not None else float('nan'))}
<div class="key">Grey band: mean ± U.</div>
<h2>Images</h2>{''.join(figs)}
<h2>Uncertainty budget</h2>
<table class="grid"><thead><tr><th>Source</th><th>Type</th><th class="n">u (nm)</th><th class="n">Share</th><th>Basis</th></tr></thead>
<tbody>{budget}</tbody></table>
<div class="note">Combined u = {R.get('combined_standard_uncertainty_nm', float('nan')):.3g} nm; k = {R.get('coverage_factor', float('nan')):.2f};
U = {U if U is not None else float('nan'):.3g} nm.</div>
{'<h2>Warnings</h2><ul class="w">' + warns + '</ul>' if warns else ''}
<div id="tip"></div>
<script>
const tip=document.getElementById('tip');
document.querySelectorAll('svg.img circle').forEach(c=>{{
 c.addEventListener('mousemove',e=>{{tip.textContent=c.dataset.t;tip.style.display='block';tip.style.left=(e.clientX+12)+'px';tip.style.top=(e.clientY+12)+'px'}});
 c.addEventListener('mouseleave',()=>tip.style.display='none')}});
</script>
</body></html>"""
    path = os.fspath(html_path) if html_path else os.path.join(out_dir, "report.html")
    with open(path, "w", encoding="utf-8") as f:
        f.write(doc)
    return path
