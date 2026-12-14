"""Interactive HTML report for a PartiCert run.

The report is one self-contained HTML file: each analysed image with the
detected particle outlines (hover or click a particle to see its
measurements), the size histogram with the mean and its expanded
uncertainty, and the uncertainty budget.

Needs numpy and Pillow, and an output folder written with ``save_masks=True``.
"""

from __future__ import annotations

import base64
import csv
import html
import io
import json
import os
from typing import Iterable, Union

PathLike = Union[str, os.PathLike]

_IMAGE_EXT = (".tif", ".tiff")


def _find_images(paths: Iterable[PathLike]) -> dict:
    found = {}
    for p in paths:
        p = os.fspath(p)
        if os.path.isdir(p):
            for name in sorted(os.listdir(p)):
                if name.lower().endswith(_IMAGE_EXT):
                    found.setdefault(name, os.path.join(p, name))
        else:
            found.setdefault(os.path.basename(p), p)
    return found


def _png_b64(img) -> str:
    buf = io.BytesIO()
    img.save(buf, format="PNG", optimize=True)
    return base64.b64encode(buf.getvalue()).decode("ascii")


def _gray_display(path: str, width: int, height: int):
    """Original image as 8-bit grayscale, cropped to the analysed area."""
    import numpy as np
    from PIL import Image

    im = Image.open(path)
    if im.mode == "P":
        im = im.convert("L")
    a = np.asarray(im, dtype=np.float64)
    if a.ndim == 3:
        a = a[..., :3].mean(axis=2)
    a = a[:height, :width]
    lo, hi = np.percentile(a, [0.5, 99.5])
    if hi <= lo:
        hi = lo + 1.0
    a = np.clip((a - lo) / (hi - lo) * 255.0, 0, 255).astype(np.uint8)
    return Image.fromarray(a, mode="L")


def _label_png(labels) -> str:
    """Encode a 16-bit label image as RGB PNG (R = low byte, G = high byte)."""
    import numpy as np
    from PIL import Image

    lab = labels.astype(np.uint32)
    rgb = np.zeros(lab.shape + (3,), dtype=np.uint8)
    rgb[..., 0] = lab & 0xFF
    rgb[..., 1] = (lab >> 8) & 0xFF
    return _png_b64(Image.fromarray(rgb, mode="RGB"))


def report(out_dir: PathLike, images: Union[PathLike, Iterable[PathLike]],
           html_path: PathLike | None = None, title: str | None = None) -> str:
    """Write ``report.html`` for the PartiCert results in ``out_dir``.

    ``images`` are the same files or folders that were analysed. Returns the
    path of the HTML file.
    """
    import numpy as np
    from PIL import Image

    out_dir = os.fspath(out_dir)
    if isinstance(images, (str, os.PathLike)):
        images = [images]
    with open(os.path.join(out_dir, "certificate.json"), encoding="utf-8") as f:
        cert = json.load(f)
    with open(os.path.join(out_dir, "particles.csv"), encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))

    available = _find_images(images)
    views = []
    for inp in cert["inputs"]:
        name = inp["file"]
        stem = os.path.splitext(name)[0]
        lab_path = os.path.join(out_dir, f"{stem}_labels.tif")
        if not os.path.exists(lab_path):
            raise FileNotFoundError(
                f"{lab_path} not found: run analyze(..., save_masks=True) before report()")
        if name not in available:
            raise FileNotFoundError(f"original image {name} not found among {list(images)}")
        labels = np.asarray(Image.open(lab_path))
        h, w = labels.shape
        parts = {}
        for r in rows:
            if r["image"] != name:
                continue
            status = ("included" if r["included"] == "true" else
                      "border" if r["touches_border"] == "true" else
                      "aggregate" if r["aggregate"] == "true" else
                      "fragment" if r.get("fragment") == "true" else "excluded")
            parts[int(r["label"])] = {
                "s": status,
                "ecd": float(r["ecd_nm"]), "fmax": float(r["feret_max_nm"]),
                "fmin": float(r["feret_min_nm"]), "ar": float(r["aspect_ratio"]),
                "sol": float(r["solidity"]), "rel": float(r.get("rel_size", "inf")), "x": float(r["x_px"]), "y": float(r["y_px"]),
            }
        views.append({
            "name": name, "w": w, "h": h,
            "px": inp.get("pixel_size_nm"), "scale": inp.get("scale_source", ""),
            "notes": inp.get("notes", []),
            "img": _png_b64(_gray_display(available[name], w, h)),
            "lab": _label_png(labels),
            "parts": parts,
        })

    data = {
        "result": cert["result"],
        "budget": cert["uncertainty_budget"],
        "dominant": cert.get("dominant_source", ""),
        "warnings": cert.get("warnings", []),
        "selection": cert.get("selection_test"),
        "distribution": cert.get("distribution_nm", {}).get("nominal", {}),
        "measurand": cert.get("measurand", ""),
        "version": cert.get("version", ""),
        "hash": cert.get("result_hash", ""),
        "included": [float(r["ecd_nm"]) for r in rows if r["included"] == "true"],
        "views": views,
        "mc": cert.get("monte_carlo_check"),
        "unresolved": cert.get("unresolved_aggregates"),
        "excluded": cert.get("excluded", {}),
        "resolution": cert.get("resolution", {}),
        "recommendation": cert.get("recommendation", {}),
        "parameters": cert.get("parameters", {}),
        "generated": cert.get("generated_unix_time"),
        "inputs": [{k: i.get(k) for k in ("file", "pixel_size_nm", "scale_source", "sha256",
                                           "particles_included", "width_px", "height_px_analyzed")}
                   for i in cert["inputs"]],
    }
    page = _TEMPLATE.replace("__TITLE__", html.escape(title or "PartiCert report"))
    page = page.replace("__DATA__", json.dumps(data, separators=(",", ":")).replace("</", "<\\/"))
    html_path = os.fspath(html_path) if html_path else os.path.join(out_dir, "report.html")
    with open(html_path, "w", encoding="utf-8") as f:
        f.write(page)
    return html_path


_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
:root{--bg:#f6f7f9;--card:#fff;--ink:#14181f;--mute:#5f6b7a;--line:#e3e7ec;--soft:#f0f3f6;
--inc:#15803d;--agg:#c2410c;--bor:#1d4ed8;--fra:#a21caf;--exc:#9aa3ad;--acc:#0f5f73;
--ok:#15803d;--okbg:#ecfdf3;--no:#b45309;--nobg:#fff7e6}
@media (prefers-color-scheme:dark){:root{--bg:#0f1318;--card:#171c23;--ink:#eef1f4;--mute:#9aa6b2;--line:#2a323c;--soft:#1e252e;
--exc:#66707b;--okbg:#0f2a1b;--nobg:#2e2410;--acc:#4fb3c9}}
*{box-sizing:border-box}
body{margin:0;font:14px/1.5 "Segoe UI",system-ui,-apple-system,Roboto,sans-serif;background:var(--bg);color:var(--ink)}
.wrap{max-width:1280px;margin:0 auto;padding:24px 28px 32px}
.top{display:flex;justify-content:space-between;align-items:flex-end;gap:16px;flex-wrap:wrap;border-bottom:2px solid var(--ink);padding-bottom:10px}
.brand{font-weight:700;letter-spacing:.08em;font-size:12px;color:var(--acc);text-transform:uppercase}
h1{margin:2px 0 0;font-size:24px;font-weight:650}
.meta{font-size:12px;color:var(--mute);text-align:right}
.verdict{margin:18px 0;border-radius:12px;padding:18px 22px;display:grid;grid-template-columns:auto 1fr;gap:6px 22px;align-items:center;border:1px solid}
.verdict.ok{background:var(--okbg);border-color:var(--ok)}.verdict.no{background:var(--nobg);border-color:var(--no)}
.badge{grid-row:span 2;font-weight:750;font-size:13px;letter-spacing:.06em;padding:8px 12px;border-radius:8px;color:#fff;text-align:center;line-height:1.25}
.ok .badge{background:var(--ok)}.no .badge{background:var(--no)}
.big{font-size:30px;font-weight:650;font-variant-numeric:tabular-nums}.big small{font-size:15px;font-weight:450;color:var(--mute)}
.stmt{font-size:13px;color:var(--mute)}
.kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));gap:10px;margin-bottom:18px}
.kpi{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:10px 14px}
.kpi b{display:block;font-size:19px;font-variant-numeric:tabular-nums;font-weight:620}.kpi span{font-size:12px;color:var(--mute)}
.checks{display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:10px;margin-bottom:18px}
.check{background:var(--card);border:1px solid var(--line);border-left:4px solid var(--c);border-radius:8px;padding:10px 14px}
.check h3{margin:0 0 2px;font-size:13px}.check p{margin:0;font-size:13px;color:var(--mute)}
main{display:grid;grid-template-columns:minmax(0,1fr) 380px;gap:16px}
@media (max-width:1050px){main{grid-template-columns:1fr}}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:14px 16px}
.card h2{font-size:12px;text-transform:uppercase;letter-spacing:.06em;color:var(--mute);margin:0 0 10px;font-weight:650}
.col{display:flex;flex-direction:column;gap:16px;min-width:0}
.tabs{display:flex;gap:6px;flex-wrap:wrap;margin-bottom:10px}
.tabs button{border:1px solid var(--line);background:transparent;color:var(--ink);border-radius:6px;padding:4px 10px;cursor:pointer;font:inherit;font-size:13px}
.tabs button.on{background:var(--acc);border-color:var(--acc);color:#fff}
.stage canvas{width:100%;height:auto;display:block;border-radius:6px;cursor:crosshair}
.legend{display:flex;gap:14px;flex-wrap:wrap;margin:8px 0 0;font-size:13px}
.legend span::before{content:"";display:inline-block;width:10px;height:10px;border-radius:2px;margin-right:5px;background:var(--c)}
.info{min-height:150px}
table{width:100%;border-collapse:collapse;font-size:13px}
td,th{padding:5px 6px;border-bottom:1px solid var(--line);text-align:left;vertical-align:top}
th{font-size:11px;text-transform:uppercase;letter-spacing:.05em;color:var(--mute);font-weight:600}
td.n,th.n{text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}
tr.dom td{font-weight:650}
.bar{height:8px;border-radius:3px;background:var(--acc);min-width:2px}tr.dom .bar{background:var(--agg)}
.basis{color:var(--mute);font-size:12px}
.pill{display:inline-block;padding:1px 8px;border-radius:99px;font-size:12px;color:#fff;background:var(--c)}
ul.warn{margin:0;padding-left:18px}ul.warn li{margin:4px 0}
svg text{fill:var(--mute);font-size:11px}
.mono{font-family:ui-monospace,Consolas,monospace;font-size:11.5px;word-break:break-all}
details summary{cursor:pointer;color:var(--acc);font-size:13px;margin-top:8px}
.grid2{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:2px 18px;font-size:13px}
.grid2 div{display:flex;justify-content:space-between;border-bottom:1px solid var(--line);padding:3px 0}
.grid2 div span:last-child{font-variant-numeric:tabular-nums;color:var(--mute)}
footer{margin-top:20px;font-size:12px;color:var(--mute)}
.full{grid-column:1/-1}
@media print{
 body{background:#fff;font-size:11px}.wrap{padding:0;max-width:none}
 .tabs,.legend label,#infocard,details summary{display:none}
 main{grid-template-columns:1fr}.card,.kpi,.check,.verdict{break-inside:avoid;box-shadow:none}
 details{display:block}details>*{display:block}
 @page{size:A4;margin:14mm}
}
</style></head><body><div class="wrap">
<div class="top">
 <div><div class="brand">PartiCert · particle size certificate</div><h1>__TITLE__</h1></div>
 <div class="meta" id="meta"></div>
</div>

<section class="verdict" id="verdict"></section>
<div class="kpis" id="kpis"></div>
<div class="checks" id="checks"></div>

<main>
 <div class="col">
  <section class="card"><h2>Images and detected particles</h2>
   <div class="tabs" id="tabs"></div>
   <div class="stage"><canvas id="cv"></canvas></div>
   <div class="legend">
    <span style="--c:var(--inc)">measured</span><span style="--c:var(--agg)">aggregate / touching</span>
    <span style="--c:var(--bor)">cut by image border</span><span style="--c:var(--fra)">watershed fragment</span><span style="--c:var(--exc)">too small / filtered</span>
    <label style="margin-left:auto"><input type="checkbox" id="ov" checked> outlines</label>
   </div>
   <div class="mute" id="imgmeta" style="margin-top:6px;font-size:12px;color:var(--mute)"></div>
  </section>
  <section class="card"><h2>Size distribution of the measured particles</h2><div id="hist"></div>
   <div style="font-size:12px;color:var(--mute)">Click a bar to highlight those particles in the image. Shaded band: mean ± U.</div>
   <div class="grid2" id="dist" style="margin-top:10px"></div></section>
  <section class="card"><h2>Uncertainty budget</h2>
   <table id="budget"><thead><tr><th>Source</th><th>Type</th><th class="n">u (nm)</th><th class="n">Share</th><th style="width:28%"></th></tr></thead><tbody></tbody></table>
   <div style="font-size:12px;color:var(--mute);margin-top:8px" id="budnote"></div></section>
 </div>
 <div class="col">
  <section class="card info" id="infocard"><h2>Particle</h2><div id="info" style="color:var(--mute)">Hover or click a particle in the image.</div></section>
  <section class="card" id="selcard"><h2>Size-selection test (spike-in recovery)</h2><div id="sel"></div>
   <div style="font-size:12px;color:var(--mute);margin-top:6px">Dots: share of pasted particles recovered, by true size (dot area ∝ number of spikes). Line: fitted capture model. Band: D10–D90 of the measured particles. A flat curve means capture does not depend on size.</div></section>
  <section class="card"><h2>Warnings</h2><ul class="warn" id="warn"></ul></section>
  <section class="card"><h2>Objects left out of the mean</h2><div class="grid2" id="excl"></div></section>
 </div>
 <section class="card full"><h2>Traceability</h2>
  <table id="inputs"><thead><tr><th>Image</th><th class="n">Pixel (nm)</th><th>Scale source</th><th class="n">Analysed (px)</th><th class="n">Measured</th><th>SHA-256</th></tr></thead><tbody></tbody></table>
  <details><summary>All analysis parameters</summary><div class="grid2" id="params" style="margin-top:8px"></div></details>
 </section>
</main>
<footer id="foot"></footer>
</div>
<script>
const D=__DATA__;
const $=id=>document.getElementById(id);
const esc=s=>String(s).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]));
const css=n=>getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const hex=c=>{const m=c.match(/[0-9a-f]{2}/gi);return m?m.map(x=>parseInt(x,16)):[128,128,128]};
const COL={included:'--inc',aggregate:'--agg',border:'--bor',fragment:'--fra',excluded:'--exc'};
const NAMES={included:'measured',aggregate:'aggregate / touching',border:'cut by border',fragment:'fragment',excluded:'filtered'};
const f1=x=>(+x).toFixed(1),f2=x=>(+x).toFixed(2),sig=(x,n=2)=>{if(!isFinite(x))return '–';if(x===0)return '0';const d=Math.max(0,n-1-Math.floor(Math.log10(Math.abs(x))));return (+x).toFixed(Math.min(d,6))};
const R=D.result,cert=R.certified!==false;
const reasonM=/^NOT CERTIFIED \(([^)]+)\)/.exec(R.statement||'');const reason=reasonM?reasonM[1]:'';
const WHY={'size-selective capture':'The segmentation captures particles of some sizes more readily than others (spike-in test), so the mean of the captured particles is biased. A range for the population mean is stated instead.',
 'mostly unresolved aggregates':'Most of the detected foreground lies in aggregates that could not be separated and measured, so the measured particles cannot be shown to represent the sample. No interval is claimed.',
 'too few particles':'Too few particles were measured for a reliable sampling uncertainty. The mean is shown, but no interval is claimed.',
 'incomplete uncertainty budget':'At least one uncertainty source could not be evaluated, so the stated U covers only part of the budget.'};

// Header and verdict.
$('meta').innerHTML=`PartiCert ${esc(D.version)}<br>${D.generated?new Date(D.generated*1000).toISOString().replace('T',' ').slice(0,16)+' UTC':''}`;
let big;
if(cert) big=`${f1(R.mean_ecd_nm)} nm ± ${f1(R.expanded_uncertainty_nm)} nm <small>U, k = ${f2(R.coverage_factor)}, ≈ 95 % coverage</small>`;
else if(Array.isArray(R.population_mean_range_nm)){const [lo,hi]=R.population_mean_range_nm;big=`${f1(lo)} – ${f1(hi)} nm <small>estimated range of the population mean · captured particles ${f1(R.mean_ecd_nm)} nm</small>`}
else big=`${f1(R.mean_ecd_nm)} nm <small>mean ECD of the measured particles · no interval claimed</small>`;
$('verdict').className='verdict '+(cert?'ok':'no');
$('verdict').innerHTML=`<div class="badge">${cert?'CERTIFIED':'NOT<br>CERTIFIED'}</div><div class="big">${big}</div>
<div class="stmt">${cert?'Measurand: '+esc(D.measurand):'<b style="color:var(--no)">'+esc(reason)+'.</b> '+esc(WHY[reason]||'')}</div>`;

// Key figures.
const K=[[R.n_particles,'particles measured'],[R.n_images,'image(s)'],
 [cert?f1(R.relative_expanded_uncertainty_percent)+' %':'–','relative U'],
 [f2(R.coverage_factor),'coverage factor k'],
 [!R.effective_degrees_of_freedom?'∞':R.effective_degrees_of_freedom>1e4?'> 10 000':Math.round(R.effective_degrees_of_freedom),'effective degrees of freedom'],
 [esc((D.dominant||'').replace(/_/g,' ')),'dominant source']];
$('kpis').innerHTML=K.map(([v,l])=>`<div class="kpi"><b>${v}</b><span>${l}</span></div>`).join('');

// Checks.
const C=[];
if(D.mc){const [a,b]=D.mc.interval_95_nm;C.push([D.mc.gum_interval_covers?'--ok':'--no','Monte Carlo check (JCGM 101)',
 `${D.mc.draws.toLocaleString('en')} draws: 95 % interval ${f1(a)}–${f1(b)} nm ${D.mc.gum_interval_covers?'lies inside':'is not inside'} mean ± U`+(D.mc.expanded_uncertainty_enlarged?'; U was enlarged to cover it.':'.')])}
if(D.selection){const S=D.selection;C.push([S.size_selective?'--no':'--ok','Size-selection test',
 `Capture ratio D90/D10 = ${f2(S.capture_ratio_d90_d10)} (95 % ${f2(S.capture_ratio_ci95[0])}–${f2(S.capture_ratio_ci95[1])}), ${S.n_spikes} spikes: ${S.size_selective?'size-selective capture.':'no size selection beyond the 1.5 limit.'}`])}
else C.push(['--exc','Size-selection test',D.parameters.external_masks?'Not run: external segmentation (--masks).':'Not run (switched off).']);
if(D.unresolved){const u=D.unresolved;C.push([u.exceeded?'--no':'--ok','Unresolved aggregates',
 `${f1(100*u.area_fraction)} % of the foreground area lies in aggregates that were not measured (limit ${Math.round(100*u.max_area_fraction)} %).`])}
C.push([R.budget_complete?'--ok':'--no','Uncertainty budget',R.budget_complete?`All ${D.budget.length} sources evaluated.`:'Incomplete: see warnings.']);
C.push([R.n_particles>=30?'--ok':'--no','Number of particles',`${R.n_particles} measured (at least 30 needed; about ${D.recommendation.particles_needed??'–'} for ${D.recommendation.target_relative_sampling_u_percent??1} % sampling uncertainty).`]);
$('checks').innerHTML=C.map(([c,h,p])=>`<div class="check" style="--c:var(${c})"><h3>${h}</h3><p>${p}</p></div>`).join('');

// Budget table.
const tb=$('budget').querySelector('tbody'),maxc=Math.max(...D.budget.map(b=>b.contribution_percent));
for(const b of D.budget){tb.insertAdjacentHTML('beforeend',`<tr class="${b.source===D.dominant?'dom':''}"><td>${esc(b.source.replace(/_/g,' '))}<div class="basis">${esc(b.basis)}</div></td>
 <td>${esc(b.type)}</td><td class="n">${sig(b.u_nm,3)}</td><td class="n">${f1(b.contribution_percent)} %</td>
 <td><div class="bar" style="width:${Math.max(1,100*b.contribution_percent/maxc)}%"></div></td></tr>`)}
tb.insertAdjacentHTML('beforeend',`<tr><td><b>combined standard uncertainty u<sub>c</sub></b></td><td></td><td class="n"><b>${sig(R.combined_standard_uncertainty_nm,3)}</b></td><td></td><td></td></tr>
<tr><td><b>expanded uncertainty U = k·u<sub>c</sub></b></td><td></td><td class="n"><b>${sig(R.expanded_uncertainty_nm,3)}</b></td><td></td><td></td></tr>`);
$('budnote').textContent='Sources combined in quadrature (GUM). Share = contribution to the combined variance. k = t95(ν_eff), never below 2.';

// Distribution.
const N=D.distribution;const dl=[['median',N.median],['D10',N.d10],['D90',N.d90],['standard deviation',N.sd],['geometric SD',N.geometric_sd],['minimum',N.min],['maximum',N.max]].filter(x=>x[1]!==undefined);
$('dist').innerHTML=dl.map(([k,v])=>`<div><span>${k}</span><span>${k==='geometric SD'?f2(v):f1(v)+' nm'}</span></div>`).join('');

// Excluded.
const ex=D.excluded,EXN={touching_border:'cut by the image border',aggregates:'aggregates / touching',fragments:'watershed fragments',undetectable:'not distinguishable from noise (Rose)'};
$('excl').innerHTML=Object.entries(ex).map(([k,v])=>`<div><span>${EXN[k]||esc(k)}</span><span>${v}</span></div>`).join('')+
 (D.resolution.effective_blur_sigma_px_median!==undefined?`<div><span>effective blur σ (median)</span><span>${f2(D.resolution.effective_blur_sigma_px_median)} px</span></div>`:'');

// Traceability.
const ti=$('inputs').querySelector('tbody');
for(const i of D.inputs)ti.insertAdjacentHTML('beforeend',`<tr><td>${esc(i.file)}</td><td class="n">${sig(i.pixel_size_nm,4)}</td><td>${esc(i.scale_source||'')}</td>
 <td class="n">${i.width_px}×${i.height_px_analyzed}</td><td class="n">${i.particles_included??''}</td><td class="mono">${esc(i.sha256||'')}</td></tr>`);
$('params').innerHTML=Object.entries(D.parameters).map(([k,v])=>`<div><span>${esc(k.replace(/_/g,' '))}</span><span>${esc(JSON.stringify(v))}</span></div>`).join('');

// Warnings.
const wl=$('warn');if(!D.warnings.length)wl.innerHTML='<li style="color:var(--mute)">none</li>';
for(const w of D.warnings){const li=document.createElement('li');li.textContent=w;wl.appendChild(li)}
$('foot').innerHTML=`Statement: ${esc(R.statement)}<br>Result hash (SHA-256 of inputs, parameters and results): <span class="mono">${esc(D.hash)}</span><br>Re-running PartiCert ${esc(D.version)} on the same files and parameters reproduces this hash.`;

// Selection plot.
(function(){const S=D.selection,box=$('sel');
 if(!S){$('selcard').style.display='none';return}
 const W=340,H=170,L=34,B=24,T=8,Rm=8,[d0,d1]=S.size_range_nm,ln=Math.log;
 const X=d=>L+(W-L-Rm)*(ln(d)-ln(d0))/(ln(d1)-ln(d0));
 const ymax=Math.min(1,Math.max(0.3,...S.recovery_by_size.map(b=>b.recovered_fraction))*1.15);
 const Y=p=>H-B-(H-B-T)*p/ymax;
 const M=S.capture_model,sg=(c,d)=>1/(1+Math.exp(-(c.a+c.b_per_ln_nm*ln(d))));
 const P=d=>M.isolated?M.f*sg(M.contact,d)+(1-M.f)*sg(M.isolated,d):sg(M.contact,d);
 const Di=D.included.slice().sort((a,b)=>a-b),q=t=>Di[Math.floor(t*(Di.length-1))];
 let g=Di.length?`<rect x="${X(Math.max(d0,q(.1)))}" y="${T}" width="${Math.max(0,X(Math.min(d1,q(.9)))-X(Math.max(d0,q(.1))))}" height="${H-B-T}" fill="var(--acc)" opacity=".10"/>`:'';
 for(const t of [0,ymax/2,ymax])g+=`<line x1="${L}" x2="${W-Rm}" y1="${Y(t)}" y2="${Y(t)}" stroke="var(--line)"/><text x="${L-4}" y="${Y(t)+4}" text-anchor="end">${Math.round(100*t)}%</text>`;
 [[d0,'start'],[Math.sqrt(d0*d1),'middle'],[d1,'end']].forEach(([d,an])=>g+=`<text x="${X(d)}" y="${H-6}" text-anchor="${an}">${Math.round(d)} nm</text>`);
 let path='';for(let i=0;i<=60;i++){const d=Math.exp(ln(d0)+(ln(d1)-ln(d0))*i/60);path+=(i?'L':'M')+X(d).toFixed(1)+','+Y(P(d)).toFixed(1)}
 g+=`<path d="${path}" fill="none" stroke="var(--acc)" stroke-width="2"/>`;
 const nmax=Math.max(...S.recovery_by_size.map(b=>b.n));
 for(const b of S.recovery_by_size){const d=Math.sqrt(b.d_lo_nm*b.d_hi_nm);
  g+=`<circle cx="${X(d)}" cy="${Y(b.recovered_fraction)}" r="${2+4*Math.sqrt(b.n/nmax)}" fill="var(--ink)" opacity=".7"><title>${Math.round(b.d_lo_nm)}–${Math.round(b.d_hi_nm)} nm: ${Math.round(100*b.recovered_fraction)} % of ${b.n}</title></circle>`}
 box.innerHTML=`<svg viewBox="0 0 ${W} ${H}" width="100%" style="display:block">${g}</svg>
 <div style="font-size:13px;margin-top:4px">Capture-weighted mean ${f1(S.capture_weighted_mean_nm)} nm vs raw ${f1(S.raw_mean_nm)} nm (diagnostic, not a correction).</div>`})();

// Image viewer.
const cv=$('cv'),ctx=cv.getContext('2d');
let cur=0,sel=0,hov=0,binSel=null;
const views=D.views.map(v=>({...v}));
async function decode(b64){const r=await fetch('data:image/png;base64,'+b64);const bl=await r.blob();
 const bm=await createImageBitmap(bl,{colorSpaceConversion:'none',premultiplyAlpha:'none'});
 const c=new OffscreenCanvas(bm.width,bm.height),x=c.getContext('2d',{colorSpace:'srgb'});x.drawImage(bm,0,0);return x.getImageData(0,0,bm.width,bm.height)}
async function show(i){
 cur=i;sel=0;hov=0;const v=views[i];
 [...document.querySelectorAll('#tabs button')].forEach((b,j)=>b.classList.toggle('on',j===i));
 if(!v.g){v.g=await decode(v.img);const L=await decode(v.lab);v.L=new Uint16Array(v.w*v.h);
  for(let k=0;k<v.L.length;k++)v.L[k]=L.data[4*k]|(L.data[4*k+1]<<8)}
 cv.width=v.w;cv.height=v.h;
 $('imgmeta').textContent=`${v.name} · ${v.w}×${v.h} px analysed · pixel ${v.px} nm (${v.scale})`+(v.notes.length?' · '+v.notes.join('; '):'');
 draw();
}
function inBin(p){return binSel&&p.s==='included'&&p.ecd>=binSel[0]&&p.ecd<binSel[1]}
function draw(){
 const v=views[cur];if(!v.g)return;const img=new ImageData(v.w,v.h),d=img.data,g=v.g.data,L=v.L,W=v.w,H=v.h;
 const Cc={};for(const s in COL)Cc[s]=hex(css(COL[s]));
 const ov=$('ov').checked;
 for(let k=0;k<W*H;k++){const q=4*k;d[q]=d[q+1]=d[q+2]=g[q];d[q+3]=255}
 if(ov){
  for(let y=0;y<H;y++)for(let x=0;x<W;x++){
   const k=y*W+x,l=L[k];if(!l)continue;const p=v.parts[l];
   const st=p?p.s:'excluded',hi=(l===sel||l===hov||(p&&inBin(p)));
   const edge=x===0||y===0||x===W-1||y===H-1||L[k-1]!==l||L[k+1]!==l||L[k-W]!==l||L[k+W]!==l;
   const q=4*k,c=Cc[st];
   if(edge){d[q]=c[0];d[q+1]=c[1];d[q+2]=c[2]}
   else if(hi){d[q]=(d[q]+c[0]*1.2)/2.2;d[q+1]=(d[q+1]+c[1]*1.2)/2.2;d[q+2]=(d[q+2]+c[2]*1.2)/2.2}
  }
 }
 ctx.putImageData(img,0,0);
}
function at(e){const v=views[cur],r=cv.getBoundingClientRect();
 const x=Math.floor((e.clientX-r.left)*v.w/r.width),y=Math.floor((e.clientY-r.top)*v.h/r.height);
 return (v.L&&x>=0&&y>=0&&x<v.w&&y<v.h)?v.L[y*v.w+x]:0}
function info(l){const el=$('info'),v=views[cur],p=v.parts[l];
 if(!l){el.style.color='var(--mute)';el.textContent='Hover or click a particle in the image.';return}
 el.style.color='';
 if(!p){el.innerHTML=`<p>Object #${l}</p><p style="color:var(--mute)">Smaller than the minimum area, or rejected by the edge fit or the noise (Rose) criterion; not measured.</p>`;return}
 el.innerHTML=`<p><b>Particle #${l}</b> <span class="pill" style="--c:var(${COL[p.s]})">${NAMES[p.s]}</span></p>
 <table><tr><td>ECD</td><td class="n">${f1(p.ecd)} nm</td></tr><tr><td>Feret max</td><td class="n">${f1(p.fmax)} nm</td></tr>
 <tr><td>Feret min</td><td class="n">${f1(p.fmin)} nm</td></tr><tr><td>Aspect ratio</td><td class="n">${f2(p.ar)}</td></tr>
 <tr><td>Solidity</td><td class="n">${f2(p.sol)}</td></tr><tr><td>Size vs largest neighbour</td><td class="n">${p.rel>=999?'alone':f2(p.rel)}</td></tr><tr><td>Centre (px)</td><td class="n">${f1(p.x)}, ${f1(p.y)}</td></tr></table>
 ${p.s==='aggregate'?'<p style="color:var(--mute);font-size:13px">Solidity below the aggregate cut-off: treated as touching particles and left out of the mean.</p>':''}
 ${p.s==='fragment'?'<p style="color:var(--mute);font-size:13px">Much smaller than the largest particle in the same agglomerate: most likely a piece cut off by the watershed, so it is left out.</p>':''}
 ${p.s==='border'?'<p style="color:var(--mute);font-size:13px">Cut by the image edge: its true size is unknown, so it is left out (the mean is corrected for this).</p>':''}`}
cv.addEventListener('mousemove',e=>{const l=at(e);if(l!==hov){hov=l;draw();info(hov||sel)}});
cv.addEventListener('mouseleave',()=>{hov=0;draw();info(sel)});
cv.addEventListener('click',e=>{sel=at(e);draw();info(sel)});
$('ov').addEventListener('change',draw);
views.forEach((v,i)=>{const b=document.createElement('button');const n=Object.values(v.parts).filter(p=>p.s==='included').length;
 b.textContent=`${v.name} (${n})`;b.onclick=()=>show(i);$('tabs').appendChild(b)});

function hist(){
 const xs=D.included;if(!xs.length)return;const W=600,H=200,m={l:40,r:10,t:10,b:30};
 const lo=0,hi=Math.max(...xs)*1.05,nb=Math.min(30,Math.max(8,Math.round(Math.sqrt(xs.length)))),bw=(hi-lo)/nb;
 const c=new Array(nb).fill(0);xs.forEach(x=>c[Math.min(nb-1,Math.floor((x-lo)/bw))]++);
 const ym=Math.max(...c),X=x=>m.l+(x-lo)/(hi-lo)*(W-m.l-m.r),Y=y=>H-m.b-y/ym*(H-m.t-m.b);
 const mu=R.mean_ecd_nm,U=R.expanded_uncertainty_nm;
 let s=`<svg viewBox="0 0 ${W} ${H}" width="100%">`;
 if(cert)s+=`<rect x="${X(mu-U)}" y="${m.t}" width="${X(mu+U)-X(mu-U)}" height="${H-m.t-m.b}" fill="var(--agg)" opacity=".15"/>`;
 c.forEach((n,i)=>{const a=lo+i*bw,on=binSel&&binSel[0]===a;
  s+=`<rect class="hb" data-a="${a}" data-b="${a+bw}" x="${X(a)+1}" y="${Y(n)}" width="${X(a+bw)-X(a)-2}" height="${Y(0)-Y(n)}" fill="var(--inc)" opacity="${on?1:.7}" style="cursor:pointer"><title>${f1(a)}–${f1(a+bw)} nm: ${n}</title></rect>`});
 s+=`<line x1="${X(mu)}" x2="${X(mu)}" y1="${m.t}" y2="${H-m.b}" stroke="var(--agg)" stroke-width="2"/>`;
 s+=`<line x1="${m.l}" x2="${W-m.r}" y1="${H-m.b}" y2="${H-m.b}" stroke="var(--line)"/>`;
 for(let t=0;t<=5;t++){const v=lo+t*(hi-lo)/5;s+=`<text x="${X(v)}" y="${H-m.b+16}" text-anchor="middle">${Math.round(v)}</text>`}
 s+=`<text x="${(W+m.l)/2}" y="${H-2}" text-anchor="middle">ECD (nm)</text><text x="${m.l-6}" y="${m.t+8}" text-anchor="end">${ym}</text><text x="${m.l-6}" y="${H-m.b}" text-anchor="end">0</text></svg>`;
 const el=$('hist');el.innerHTML=s;
 el.querySelectorAll('.hb').forEach(r=>r.onclick=()=>{const a=+r.dataset.a,b=+r.dataset.b;
  binSel=(binSel&&binSel[0]===a)?null:[a,b];hist();draw()});
}
hist();if(views.length)show(0);
</script></body></html>
"""
