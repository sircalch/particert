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

_IMAGE_EXT = (".tif", ".tiff", ".dm3", ".dm4", ".png", ".jpg", ".jpeg", ".bmp", ".gif", ".webp")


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


def load_gray(path: str, crop_bottom: int = 0, detect_databar: bool = True):
    """Image as the analysis reads it (TIFF, .dm3/.dm4, PNG, JPEG, ...; data bar removed):
    a float32 array of shape (height, width), plus the metadata pixel size in
    nm (or None)."""
    import numpy as np

    from ._core import load_image

    w, h, raw, px, _src, _notes = load_image(os.fspath(path), crop_bottom, detect_databar)
    return np.frombuffer(raw, dtype="<f4").reshape(h, w), px


def display8(a):
    """8-bit display version of a grayscale array (0.5-99.5 % stretch)."""
    import numpy as np
    from PIL import Image

    a = np.asarray(a, dtype=np.float64)
    lo, hi = np.percentile(a, [0.5, 99.5])
    if hi <= lo:
        hi = lo + 1.0
    a = np.clip((a - lo) / (hi - lo) * 255.0, 0, 255).astype(np.uint8)
    return Image.fromarray(a, mode="L")


def _gray_display(path: str, width: int, height: int, crop_bottom: int = 0, region=None):
    """Original image as 8-bit grayscale, cropped to the analysed area
    (including the user's analysis region, if any)."""
    a, _ = load_gray(path, crop_bottom)
    x0, y0 = ((region or {}).get("crop") or [0, 0])[:2]
    return display8(a[y0:y0 + height, x0:x0 + width])


def _shape(rows, cert=None) -> dict:
    from .shape import summarize

    s = summarize(rows, cert)
    s["particles"] = [{k: (round(v, 3) if isinstance(v, float) else v) for k, v in p.items()}
                      for p in s["particles"]]
    return s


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
    if cert.get("mode") == "fibres":
        from .fibre_report import fibre_report

        return fibre_report(out_dir, images, html_path, title)
    with open(os.path.join(out_dir, "particles.csv"), encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))

    available = _find_images(images)
    views = []
    for inp in cert["inputs"]:
        name = inp["file"]
        px = float(inp.get("pixel_size_nm") or 0)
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
            from .shape import classify

            shp, edge = classify(float(r["ecd_nm"]), float(r["feret_max_nm"]), float(r["feret_min_nm"]),
                                 ecd_px=float(r["ecd_nm"]) / px if px else None)
            parts[int(r["label"])] = {
                "shape": shp, "edge": edge,
                "s": status,
                "ecd": float(r["ecd_nm"]), "fmax": float(r["feret_max_nm"]),
                "fmin": float(r["feret_min_nm"]), "ar": float(r["aspect_ratio"]),
                "sol": float(r["solidity"]), "rel": float(r.get("rel_size", "inf")), "x": float(r["x_px"]), "y": float(r["y_px"]),
            }
        views.append({
            "name": name, "w": w, "h": h,
            "px": inp.get("pixel_size_nm"), "scale": inp.get("scale_source", ""),
            "notes": inp.get("notes", []),
            "img": _png_b64(_gray_display(available[name], w, h,
                                          int(cert.get("parameters", {}).get("crop_bottom_px", 0) or 0),
                                          inp.get("region"))),
            "lab": _label_png(labels),
            "parts": parts,
        })

    from .trust import trust

    shape = _shape([r for r in rows if r["included"] == "true"], cert)
    data = {
        "title": title or "not specified",
        "result": cert["result"],
        "budget": cert["uncertainty_budget"],
        "dominant": cert.get("dominant_source", ""),
        "warnings": cert.get("warnings", []),
        "selection": cert.get("selection_test"),
        "zone": cert.get("zone_check"),
        "afm_height": cert.get("afm_height"),
        "distribution": cert.get("distribution_nm", {}).get("nominal", {}),
        "measurand": cert.get("measurand", ""),
        "version": cert.get("version", ""),
        "hash": cert.get("result_hash", ""),
        "included": [float(r["ecd_nm"]) for r in rows if r["included"] == "true"],
        "shape": shape,
        "trust": trust(cert, rows, shape["summary"]),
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
:root{--ink:#000;--mute:#555;--rule:#000;--hair:#bbb;
--inc:#0072b2;--agg:#d55e00;--bor:#009e73;--fra:#cc79a7;--exc:#999999}
*{box-sizing:border-box}
html{background:#e9e9e9}
body{margin:0;font:13.5px/1.5 Arial,Helvetica,sans-serif;color:var(--ink)}
.page{max-width:900px;margin:24px auto;background:#fff;padding:44px 56px 40px;box-shadow:0 0 0 1px #d0d0d0}
.tb{display:flex;justify-content:space-between;align-items:baseline;gap:16px}
h1{font-size:21px;margin:0}
.sub{color:var(--mute)}
hr{border:0;border-top:1px solid var(--rule);margin:8px 0 4px}
table{width:100%;border-collapse:collapse}
.info td{padding:4px 0;vertical-align:top}.info td:first-child{color:var(--mute);width:150px}
h2{font-size:15px;margin:26px 0 8px}
.res{font-size:18px;font-weight:bold;margin:10px 0 8px 24px}
.grid th,.grid td{padding:4px 6px 4px 0;text-align:left;vertical-align:top}
.grid thead th{border-top:1px solid var(--rule);border-bottom:1px solid var(--rule)}
.grid tbody tr:last-child td{border-bottom:1px solid var(--rule)}
.grid .n{text-align:right;white-space:nowrap;font-variant-numeric:tabular-nums}
.grid .sum td{border-top:1px solid var(--rule)}
.basis{color:var(--mute);font-size:12px}
.note{color:var(--mute);font-size:12px;margin-top:6px}
.fail{font-weight:bold}
.trust{margin:14px 0 0;border:1px solid var(--rule);padding:10px 14px}
.trust .head{font-weight:bold;margin-bottom:6px}
.trust table td{padding:4px 8px 4px 0;vertical-align:top}
.tl{white-space:nowrap;font-weight:bold}
.tl i{display:inline-block;width:10px;height:10px;border-radius:50%;margin-right:5px;vertical-align:-1px;background:var(--c)}
.tl.ok{--c:#1a7f37}.tl.caution{--c:#9a6700}.tl.problem{--c:#b42318}
.todo{color:var(--mute);font-size:12px}
figure{margin:14px 0 0}
figcaption{font-size:12px;color:var(--mute);margin-top:6px}
.tabs{margin:0 0 6px;font-size:12.5px}
.tabs button{font:inherit;border:1px solid #888;background:#fff;padding:2px 8px;margin:0 4px 4px 0;cursor:pointer}
.tabs button.on{background:#000;color:#fff;border-color:#000}
canvas{width:100%;height:auto;display:block;cursor:crosshair;border:1px solid var(--hair)}
.key{font-size:12px;color:var(--mute);margin-top:6px}
.key i{display:inline-block;width:14px;height:0;border-top:2px solid var(--c);vertical-align:middle;margin:0 4px 0 10px}
.key i:first-child{margin-left:0}
#info{font-size:12.5px;min-height:20px;margin-top:6px}
.two{display:grid;grid-template-columns:1fr 1fr;gap:0 32px}
.two div{display:flex;justify-content:space-between;border-bottom:1px solid #ddd;padding:3px 0}
.two div span:first-child{color:var(--mute)}
ol.rem{margin:0;padding-left:20px}ol.rem li{margin:3px 0}
.mono{font-family:Consolas,"Courier New",monospace;font-size:12px;word-break:break-all}
.disc{color:var(--mute);font-size:11.5px;margin-top:22px;border-top:1px solid var(--hair);padding-top:8px}
svg text{fill:#333;font:11px Arial,Helvetica,sans-serif}
@media print{html{background:#fff}.page{box-shadow:none;margin:0;padding:0;max-width:none}.tabs,#info{display:none}@page{size:A4;margin:16mm}h2{break-after:avoid}tr,figure{break-inside:avoid}}
@media (max-width:700px){.page{padding:24px 18px}.two{grid-template-columns:1fr}}
</style></head><body><div class="page">
<div class="tb"><h1>Particle size measurement report</h1><span id="rid"></span></div>
<div class="tb sub"><span id="subtitle">Mean equivalent circular diameter from electron micrographs</span><span id="date"></span></div>
<hr>
<table class="info" id="info0"></table>
<hr>

<h2>1&nbsp; Result</h2>
<div id="result"></div>
<div class="trust" id="trust"></div>
<div id="afmh"></div>

<h2>2&nbsp; Images and measured particles</h2>
<figure>
 <div class="tabs" id="tabs"></div>
 <canvas id="cv"></canvas>
 <div class="key"><i style="--c:var(--inc)"></i>measured <i style="--c:var(--agg)"></i>aggregate, not separated <i style="--c:var(--bor)"></i>cut by image border <i style="--c:var(--fra)"></i>fragment <i style="--c:var(--exc)"></i>below minimum size or rejected
  &nbsp; <label><input type="checkbox" id="ov" checked> outlines</label></div>
 <div id="info"></div>
 <figcaption id="cap1"></figcaption>
</figure>
<figure><div class="tabs" id="hsel"></div><div id="hist"></div><figcaption id="cap2"></figcaption></figure>

<h2>3&nbsp; Uncertainty budget</h2>
<table class="grid" id="budget"><thead><tr><th>No.</th><th>Component</th><th>Type</th><th class="n">u / nm</th><th class="n">Contribution</th></tr></thead><tbody></tbody></table>
<div class="note">Components are combined in quadrature. Contribution: share of the combined variance. Type B components with a rectangular distribution are converted with 1/√3. The coverage factor is t<sub>95</sub> of the effective degrees of freedom (Welch–Satterthwaite) and is never taken below 2.</div>

<h2>4&nbsp; Validity checks</h2>
<table class="grid" id="checks"><thead><tr><th>Check</th><th>Criterion</th><th>Value</th><th class="n">Outcome</th></tr></thead><tbody></tbody></table>
<figure id="selfig"><div id="sel"></div><figcaption>Figure 3. Spike-in recovery test. Points: fraction of pasted particles recovered by the analysis, by true size (point area proportional to the number of spikes). Line: fitted capture model. Shaded: D10 to D90 of the measured particles. A flat curve means that capture does not depend on size.</figcaption></figure>

<h2>5&nbsp; Size distribution of the measured particles</h2>
<div class="two" id="dist"></div>
<div class="note" id="excl"></div>
<h3 style="font-size:13.5px;margin:16px 0 6px">Shape</h3>
<table class="grid" id="shape"><thead><tr><th>Shape</th><th class="n">Particles</th><th class="n">Share</th><th>Size</th></tr></thead><tbody></tbody></table>
<div class="note" id="shapenote"></div>

<h2>6&nbsp; Remarks</h2>
<ol class="rem" id="warn"></ol>

<h2>7&nbsp; Records and reproducibility</h2>
<table class="grid" id="inputs"><thead><tr><th>Image</th><th class="n">Pixel size / nm</th><th>Scale source</th><th class="n">Analysed / px</th><th class="n">Particles</th></tr></thead><tbody></tbody></table>
<div class="note" id="params"></div>
<p style="margin:12px 0 2px">Result hash (SHA-256 over input files, parameters and results):</p>
<div class="mono" id="hash"></div>
<div class="note" id="repro"></div>
<div class="disc">This report was produced automatically by software. It is not a calibration certificate issued by an accredited laboratory.</div>
</div>
<script>
const D=__DATA__;
const $=id=>document.getElementById(id);
const esc=s=>String(s).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]));
const css=n=>getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const hex=c=>{const m=c.match(/[0-9a-f]{2}/gi);return m?m.map(x=>parseInt(x,16)):[128,128,128]};
const COL={included:'--inc',aggregate:'--agg',border:'--bor',fragment:'--fra',excluded:'--exc'};
const NAMES={included:'measured',aggregate:'aggregate, not separated',border:'cut by image border',fragment:'fragment',excluded:'below minimum size or rejected'};
const f1=x=>(+x).toFixed(1),f2=x=>(+x).toFixed(2);
const sig=(x,n=3)=>{if(x===null||x===undefined||!isFinite(x))return '–';if(x===0)return '0';if(Math.abs(x)<1e-3)return '< 0.001';const d=Math.max(0,n-1-Math.floor(Math.log10(Math.abs(x))));return (+x).toFixed(Math.min(d,6))};
const R=D.result,cert=R.certified!==false;
const rm=/^NOT CERTIFIED \(([^)]+)\)/.exec(R.statement||'');const reason=rm?rm[1]:'';
const REASON={'size-selective capture':'the image analysis captures particles of some sizes more readily than others (spike-in recovery test), so the measured particles are a biased sample of the population',
 'mostly unresolved aggregates':'most of the detected foreground area lies in aggregates that could not be separated and measured, so the measured particles cannot be shown to represent the sample',
 'too few particles':'fewer than 30 particles were measured, too few for a reliable evaluation of the sampling uncertainty',
 'incomplete uncertainty budget':'at least one component of the uncertainty budget could not be evaluated',
 'composite figure':'the image is a figure with several panels (white or black gutters across it), which may have different scales, plots or text; each micrograph must be measured on its own',
 'two size populations':'the measured objects fall in two groups of very different size (for example one large particle with small specks of dust or texture), so one mean describes neither'};
const nu=R.effective_degrees_of_freedom,nuTxt=(!nu||nu>1e4)?'more than 10 000':Math.round(nu);

$('rid').textContent='Report '+(D.hash||'').slice(0,12).toUpperCase();
$('date').textContent=D.generated?new Date(D.generated*1000).toISOString().slice(0,10):'';
const files=D.inputs.map(i=>i.file);
const meas=D.measurand?D.measurand[0].toUpperCase()+D.measurand.slice(1):'';
const seg=D.parameters.external_masks_source?'segmentation by '+esc(D.parameters.external_masks_source):D.parameters.external_masks?'external segmentation supplied by the user':'automatic segmentation with separation of touching particles';
$('info0').innerHTML=[
 ['Item',esc(D.title)],
 ['Images',`${files.length} (${esc(files.slice(0,4).join(', '))}${files.length>4?` and ${files.length-4} more`:''})`],
 ['Measurand',esc(meas)],
 ['Method',`Image analysis with PartiCert ${esc(D.version)}: ${seg}; particle edge at ${Math.round(100*(D.parameters.edge_level??0.5))} % of the local contrast; uncertainty evaluated according to JCGM 100:2008 (GUM) and checked by Monte Carlo propagation according to JCGM 101:2008.`],
 ['Result status',`<b>${cert?'Certified: an uncertainty statement is issued.':'Not certified ('+esc(reason)+'): no uncertainty statement is issued.'}</b>`]
].map(([a,b])=>`<tr><td>${a}</td><td>${b}</td></tr>`).join('');

if(cert) $('result').innerHTML=`<div class="res">mean ECD = (${f2(R.mean_ecd_nm)} ± ${f2(R.expanded_uncertainty_nm)}) nm</div>
<p>The reported expanded uncertainty of measurement is stated as the standard uncertainty of measurement multiplied by the coverage factor k = ${f2(R.coverage_factor)}, which for a t-distribution with ${nuTxt} effective degrees of freedom corresponds to a coverage probability of approximately 95 %. N = ${R.n_particles} particles were measured in ${R.n_images} image(s).</p>`;
else if(Array.isArray(R.population_mean_range_nm)){const [lo,hi]=R.population_mean_range_nm;
 $('result').innerHTML=`<div class="res">population mean ECD between ${f1(lo)} and ${f1(hi)} nm</div>
<p>No uncertainty statement is issued because ${REASON[reason]||esc(reason)}. The range above is bounded by the raw and the capture-weighted means, each ± its expanded uncertainty without the selection term. Mean ECD of the ${R.n_particles} measured particles: ${f2(R.mean_ecd_nm)} nm.</p>`}
else $('result').innerHTML=`<div class="res">mean ECD of the measured particles = ${f2(R.mean_ecd_nm)} nm</div>
<p>No uncertainty statement is issued because ${REASON[reason]||esc(reason)}. The value above describes the ${R.n_particles} measured particles only and is not a result for the sample.</p>`;

// AFM heights.
if(D.afm_height){const A=D.afm_height;
 $('subtitle').textContent='Particle size from AFM height images: equivalent circular diameter and height';
 $('afmh').innerHTML=A.n_particles?`<div class="res">mean particle height = ${f2(A.mean_height_nm)} nm <span style="font-weight:normal;font-size:.8em">(SD ${f2(A.sd_height_nm)} nm, median ${f2(A.median_height_nm)} nm, ${A.n_particles} particles; standard uncertainty of the mean from sampling ${f2(A.u_mean_sampling_nm)} nm)</span></div>
<p>Height: ${esc(A.definition)}. ${esc(A.note)}</p>`:'<p>No particle heights could be measured.</p>'}

// Budget.
if(!cert)document.querySelector('h2:nth-of-type(3)').innerHTML='3&nbsp; Uncertainty budget (for information only)';
const tb=$('budget').querySelector('tbody');
D.budget.forEach((b,i)=>tb.insertAdjacentHTML('beforeend',`<tr><td>${i+1}</td><td>${esc(b.source.replace(/_/g,' '))}<div class="basis">${esc(b.basis)}</div></td><td>${esc(b.type)}</td><td class="n">${sig(b.u_nm)}</td><td class="n">${f1(b.contribution_percent)} %</td></tr>`));
tb.insertAdjacentHTML('beforeend',`<tr class="sum"><td></td><td>Combined standard uncertainty u<sub>c</sub></td><td></td><td class="n">${sig(R.combined_standard_uncertainty_nm)}</td><td></td></tr>
<tr><td></td><td>Coverage factor k</td><td></td><td class="n">${f2(R.coverage_factor)}</td><td></td></tr>
<tr><td></td><td>Expanded uncertainty U = k u<sub>c</sub></td><td></td><td class="n">${sig(R.expanded_uncertainty_nm)}</td><td></td></tr>`);

// Can I trust this result? (traffic light, plain language)
(function(){const T=D.trust;if(!T){$('trust').style.display='none';return}
 const L={ok:['✓','OK'],caution:['!','Caution'],problem:['✗','Problem']};
 const tl=l=>`<span class="tl ${l}"><i></i>${L[l][0]} ${L[l][1]}</span>`;
 $('trust').innerHTML=`<div class="head">Can I trust this result? ${tl(T.overall)} ${esc(T.headline.en)}</div><table>${T.items.map(i=>
  `<tr><td>${tl(i.level)}</td><td><b>${esc(i.q.en)}</b> ${esc(i.a.en)}${i.todo?`<div class="todo">What to do: ${esc(i.todo.en)}</div>`:''}</td></tr>`).join('')}</table>`})();

// Checks.
const C=[];
if(D.mc){const [a,b]=D.mc.interval_95_nm;C.push(['Monte Carlo propagation (JCGM 101)','MC 95 % interval within mean ± U',`${f2(a)} to ${f2(b)} nm`+(D.mc.expanded_uncertainty_enlarged?' (U enlarged)':''),D.mc.gum_interval_covers?'passed':'not passed'])}
if(D.selection){const S=D.selection;C.push(['Size-selective capture (spike-in)','capture ratio D90/D10 ≤ 1.5 or its 95 % CI includes 1',`${f2(S.capture_ratio_d90_d10)} (95 % CI ${f2(S.capture_ratio_ci95[0])} to ${f2(S.capture_ratio_ci95[1])})`,S.size_selective?'not passed':'passed'])}
else C.push(['Size-selective capture (spike-in)','–','not run','not applicable']);
if(D.zone){const Z=D.zone,V={consistent:'passed',differs_slightly:'passed (small difference)',selective:'not passed',not_checked:'not applicable'};
 C.push(['Analysis region representative of its image','particles outside the region: mean within 2 u of the inside mean, or difference ≤ U',
  Z.verdict==='not_checked'?`${Z.n_outside} particles outside: too few`:`outside ${f2(Z.mean_outside_nm)} nm (n = ${Z.n_outside}) vs inside ${f2(Z.mean_inside_nm)} nm (n = ${Z.n_inside}); ${f1(Math.abs(Z.z))} u`,V[Z.verdict]||Z.verdict])}
if(D.unresolved){const u=D.unresolved;C.push(['Unresolved aggregates',`foreground area fraction ≤ ${Math.round(100*u.max_area_fraction)} %`,`${f1(100*u.area_fraction)} %`,u.exceeded?'not passed':'passed'])}
C.push(['Uncertainty budget','all components evaluated',`${D.budget.length} components`,R.budget_complete?'passed':'not passed']);
C.push(['Number of particles','N ≥ 30',String(R.n_particles),R.n_particles>=30?'passed':'not passed']);
$('checks').querySelector('tbody').innerHTML=C.map(([a,b,c,d])=>`<tr><td>${a}</td><td>${b}</td><td>${c}</td><td class="n ${d==='not passed'?'fail':''}">${d}</td></tr>`).join('');

// Distribution and exclusions.
const N=D.distribution;
$('dist').innerHTML=[['N',R.n_particles],['median',f1(N.median)+' nm'],['D10',f1(N.d10)+' nm'],['D90',f1(N.d90)+' nm'],['standard deviation',f1(N.sd)+' nm'],['geometric standard deviation',(+N.geometric_sd).toFixed(3)]]
 .map(([a,b])=>`<div><span>${a}</span><span>${b}</span></div>`).join('');
$('excl').textContent='Objects not measured: '+Object.entries(D.excluded).map(([k,v])=>`${k.replace(/_/g,' ')} ${v}`).join(', ')+'. Particles cut by the image border are excluded and the mean is corrected for their loss (Miles–Lantuéjoul).';

// Remarks.
const W=D.warnings.length?D.warnings:['None.'];
$('warn').innerHTML=W.map(w=>`<li>${esc(w[0].toUpperCase()+w.slice(1)+(w.endsWith('.')?'':'.'))}</li>`).join('');

// Records.
$('inputs').querySelector('tbody').innerHTML=D.inputs.map(i=>`<tr><td>${esc(i.file)}<div class="mono" style="color:var(--mute)">SHA-256 ${esc(i.sha256||'')}</div></td><td class="n">${sig(i.pixel_size_nm,4)}</td><td>${esc(i.scale_source||'')}</td><td class="n">${i.width_px} × ${i.height_px_analyzed}</td><td class="n">${i.particles_included??''}</td></tr>`).join('');
$('params').textContent='Parameters: '+Object.entries(D.parameters).map(([k,v])=>`${k} = ${JSON.stringify(v)}`).join('; ')+'.';
$('hash').textContent=D.hash;
$('repro').textContent=`Running PartiCert ${D.version} on the same files with the same parameters reproduces this hash. The complete record is certificate.json; every detected object is listed in particles.csv.`;

// Figure 3: spike-in recovery.
(function(){const S=D.selection,box=$('sel');
 if(!S){$('selfig').style.display='none';return}
 const Wd=560,H=210,L=44,B=30,T=10,Rm=10,[d0,d1]=S.size_range_nm,ln=Math.log;
 const X=d=>L+(Wd-L-Rm)*(ln(d)-ln(d0))/(ln(d1)-ln(d0));
 const ymax=Math.min(1,Math.max(0.3,...S.recovery_by_size.map(b=>b.recovered_fraction))*1.15);
 const Y=p=>H-B-(H-B-T)*p/ymax;
 const M=S.capture_model,sg=(c,d)=>1/(1+Math.exp(-(c.a+c.b_per_ln_nm*ln(d))));
 const P=d=>M.isolated?M.f*sg(M.contact,d)+(1-M.f)*sg(M.isolated,d):sg(M.contact,d);
 const Di=D.included.slice().sort((a,b)=>a-b),q=t=>Di[Math.floor(t*(Di.length-1))];
 let g=Di.length?`<rect x="${X(Math.max(d0,q(.1)))}" y="${T}" width="${Math.max(0,X(Math.min(d1,q(.9)))-X(Math.max(d0,q(.1))))}" height="${H-B-T}" fill="#000" opacity=".06"/>`:'';
 g+=`<line x1="${L}" x2="${L}" y1="${T}" y2="${H-B}" stroke="#000"/><line x1="${L}" x2="${Wd-Rm}" y1="${H-B}" y2="${H-B}" stroke="#000"/>`;
 for(const t of [0,ymax/2,ymax])g+=`<line x1="${L-4}" x2="${L}" y1="${Y(t)}" y2="${Y(t)}" stroke="#000"/><text x="${L-7}" y="${Y(t)+4}" text-anchor="end">${Math.round(100*t)} %</text>`;
 [[d0,'start'],[Math.sqrt(d0*d1),'middle'],[d1,'end']].forEach(([d,an])=>g+=`<text x="${X(d)}" y="${H-B+15}" text-anchor="${an}">${Math.round(d)}</text>`);
 g+=`<text x="${(Wd+L)/2}" y="${H-2}" text-anchor="middle">true diameter of the pasted particle / nm (log scale)</text>`;
 let path='';for(let i=0;i<=60;i++){const d=Math.exp(ln(d0)+(ln(d1)-ln(d0))*i/60);path+=(i?'L':'M')+X(d).toFixed(1)+','+Y(P(d)).toFixed(1)}
 g+=`<path d="${path}" fill="none" stroke="#000" stroke-width="1.3"/>`;
 const nmax=Math.max(...S.recovery_by_size.map(b=>b.n));
 for(const b of S.recovery_by_size){const d=Math.sqrt(b.d_lo_nm*b.d_hi_nm);
  g+=`<circle cx="${X(d)}" cy="${Y(b.recovered_fraction)}" r="${2+4*Math.sqrt(b.n/nmax)}" fill="#fff" stroke="#000"><title>${Math.round(b.d_lo_nm)}–${Math.round(b.d_hi_nm)} nm: ${Math.round(100*b.recovered_fraction)} % of ${b.n}</title></circle>`}
 box.innerHTML=`<svg viewBox="0 0 ${Wd} ${H}" width="100%" style="max-width:620px;display:block">${g}</svg>`})();

// Figure 1: image viewer.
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
 $('cap1').textContent=`Figure 1. ${v.name}: ${v.w} × ${v.h} px analysed, pixel size ${v.px} nm (${v.scale})`+(v.notes.length?'; '+v.notes.join('; '):'')+'. Outlines show how every detected object was treated. Point at an object to see its measurements.';
 draw();info(0);
}
function inBin(p){if(!binSel||p.s!=='included')return false;const v=p[hq];return v!=null&&v>=binSel[0]&&v<binSel[1]}
function draw(){
 const v=views[cur];if(!v.g)return;const img=new ImageData(v.w,v.h),d=img.data,g=v.g.data,L=v.L,Wd=v.w,H=v.h;
 const Cc={};for(const s in COL)Cc[s]=hex(css(COL[s]));
 const ov=$('ov').checked;
 for(let k=0;k<Wd*H;k++){const q=4*k;d[q]=d[q+1]=d[q+2]=g[q];d[q+3]=255}
 if(ov){
  for(let y=0;y<H;y++)for(let x=0;x<Wd;x++){
   const k=y*Wd+x,l=L[k];if(!l)continue;const p=v.parts[l];
   const st=p?p.s:'excluded',hi=(l===sel||l===hov||(p&&inBin(p)));
   const edge=x===0||y===0||x===Wd-1||y===H-1||L[k-1]!==l||L[k+1]!==l||L[k-Wd]!==l||L[k+Wd]!==l;
   const q=4*k,c=Cc[st];
   if(edge){d[q]=c[0];d[q+1]=c[1];d[q+2]=c[2]}
   else if(hi){d[q]=(d[q]+c[0])/2;d[q+1]=(d[q+1]+c[1])/2;d[q+2]=(d[q+2]+c[2])/2}
  }
 }
 ctx.putImageData(img,0,0);
}
function at(e){const v=views[cur],r=cv.getBoundingClientRect();
 const x=Math.floor((e.clientX-r.left)*v.w/r.width),y=Math.floor((e.clientY-r.top)*v.h/r.height);
 return (v.L&&x>=0&&y>=0&&x<v.w&&y<v.h)?v.L[y*v.w+x]:0}
function info(l){const el=$('info'),v=views[cur],p=v.parts[l];
 if(!l){el.innerHTML='&nbsp;';return}
 if(!p){el.textContent=`Object ${l}: below the minimum size, or rejected by the edge fit or the noise criterion; not measured.`;return}
 el.textContent=`Object ${l} (${NAMES[p.s]}): ECD ${f1(p.ecd)} nm; Feret max ${f1(p.fmax)} nm, min ${f1(p.fmin)} nm; aspect ratio ${f2(p.ar)}; solidity ${f2(p.sol)}; shape ${SN[p.shape]||p.shape}${p.edge?', edge '+f1(p.edge)+' nm':''}; centre (${f1(p.x)}, ${f1(p.y)}) px.`}
cv.addEventListener('mousemove',e=>{const l=at(e);if(l!==hov){hov=l;draw();info(hov||sel)}});
cv.addEventListener('mouseleave',()=>{hov=0;draw();info(sel)});
cv.addEventListener('click',e=>{sel=at(e);draw();info(sel)});
$('ov').addEventListener('change',draw);
if(views.length>1)views.forEach((v,i)=>{const b=document.createElement('button');b.textContent=v.name;b.onclick=()=>show(i);$('tabs').appendChild(b)});

// Section 5: shape.
const SN={round:'round',square:'square / cube',triangle:'triangle',hexagon:'hexagon',rod:'rod / wire',irregular:'irregular',unresolved:'too small to tell'};
(function(){const S=D.shape.summary,tb=$('shape').querySelector('tbody');if(!S.n){$('shape').style.display='none';return}
 const UN=S.uncertainty||{};
 const ms=(s,key,unit=' nm',d=f1)=>{if(!s)return'';const u=UN[key];
  const um=u&&u.U!=null?`mean ${d(u.mean)} ± ${d(u.U)}${unit} (U, k = ${f2(u.k)})`:`mean ${d(s.mean)}${unit}`;
  return `${um}; SD ${d(s.sd)}, median ${d(s.median)}`};
 tb.innerHTML=Object.entries(S.counts).sort((a,b)=>b[1]-a[1]).map(([k,n])=>{
  const sz=S.edge_nm[k]?'edge '+ms(S.edge_nm[k],'edge_nm:'+k):k==='rod'?`length ${ms(S.rod_length_nm,'rod_length_nm')}<br>width ${ms(S.rod_width_nm,'rod_width_nm')}<br>aspect ratio ${ms(S.rod_aspect_ratio,'rod_aspect_ratio','',f2)}`:'';
  return `<tr><td>${SN[k]}</td><td class="n">${n}</td><td class="n">${Math.round(100*n/S.n)} %</td><td>${sz}</td></tr>`}).join('');
 $('shapenote').textContent=`Aspect ratio (Feret max/min): median ${f2(S.aspect_ratio.median)} (10–90 %: ${f2(S.aspect_ratio.p10)}–${f2(S.aspect_ratio.p90)}); roundness 4A/(π·Feret max²): median ${f2(S.roundness.median)}. Shape is assigned from the width ratio Feret min/max and the roundness, nearest to an ideal disc, square, equilateral triangle or regular hexagon; the edge length comes from the projected area; rod length is the maximum Feret diameter and rod width comes from the area and the length (rounded ends). The ± values are expanded uncertainties of the class means, built from this certificate's budget: sampling, calibration, edge placement (scaled to each measurand), population terms, digitisation, rod end shape (rounded vs flat) and the class thresholds. Validated on synthetic rods and faceted plates (validation/shape_study.py); roundness and the all-particle aspect ratio carry no uncertainty.`})();

// Figure 2: histogram of the chosen quantity.
const HQ=[['ecd','ECD','ECD / nm'],['edge','edge length','edge length / nm'],['fmax','Feret max','Feret max / nm'],['fmin','Feret min','Feret min / nm'],['ar','aspect ratio','aspect ratio (Feret max/min)']];
let hq='ecd';
(function(){const P=D.shape.particles,box=$('hsel');
 HQ.forEach(([k,lab])=>{if(k==='edge'&&!P.some(p=>p.edge))return;const b=document.createElement('button');b.textContent=lab;b.dataset.k=k;
  b.onclick=()=>{hq=k;binSel=null;hist();draw()};box.appendChild(b)})})();
function hist(){
 document.querySelectorAll('#hsel button').forEach(b=>b.classList.toggle('on',b.dataset.k===hq));
 const lab=HQ.find(h=>h[0]===hq),isE=hq==='ecd';
 $('cap2').textContent=`Figure 2. ${lab[1][0].toUpperCase()+lab[1].slice(1)} of the measured particles`+(hq==='edge'?' (faceted particles only)':'')+'.'+(isE?' Vertical line: mean; shaded: mean ± U (certified results only).':' Not covered by the uncertainty budget.')+' Click a bar to mark those particles in Figure 1.';
 const xs=isE?D.included:D.shape.particles.map(p=>p[hq]).filter(x=>x!=null&&isFinite(x));if(!xs.length){$('hist').innerHTML='';return}const Wd=620,H=210,m={l:44,r:10,t:10,b:32};
 const x0=Math.min(...xs),x1=Math.max(...xs),pad=Math.max(0.08*(x1-x0),0.05*x1);
 const lo=Math.max(hq==="ar"?1:0,x0-pad),hi=x1+pad,nb=Math.min(30,Math.max(8,Math.round(Math.sqrt(xs.length)))),bw=(hi-lo)/nb;
 const c=new Array(nb).fill(0);xs.forEach(x=>c[Math.min(nb-1,Math.floor((x-lo)/bw))]++);
 const ym=Math.max(...c),X=x=>m.l+(x-lo)/(hi-lo)*(Wd-m.l-m.r),Y=y=>H-m.b-y/ym*(H-m.t-m.b);
 const mu=isE?R.mean_ecd_nm:xs.reduce((a,b)=>a+b,0)/xs.length,U=R.expanded_uncertainty_nm;
 let s=`<svg viewBox="0 0 ${Wd} ${H}" width="100%" style="max-width:680px;display:block">`;
 if(cert&&isE)s+=`<rect x="${X(mu-U)}" y="${m.t}" width="${X(mu+U)-X(mu-U)}" height="${H-m.t-m.b}" fill="#000" opacity=".08"/>`;
 c.forEach((n,i)=>{const a=lo+i*bw,on=binSel&&binSel[0]===a;
  s+=`<rect class="hb" data-a="${a}" data-b="${a+bw}" x="${X(a)}" y="${Y(n)}" width="${X(a+bw)-X(a)}" height="${Y(0)-Y(n)}" fill="${on?'#0072b2':'#bdbdbd'}" stroke="#555" stroke-width=".6" style="cursor:pointer"><title>${hq==='ar'?f2(a)+'–'+f2(a+bw):f1(a)+'–'+f1(a+bw)+' nm'}: ${n}</title></rect>`});
 s+=`<line x1="${X(mu)}" x2="${X(mu)}" y1="${m.t}" y2="${H-m.b}" stroke="#000" stroke-width="1.4"/>`;
 s+=`<line x1="${m.l}" x2="${Wd-m.r}" y1="${H-m.b}" y2="${H-m.b}" stroke="#000"/><line x1="${m.l}" x2="${m.l}" y1="${m.t}" y2="${H-m.b}" stroke="#000"/>`;
 for(let t=0;t<=5;t++){const v=lo+t*(hi-lo)/5;s+=`<line x1="${X(v)}" x2="${X(v)}" y1="${H-m.b}" y2="${H-m.b+4}" stroke="#000"/><text x="${X(v)}" y="${H-m.b+16}" text-anchor="middle">${hq==='ar'?f2(v):Math.round(v)}</text>`}
 s+=`<text x="${(Wd+m.l)/2}" y="${H-2}" text-anchor="middle">${lab[2]}</text><text x="${m.l-7}" y="${m.t+8}" text-anchor="end">${ym}</text><text x="${m.l-7}" y="${H-m.b}" text-anchor="end">0</text>`;
 s+=`<text transform="translate(12 ${(H-m.b+m.t)/2}) rotate(-90)" text-anchor="middle">count</text></svg>`;
 const el=$('hist');el.innerHTML=s;
 el.querySelectorAll('.hb').forEach(r=>r.onclick=()=>{const a=+r.dataset.a,b=+r.dataset.b;
  binSel=(binSel&&binSel[0]===a)?null:[a,b];hist();draw()});
}
hist();if(views.length)show(0);
</script></body></html>
"""
