"""The page of the PartiCert app (see gui.py)."""

PAGE = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>PartiCert</title>
<style>
:root{--bg:#f4f5f7;--panel:#fff;--ink:#16191d;--mute:#5d6670;--line:#dde1e6;--acc:#1f5fa8;--acc2:#174a84;
--ok:#1a7f37;--bad:#b42318;--warn:#9a6700;
--inc:#0072b2;--agg:#d55e00;--bor:#009e73;--fra:#cc79a7;--exc:#999999}
*{box-sizing:border-box}
html,body{margin:0;height:100%}
body{font:14px/1.45 system-ui,-apple-system,"Segoe UI",Roboto,Arial,sans-serif;color:var(--ink);background:var(--bg);display:flex;flex-direction:column}
header{display:flex;align-items:center;gap:14px;padding:10px 18px;background:#fff;border-bottom:1px solid var(--line)}
header h1{font-size:18px;margin:0;letter-spacing:.2px}
header .tag{color:var(--mute)}
header .sp{flex:1}
.seg{display:inline-flex;border:1px solid var(--line);border-radius:7px;overflow:hidden}
.seg button{border:0;background:#fff;padding:5px 10px;font:inherit;cursor:pointer;color:var(--mute)}
.seg button+button{border-left:1px solid var(--line)}
.seg button.on{background:var(--acc);color:#fff}
main{flex:1;display:grid;grid-template-columns:400px 1fr;min-height:0}
#side{overflow:auto;padding:14px 16px 24px;border-right:1px solid var(--line);background:var(--panel)}
#view{overflow:auto;padding:18px 22px}
h2{font-size:13px;text-transform:uppercase;letter-spacing:.6px;color:var(--mute);margin:18px 0 8px}
h2:first-child{margin-top:4px}
.drop{border:2px dashed #b9c1ca;border-radius:10px;padding:18px;text-align:center;color:var(--mute);cursor:pointer;background:#fafbfc}
.drop.over{border-color:var(--acc);background:#eef4fb;color:var(--acc)}
.drop b{color:var(--ink)}
#files{list-style:none;margin:10px 0 0;padding:0}
#files li{display:grid;grid-template-columns:22px 52px 1fr 24px;gap:8px;align-items:center;padding:6px 0;border-bottom:1px solid #eef0f2}
#files img{width:52px;height:52px;object-fit:cover;border-radius:4px;background:#000}
#files .nm{font-weight:600;word-break:break-all;font-size:13px}
#files .mt{color:var(--mute);font-size:12px}
#files .rm{border:0;background:none;color:var(--mute);cursor:pointer;font-size:18px;line-height:1}
#files .up{color:var(--mute);font-size:12px}
label.f{display:block;margin:10px 0 3px;font-weight:600}
.hint{color:var(--mute);font-size:12px;margin-top:3px}
input[type=text],input[type=number],select{width:100%;padding:7px 9px;border:1px solid #c5ccd3;border-radius:6px;font:inherit;background:#fff}
input:focus,select:focus,button:focus-visible,.drop:focus-visible{outline:2px solid var(--acc);outline-offset:1px}
.row{display:grid;grid-template-columns:1fr 1fr;gap:10px}
.chk{display:flex;gap:8px;align-items:flex-start;margin:8px 0}
.chk input{margin-top:3px}
details{margin-top:14px;border-top:1px solid var(--line);padding-top:8px}
summary{cursor:pointer;font-weight:600;color:var(--mute)}
.btns{display:flex;gap:8px;margin-top:18px;position:sticky;bottom:-24px;background:var(--panel);padding:10px 0 4px}
.btn{flex:1;padding:10px 12px;border-radius:8px;border:1px solid var(--acc);font:inherit;font-weight:600;cursor:pointer;background:#fff;color:var(--acc)}
.btn.pri{background:var(--acc);color:#fff}
.btn.pri:hover{background:var(--acc2)}
.btn:disabled{opacity:.45;cursor:not-allowed}
.kinds{display:grid;grid-template-columns:1fr 1fr 1fr;gap:6px}
.kinds button{padding:8px 6px;border:1px solid #c5ccd3;border-radius:7px;background:#fff;font:inherit;font-size:12.5px;cursor:pointer;line-height:1.25}
.kinds button.on{border-color:var(--acc);background:#eef4fb;color:var(--acc);font-weight:600}
.empty{max-width:640px;margin:40px auto;color:var(--mute)}
.empty h3{color:var(--ink);font-size:20px;margin:0 0 12px}
.empty ol{padding-left:20px}.empty li{margin:8px 0}
.card{background:#fff;border:1px solid var(--line);border-radius:10px;padding:14px 16px;margin-bottom:14px}
.status{display:flex;gap:14px;align-items:center}
.status .ic{width:38px;height:38px;border-radius:50%;display:grid;place-items:center;color:#fff;font-weight:700;font-size:20px;flex:none}
.status.ok .ic{background:var(--ok)}.status.no .ic{background:var(--warn)}
.status .big{font-size:20px;font-weight:700}
.status .sub{color:var(--mute)}
.dl{display:flex;flex-wrap:wrap;gap:8px;margin-top:12px}
.dl a{padding:6px 11px;border:1px solid #c5ccd3;border-radius:6px;text-decoration:none;color:var(--ink);background:#fff;font-size:13px}
.dl a:hover{border-color:var(--acc);color:var(--acc)}
.dl a.pri{background:var(--acc);border-color:var(--acc);color:#fff}
iframe{width:100%;height:1400px;border:1px solid var(--line);border-radius:10px;background:#e9e9e9}
canvas{width:100%;height:auto;display:block;border-radius:6px;cursor:crosshair;background:#000}
#cvbox.full{max-height:72vh;overflow:auto;border-radius:6px}#cvbox.full canvas{max-width:none;border-radius:0}
.edbar{margin:0 0 8px}
.key{font-size:12px;color:var(--mute);margin-top:8px;display:flex;flex-wrap:wrap;gap:4px 14px;align-items:center}
.key i{display:inline-block;width:16px;height:0;border-top:3px solid var(--c);vertical-align:middle;margin-right:5px}
#pinfo{min-height:20px;margin-top:6px;font-size:13px}
.stats{display:flex;gap:26px;flex-wrap:wrap;margin:4px 0 10px}
.stats div span{display:block;color:var(--mute);font-size:12px}
.stats div b{font-size:18px}
ul.warn{margin:8px 0 0;padding-left:18px;color:var(--mute);font-size:12.5px}
.trust{margin-top:12px;border-top:1px solid var(--line,#ddd);padding-top:10px}
.trust h4{margin:0 0 6px;font-size:14px}
.trust ul{list-style:none;margin:0;padding:0}.trust li{display:flex;gap:10px;padding:4px 0;font-size:13px}
.tl{flex:none;width:92px;font-weight:700;white-space:nowrap}.tl i{display:inline-block;width:10px;height:10px;border-radius:50%;margin-right:5px;background:var(--c)}
.tl.ok{--c:var(--ok);color:var(--ok)}.tl.caution{--c:var(--warn);color:var(--warn)}.tl.problem{--c:var(--bad);color:var(--bad)}
.trust .todo{color:var(--mute);font-size:12px}
#busy{position:fixed;inset:0;background:rgba(244,245,247,.82);display:none;place-items:center;z-index:9}
#busy.on{display:grid}
#busy .box{background:#fff;border:1px solid var(--line);border-radius:12px;padding:24px 30px;text-align:center;box-shadow:0 8px 30px rgba(0,0,0,.08)}
.spin{width:36px;height:36px;border:4px solid #d6e2f0;border-top-color:var(--acc);border-radius:50%;margin:0 auto 12px;animation:r 1s linear infinite}
@keyframes r{to{transform:rotate(360deg)}}
#toast{position:fixed;left:50%;bottom:22px;transform:translateX(-50%);background:#2b2f35;color:#fff;padding:10px 16px;border-radius:8px;max-width:80vw;display:none;z-index:10}
#toast.on{display:block}
.pill{display:inline-block;font-size:11px;padding:1px 7px;border-radius:9px;background:#eef0f2;color:var(--mute);margin-left:6px;vertical-align:middle}
.pxrow{display:flex;gap:8px}.pxrow input{flex:1;min-width:0}.pxrow .btn{flex:none;padding:6px 10px;font-weight:600;font-size:13px}
#sbm{position:fixed;inset:0;background:rgba(20,24,30,.55);display:none;place-items:center;z-index:8}
#sbm.on{display:grid}
#sbm .mbox{background:#fff;border-radius:12px;padding:16px 18px;width:min(1200px,94vw);max-height:94vh;display:flex;flex-direction:column;gap:10px}
#sbm h3{margin:0;font-size:17px}
#sbwrap{overflow:auto;flex:1;min-height:200px;max-height:66vh;background:#000;border-radius:6px}
#sbwrap canvas{width:auto;max-width:none;border-radius:0}
.sbrow{display:flex;flex-wrap:wrap;gap:10px 16px;align-items:center}
.sbrow input{width:110px}.sbrow select{width:auto}
.sbrow .zoom button{padding:4px 9px}
#sbres{font-weight:600}
.zb{margin-top:3px;border:1px solid #c5ccd3;background:#fff;border-radius:5px;font:inherit;font-size:12px;padding:1px 8px;cursor:pointer;color:var(--acc)}
.zt{color:var(--acc);font-weight:600}
#zm{position:fixed;inset:0;background:rgba(20,24,30,.55);display:none;place-items:center;z-index:8}
#zm.on{display:grid}
#zm .mbox{background:#fff;border-radius:12px;padding:16px 18px;width:min(1200px,94vw);max-height:94vh;display:flex;flex-direction:column;gap:10px}
#zm h3{margin:0;font-size:17px}
#zwrap{overflow:auto;flex:1;min-height:200px;max-height:68vh;background:#000;border-radius:6px;text-align:center}
#zc{width:auto;max-width:100%;max-height:66vh;border-radius:0;display:inline-block}
#zmode button.on.ex{background:#b42318}
@media (max-width:900px){main{grid-template-columns:1fr}#side{border-right:0;border-bottom:1px solid var(--line)}}
</style></head>
<body>
<header>
 <h1>PartiCert <span class="pill">__VERSION__</span></h1>
 <span class="tag" data-i="tagline">Particle size from microscope images, with a certified uncertainty</span>
 <span class="sp"></span>
 <a class="btn" style="flex:none;padding:5px 12px;text-decoration:none" href="/manual?t=__TOKEN__">Medir a mano / Manual</a>
 <div class="seg" role="group" aria-label="Language"><button id="lang-en">EN</button><button id="lang-es">ES</button></div>
 <button class="btn" style="flex:none;padding:5px 12px" id="quit" data-i="quit">Quit</button>
</header>
<main>
<section id="side">
 <h2 data-i="h_images">1 · Images</h2>
 <div class="drop" id="drop" tabindex="0" role="button">
  <div><b data-i="drop1">Drop images or folders here</b></div>
  <div data-i="drop2">or click to choose files · TIFF, JPG, PNG, DM3/DM4…</div>
 </div>
 <input type="file" id="pick" multiple accept=".tif,.tiff,.dm3,.dm4,.png,.jpg,.jpeg,.bmp,.gif,.webp,.gwy,.ibw,.spm" hidden>
 <ul id="files"></ul>
 <div class="hint" id="filehint" data-i="filehint">All images should show the same sample.</div>

 <h2 data-i="h_kind">2 · Kind of images</h2>
 <div class="kinds" id="kinds">
  <button data-k="sem" class="on" data-i="k_sem">SEM / TEM</button>
  <button data-k="hrtem" data-i="k_hrtem">High-resolution TEM</button>
  <button data-k="fluo" data-i="k_fluo">Fluorescence / light</button>
  <button data-k="afm" data-i="k_afm">AFM</button>
  <button data-k="fibres" data-i="k_fibres">Fibres</button>
 </div>
 <div class="hint" id="kindhint"></div>

 <h2 data-i="h_scale">3 · Scale and particles</h2>
 <label class="f" for="px" data-i="px">Pixel size (nm per pixel)</label>
 <div class="pxrow"><input type="number" id="px" min="0" step="any" placeholder=""><button class="btn" id="bsb" type="button" disabled data-i="sb_btn">Measure the scale bar</button></div>
 <div class="hint" id="pxhint"></div>
 <label class="f" for="pol" data-i="pol">Particles are</label>
 <select id="pol">
  <option value="auto" data-i="pol_auto">detected automatically</option>
  <option value="bright" data-i="pol_bright">brighter than the background</option>
  <option value="dark" data-i="pol_dark">darker than the background</option>
 </select>
 <div id="cpbox" hidden>
  <label class="chk"><input type="checkbox" id="cellpose"><span data-i="cp">Densely agglomerated particles (Cellpose)</span></label>
  <div class="hint" data-i="cp_hint"></div>
 </div>
 <label class="f" for="title" data-i="title">Sample name (for the certificate)</label>
 <input type="text" id="title" maxlength="200">

 <details id="adv"><summary data-i="adv">Advanced settings</summary>
  <div class="row">
   <div><label class="f" for="sigma" data-i="sigma">Smoothing (px)</label><input type="number" id="sigma" min="0" step="any" value="1"></div>
   <div><label class="f" for="minarea" data-i="minarea">Smallest object (px)</label><input type="number" id="minarea" min="1" step="1" value="20"></div>
  </div>
  <label class="f" for="edge" data-i="edge">Particle edge</label>
  <select id="edge">
   <option value="std" data-i="edge_std">50 % of the local contrast (recommended)</option>
   <option value="manual" data-i="edge_man">as in manual tracing (20 %)</option>
  </select>
  <div class="row">
   <div><label class="f" for="cal" data-i="cal">Scale uncertainty (%)</label><input type="number" id="cal" min="0" step="any" value="2"></div>
   <div><label class="f" for="crop" data-i="crop">Cut from bottom (px)</label><input type="number" id="crop" min="0" step="1" value="0"></div>
  </div>
  <div class="hint" data-i="crophint">Info bars of SEM images are found and removed automatically; use this only if one is missed.</div>
  <label class="chk"><input type="checkbox" id="split" checked><span data-i="split">Separate touching particles</span></label>
  <label class="chk"><input type="checkbox" id="seltest" checked><span data-i="seltest">Test whether some sizes are missed (spike-in test)</span></label>
  <label class="chk"><input type="checkbox" id="texture" checked><span data-i="texture">Reject background texture</span></label>
  <div class="row">
   <div><label class="f" for="boot" data-i="boot">Bootstrap replicates</label><input type="number" id="boot" min="100" step="100" value="2000"></div>
   <div><label class="f" for="seed" data-i="seed">Random seed</label><input type="number" id="seed" step="1" value="42"></div>
  </div>
 </details>

 <div class="btns">
  <button class="btn" id="bprev" data-i="preview" disabled>Preview detection</button>
  <button class="btn pri" id="brun" data-i="run" disabled>Measure</button>
 </div>
</section>

<section id="view">
 <div class="empty" id="empty">
  <h3 data-i="e_title">Measure particle sizes in three steps</h3>
  <ol>
   <li data-i="e1">Drop your images on the left: TIFF, JPG or PNG from any SEM, TEM or light microscope, or Gatan DM3/DM4.</li>
   <li data-i="e2">Check the scale. It is read from the file when the microscope stored it; otherwise press <b>Measure the scale bar</b> and draw a line along the bar in the image.</li>
   <li data-i="e3">Press <b>Preview detection</b> to see what will be measured, then <b>Measure</b> for the result with its uncertainty.</li>
  </ol>
  <p data-i="e4">Everything runs on this computer; no image leaves it.</p>
 </div>
 <div id="out"></div>
</section>
</main>
<div id="busy"><div class="box"><div class="spin"></div><div id="busymsg"></div><div class="hint" id="busyt"></div></div></div>
<div id="toast" role="status"></div>
<div id="zm" role="dialog" aria-modal="true" aria-labelledby="zh"><div class="mbox">
 <h3 id="zh" data-i="z_title">Zones to measure and to ignore</h3>
 <div class="hint" data-i="z_help">Drag a rectangle on the image. <b>Measure only here</b>: one rectangle, the rest of the image is left out (use it for one panel of a figure). <b>Ignore</b>: as many as you need (scale bars, labels, a support film); particles touching them are dropped. Click a rectangle to delete it.</div>
 <div class="sbrow"><span class="seg" id="zmode"><button data-m="crop" class="on" data-i="z_crop">Measure only here</button><button data-m="ex" class="ex" data-i="z_ex">Ignore</button></span>
  <button class="btn" id="zclr" style="flex:none;padding:5px 12px" data-i="z_clear">Clear all</button><span class="hint" id="zinfo"></span></div>
 <div id="zwrap"><canvas id="zc"></canvas></div>
 <div class="sbrow" style="justify-content:flex-end"><button class="btn" id="zno" style="flex:none" data-i="sb_cancel">Cancel</button><button class="btn pri" id="zok" style="flex:none" data-i="z_ok">Save zones</button></div>
</div></div>
<div id="sbm" role="dialog" aria-modal="true" aria-labelledby="sbh"><div class="mbox">
 <h3 id="sbh" data-i="sb_title">Scale from the scale bar</h3>
 <div class="hint" data-i="sb_help">Drag the mouse along the scale bar, from its left end to its right end. Zoom in to place the ends precisely; the line snaps to horizontal.</div>
 <div class="sbrow"><span class="seg zoom" id="sbz"><button data-z="0" class="on" data-i="sb_fit">Fit</button><button data-z="1">100 %</button><button data-z="2">200 %</button><button data-z="4">400 %</button></span>
  <label><span data-i="sb_len">The bar measures</span> <input type="number" id="sbv" min="0" step="any"></label>
  <select id="sbu"><option value="1">nm</option><option value="1000">µm</option><option value="1000000">mm</option></select>
  <span id="sbres"></span></div>
 <div id="sbwrap"><canvas id="sbc"></canvas></div>
 <div class="sbrow" style="justify-content:flex-end"><button class="btn" id="sbno" style="flex:none" data-i="sb_cancel">Cancel</button><button class="btn pri" id="sbok" style="flex:none" disabled data-i="sb_ok">Use this scale</button></div>
</div></div>
<script>
const TOKEN='__TOKEN__';const CP='__CELLPOSE__'==='1';
const T={
en:{tagline:'Particle size from microscope images, with a certified uncertainty',quit:'Quit',h_images:'1 · Images',drop1:'Drop images or folders here',drop2:'or click to choose files · TIFF, JPG, PNG, DM3/DM4, AFM…',filehint:'All images should show the same sample.',h_kind:'2 · Kind of images',k_sem:'SEM / TEM',k_hrtem:'High-resolution TEM',k_fluo:'Fluorescence / light',k_afm:'AFM',k_fibres:'Fibres',fp_note:'Blue: fibre centrelines found. Yellow: fibre pieces measured (one point per piece). Red: left out (thinner than the blur, or two fibres side by side).',fp_n:'fibre pieces measured',fk_line:'centreline',fk_meas:'measured piece',fk_out:'left out',r_nf:'{n} fibre pieces in {i} image(s) · {s} s',h_scale:'3 · Scale and particles',px:'Pixel size (nm per pixel)',pol:'Particles are',pol_auto:'detected automatically',pol_bright:'brighter than the background',pol_dark:'darker than the background',title:'Sample name (for the certificate)',adv:'Advanced settings',sigma:'Smoothing (px)',minarea:'Smallest object (px)',edge:'Particle edge',edge_std:'50 % of the local contrast (recommended)',edge_man:'as in manual tracing (20 %)',cal:'Scale uncertainty (%)',crop:'Cut from bottom (px)',crophint:'Info bars of SEM images are found and removed automatically; use this only if one is missed.',split:'Separate touching particles',seltest:'Test whether some sizes are missed (spike-in test)',texture:'Reject background texture',boot:'Bootstrap replicates',seed:'Random seed',preview:'Preview detection',run:'Measure',cp:'Densely agglomerated particles (Cellpose)',cp_hint:'For powders where most particles touch or overlap. Cellpose separates the particles and PartiCert measures them; the certificate adds the validated Cellpose terms (about 9 % median error on expert-annotated SEM, wider interval). Slower: about half a minute to a few minutes per image.',busy_cp:'Cellpose is separating the particles… (can take a few minutes per image)',
e_title:'Measure particle sizes in three steps',e1:'Drop your images on the left: TIFF, JPG or PNG from any SEM, TEM or light microscope, or Gatan DM3/DM4.',e2:'Check the scale. It is read from the file when the microscope stored it; otherwise press <b>Measure the scale bar</b> and draw a line along the bar in the image.',e3:'Press <b>Preview detection</b> to see what will be measured, then <b>Measure</b> for the result with its uncertainty.',e4:'Everything runs on this computer; no image leaves it.',
kh_sem:'Standard settings for SEM and conventional TEM.',kh_hrtem:'Stronger smoothing (about 0.8 nm) so that lattice fringes and noise are not taken as particles.',kh_fluo:'Bright objects on a dark background. Without a pixel size, sizes are in pixels.',kh_fibres:'Fibre mats and wires (electrospinning, nanowires, filaments): the diameter of each fibre piece between crossings is measured across the fibre. Fibres should be at least 6 pixels wide; particles on the fibres are not measured.',kh_afm:'Height images. Gwyddion (.gwy), Asylum (.ibw) and Bruker Nanoscope (.spm, .001) files give the scale and the particle heights by themselves; pictures (PNG, JPG, also colour maps such as jet or gold) are levelled and need the pixel size. The tip widens lateral sizes, so the report also gives the height of each particle.',
px_file:'Read from the file: {v} nm/px. Leave empty to use it, or type a value to replace it.',px_mixed:'Read from the files where available. Images without a stored scale need a value here.',px_none:'Not stored in the file: press <b>Measure the scale bar</b>, or type the pixel size if you know it.',px_fluo_none:'Not stored in the file. Leave empty to measure in pixels.',
uploading:'Loading {n}…',up_fail:'Could not load {n}: {e}',no_scale:'no scale in file',use_img:'Use this image',
busy_prev:'Detecting particles in the first image…',busy_run:'Measuring and evaluating the uncertainty…',busy_t:'{s} s · large TEM images can take a minute',
p_title:'Preview: {n}',p_of:'image {i} of {n}',p_prev:'Previous image',p_next:'Next image',p_note:'Fast check of one image (no uncertainty); go to the other images with the arrows. Point at an object to see its size; corrections are kept for each image.',p_n:'measured particles',p_mean:'mean diameter',p_px:'pixel size',p_scale:'scale from',
k_inc:'measured',k_agg:'aggregate, not separated',k_bor:'cut by the border',k_fra:'fragment',k_exc:'too small or rejected',outl:'outlines',
obj:'Object {l} ({s}): diameter {d}',r_cert:'Certified result',r_big:'mean diameter {m} ± {u} {un}',r_k:'expanded uncertainty with coverage factor k = {k} (about 95 % coverage); equivalent circular diameter',full:'full size',r_not:'Not certified',r_n:'{n} particles in {i} image(s) · {s} s',r_range:'The population mean lies between {a} and {b} nm.',tr_title:'Can I trust this result?',tr_todo:'What to do:',tl_ok:'✓ OK',tl_caution:'! Caution',tl_problem:'✗ Problem',
dl_pdf:'Certificate (PDF)',dl_html:'Report (HTML)',dl_csv:'Particles (CSV)',dl_json:'Certificate (JSON)',dl_zip:'Everything (ZIP)',need_px:'Some images have no stored scale: type the pixel size, or untick those images.',quit_done:'PartiCert has stopped. You can close this tab.',warn:'Remarks',
nopx_warn:'No pixel size: sizes will be in pixels.',sc_user:'value typed here',sc_bar:'scale bar',
ed_look:'Inspect',ed_add:'Add',ed_h_add:'Drag from the centre of a missed particle to just past its edge; PartiCert finds the exact outline.',ed_remove:'Remove',ed_cut:'Cut',ed_join:'Join',ed_undo:'Undo',ed_h_look:'Point at an object to see its size. To correct the detection, choose Add, Remove, Cut or Join.',ed_h_remove:'Click an object to leave it out (dust, a label, a wrong detection).',ed_h_cut:'Drag a line across touching particles to separate them.',ed_h_join:'Drag a line across the pieces of one particle to make it one.',ed_n:'{n} correction(s) so far; they are recorded in the certificate.',
s_btn:'Scale…',pn_btn:'Split {n} panels',pn_size:'panel {w} × {h} px',pn_busy:'Finding the panels…',pn_done:'{n} panels: each is now its own image. Untick the ones that are not the same sample, and press Scale… on each to measure its scale bar.',
z_btn:'Zones…',z_set:'zones set',z_title:'Zones to measure and to ignore',z_help:'Drag a rectangle on the image. <b>Measure only here</b>: one rectangle, the rest of the image is left out (use it for one panel of a figure). <b>Ignore</b>: as many as you need (scale bars, labels, a support film); particles touching them are dropped. Click a rectangle to delete it.',z_crop:'Measure only here',z_ex:'Ignore',z_clear:'Clear all',z_ok:'Save zones',z_info:'{c} · {n} zone(s) ignored',z_whole:'whole image',z_region:'region {w} × {h} px',
formats:'not an image PartiCert reads. Use TIFF, JPG, PNG, BMP, GIF, WebP or Gatan DM3/DM4.',
sb_btn:'Measure the scale bar',sb_title:'Scale from the scale bar',sb_help:'Drag the mouse along the scale bar, from its left end to its right end. Zoom in to place the ends precisely; the line snaps to horizontal.',sb_fit:'Fit',sb_len:'The bar measures',sb_cancel:'Cancel',sb_ok:'Use this scale',
sb_res:'{p} px → {v} nm per pixel',sb_draw:'Draw the line first.',sb_hint:'From the scale bar of {f}: {l} = {p} px → {v} nm/px (scale uncertainty set to {u} %).',sb_short:'The line is only {p} px long: zoom in and use the whole bar.'},
es:{tagline:'Tamaño de partícula en imágenes de microscopio, con incertidumbre certificada',quit:'Salir',h_images:'1 · Imágenes',drop1:'Suelta aquí imágenes o carpetas',drop2:'o haz clic para elegir archivos · TIFF, JPG, PNG, DM3/DM4, AFM…',filehint:'Todas las imágenes deben ser de la misma muestra.',h_kind:'2 · Tipo de imágenes',k_sem:'MEB / MET',k_hrtem:'MET de alta resolución',k_fluo:'Fluorescencia / luz',k_afm:'AFM',k_fibres:'Fibras',fp_note:'Azul: ejes de las fibras encontrados. Amarillo: tramos de fibra medidos (un punto por tramo). Rojo: fuera (más delgados que el desenfoque, o dos fibras juntas).',fp_n:'tramos de fibra medidos',fk_line:'eje de fibra',fk_meas:'tramo medido',fk_out:'fuera',r_nf:'{n} tramos de fibra en {i} imagen(es) · {s} s',h_scale:'3 · Escala y partículas',px:'Tamaño de píxel (nm por píxel)',pol:'Las partículas son',pol_auto:'detectadas automáticamente',pol_bright:'más claras que el fondo',pol_dark:'más oscuras que el fondo',title:'Nombre de la muestra (para el certificado)',adv:'Ajustes avanzados',sigma:'Suavizado (px)',minarea:'Objeto más pequeño (px)',edge:'Borde de la partícula',edge_std:'50 % del contraste local (recomendado)',edge_man:'como en el trazado manual (20 %)',cal:'Incertidumbre de la escala (%)',crop:'Recortar abajo (px)',crophint:'Las barras de datos de las imágenes MEB se detectan y quitan solas; usa esto solo si alguna no se detecta.',split:'Separar partículas que se tocan',seltest:'Probar si se pierden algunos tamaños (prueba de inserción)',texture:'Rechazar la textura del fondo',boot:'Réplicas bootstrap',seed:'Semilla aleatoria',preview:'Ver detección',run:'Medir',cp:'Partículas muy aglomeradas (Cellpose)',cp_hint:'Para polvos donde casi todas las partículas se tocan o se enciman. Cellpose separa las partículas y PartiCert las mide; el certificado añade los términos validados de Cellpose (error mediano de unos 9 % en MEB anotado por expertos, intervalo más ancho). Más lento: de medio minuto a unos minutos por imagen.',busy_cp:'Cellpose está separando las partículas… (puede tardar unos minutos por imagen)',
e_title:'Mide tamaños de partícula en tres pasos',e1:'Suelta tus imágenes a la izquierda: TIFF, JPG o PNG de cualquier MEB, MET o microscopio óptico, o DM3/DM4 de Gatan.',e2:'Revisa la escala. Se lee del archivo cuando el microscopio la guardó; si no, pulsa <b>Medir la barra de escala</b> y traza una línea sobre la barra de la imagen.',e3:'Pulsa <b>Ver detección</b> para ver qué se va a medir y luego <b>Medir</b> para obtener el resultado con su incertidumbre.',e4:'Todo se ejecuta en esta computadora; ninguna imagen sale de ella.',
kh_sem:'Ajustes estándar para MEB y MET convencional.',kh_hrtem:'Suavizado mayor (unos 0.8 nm) para que las franjas de red y el ruido no se tomen como partículas.',kh_fluo:'Objetos claros sobre fondo oscuro. Sin tamaño de píxel, los tamaños quedan en píxeles.',kh_fibres:'Mallas de fibras e hilos (electrohilado, nanoalambres, filamentos): se mide el diámetro de cada tramo de fibra entre cruces, de lado a lado de la fibra. Las fibras deben medir al menos 6 píxeles de ancho; las partículas sobre las fibras no se miden.',kh_afm:'Imágenes de altura. Los archivos Gwyddion (.gwy), Asylum (.ibw) y Bruker Nanoscope (.spm, .001) dan por sí solos la escala y la altura de las partículas; las imágenes (PNG, JPG, también en mapas de color como jet o dorado) se nivelan y necesitan el tamaño de píxel. La punta ensancha los tamaños laterales, por eso el informe da también la altura de cada partícula.',
px_file:'Leído del archivo: {v} nm/px. Déjalo vacío para usarlo o escribe un valor para reemplazarlo.',px_mixed:'Se lee de los archivos que lo tienen. Las imágenes sin escala guardada necesitan un valor aquí.',px_none:'El archivo no la guarda: pulsa <b>Medir la barra de escala</b> o escribe el tamaño de píxel si lo conoces.',px_fluo_none:'El archivo no la guarda. Déjalo vacío para medir en píxeles.',
uploading:'Cargando {n}…',up_fail:'No se pudo cargar {n}: {e}',no_scale:'sin escala en el archivo',use_img:'Usar esta imagen',
busy_prev:'Detectando partículas en la primera imagen…',busy_run:'Midiendo y evaluando la incertidumbre…',busy_t:'{s} s · las imágenes MET grandes pueden tardar un minuto',
p_title:'Vista previa: {n}',p_of:'imagen {i} de {n}',p_prev:'Imagen anterior',p_next:'Imagen siguiente',p_note:'Revisión rápida de una imagen (sin incertidumbre); pasa a las demás con las flechas. Apunta a un objeto para ver su tamaño; las correcciones se guardan para cada imagen.',p_n:'partículas medidas',p_mean:'diámetro medio',p_px:'tamaño de píxel',p_scale:'escala tomada de',
k_inc:'medida',k_agg:'agregado, sin separar',k_bor:'cortada por el borde',k_fra:'fragmento',k_exc:'muy pequeño o rechazado',outl:'contornos',
obj:'Objeto {l} ({s}): diámetro {d}',r_cert:'Resultado certificado',r_big:'diámetro medio {m} ± {u} {un}',r_k:'incertidumbre expandida con factor de cobertura k = {k} (cobertura de aprox. 95 %); diámetro circular equivalente',full:'tamaño real',r_not:'No certificado',r_n:'{n} partículas en {i} imagen(es) · {s} s',r_range:'La media de la población está entre {a} y {b} nm.',tr_title:'¿Es confiable este resultado?',tr_todo:'Qué hacer:',tl_ok:'✓ Bien',tl_caution:'! Cuidado',tl_problem:'✗ Problema',
dl_pdf:'Certificado (PDF)',dl_html:'Informe (HTML)',dl_csv:'Partículas (CSV)',dl_json:'Certificado (JSON)',dl_zip:'Todo (ZIP)',need_px:'Algunas imágenes no tienen escala guardada: escribe el tamaño de píxel o desmarca esas imágenes.',quit_done:'PartiCert se detuvo. Puedes cerrar esta pestaña.',warn:'Observaciones',
nopx_warn:'Sin tamaño de píxel: los tamaños quedarán en píxeles.',sc_user:'valor escrito aquí',sc_bar:'barra de escala',
 ed_look:'Ver',ed_add:'Añadir',ed_h_add:'Arrastra desde el centro de una partícula no detectada hasta un poco más allá de su borde; PartiCert encuentra el contorno exacto.',ed_remove:'Quitar',ed_cut:'Cortar',ed_join:'Unir',ed_undo:'Deshacer',ed_h_look:'Apunta a un objeto para ver su tamaño. Para corregir la detección elige Añadir, Quitar, Cortar o Unir.',ed_h_remove:'Haz clic en un objeto para dejarlo fuera (polvo, un letrero, una detección equivocada).',ed_h_cut:'Arrastra una línea entre partículas pegadas para separarlas.',ed_h_join:'Arrastra una línea sobre los trozos de una misma partícula para unirlos.',ed_n:'{n} corrección(es) hasta ahora; quedan registradas en el certificado.',
s_btn:'Escala…',pn_btn:'Separar {n} paneles',pn_size:'panel de {w} × {h} px',pn_busy:'Buscando los paneles…',pn_done:'{n} paneles: cada uno es ahora una imagen. Desmarca los que no sean la misma muestra y pulsa Escala… en cada uno para medir su barra de escala.',
z_btn:'Zonas…',z_set:'con zonas',z_title:'Zonas a medir y a ignorar',z_help:'Arrastra un rectángulo sobre la imagen. <b>Medir solo aquí</b>: un rectángulo; el resto de la imagen no se mide (útil para un panel de una figura). <b>Ignorar</b>: los que necesites (barras de escala, letreros, película de soporte); las partículas que los tocan se descartan. Haz clic en un rectángulo para borrarlo.',z_crop:'Medir solo aquí',z_ex:'Ignorar',z_clear:'Borrar todo',z_ok:'Guardar zonas',z_info:'{c} · {n} zona(s) ignorada(s)',z_whole:'imagen completa',z_region:'zona de {w} × {h} px',
 formats:'no es una imagen que PartiCert lea. Usa TIFF, JPG, PNG, BMP, GIF, WebP o DM3/DM4 de Gatan.',
 sb_btn:'Medir la barra de escala',sb_title:'Escala a partir de la barra de escala',sb_help:'Arrastra el ratón sobre la barra de escala, de su extremo izquierdo al derecho. Acerca la imagen para colocar bien los extremos; la línea se ajusta a horizontal.',sb_fit:'Ajustar',sb_len:'La barra mide',sb_cancel:'Cancelar',sb_ok:'Usar esta escala',
 sb_res:'{p} px → {v} nm por píxel',sb_draw:'Primero traza la línea.',sb_hint:'Según la barra de escala de {f}: {l} = {p} px → {v} nm/px (incertidumbre de la escala fijada en {u} %).',sb_short:'La línea mide solo {p} px: acerca la imagen y usa la barra completa.',
 err_few:'Solo se encontraron {n} partículas medibles: revisa si las partículas son claras u oscuras, el tamaño de píxel o el objeto más pequeño.',err_scale:'{f}: el archivo no guarda el tamaño de píxel; escríbelo.',err_busy:'Ya hay una medición en curso.'}};
let lang=(localStorage.getItem('pc_lang')||(navigator.language||'en').slice(0,2))==='es'?'es':'en';
const t=(k,v={})=>(T[lang][k]||T.en[k]||k).replace(/\{(\w+)\}/g,(_,x)=>v[x]??'');
const $=id=>document.getElementById(id);
const esc=s=>String(s).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]));
function applyLang(){document.documentElement.lang=lang;
 document.querySelectorAll('[data-i]').forEach(e=>{const k=e.dataset.i;if(T[lang][k]!==undefined)e.innerHTML=T[lang][k]});
 $('lang-en').classList.toggle('on',lang==='en');$('lang-es').classList.toggle('on',lang==='es');
 renderFiles();kindHint();pxHint();if(last)last.render()}
$('lang-en').onclick=()=>{lang='en';localStorage.setItem('pc_lang',lang);applyLang()};
$('lang-es').onclick=()=>{lang='es';localStorage.setItem('pc_lang',lang);applyLang()};
function trErr(m){if(lang!=='es')return m;let r;
 if(r=/only (\d+) measurable particles found/.exec(m))return t('err_few',{n:r[1]});
 if(r=/^(.*): no pixel size in metadata/.exec(m))return t('err_scale',{f:r[1].split(/[\/]/).pop()});
 if(/already running/.test(m))return t('err_busy');return m}
const scaleTxt=s=>/^user value/.test(s||'')?(sbInfo&&sbInfo.v===$('px').value?t('sc_bar'):t('sc_user')):(s||'');
function toast(m,ms=5000){const e=$('toast');e.textContent=m;e.classList.add('on');clearTimeout(e._t);e._t=setTimeout(()=>e.classList.remove('on'),ms)}

// ---- files ----
let sbInfo=null,sb=null;// scale-bar result and dialog state
const files=[];// {id,name,w,h,px,thumb,use,pending}
function renderFiles(){
 $('files').innerHTML=files.map((f,i)=>f.pending?`<li><span></span><span></span><span class="up">${esc(t('uploading',{n:f.name}))}</span><span></span></li>`:
 `<li><input type="checkbox" ${f.use?'checked':''} data-u="${i}" title="${esc(t('use_img'))}" aria-label="${esc(t('use_img'))}"><img src="data:image/png;base64,${f.thumb}" alt=""><span><div class="nm">${esc(f.name)}</div><div class="mt">${f.panel?esc(t('pn_size',{w:f.panel[0],h:f.panel[1]})):f.w+' × '+f.h+' px'} · ${ownPx(f)?(+ownPx(f)).toPrecision(4)+' nm/px'+(f.px?'':' ('+esc(t('sc_bar'))+')'):esc(t('no_scale'))}${f.region&&(f.region.exclude.length||(f.region.crop&&!f.panel))?' · <b class="zt">'+esc(t('z_set'))+'</b>':''}</div><button class="zb" data-z="${i}">${esc(t('z_btn'))}</button> <button class="zb" data-s="${i}">${esc(t('s_btn'))}</button>${(f.n_panels||1)>1&&!f.panel?` <button class="zb pn" data-p="${i}">${esc(t('pn_btn',{n:f.n_panels}))}</button>`:''}</span><button class="rm" data-r="${i}" aria-label="remove">×</button></li>`).join('');
 document.querySelectorAll('[data-z]').forEach(b=>b.onclick=()=>openZones(files[+b.dataset.z]));
 document.querySelectorAll('[data-s]').forEach(b=>b.onclick=()=>openScale(files[+b.dataset.s]));
 document.querySelectorAll('[data-p]').forEach(b=>b.onclick=()=>splitPanels(files[+b.dataset.p]));
 document.querySelectorAll('[data-u]').forEach(c=>c.onchange=()=>{files[+c.dataset.u].use=c.checked;update()});
 document.querySelectorAll('[data-r]').forEach(b=>b.onclick=async()=>{const f=files[+b.dataset.r];files.splice(+b.dataset.r,1);renderFiles();update();
  await api('/api/remove',{id:f.id})});
}
const used=()=>files.filter(f=>f.use&&!f.pending);
function update(){const n=used().length,busy=files.some(f=>f.pending);
 $('bprev').disabled=$('brun').disabled=!n||busy;pxHint();kindHint()}
async function api(path,body){const r=await fetch(path,{method:'POST',headers:{'X-PartiCert-Token':TOKEN,'Content-Type':'application/json'},body:JSON.stringify(body)});
 const j=await r.json().catch(()=>({error:r.statusText}));if(!r.ok)throw new Error(j.error||r.statusText);return j}
function upload(file){return new Promise((res,rej)=>{const x=new XMLHttpRequest();
 x.open('POST','/api/upload?name='+encodeURIComponent(file.name));x.setRequestHeader('X-PartiCert-Token',TOKEN);
 x.onload=()=>{let j={};try{j=JSON.parse(x.responseText)}catch(e){}x.status===200?res(j):rej(new Error(j.error||x.statusText))};
 x.onerror=()=>rej(new Error('network error'));x.send(file)})}
async function addFiles(list){
 const ok=[...list].filter(f=>/\.(tiff?|dm[34]|png|jpe?g|bmp|gif|webp|gwy|ibw|spm|\d{3})$/i.test(f.name));
 if(!ok.length&&list.length){toast(t('up_fail',{n:list[0].name,e:t('formats')}),8000);return}
 for(const f of ok){const ph={name:f.name,pending:true};files.push(ph);renderFiles();update();
  try{const j=await upload(f);Object.assign(ph,j,{pending:false,use:true})}
  catch(e){files.splice(files.indexOf(ph),1);toast(t('up_fail',{n:f.name,e:e.message}))}
  renderFiles();update()}
 if(files.length&&!$('title').value){const s=files[0].name.replace(/\.[^.]+$/,'');$('title').value=s}
}
async function entries(items){const out=[];
 async function walk(e){if(!e)return;if(e.isFile){out.push(await new Promise(r=>e.file(r)))}
  else if(e.isDirectory){const rd=e.createReader();let batch;do{batch=await new Promise(r=>rd.readEntries(r));for(const x of batch)await walk(x)}while(batch.length)}}
 for(const it of items){const e=it.webkitGetAsEntry&&it.webkitGetAsEntry();if(e)await walk(e);else{const f=it.getAsFile&&it.getAsFile();if(f)out.push(f)}}
 return out}
const drop=$('drop');
drop.onclick=()=>$('pick').click();drop.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();$('pick').click()}};
$('pick').onchange=e=>{addFiles(e.target.files);e.target.value=''};
['dragenter','dragover'].forEach(ev=>drop.addEventListener(ev,e=>{e.preventDefault();drop.classList.add('over')}));
['dragleave','drop'].forEach(ev=>drop.addEventListener(ev,e=>{e.preventDefault();drop.classList.remove('over')}));
drop.addEventListener('drop',async e=>{const it=e.dataTransfer.items;addFiles(it&&it.length?await entries([...it]):e.dataTransfer.files)});
document.addEventListener('dragover',e=>e.preventDefault());document.addEventListener('drop',e=>e.preventDefault());

// ---- kind presets ----
let kind='sem';
document.querySelectorAll('#kinds button').forEach(b=>b.onclick=()=>{kind=b.dataset.k;
 document.querySelectorAll('#kinds button').forEach(x=>x.classList.toggle('on',x===b));
 if(kind==='hrtem'){$('minarea').value=150}else{$('minarea').value=20;$('sigma').value=1}
 if(kind==='fluo'||kind==='afm')$('pol').value='bright';else $('pol').value='auto';
 kindHint();pxHint()});
const ownPx=f=>f.px||(f.region&&f.region.pixel_size_nm)||null;
function filePx(){const u=used();const v=u.map(ownPx).filter(x=>x);return {all:u.length&&v.length===u.length,some:v.length>0,v:v[0]}}
function hrtemSigma(){const px=+$('px').value||filePx().v;return px?Math.max(1,Math.round(0.8/px*10)/10):null}
function kindHint(){$('kindhint').textContent=t('kh_'+kind);
 if(kind==='hrtem'){const s=hrtemSigma();if(s)$('sigma').value=s}}
function pxHint(){const fp=filePx();let h;
 if(!used().length)h='';else if(fp.all){h=t('px_file',{v:(+fp.v).toPrecision(4)});$('px').placeholder=(+fp.v).toPrecision(4)}
 else if(fp.some)h=t('px_mixed');else h=kind==='fluo'?t('px_fluo_none'):t('px_none');
 if(!fp.all)$('px').placeholder='';
 if(sbInfo&&String(sbInfo.v)===$('px').value)h=sbInfo.txt;
 $('pxhint').innerHTML=h;$('bsb').disabled=!used().length}
$('px').oninput=()=>{if(kind==='hrtem')kindHint();pxHint()};

// ---- scale bar ----
$('bsb').onclick=()=>openScale(used()[0],false);
// own=true: the scale belongs to this image only (e.g. one panel of a figure)
async function openScale(f,own=true){if(!f||f.pending)return;
 let j;try{const r=await fetch('/api/image?crop=1&id='+encodeURIComponent(f.id),{headers:{'X-PartiCert-Token':TOKEN}});j=await r.json();if(!r.ok)throw new Error(j.error||r.statusText)}
 catch(e){toast(trErr(e.message));return}
 const img=new Image();img.onload=()=>{sb={f,own,img,w:j.w,h:j.h,z:0,a:null,b:null};$('sbm').classList.add('on');sbZoom(0);sbUpd();$('sbv').focus()};
 img.src='data:image/png;base64,'+j.png}
async function splitPanels(f){busy(true,t('pn_busy'));
 try{const j=await api('/api/panels',{id:f.id});const k=files.indexOf(f);
  if(j.panels.length){files.splice(k,1,...j.panels.map(e=>Object.assign(e,{use:true})));toast(t('pn_done',{n:j.panels.length}),9000)}}
 catch(e){toast(trErr(e.message))}finally{busy(false)}renderFiles();update()}
function sbZoom(z){sb.z=z;document.querySelectorAll('#sbz button').forEach(b=>b.classList.toggle('on',+b.dataset.z===z));
 const c=$('sbc'),im=sb.img;c.width=im.width;c.height=im.height;
 const box=$('sbwrap');
 if(z){c.style.width=(sb.w*z)+'px';c.style.maxWidth='none';c.style.maxHeight='none'}
 else{c.style.width='auto';c.style.maxWidth='100%';c.style.maxHeight='64vh'}
 if(z&&sb.a){box.scrollLeft=(sb.a.x/im.width)*c.clientWidth-box.clientWidth/3;box.scrollTop=(sb.a.y/im.height)*c.clientHeight-box.clientHeight/2}
 sbDraw()}
document.querySelectorAll('#sbz button').forEach(b=>b.onclick=()=>sbZoom(+b.dataset.z));
function sbDraw(){const c=$('sbc'),g=c.getContext('2d');g.drawImage(sb.img,0,0);if(!sb.a||!sb.b)return;
 const lw=Math.max(1.5,2*c.width/c.clientWidth);g.lineWidth=lw;g.strokeStyle='#ffd400';g.beginPath();g.moveTo(sb.a.x,sb.a.y);g.lineTo(sb.b.x,sb.b.y);g.stroke();
 g.lineWidth=lw;for(const p of[sb.a,sb.b]){g.beginPath();g.moveTo(p.x,p.y-8*lw);g.lineTo(p.x,p.y+8*lw);g.stroke()}}
function sbPt(e){const c=$('sbc'),r=c.getBoundingClientRect();return{x:(e.clientX-r.left)*c.width/r.width,y:(e.clientY-r.top)*c.height/r.height}}
let sbDrag=false;
$('sbc').onpointerdown=e=>{e.preventDefault();sbDrag=true;$('sbc').setPointerCapture(e.pointerId);sb.a=sbPt(e);sb.b=null;sbDraw();sbUpd()};
$('sbc').onpointermove=e=>{if(!sbDrag)return;let p=sbPt(e);if(Math.abs(p.y-sb.a.y)<0.08*Math.abs(p.x-sb.a.x))p.y=sb.a.y;sb.b=p;sbDraw();sbUpd()};
$('sbc').onpointerup=()=>{sbDrag=false;sbUpd()};
const sbLen=()=>sb&&sb.a&&sb.b?Math.hypot(sb.b.x-sb.a.x,sb.b.y-sb.a.y)*sb.w/sb.img.width:0;
function sbUpd(){const L=sbLen(),v=(+$('sbv').value)*(+$('sbu').value);let m='';
 if(L&&L<20)m=t('sb_short',{p:L.toFixed(0)});else if(L&&v>0)m=t('sb_res',{p:L.toFixed(1),v:(v/L).toPrecision(4)});else if(!L)m=t('sb_draw');
 $('sbres').textContent=m;$('sbok').disabled=!(L>=20&&v>0)}
$('sbv').oninput=sbUpd;$('sbu').onchange=sbUpd;
function sbClose(){$('sbm').classList.remove('on');sb=null}
$('sbno').onclick=sbClose;
$('sbm').onkeydown=e=>{if(e.key==='Escape')sbClose()};
$('sbok').onclick=async()=>{const L=sbLen(),v=(+$('sbv').value)*(+$('sbu').value);if(!(L>=20&&v>0))return;
 const px=+(v/L).toPrecision(4),u=Math.max(2,Math.round(1000*2/L)/10);
 const unit=$('sbu').selectedOptions[0].textContent;
 $('cal').value=String(Math.max(+$('cal').value||0,u));
 if(sb.own){const f=sb.f,rg=f.region||{};
  try{const j=await api('/api/region',{id:f.id,crop:rg.crop||null,exclude:rg.exclude||[],pixel_size_nm:px});f.region=j.region}
  catch(e){toast(trErr(e.message));return}
  sbClose();renderFiles();update();return}
 $('px').value=String(px);$('cal').value=String(Math.max(+$('cal').value||0,u));
 sbInfo={v:String(px),txt:esc(t('sb_hint',{f:sb.f.name,l:$('sbv').value+' '+unit,p:L.toFixed(1),v:px,u:Math.max(+$('cal').value,u)}))};
 sbClose();pxHint();if(kind==='hrtem')kindHint()};
// ---- zones ----
let zs=null;
async function openZones(f){if(!f||f.pending)return;
 let j;try{const r=await fetch('/api/image?id='+encodeURIComponent(f.id),{headers:{'X-PartiCert-Token':TOKEN}});j=await r.json();if(!r.ok)throw new Error(j.error||r.statusText)}
 catch(e){toast(trErr(e.message));return}
 const img=new Image();img.onload=()=>{const rg=f.region||{};
  zs={f,img,w:j.w,h:j.h,k:j.w/img.width,mode:'crop',crop:rg.crop?[...rg.crop]:null,ex:(rg.exclude||[]).map(r=>[...r]),a:null,b:null};
  const c=$('zc');c.width=img.width;c.height=img.height;$('zm').classList.add('on');zMode('crop');zDraw()};
 img.src='data:image/png;base64,'+j.png}
function zMode(m){zs.mode=m;document.querySelectorAll('#zmode button').forEach(b=>b.classList.toggle('on',b.dataset.m===m))}
document.querySelectorAll('#zmode button').forEach(b=>b.onclick=()=>zMode(b.dataset.m));
function zDraw(){const c=$('zc'),g=c.getContext('2d'),k=zs.k,lw=Math.max(2,2*c.width/(c.clientWidth||c.width));
 g.drawImage(zs.img,0,0);
 if(zs.crop){const [x0,y0,x1,y1]=zs.crop.map(v=>v/k);g.fillStyle='rgba(0,0,0,.55)';
  g.fillRect(0,0,c.width,y0);g.fillRect(0,y1,c.width,c.height-y1);g.fillRect(0,y0,x0,y1-y0);g.fillRect(x1,y0,c.width-x1,y1-y0);
  g.strokeStyle='#4ea1ff';g.lineWidth=lw;g.strokeRect(x0,y0,x1-x0,y1-y0)}
 for(const r of zs.ex){const [x0,y0,x1,y1]=r.map(v=>v/k);g.fillStyle='rgba(220,40,40,.35)';g.fillRect(x0,y0,x1-x0,y1-y0);g.strokeStyle='#ff4d4d';g.lineWidth=lw;g.strokeRect(x0,y0,x1-x0,y1-y0)}
 if(zs.a&&zs.b){g.setLineDash([6,4]);g.strokeStyle=zs.mode==='crop'?'#4ea1ff':'#ff4d4d';g.lineWidth=lw;g.strokeRect(zs.a.x,zs.a.y,zs.b.x-zs.a.x,zs.b.y-zs.a.y);g.setLineDash([])}
 const c0=zs.crop?t('z_region',{w:zs.crop[2]-zs.crop[0],h:zs.crop[3]-zs.crop[1]}):t('z_whole');
 $('zinfo').textContent=t('z_info',{c:c0,n:zs.ex.length})}
function zPt(e){const c=$('zc'),r=c.getBoundingClientRect();return{x:Math.max(0,Math.min(c.width,(e.clientX-r.left)*c.width/r.width)),y:Math.max(0,Math.min(c.height,(e.clientY-r.top)*c.height/r.height))}}
$('zc').onpointerdown=e=>{e.preventDefault();$('zc').setPointerCapture(e.pointerId);zs.a=zPt(e);zs.b=null};
$('zc').onpointermove=e=>{if(!zs||!zs.a)return;zs.b=zPt(e);zDraw()};
$('zc').onpointerup=e=>{if(!zs.a)return;const a=zs.a,b=zPt(e),k=zs.k;zs.a=zs.b=null;
 const r=[Math.min(a.x,b.x),Math.min(a.y,b.y),Math.max(a.x,b.x),Math.max(a.y,b.y)].map(v=>Math.round(v*k));
 if(r[2]-r[0]<4&&r[3]-r[1]<4){// a click: delete the rectangle under it (ignored zones first)
  const x=a.x*k,y=a.y*k,inR=q=>q&&x>=q[0]&&x<=q[2]&&y>=q[1]&&y<=q[3];
  const i=zs.ex.findIndex(inR);if(i>=0)zs.ex.splice(i,1);else if(inR(zs.crop))zs.crop=null;zDraw();return}
 if(zs.mode==='crop')zs.crop=r;else zs.ex.push(r);zDraw()};
$('zclr').onclick=()=>{zs.crop=null;zs.ex=[];zDraw()};
function zClose(){$('zm').classList.remove('on');zs=null}
$('zno').onclick=zClose;$('zm').onkeydown=e=>{if(e.key==='Escape')zClose()};
$('zok').onclick=async()=>{const f=zs.f;try{const j=await api('/api/region',{id:f.id,crop:zs.crop,exclude:zs.ex});f.region=j.region}
 catch(e){toast(trErr(e.message));return}zClose();renderFiles()};

// Tell the app the page is still open (the standalone app stops a few
// minutes after its last page is closed).
setInterval(()=>api('/api/ping',{}).catch(()=>{}),20000);

function params(){const p={polarity:$('pol').value,sigma:+$('sigma').value,min_area_px:+$('minarea').value,
 cal_rel_u:(+$('cal').value)/100,crop_bottom:+$('crop').value||0,split_touching:$('split').checked,
 selection_test:$('seltest').checked,texture_filter:$('texture').checked,bootstrap:+$('boot').value||2000,seed:+$('seed').value||42};
 if(kind==='afm')p.afm=true;
 if(kind==='fibres'){p.fibres=true;p.selection_test=false}
 const px=+$('px').value;const fp=filePx();
 if(px>0)p.pixel_size_nm=px;else if(!fp.all)p.pixel_size_nm=1;
 if($('edge').value==='manual'){p.edge_level=0.2;p.edge_level_u=0.1}
 if(CP&&$('cellpose').checked)p.segmenter='cellpose';
 return p}

// ---- busy ----
let tick=null;
function busy(on,msg){$('busy').classList.toggle('on',on);if(!on){clearInterval(tick);return}
 $('busymsg').textContent=msg;const t0=Date.now();const f=()=>$('busyt').textContent=t('busy_t',{s:Math.round((Date.now()-t0)/1000)});f();tick=setInterval(f,1000)}

// ---- preview ----
const COL={included:'--inc',aggregate:'--agg',border:'--bor',fragment:'--fra',excluded:'--exc'};
const KEYN={included:'k_inc',aggregate:'k_agg',border:'k_bor',fragment:'k_fra',excluded:'k_exc'};
const css=n=>getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const rgb=c=>{const m=c.match(/[0-9a-f]{2}/gi);return m.map(x=>parseInt(x,16))};
async function decode(b64){const r=await fetch('data:image/png;base64,'+b64);const bm=await createImageBitmap(await r.blob(),{colorSpaceConversion:'none',premultiplyAlpha:'none'});
 const c=document.createElement('canvas');c.width=bm.width;c.height=bm.height;const x=c.getContext('2d');x.drawImage(bm,0,0);return x.getImageData(0,0,bm.width,bm.height)}
let last=null;
const unit=()=>{const fp=filePx();return (+$('px').value>0||fp.all)?'nm':'px'};
// ---- manual corrections (on the preview) ----
let edMode='look';
const edOf=f=>{const r=f.region||{};return{add:r.add||[],remove:r.remove||[],cut:r.cut||[],join:r.join||[]}};
const edN=e=>e.add.length+e.remove.length+e.cut.length+e.join.length;
async function edSave(f,ed){try{const j=await api('/api/region',{id:f.id,...ed});f.region=j.region}
 catch(e){toast(trErr(e.message));return}renderFiles();go(true)}
async function showPreview(j,f){const name=f.name,off=j.off||[0,0];
 if(j.fibres){const u=unit();last={render(){
  $('out').innerHTML=`<div class="card"><h3 style="margin:0 0 4px">${esc(t('p_title',{n:name}))}</h3><div class="hint" style="margin-bottom:10px">${esc(t('fp_note'))}</div>
  <div class="stats"><div><span>${esc(t('fp_n'))}</span><b>${j.n||0}</b></div><div><span>${esc(t('p_mean'))}</span><b>${j.mean!=null?(+j.mean).toFixed(1)+' '+u:'–'}</b></div>
  <div><span>${esc(t('p_px'))}</span><b>${j.px?(+j.px).toPrecision(4)+' nm':'–'}</b></div><div><span>${esc(t('p_scale'))}</span><b style="font-size:14px">${esc(scaleTxt(j.scale))}</b></div></div>
  <img alt="" src="data:image/png;base64,${j.img}" style="width:100%;display:block;border:1px solid #ccc">
  <div class="key"><span><i style="--c:#4682ff"></i>${esc(t('fk_line'))}</span><span><i style="--c:#ffcc00"></i>${esc(t('fk_meas'))}</span><span><i style="--c:#ff4040"></i>${esc(t('fk_out'))}</span></div>
  ${j.warnings&&j.warnings.length?`<ul class="warn">${j.warnings.map(w=>`<li>${esc(w)}</li>`).join('')}</ul>`:''}</div>`}};
  $('empty').style.display='none';last.render();return}
 const g=await decode(j.img),L0=await decode(j.lab),L=new Uint16Array(j.w*j.h);
 for(let k=0;k<L.length;k++)L[k]=L0.data[4*k]|(L0.data[4*k+1]<<8);
 const u=unit();
 last={render(){
  const n=Object.values(j.parts).filter(p=>p.s==='included').length;
  const us=used(),ui=us.findIndex(x=>x.id===f.id);
  const nav=us.length>1?`<span class="pvnav" style="float:right;font-size:13px;font-weight:400"><button class="btn" id="pvp" style="padding:2px 10px" title="${esc(t('p_prev'))}" aria-label="${esc(t('p_prev'))}">◀</button> ${esc(t('p_of',{i:ui+1,n:us.length}))} <button class="btn" id="pvn" style="padding:2px 10px" title="${esc(t('p_next'))}" aria-label="${esc(t('p_next'))}">▶</button></span>`:'';
  $('out').innerHTML=`<div class="card"><h3 style="margin:0 0 4px">${nav}${esc(t('p_title',{n:name}))}</h3><div class="hint" style="margin-bottom:10px">${esc(t('p_note'))}</div>
  <div class="stats"><div><span>${esc(t('p_n'))}</span><b>${n}</b></div><div><span>${esc(t('p_mean'))}</span><b>${j.mean!=null?(+j.mean).toFixed(1)+' '+u:'–'}</b></div>
  <div><span>${esc(t('p_px'))}</span><b>${j.px?(+j.px).toPrecision(4)+' nm':'–'}</b></div><div><span>${esc(t('p_scale'))}</span><b style="font-size:14px">${esc(scaleTxt(j.scale))}</b></div></div>
  <div class="sbrow edbar"><span class="seg" id="edm">${['look','add','remove','cut','join'].map(m=>`<button data-m="${m}" class="${m===edMode?'on':''}">${esc(t('ed_'+m))}</button>`).join('')}</span>
   <button class="btn" id="edundo" style="flex:none;padding:4px 12px" ${edN(edOf(f))?'':'disabled'}>${esc(t('ed_undo'))}</button>
   <span class="hint" id="edinfo">${esc(t('ed_h_'+edMode))}${(()=>{const n=edN(edOf(f));return n?' '+esc(t('ed_n',{n})):''})()}</span></div>
  <div id="cvbox"><canvas id="cv"></canvas></div><div class="key">${Object.keys(COL).map(s=>`<span><i style="--c:var(${COL[s]})"></i>${esc(t(KEYN[s]))}</span>`).join('')}<label><input type="checkbox" id="ov" checked> ${esc(t('outl'))}</label><label><input type="checkbox" id="full"> ${esc(t('full'))}</label></div>
  <div id="pinfo">&nbsp;</div>${j.warnings&&j.warnings.length?`<ul class="warn">${j.warnings.map(w=>`<li>${esc(w)}</li>`).join('')}</ul>`:''}</div>`;
  const cv=$('cv'),ctx=cv.getContext('2d');cv.width=j.w;cv.height=j.h;let hov=0;
  const C={};for(const s in COL)C[s]=rgb(css(COL[s]));
  // Outline pixels (label of the object they belong to), thickened so
  // that they stay visible when the image is shown smaller than its size.
  let E=null,Ew=0;
  function edges(){const W=j.w,H=j.h,th=Math.max(1,Math.round(W/Math.max(200,cv.clientWidth)));
   if(E&&Ew===th)return;Ew=th;E=new Uint16Array(W*H);
   for(let y=0;y<H;y++)for(let x=0;x<W;x++){const k=y*W+x,l=L[k];if(!l)continue;
    if(x===0||y===0||x===W-1||y===H-1||L[k-1]!==l||L[k+1]!==l||L[k-W]!==l||L[k+W]!==l)E[k]=l}
   for(let it=1;it<th;it++){const P=E.slice();for(let y=0;y<H;y++)for(let x=0;x<W;x++){const k=y*W+x;if(P[k]||L[k]===0)continue;const l=L[k];
    if((x>0&&P[k-1]===l)||(x<W-1&&P[k+1]===l)||(y>0&&P[k-W]===l)||(y<H-1&&P[k+W]===l))E[k]=l}}}
  function draw(){const img=new ImageData(j.w,j.h),d=img.data,W=j.w,H=j.h,ov=$('ov').checked;
   for(let k=0;k<W*H;k++){const q=4*k;d[q]=d[q+1]=d[q+2]=g.data[q];d[q+3]=255}
   if(ov){edges();for(let k=0;k<W*H;k++){const l=L[k];if(!l)continue;const p=j.parts[l],c=C[p?p.s:'excluded'],q=4*k;
    if(E[k]){d[q]=c[0];d[q+1]=c[1];d[q+2]=c[2]}else if(l===hov){d[q]=(d[q]+c[0])/2;d[q+1]=(d[q+1]+c[1])/2;d[q+2]=(d[q+2]+c[2])/2}}}
   ctx.putImageData(img,0,0);
   // The corrections already made, and the line being drawn.
   const e=edOf(f),lw=Math.max(1.5,2*j.w/Math.max(200,cv.clientWidth));ctx.lineWidth=lw;
   const seg=(s,c,dash)=>{ctx.setLineDash(dash?[3*lw,2*lw]:[]);ctx.strokeStyle=c;ctx.beginPath();ctx.moveTo(s[0]-off[0],s[1]-off[1]);ctx.lineTo(s[2]-off[0],s[3]-off[1]);ctx.stroke()};
   e.cut.forEach(s=>seg(s,'#ff3b30',true));e.join.forEach(s=>seg(s,'#34c759',false));
   const r=4*lw;e.remove.forEach(([x,y])=>{x-=off[0];y-=off[1];seg([x-r+off[0],y-r+off[1],x+r+off[0],y+r+off[1]],'#ff3b30');seg([x-r+off[0],y+r+off[1],x+r+off[0],y-r+off[1]],'#ff3b30')});
   const circ=([x,y,r],c,dash)=>{ctx.setLineDash(dash?[3*lw,2*lw]:[]);ctx.strokeStyle=c;ctx.beginPath();ctx.arc(x-off[0],y-off[1],r,0,2*Math.PI);ctx.stroke()};
   e.add.forEach(a=>circ(a,'#00c7ff',true));
   if(drag&&drag.b&&edMode==='add')circ([drag.a[0]+off[0],drag.a[1]+off[1],Math.hypot(drag.b[0]-drag.a[0],drag.b[1]-drag.a[1])],'#00c7ff',false);
   else if(drag&&drag.b)seg([drag.a[0]+off[0],drag.a[1]+off[1],drag.b[0]+off[0],drag.b[1]+off[1]],edMode==='join'?'#34c759':'#ff3b30',edMode==='cut');
   ctx.setLineDash([])}
  let drag=null;
  const pt=ev=>{const r=cv.getBoundingClientRect();return[(ev.clientX-r.left)*j.w/r.width,(ev.clientY-r.top)*j.h/r.height]};
  cv.style.cursor=edMode==='look'?'':'crosshair';
  if(us.length>1){const mv=d=>{pvIdx=((ui<0?0:ui)+d+us.length)%us.length;go(true)};$('pvp').onclick=()=>mv(-1);$('pvn').onclick=()=>mv(1)}
  document.querySelectorAll('#edm button').forEach(b=>b.onclick=()=>{edMode=b.dataset.m;last.render()});
  $('edundo').onclick=()=>{const e=edOf(f),h=f.edHist||[];let k=h.pop();
   if(!k||!e[k].length)k=['join','cut','remove','add'].find(q=>e[q].length);if(!k)return;e[k]=e[k].slice(0,-1);edSave(f,e)};
  cv.onpointerdown=ev=>{if(edMode==='look')return;ev.preventDefault();cv.setPointerCapture(ev.pointerId);drag={a:pt(ev),b:null}};
  cv.onpointerup=ev=>{if(!drag)return;const a=drag.a,b=pt(ev);drag=null;const e=edOf(f),R=v=>Math.round(v*10)/10;
   if(edMode==='remove')e.remove=[...e.remove,[R(a[0]+off[0]),R(a[1]+off[1])]];
   else if(edMode==='add'){const r=Math.hypot(b[0]-a[0],b[1]-a[1]);if(r<2){draw();return}
    e.add=[...e.add,[R(a[0]+off[0]),R(a[1]+off[1]),R(r)]]}
   else{if(Math.hypot(b[0]-a[0],b[1]-a[1])<3){draw();return}
    e[edMode]=[...e[edMode],[R(a[0]+off[0]),R(a[1]+off[1]),R(b[0]+off[0]),R(b[1]+off[1])]]}
   (f.edHist=f.edHist||[]).push(edMode);edSave(f,e)};
  new ResizeObserver(()=>{const th=Math.max(1,Math.round(j.w/Math.max(200,cv.clientWidth)));if(th!==Ew)draw()}).observe(cv);
  cv.onmousemove=e=>{if(drag){drag.b=pt(e);draw();return}const r=cv.getBoundingClientRect(),x=Math.floor((e.clientX-r.left)*j.w/r.width),y=Math.floor((e.clientY-r.top)*j.h/r.height);
   const l=(x>=0&&y>=0&&x<j.w&&y<j.h)?L[y*j.w+x]:0;if(l===hov)return;hov=l;draw();const p=j.parts[l];
   $('pinfo').textContent=l?(p?t('obj',{l,s:t(KEYN[p.s]),d:(+p.ecd).toFixed(1)+' '+u}):t('obj',{l,s:t('k_exc'),d:'–'})):' '};
  cv.onmouseleave=()=>{hov=0;draw()};$('ov').onchange=draw;
  $('full').onchange=()=>{const f=$('full').checked;$('cvbox').classList.toggle('full',f);cv.style.width=f?j.w+'px':'';draw()};draw()}};
 $('empty').style.display='none';last.render()}

// ---- full result ----
function showResult(j){const q='?t='+encodeURIComponent(TOKEN),b=`/run/${j.run}/`;
 const rm=/^NOT CERTIFIED \(([^)]+)\)/.exec(j.statement||'');
 last={render(){
  $('out').innerHTML=`<div class="card"><div class="status ${j.certified?'ok':'no'}"><div class="ic">${j.certified?'✓':'!'}</div><div>
   <div class="sub">${esc(j.certified?t('r_cert'):t('r_not')+(rm?' — '+rm[1]:''))}</div>
   <div class="big">${j.certified?esc(t('r_big',{m:(+j.mean).toFixed(1),u:(+j.U).toFixed(1),un:unit()})):esc(j.statement.replace(/^NOT CERTIFIED \([^)]+\):?\s*/,''))}</div>
   ${j.certified?`<div class="sub">${esc(t('r_k',{k:(+j.k).toFixed(2)}))}</div>`:''}
   <div class="sub">${esc(t(j.fibres?'r_nf':'r_n',{n:j.n,i:used().length,s:j.seconds}))}</div>
   </div></div>
   ${j.trust?`<div class="trust"><h4>${esc(t('tr_title'))} <span class="tl ${j.trust.overall}" style="width:auto"><i></i>${esc(t('tl_'+j.trust.overall))}</span> ${esc(j.trust.headline[lang])}</h4><ul>${j.trust.items.map(i=>`<li><span class="tl ${i.level}"><i></i>${esc(t('tl_'+i.level))}</span><span><b>${esc(i.q[lang])}</b> ${esc(i.a[lang])}${i.todo?`<div class="todo">${esc(t('tr_todo'))} ${esc(i.todo[lang])}</div>`:''}</span></li>`).join('')}</ul></div>`:''}
   <div class="dl"><a class="pri" href="${b}certificate.pdf${q}">${esc(t('dl_pdf'))}</a><a href="${b}report.html${q}" target="_blank" rel="noopener">${esc(t('dl_html'))}</a>
   <a href="${b}${j.fibres?'fibres':'particles'}.csv${q}">${esc(t('dl_csv'))}</a><a href="${b}certificate.json${q}">${esc(t('dl_json'))}</a><a href="${b}results.zip${q}">${esc(t('dl_zip'))}</a></div></div>
   <iframe src="${b}report.html${q}" title="report"></iframe>`}};
 $('empty').style.display='none';last.render()}

// The image shown in the preview (corrections can be made on every image).
let pvIdx=0;
async function go(preview){const u=used();if(!u.length)return;
 if(pvIdx>=u.length)pvIdx=0;const pf=u[pvIdx];
 const fp=filePx(),pxv=+$('px').value>0;
 if(!pxv&&fp.some&&!fp.all){toast(t('need_px'),8000);$('px').focus();return}
 const p=params();if(!pxv&&!fp.all&&kind!=='fluo')toast(t('nopx_warn'));
 busy(true,p.segmenter==='cellpose'?t('busy_cp'):preview?t('busy_prev'):t('busy_run'));
 try{const j=await api('/api/run',{ids:preview?[pf.id]:u.map(f=>f.id),params:p,preview,title:$('title').value});
  if(preview)await showPreview(j,pf);else showResult(j)}
 catch(e){toast(trErr(e.message),9000)}finally{busy(false)}}
$('bprev').onclick=()=>go(true);$('brun').onclick=()=>go(false);
$('quit').onclick=async()=>{try{await api('/api/quit',{})}catch(e){}document.body.innerHTML=`<div class="empty"><h3>${esc(t('quit_done'))}</h3></div>`};
$('cpbox').hidden=!CP;
applyLang();update();
fetch('/api/files',{headers:{'X-PartiCert-Token':TOKEN}}).then(r=>r.json()).then(l=>{
 for(const f of l)if(!files.some(x=>x.id===f.id))files.push({...f,use:true});
 if(files.length&&!$('title').value)$('title').value=files[0].name.replace(/\.[^.]+$/,'');renderFiles();update()}).catch(()=>{});
</script>
</body></html>
"""
