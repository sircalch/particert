"""Page of the app's manual mode: lines snapped to the edge, or areas by one click."""

PAGE = r"""<!doctype html>
<html lang="es"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>PartiCert · Medir a mano</title>
<style>
:root{--bg:#f6f7f9;--card:#fff;--ink:#1c2430;--mut:#5b6675;--line:#d8dde5;--acc:#1f5fbf}
@media (prefers-color-scheme:dark){:root{--bg:#14171c;--card:#1d2128;--ink:#e8ebf0;--mut:#98a2b3;--line:#333a45;--acc:#6ea8ff}}
body{margin:0;font:14px system-ui,sans-serif;background:var(--bg);color:var(--ink)}
header{display:flex;gap:12px;align-items:center;padding:10px 16px;border-bottom:1px solid var(--line);flex-wrap:wrap}
h1{font-size:18px;margin:0}a{color:var(--acc)}
main{display:grid;grid-template-columns:300px minmax(0,1fr);gap:12px;padding:12px}
@media (max-width:800px){main{grid-template-columns:1fr}}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:12px}
label{display:block;margin:8px 0 2px;color:var(--mut)}
input,select,button{font:inherit;color:inherit;background:var(--card);border:1px solid var(--line);border-radius:6px;padding:6px 8px}
input[type=number],select{width:100%;box-sizing:border-box}
button{cursor:pointer}button.pri{background:var(--acc);color:#fff;border-color:var(--acc)}
#wrap{overflow:auto;max-height:80vh}canvas{cursor:crosshair;touch-action:none;display:block;max-width:100%;height:auto}
#res{margin-top:10px;font-weight:600}table{border-collapse:collapse;width:100%}td{border-bottom:1px solid var(--line);padding:2px 6px}
ul{padding-left:18px;color:#b06a00}
</style></head><body>
<header><h1>Medir a mano</h1><span style="color:var(--mut)" id="help"></span>
<span style="flex:1"></span><a id="back" href="/?t=__TOKEN__">← Volver</a></header>
<main>
<div class="card">
 <div id="scalebox" style="border:2px solid var(--line);border-radius:8px;padding:8px;margin-bottom:6px">
  <b>1. Escala</b><div id="scstate" style="margin:4px 0"></div>
  <div style="display:flex;gap:6px"><input type="number" id="calv" step="any" min="0" placeholder="La barra vale… ej. 100"><select id="calu" style="width:80px"><option value="1">nm</option><option value="1000">µm</option><option value="1000000">mm</option></select></div>
  <p style="margin:6px 0 0"><button id="mark" class="pri">Marcar la barra en la imagen</button></p>
  <details style="margin-top:6px"><summary style="color:var(--mut);cursor:pointer">Ya sé los nm por píxel</summary><input type="number" id="px" step="any" min="0" style="margin-top:4px"></details>
 </div>
 <b>2. Medir</b>
 <label>Qué medir</label><select id="tool"><option value="lines">Línea: ancho, espesor, distancia</option><option value="areas">Área: un clic dentro del objeto</option><option value="threshold">Umbral: analiza todas las partículas (como ImageJ)</option><option value="points">Puntos: los pongo yo (radio, ángulo, área…)</option></select>
 <div id="thopts" hidden><label>Los objetos son</label><select id="side"><option value="auto">Automático</option><option value="bright">Claros sobre fondo oscuro</option><option value="dark">Oscuros sobre fondo claro</option></select>
 <label>Umbral (0–255): <b id="lvv">automático</b></label><input type="range" id="level" min="0" max="255" step="1" value="128" style="width:100%"><button id="lva" type="button">Automático (Otsu)</button>
 <label>Área mínima (px²)</label><input type="number" id="amin" min="4" value="20">
 <label>Área máxima (px², vacío = sin límite)</label><input type="number" id="amax" min="0">
 <label>Circularidad mínima (0 a 1)</label><input type="number" id="circ" min="0" max="1" step="0.05" value="0">
 <label><input type="checkbox" id="exed" checked> Excluir los que tocan el borde</label>
 <label><input type="checkbox" id="fillh" checked> Rellenar huecos</label>
 <label><input type="checkbox" id="wsh"> Separar los que se tocan (watershed)</label></div>
 <div id="areaopts"><label><input type="checkbox" id="gr"> Granos en contacto, sin fondo (cerámicas, películas, metales). Revisa cada contorno</label><label id="cpl" hidden><input type="checkbox" id="cp" checked> Separar partículas juntas (Cellpose; tarda la primera vez). Desmárcalo si son estrellas, dendritas o amorfas</label><label>Forma</label><select id="shape"><option value="auto">Automática</option><option value="round">Redondeada (imagen granulada o con fondo)</option><option value="any">Cualquiera (fondo liso)</option></select></div>
 <div id="edgeopts"> <label>Dónde termina el objeto (en SEM con borde brillante suele convenir el exterior)</label><select id="edge"><option value="0.5">Borde a media altura (estándar)</option><option value="0.2">Borde exterior (incluye el halo claro u oscuro)</option></select></div>
 <div id="ptopts"><label>Qué calcular</label><select id="kind"><option value="distance">Distancia (2 puntos)</option><option value="circle">Radio y diámetro (3 o más puntos del borde)</option><option value="angle">Ángulo (3 puntos, el vértice en medio)</option><option value="path">Longitud siguiendo una curva (2 o más)</option><option value="polygon">Área y perímetro (3 o más)</option><option value="freehand">Mano alzada: dibuja el contorno arrastrando</option><option value="oval">Óvalo: arrastra de una esquina a la otra</option><option value="ellipse">Elipse inclinada: 2 extremos del eje y 1 punto del lado</option></select>
 <label>Precisión de cada punto (píxeles)</label><input type="number" id="pu" step="0.1" min="0.1" value="1">
 <p><button id="finish" class="pri">Terminar medida</button></p>
</div>
 <label>Imagen</label><select id="img"></select>
 <input type="file" id="pick" accept=".tif,.tiff,.dm3,.dm4,.png,.jpg,.jpeg,.bmp,.gif,.webp" style="margin-top:6px;width:100%">
 <div id="lineopts"><label><input type="checkbox" id="across" checked> Es un ancho, diámetro o espesor (enderezar la línea)</label>
 <label><input type="checkbox" id="snap" checked> Ajustar los extremos al borde</label></div>
 <p><button id="run" class="pri">Calcular</button> <button id="undo">Deshacer</button> <button id="clear">Borrar todo</button></p>
 <div id="count" style="color:var(--mut)"></div>
 <div id="res"></div><div id="ptres"></div><ul id="warn"></ul><div id="dl"></div>
</div>
<div class="card" style="position:relative"><div id="wrap"><canvas id="cv"></canvas></div><canvas id="loupe" width="168" height="168" hidden style="position:absolute;top:20px;right:20px;border:2px solid var(--acc);border-radius:8px;pointer-events:none;background:#000"></canvas></div>
</main>
<script>
const ES={'grain':'grano','sphere / disc':'esfera / disco','cube / square':'cubo / cuadrado','rectangle':'rectángulo','rod':'barra (rod)','star or branched':'estrella o ramificada','irregular / amorphous':'irregular / amorfa','elongated, irregular':'alargada irregular','triangle':'triángulo','hexagon or faceted':'hexágono o facetada','ellipse / oval':'elipse / óvalo','too small to tell (under 10 px)':'muy pequeña para saberlo (<10 px)'};
const TOKEN='__TOKEN__',$=id=>document.getElementById(id);
let timer=null,turn=0,busy=false,again=false,done=0,out=[],files=[],img=null,scale=1,lines=[],fitted=[],drag=null;
const thr=()=>$('tool').value==='threshold',areas=()=>$('tool').value==='areas'||thr(),pointing=()=>$('tool').value==='points';
let cur=[],meas=[],held=null,calrel=null,source=null,mark=null,marking=false,filepx=null;
const NEED={distance:[2,2],circle:[3,0],angle:[3,3],path:[2,0],polygon:[3,0],oval:[2,2],ellipse:[3,3],freehand:[3,0]};
let level=null,stroke=false;
const NAMES={length:'longitud',radius:'radio',diameter:'diámetro',angle:'ángulo',area:'área',perimeter:'perímetro',width:'ancho',height:'alto','major axis':'eje mayor','minor axis':'eje menor','equivalent diameter':'diámetro equivalente'};
// ---- step 1: the scale, shared by every way of measuring ----
const unit=()=>$('calu').selectedOptions[0].text;
function state(){const px=+$('px').value,el=$('scstate');let t,ok=false;
  if(marking)t='Arrastra sobre la barra o la regla, de un extremo al otro.';
  else if(mark&&!(+$('calv').value>0))t=`La barra mide ${mark.n.toFixed(1)} px. Escribe cuánto vale.`;
  else if(!(px>0))t='⚠ Sin escala. Escribe cuánto vale la barra y márcala.';
  else{ok=true;t=`✓ 1 px = ${px} nm`+(source==='file'?' (leída del archivo)':source==='bar'?` (${mark.n.toFixed(1)} px = ${$('calv').value} ${unit()}, ±${(200*calrel).toFixed(1)} %)`:' (escrita por ti)');
    const notes=[];if(mark&&source==='bar'){if(mark.n<100)notes.push('La barra mide pocos píxeles: la escala es poco precisa.');if(mark.tilt>3)notes.push(`La línea está inclinada ${mark.tilt.toFixed(0)}°: revisa que siga la barra.`)}
    if(filepx&&Math.abs(px/filepx-1)>.05)notes.push(`El archivo dice ${+filepx.toPrecision(5)} nm por píxel, distinto de tu escala.`);
    if(notes.length){ok=false;t+=' ⚠ '+notes.join(' ')}}
  el.textContent=t;$('scalebox').style.borderColor=ok?'#2e9e5b':'#d08a00';$('mark').textContent=marking?'Cancelar':mark?'Volver a marcar la barra':'Marcar la barra en la imagen'}
// Whatever was already measured follows a change of scale.
let pending=null;
function rescale(){state();draw();clearTimeout(pending);pending=setTimeout(async()=>{
  if(pointing()){if(!(+$('px').value>0))return;for(let i=0;i<meas.length;i++)meas[i]=await calc(meas[i].kind,meas[i].points);table();draw()}
  else if((lines.length||thr())&&+$('px').value>0)run()},400)}
function fromBar(){const v=+$('calv').value*+$('calu').value;if(!mark){state();return}
  if(!(v>0)){$('px').value='';source=null;state();draw();return}
  $('px').value=+(v/mark.n).toPrecision(5);source='bar';
  // calibration of the microscope (2 %) and placing of the two ends
  calrel=Math.hypot(.02,Math.SQRT2*mark.end/mark.n);rescale()}
// Ends of a solid bar are found to the pixel; on a ruler of ticks the drawn ends are kept.
async function marked(a,b){const n=Math.hypot(b[0]-a[0],b[1]-a[1]);marking=false;if(n<5){state();draw();return}
  const tilt=Math.atan2(Math.abs(b[1]-a[1]),Math.abs(b[0]-a[0]))*180/Math.PI;mark={a,b,n,tilt,end:1};
  if(tilt<8)try{const s=await api('/api/scalebar',{method:'POST',body:JSON.stringify({id:$('img').value,line:[...a,...b]})});
    if(Math.abs(s.length_px/n-1)<.08)mark={a:[s.x0,s.y+.5],b:[s.x1+1,s.y+.5],n:s.length_px,tilt:0,end:.5}}catch(e){}
  fromBar();draw()}
function reset(){clearTimeout(timer);turn++;again=false;done=0;out=[];cur=[];meas=[];held=null;marking=false;$('ptres').innerHTML='';lines=[];fitted=[];$('res').textContent='';$('warn').innerHTML='';$('dl').innerHTML=''}
function help(){$('help').textContent=areas()?'Haz un clic dentro de cada objeto; PartiCert lo delinea solo. Si varios se tocan, haz clic en cada uno para separarlos.':'Traza cada línea de borde a borde de lo que quieres medir; PartiCert afina los extremos. Si la línea queda roja, no encontró un borde que coincida: quita «Ajustar los extremos» para usar tus puntos.';$('lineopts').hidden=areas()||pointing();$('ptopts').hidden=!pointing();$('run').hidden=pointing();$('areaopts').hidden=$('tool').value!=='areas';$('edgeopts').hidden=thr()||pointing();$('edge').disabled=areas()&&$('gr').checked;$('thopts').hidden=!thr();
 if(thr())$('help').textContent='Mueve el umbral hasta que los contornos sigan a las partículas; se miden todas. Pasa la escala en el paso 1.';
 if(pointing())$('help').textContent='Cada punto queda exactamente donde haces clic. Arrastra un punto para corregirlo; con las flechas mueves el último medio píxel.';}
const HASCP='__CELLPOSE__'==='1';$('cpl').hidden=!HASCP;
$('cp').onchange=$('shape').onchange=()=>{if(areas()&&lines.length)later()};$('edge').onchange=()=>{if(lines.length&&(areas()||done))later()};
$('tool').onchange=()=>{reset();help();draw();if(thr()&&img)later()};help();
const setLevel=v=>{level=v;$('lvv').textContent=v===null?'automático':v;if(v!==null)$('level').value=v};
$('level').oninput=()=>{setLevel(+$('level').value);later()};$('lva').onclick=()=>{setLevel(null);later()};
for(const i of ['side','amin','amax','circ','exed','fillh','wsh'])$(i).onchange=()=>later();
async function api(u,opt={}){opt.headers={'X-PartiCert-Token':TOKEN,...(opt.headers||{})};const r=await fetch(u,opt),j=await r.json();if(!r.ok)throw Object.assign(new Error(j.error||r.status),{es:j.error_es||j.error||String(r.status)});return j}
async function refresh(sel){files=await api('/api/files');$('img').innerHTML=files.map(f=>`<option value="${f.id}">${f.name.replace(/[<&]/g,'')}</option>`).join('');
 if(sel)$('img').value=sel;if(files.length)await load()}
async function load(){const f=files.find(f=>f.id===$('img').value);if(!f)return;reset();mark=null;calrel=null;$('calv').value='';
 filepx=f.px||null;source=f.px?'file':null;$('px').value=f.px?+f.px.toPrecision(5):'';state();
 const j=await api('/api/image?id='+f.id);img=new Image();img.src='data:image/png;base64,'+j.png;await img.decode();
 scale=img.width/j.w;const cv=$('cv');cv.width=img.width;cv.height=img.height;draw();setLevel(null);if(thr()&&+$('px').value>0)later()}
const HUE=['#00e5ff','#ffd400','#ff4fd8','#5dff6a','#ff8a3d','#b18cff'];
// Smallest rectangle around the outline: the length and width that were measured.
function box(o){let best=null;for(let d=0;d<180;d++){const a=d*Math.PI/180,ux=Math.cos(a),uy=Math.sin(a);let p0=1e9,p1=-1e9,q0=1e9,q1=-1e9;
  for(const [x,y] of o){const p=x*ux+y*uy,q=-x*uy+y*ux;if(p<p0)p0=p;if(p>p1)p1=p;if(q<q0)q0=q;if(q>q1)q1=q}
  const A=(p1-p0+1)*(q1-q0+1);if(!best||A<best.A)best={A,ux,uy,p0,p1,q0,q1}}return best}
const at=(b,p,q)=>[(p*b.ux-q*b.uy+.5)*scale,(p*b.uy+q*b.ux+.5)*scale];
$('gr').addEventListener('change',()=>{for(const i of ['cpl','shape','edge']){const e=$(i);e.style.opacity=$('gr').checked?.4:1;(i==='cpl'?$('cp'):e).disabled=$('gr').checked}});
const round1=m=>m.shape==='sphere / disc';
const size=v=>v>=10000?(v/1000).toFixed(1)+' µm':v>=1000?(v/1000).toFixed(2)+' µm':v.toFixed(1)+' nm';
function object(c,m,i,lw){const col=m.check?'#ff8c00':HUE[i%HUE.length];c.beginPath();const mx=m.outline.reduce((s,p)=>s+p[0],0)/m.outline.length,my=m.outline.reduce((s,p)=>s+p[1],0)/m.outline.length;
  m.outline.forEach((p,k)=>{const dx=p[0]-mx,dy=p[1]-my,d=Math.hypot(dx,dy)||1;c[k?'lineTo':'moveTo']((p[0]+.5+.6*dx/d)*scale,(p[1]+.5+.6*dy/d)*scale)});c.closePath();
  c.fillStyle=col+'38';c.fill();c.lineJoin='round';c.strokeStyle='#000';c.lineWidth=lw*2.6;c.stroke();c.strokeStyle=col;c.lineWidth=lw*1.4;if(m.check)c.setLineDash([lw*5,lw*3]);c.stroke();c.setLineDash([]);
  const b=box(m.outline),pm=(b.p0+b.p1)/2,qm=(b.q0+b.q1)/2;
  const axes=round1(m)?[[at(b,b.p0,qm),at(b,b.p1,qm)]]:[[at(b,b.p0,qm),at(b,b.p1,qm)],[at(b,pm,b.q0),at(b,pm,b.q1)]];
  for(const [s,e] of axes){for(const [w,k] of [[lw*2.2,'#000'],[lw,'#fff']]){c.lineWidth=w;c.strokeStyle=k;c.beginPath();c.moveTo(...s);c.lineTo(...e);c.stroke()}}
  c.lineWidth=lw}
function label(c,m,i){const cv=$('cv'),k=cv.width/Math.max(300,cv.clientWidth),b=box(m.outline),[x,y]=at(b,(b.p0+b.p1)/2,(b.q0+b.q1)/2);
  const text=round1(m)?['⌀ '+size(m.value_nm)]:[size(Math.max(m.length_nm,m.width_nm)),'× '+size(Math.min(m.length_nm,m.width_nm))];
  const wide=Math.max(...m.outline.map(p=>p[0]))-Math.min(...m.outline.map(p=>p[0]));
  const f=Math.max(9,Math.min(13,wide*scale/k/6))*k;c.font=`600 ${f}px system-ui,sans-serif`;
  const rows=[String(i+1)+(m.check?' ⚠ revisar':''),...(wide*scale/k>=55?text:[])],h=f*1.15,w=Math.max(...rows.map(r=>c.measureText(r).width))+f*.6;
  c.fillStyle='rgba(0,0,0,.72)';c.fillRect(x-w/2,y-h*rows.length/2,w,h*rows.length);
  c.fillStyle='#fff';c.textAlign='center';c.textBaseline='middle';rows.forEach((r,n)=>c.fillText(r,x,y+h*(n-(rows.length-1)/2)));c.textAlign='start'}
// A clicked object that was not measured, and why.
function cross(c,o,lw){const x=(o.point[0]+.5)*scale,y=(o.point[1]+.5)*scale,r=lw*5,cv=$('cv'),f=12*cv.width/Math.max(300,cv.clientWidth);
  for(const [w,col] of [[lw*3,'#000'],[lw*1.6,'#ff4040']]){c.lineWidth=w;c.strokeStyle=col;c.beginPath();c.moveTo(x-r,y-r);c.lineTo(x+r,y+r);c.moveTo(x+r,y-r);c.lineTo(x-r,y+r);c.stroke()}
  const text=o.reason.includes('border')?'no medido: cortado por el borde':'no medido: sin borde claro';
  c.font=`600 ${f}px system-ui,sans-serif`;const w=c.measureText(text).width+f*.6,cx=Math.min(Math.max(x,w/2),cv.width-w/2),cy=Math.max(y-r-f,f);
  c.fillStyle='rgba(160,0,0,.9)';c.fillRect(cx-w/2,cy-f*.7,w,f*1.4);c.fillStyle='#fff';c.textAlign='center';c.textBaseline='middle';c.fillText(text,cx,cy);c.textAlign='start';c.lineWidth=lw}
// ---- points placed by the user ----
const num=v=>v>=1000?v.toFixed(0):v>=100?v.toFixed(1):v.toFixed(2);
// A value and its uncertainty in the most readable unit.
function show(v){let {value:a,expanded_uncertainty:u,unit}=v;if(unit==='nm'&&a>=1000){a/=1000;u/=1000;unit='µm'}if(unit==='nm²'&&a>=1e6){a/=1e6;u/=1e6;unit='µm²'}return `${num(a)} ± ${u<1?u.toPrecision(2):num(u)} ${unit}`}
const inpx=v=>v.unit==='°'?'–':num(v.pixels)+(v.unit==='nm²'?' px²':' px');
function shape(c,m,col,lw){const P=m.points.map(p=>[p[0]*scale,p[1]*scale]);
  const marks=m.kind!=='freehand';
  const stroke=path=>{for(const [w,k] of [[lw*2.4,'#000'],[lw*1.2,col]]){c.lineWidth=w;c.strokeStyle=k;c.beginPath();path();c.stroke()}};
  const poly=close=>()=>{P.forEach((p,i)=>c[i?'lineTo':'moveTo'](...p));if(close)c.closePath()};
  if(m.centre){const x=m.centre[0]*scale,y=m.centre[1]*scale,r=m.radius_px*scale;stroke(()=>c.arc(x,y,r,0,7));stroke(()=>{c.moveTo(x,y);c.lineTo(...P[0])});stroke(()=>{c.moveTo(x-lw*4,y);c.lineTo(x+lw*4,y);c.moveTo(x,y-lw*4);c.lineTo(x,y+lw*4)})}
  else if(m.kind==='oval'&&P.length===2){const [a,b]=P;stroke(()=>c.ellipse((a[0]+b[0])/2,(a[1]+b[1])/2,Math.abs(b[0]-a[0])/2,Math.abs(b[1]-a[1])/2,0,0,7))}
  else if(m.kind==='ellipse'&&P.length===3){const [a,b,q]=P,cx=(a[0]+b[0])/2,cy=(a[1]+b[1])/2,A=Math.hypot(b[0]-a[0],b[1]-a[1])/2,t=Math.atan2(b[1]-a[1],b[0]-a[0]),dx=q[0]-cx,dy=q[1]-cy,u=(dx*Math.cos(t)+dy*Math.sin(t))/A,v=Math.abs(dy*Math.cos(t)-dx*Math.sin(t));if(Math.abs(u)<1)stroke(()=>c.ellipse(cx,cy,A,v/Math.sqrt(1-u*u),t,0,7));stroke(poly(false))}
  else if(P.length>1)stroke(poly(m.kind==='polygon'||m.kind==='freehand'));
  if(marks)P.forEach(([x,y])=>{for(const [w,k] of [[lw*2.4,'#000'],[lw,col]]){c.lineWidth=w;c.strokeStyle=k;c.beginPath();c.moveTo(x-lw*4,y);c.lineTo(x-lw,y);c.moveTo(x+lw,y);c.lineTo(x+lw*4,y);c.moveTo(x,y-lw*4);c.lineTo(x,y-lw);c.moveTo(x,y+lw);c.lineTo(x,y+lw*4);c.stroke()}})}
function tag(c,x,y,text){const cv=$('cv'),f=12*cv.width/Math.max(300,cv.clientWidth);c.font=`600 ${f}px system-ui,sans-serif`;const w=c.measureText(text).width+f*.6;x=Math.min(Math.max(x,w/2),cv.width-w/2);y=Math.min(Math.max(y,f),cv.height-f);
  c.fillStyle='rgba(0,0,0,.75)';c.fillRect(x-w/2,y-f*.75,w,f*1.5);c.fillStyle='#fff';c.textAlign='center';c.textBaseline='middle';c.fillText(text,x,y);c.textAlign='start'}
function drawPoints(c,lw){meas.forEach((m,i)=>shape(c,m,HUE[i%HUE.length],lw));if(cur.length)shape(c,{kind:['oval','freehand'].includes($('kind').value)?$('kind').value:'path',points:cur},'#ffffff',lw);
  meas.forEach((m,i)=>{const n=m.points.length,x=m.points.reduce((s,p)=>s+p[0],0)/n*scale,y=m.points.reduce((s,p)=>s+p[1],0)/n*scale,v=m.values.find(v=>v.name==='equivalent diameter')||m.values[0];tag(c,x,y,`${i+1}: ${v.name==='radius'?'R ':''}${show(v).split(' ± ')[0]} ${v.value>=1000&&v.unit==='nm'?'µm':v.unit}`)});
  $('count').textContent=cur.length?cur.length+' punto(s) en la medida actual':meas.length+' medida(s)'}
function table(){if(!meas.length){$('ptres').innerHTML='';return}
  $('ptres').innerHTML='<table style="margin-top:8px"><tr><td>#</td><td>medida</td><td>píxeles</td><td>valor (U, k=2)</td></tr>'+meas.map((m,i)=>m.values.map((v,k)=>`<tr><td>${k?'':i+1}</td><td>${NAMES[v.name]||v.name}</td><td>${inpx(v)}</td><td>${show(v)}</td></tr>`+(v.noise_lengthening>v.expanded_uncertainty/2?`<tr><td></td><td colspan="3" style="color:var(--mut)">muchos puntos juntos alargan la línea: marca menos puntos o usa «Mano alzada»</td></tr>`:'')).join('')+(m.arc_degrees!==undefined?`<tr><td></td><td colspan="3" style="color:var(--mut)">arco marcado ${m.arc_degrees.toFixed(0)}°, los puntos se apartan ${m.rms_residual_px.toFixed(2)} px del círculo${m.arc_degrees<60?'. Arco corto: el radio es poco seguro, marca más del borde':''}</td></tr>`:'')).join('')+'</table>'
   +`<p style="color:var(--mut)">1 px = ${meas[meas.length-1].pixel_size_nm} nm</p><button id="csv">Guardar CSV</button>`;
  $('csv').onclick=()=>{const rows=[['n','tipo','magnitud','pixeles','valor','unidad','U_k2','nm_por_pixel','puntos_x_y']];meas.forEach((m,i)=>m.values.forEach(v=>rows.push([i+1,m.kind,NAMES[v.name]||v.name,v.pixels,v.value,v.unit,v.expanded_uncertainty,m.pixel_size_nm,m.points.map(p=>p.map(n=>n.toFixed(2)).join(' ')).join('; ')])));
   const a=document.createElement('a');a.href=URL.createObjectURL(new Blob(['\ufeff'+rows.map(r=>r.join(',')).join('\r\n')],{type:'text/csv'}));a.download='medidas_puntos.csv';a.click()}}
async function calc(kind,points){return api('/api/points',{method:'POST',body:JSON.stringify({kind,points,pixel_size_nm:+$('px').value||null,point_u_px:+$('pu').value||1,pixel_size_u:calrel})})}
async function finish(){const kind=$('kind').value;if(cur.length<NEED[kind][0]){$('res').textContent=`Faltan puntos: ${NEED[kind][0]} como mínimo.`;return}
  const points=cur;
  if(!(+$('px').value>0)){$('res').textContent='Primero pon la escala (paso 1).';return}
  try{const m=await calc(kind,points);cur=[];meas.push(m);$('res').textContent='';table();draw()}catch(e){$('res').textContent=e.message.includes('pixel size')?'Primero define la escala (tamaño de píxel o barra de escala).':e.message.includes('straight line')?'Los puntos están en línea recta: no definen un círculo.':e.message}}
async function redo(i){try{meas[i]=await calc(meas[i].kind,meas[i].points);table();draw()}catch(e){$('res').textContent=e.es||e.message}}
function grab(p){const tol=8*$('cv').width/$('cv').getBoundingClientRect().width/scale;for(const [i,pts] of [[-1,cur],...meas.map((m,i)=>[i,m.points])])for(let k=0;k<pts.length&&pts.length<50;k++)if(Math.hypot(pts[k][0]-p[0],pts[k][1]-p[1])<tol)return{i,pts,k};return null}
function loupe(p){const l=$('loupe'),g=l.getContext('2d');l.hidden=false;g.imageSmoothingEnabled=false;const n=21,z=l.width/n;g.fillStyle='#000';g.fillRect(0,0,l.width,l.height);
  g.drawImage(img,p[0]*scale-n/2,p[1]*scale-n/2,n,n,0,0,l.width,l.height);g.strokeStyle='#00e5ff';g.lineWidth=1;g.beginPath();const m=l.width/2;g.moveTo(m,0);g.lineTo(m,m-z/2);g.moveTo(m,m+z/2);g.lineTo(m,l.width);g.moveTo(0,m);g.lineTo(m-z/2,m);g.moveTo(m+z/2,m);g.lineTo(l.width,m);g.stroke()}
$('finish').onclick=finish;$('mark').onclick=()=>{marking=!marking;drag=null;state();draw()};$('calv').oninput=fromBar;$('calu').onchange=fromBar;
$('px').oninput=()=>{mark=null;calrel=null;source=+$('px').value>0?'typed':null;rescale()};$('kind').onchange=()=>{cur=[];$('res').textContent='';draw()};
document.addEventListener('keydown',e=>{const d={ArrowLeft:[-.5,0],ArrowRight:[.5,0],ArrowUp:[0,-.5],ArrowDown:[0,.5]}[e.key];
  if(!pointing()||$('kind').value==='freehand'||/INPUT|SELECT/.test(e.target.tagName))return;if(e.key==='Enter'){finish();return}if(!d)return;e.preventDefault();
  const i=cur.length?-1:meas.length-1,pts=i<0?cur:meas[i]&&meas[i].points;if(!pts||!pts.length)return;const q=pts[pts.length-1];q[0]+=d[0];q[1]+=d[1];loupe(q);if(i<0)draw();else redo(i)});
function drawMark(c,lw){const seg=(p,q)=>{for(const [w,k] of [[lw*2.4,'#000'],[lw*1.2,'#ff3df5']]){c.lineWidth=w;c.strokeStyle=k;c.beginPath();c.moveTo(p[0]*scale,p[1]*scale);c.lineTo(q[0]*scale,q[1]*scale);c.stroke()}};
  if(marking&&drag)seg(drag.a,drag.b);else if(mark){seg(mark.a,mark.b);for(const [x,y] of [mark.a,mark.b])seg([x,y-7*lw/scale],[x,y+7*lw/scale])}c.lineWidth=lw}
function draw(){const cv=$('cv'),c=cv.getContext('2d');if(!img)return;c.drawImage(img,0,0);const lw=Math.max(1,cv.width/Math.max(300,cv.clientWidth)*1.5);drawn(c,lw);drawMark(c,lw)}
function drawn(c,lw){c.lineWidth=lw;
 const seg=(l,col)=>{c.strokeStyle=col;c.beginPath();c.moveTo(l[0]*scale,l[1]*scale);c.lineTo(l[2]*scale,l[3]*scale);c.stroke()};
 if(pointing()){drawPoints(c,lw);return}
 if(areas()){fitted.forEach((m,i)=>m&&object(c,m,i,lw));
  // points still waiting for their outline
  c.fillStyle='#00c7ff';lines.slice(done).forEach(p=>{c.beginPath();c.arc(p[0]*scale,p[1]*scale,lw*2.5,0,7);c.fill()});
  if(fitted.length<=60)fitted.forEach((m,i)=>m&&label(c,m,i));
  out.forEach(o=>cross(c,o,lw));
  $('count').textContent=fitted.length?fitted.length+' objeto(s) delineado(s)':lines.length+' clic(s)';return}
 lines.forEach((l,i)=>seg(l,fitted[i]?'rgba(255,255,255,.45)':'#00c7ff'));
 fitted.forEach(m=>m&&seg(m.line,m.used?'#ffd400':'#ff4040'));if(drag&&!marking)seg([...drag.a,...drag.b],'#00c7ff');
 $('count').textContent=lines.length+' línea(s)'}
const pt=e=>{const r=$('cv').getBoundingClientRect();return[(e.clientX-r.left)*$('cv').width/r.width/scale,(e.clientY-r.top)*$('cv').height/r.height/scale]};
$('cv').onpointerleave=()=>{$('loupe').hidden=true};
$('cv').onpointerdown=e=>{if(!img)return;if(marking){$('cv').setPointerCapture(e.pointerId);drag={a:pt(e),b:pt(e)};return}if(pointing()&&$('kind').value==='freehand'){$('cv').setPointerCapture(e.pointerId);stroke=true;cur=[pt(e)];draw();return}if(pointing()&&$('kind').value==='oval'){$('cv').setPointerCapture(e.pointerId);stroke=true;const p=pt(e);cur=[p,p.slice()];loupe(p);draw();return}if(pointing()){const p=pt(e);held=grab(p);$('cv').setPointerCapture(e.pointerId);if(!held){cur.push(p);held={i:-1,pts:cur,k:cur.length-1,fresh:true}}loupe(p);draw();return}if(thr())return;if(areas()){lines.push(pt(e).map(v=>Math.round(v)));draw();later();return}$('cv').setPointerCapture(e.pointerId);drag={a:pt(e),b:pt(e)}};
$('cv').onpointermove=e=>{if(img&&(pointing()||marking))loupe(pt(e));if(stroke){const p=pt(e);if($('kind').value==='oval')cur[1]=p;else{const q=cur[cur.length-1];if(Math.hypot(p[0]-q[0],p[1]-q[1])>=1.5&&cur.length<2000)cur.push(p)}draw();return}if(held){held.pts[held.k]=pt(e);draw();return}if(drag){drag.b=pt(e);draw()}};
$('cv').onpointerup=async e=>{if(stroke){stroke=false;const o=$('kind').value==='oval';if(o?Math.abs(cur[1][0]-cur[0][0])>2&&Math.abs(cur[1][1]-cur[0][1])>2:cur.length>=8)finish();else{cur=[];draw()}return}if(held){const h=held;held=null;if(h.i>=0)redo(h.i);else{const n=NEED[$('kind').value][1];if(n&&cur.length===n)finish()}return}if(!drag)return;const b=pt(e),a=drag.a;drag=null;if(marking){marked(a,b);return}
 if(Math.hypot(b[0]-a[0],b[1]-a[1])>2){lines.push([...a,...b].map(v=>Math.round(v*100)/100));fitted.push(null)}draw()};
$('undo').onclick=()=>{if(pointing()){if(cur.length)cur.pop();else meas.pop();table();draw();return}lines.pop();if(areas()){turn++;fitted=[];out=[];done=0;draw();if(lines.length)later();else{reset();draw()}}else{fitted.pop();draw()}};$('clear').onclick=()=>{reset();draw()};
$('img').onchange=load;
$('pick').onchange=async()=>{const f=$('pick').files[0];if(!f)return;try{const j=await api('/api/upload?name='+encodeURIComponent(f.name),{method:'POST',body:f});await refresh(j.id)}catch(e){$('res').textContent=e.es||e.message}};
function later(){clearTimeout(timer);$('res').textContent='Delineando…';timer=setTimeout(run,500)}
async function run(){clearTimeout(timer);if(!(+$('px').value>0)){$('res').textContent='Primero pon la escala (paso 1); tus marcas se conservan.';return}if(busy){again=true;return}busy=true;const mine=turn,sent=lines.length;const cp=$('tool').value==='areas'&&HASCP&&$('cp').checked&&!$('gr').checked;$('res').textContent=cp?'Delineando con Cellpose… la primera vez puede tardar uno o varios minutos.':areas()?'Delineando…':'Calculando…';$('run').disabled=true;try{const j=await api('/api/manual',{method:'POST',body:JSON.stringify({id:$('img').value,tool:$('tool').value,shape:$('shape').value,cellpose:cp,grains:$('tool').value==='areas'&&$('gr').checked,edge_level:+$('edge').value,lines:areas()?[]:lines,points:areas()?lines:[],pixel_size_nm:source==='file'?null:+$('px').value,pixel_size_u:calrel,across:$('across').checked,snap:$('snap').checked,level,side:$('side').value,min_area:$('amin').value,max_area:$('amax').value,min_circ:$('circ').value,exclude_edges:$('exed').checked,fill_holes:$('fillh').checked,watershed:$('wsh').checked})});
 if(thr()&&level===null){$('level').value=Math.round(j.threshold.level);$('lvv').textContent=Math.round(j.threshold.level)+' (automático)'}
 if(mine!==turn)return;fitted=j.measurements;out=j.left_out||[];done=sent;draw();const r=j.result,f=v=>v.toFixed(1);
 $('res').textContent=(r.certified?'Certificado. ':j.segmenter==='grains'?'Sin certificar (granos en contacto: bordes estimados). ':'NO certificado (menos de 30 medidas). ')+`${areas()?'Diámetro equivalente medio':'Media'}: ${f(r.mean_nm)} ± ${f(r.expanded_uncertainty_nm)} nm (k = ${r.coverage_factor.toFixed(2)}), ${r.n} ${areas()?'objetos':'medidas'}. Mediana ${f(r.median_nm)}, DE ${f(r.sd_nm)} nm.`
  +(areas()?` Área media: ${(j.measurements.reduce((s,m)=>s+m.area_nm2,0)/r.n).toPrecision(4)} nm².`:'');
 if(areas())$('res').insertAdjacentHTML('beforeend','<table style="font-weight:400;margin-top:8px"><tr><td>#</td><td>forma</td><td>largo × ancho (nm)</td><td>en píxeles</td><td>adentro / pared</td></tr>'+j.measurements.slice(0,100).map((m,i)=>`<tr><td>${i+1}</td><td>${ES[m.shape]||m.shape}</td><td>${f(m.length_nm)} × ${f(m.width_nm)}</td><td>${f(m.length_nm/+$('px').value)} × ${f(m.width_nm/+$('px').value)}</td><td>${m.inner?f(m.inner.diameter_nm)+' / '+f(m.inner.wall_nm):'-'}</td></tr>`).join('')+'</table>'+(j.measurements.length>100?'<p style="color:var(--mut)">Se muestran 100; el CSV los trae todos.</p>':''));
 if(areas())for(const [k,s] of Object.entries(j.shapes||{}))if(k==='rod'||k==='elongated, irregular')$('res').insertAdjacentHTML('beforeend',`<div style="margin-top:6px">${ES[k]} (${s.n}): largo ${f(s.mean_length_nm)} ± ${f(s.U_length_nm)} nm, diámetro ${f(s.mean_width_nm)} ± ${f(s.U_width_nm)} nm (k = 2).</div>`);
 const doubt=j.measurements.filter(m=>m.check).length;
 if(areas()&&doubt&&j.segmenter==='grains'){$('res').insertAdjacentHTML('afterbegin',`<div style="color:#d08a00;margin-bottom:6px">⚠ ${doubt} de ${r.n} granos dudosos (contorno naranja): los dos métodos no coinciden y cerca de la mitad de estos salen mal. Revísalos; si el contorno no es, quítalo y delinea ese grano con «Puntos → Área».</div>`)}else if(areas()&&doubt){const ok=j.measurements.filter(m=>!m.check);$('res').insertAdjacentHTML('afterbegin',`<div style="color:#d08a00;margin-bottom:6px">⚠ ${doubt} de ${r.n} con aspecto de varias partículas juntas (contorno naranja). Haz clic en cada una, o delinéalas con «Puntos → Área».${ok.length?` Media sin ellas: ${f(ok.reduce((s,m)=>s+m.value_nm,0)/ok.length)} nm.`:''}</div>`)}
 $('warn').innerHTML=(j.warnings_es||j.warnings).map(w=>'<li>'+w.replace(/[<&]/g,'')+'</li>').join('');
 const b=`/run/${j.run}/`,q='?t='+encodeURIComponent(TOKEN);$('dl').innerHTML=`<a href="${b}report.html${q}" target="_blank" rel="noopener">Reporte</a> · <a href="${b}measurements.csv${q}">CSV</a> · <a href="${b}certificate.json${q}">JSON</a>`}
 catch(e){if(mine===turn){$('res').textContent=(e.es||e.message);$('warn').innerHTML='';if(areas()){fitted=[];draw()}}}
 finally{busy=false;$('run').disabled=false;if(again){again=false;if(lines.length||thr())run()}}}
$('run').onclick=run;
refresh();
</script></body></html>
"""
