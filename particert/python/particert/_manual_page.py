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
 <label>Qué medir</label><select id="tool"><option value="lines">Línea: ancho, espesor, distancia</option><option value="areas">Área: un clic dentro del objeto</option><option value="points">Puntos: los pongo yo (radio, ángulo, área…)</option><option value="scale">Calibrar con la barra de escala</option></select>
 <div id="areaopts"><label>Forma</label><select id="shape"><option value="auto">Automática</option><option value="round">Redondeada (imagen granulada o con fondo)</option><option value="any">Cualquiera (fondo liso)</option></select>
 <label>Dónde termina el objeto</label><select id="edge"><option value="0.5">Borde a media altura (estándar)</option><option value="0.2">Borde exterior (incluye el halo claro u oscuro)</option></select></div>
 <div id="ptopts"><label>Qué calcular</label><select id="kind"><option value="distance">Distancia (2 puntos)</option><option value="circle">Radio y diámetro (3 o más puntos del borde)</option><option value="angle">Ángulo (3 puntos, el vértice en medio)</option><option value="path">Longitud siguiendo una curva (2 o más)</option><option value="polygon">Área y perímetro (3 o más)</option></select>
 <label>Precisión de cada punto (píxeles)</label><input type="number" id="pu" step="0.1" min="0.1" value="1">
 <p><button id="finish" class="pri">Terminar medida</button></p>
 <div id="calbox" hidden style="border:1px solid var(--line);border-radius:8px;padding:8px"><div id="caltext"></div>
  <div style="display:flex;gap:6px;margin-top:6px"><input type="number" id="calv" step="any" min="0" placeholder="ej. 100"><select id="calu" style="width:80px"><option value="1">nm</option><option value="1000">µm</option><option value="1000000">mm</option></select></div>
  <p style="margin:6px 0 0"><button id="caluse">Usar como escala</button></p></div></div>
 <div id="scaleopts"><label>La barra de la imagen vale</label><div style="display:flex;gap:6px"><input type="number" id="barv" step="any" min="0" placeholder="ej. 10"><select id="baru" style="width:90px"><option value="1">nm</option><option value="1000" selected>µm</option><option value="1000000">mm</option></select></div><div id="barinfo" style="color:var(--mut);margin-top:4px"></div></div>
 <label>Imagen</label><select id="img"></select>
 <input type="file" id="pick" accept=".tif,.tiff,.dm3,.dm4,.png,.jpg,.jpeg,.bmp,.gif,.webp" style="margin-top:6px;width:100%">
 <label>Tamaño de píxel (nm por píxel)</label><input type="number" id="px" step="any" min="0">
 <div id="lineopts"><label><input type="checkbox" id="across" checked> Es un ancho, diámetro o espesor (enderezar la línea)</label>
 <label><input type="checkbox" id="snap" checked> Ajustar los extremos al borde</label></div>
 <p><button id="run" class="pri">Calcular</button> <button id="undo">Deshacer</button> <button id="clear">Borrar todo</button></p>
 <div id="count" style="color:var(--mut)"></div>
 <div id="res"></div><div id="ptres"></div><ul id="warn"></ul><div id="dl"></div>
</div>
<div class="card" style="position:relative"><div id="wrap"><canvas id="cv"></canvas></div><canvas id="loupe" width="168" height="168" hidden style="position:absolute;top:20px;right:20px;border:2px solid var(--acc);border-radius:8px;pointer-events:none;background:#000"></canvas></div>
</main>
<script>
const ES={'sphere / disc':'esfera / disco','cube / square':'cubo / cuadrado','rod':'barra (rod)','star or branched':'estrella o ramificada','irregular / amorphous':'irregular / amorfa','elongated, irregular':'alargada irregular','triangle':'triángulo','hexagon or faceted':'hexágono o facetada','ellipse / oval':'elipse / óvalo','too small to tell (under 10 px)':'muy pequeña para saberlo (<10 px)'};
const TOKEN='__TOKEN__',$=id=>document.getElementById(id);
let timer=null,turn=0,busy=false,again=false,done=0,out=[],files=[],img=null,scale=1,lines=[],fitted=[],drag=null;
const areas=()=>$('tool').value==='areas',scaling=()=>$('tool').value==='scale',pointing=()=>$('tool').value==='points';
let cur=[],meas=[],held=null,cal=null,calrel=null;
const NEED={distance:[2,2],circle:[3,0],angle:[3,3],path:[2,0],polygon:[3,0]};
const NAMES={length:'longitud',radius:'radio',diameter:'diámetro',angle:'ángulo',area:'área',perimeter:'perímetro','equivalent diameter':'diámetro equivalente'};let bar=null;
function applyBar(){if(!bar)return;const v=+$('barv').value,u=+$('baru').value;if(!v){$('barinfo').textContent=`Barra: ${bar.length_px} px. Escribe cuánto vale.`;return}
 $('px').value=+(v*u/bar.length_px).toPrecision(5);$('barinfo').textContent=`Barra: ${bar.length_px} px = ${v} ${$('baru').selectedOptions[0].text} → ${$('px').value} nm por píxel`}
function reset(){clearTimeout(timer);turn++;again=false;done=0;out=[];cur=[];meas=[];held=null;cal=null;calrel=null;$('calbox').hidden=true;$('ptres').innerHTML='';lines=[];fitted=[];$('res').textContent='';$('warn').innerHTML='';$('dl').innerHTML=''}
function help(){$('help').textContent=areas()?'Haz un clic dentro de cada objeto; PartiCert lo delinea solo. Si varios se tocan, haz clic en cada uno para separarlos.':'Traza una línea cruzando lo que quieres medir; PartiCert ajusta los extremos al borde.';$('lineopts').hidden=areas()||scaling()||pointing();$('ptopts').hidden=!pointing();$('run').hidden=pointing();$('areaopts').hidden=!areas();$('scaleopts').hidden=!scaling();
 if(pointing())$('help').textContent='Cada punto queda exactamente donde haces clic. Arrastra un punto para corregirlo; con las flechas mueves el último medio píxel.';
 if(scaling())$('help').textContent='Arrastra sobre la barra de escala, de un extremo al otro; los extremos se ajustan solos.'}
$('edge').onchange=$('shape').onchange=()=>{if(areas()&&lines.length)later()};
$('tool').onchange=()=>{reset();help();draw()};help();
async function api(u,opt={}){opt.headers={'X-PartiCert-Token':TOKEN,...(opt.headers||{})};const r=await fetch(u,opt),j=await r.json();if(!r.ok)throw new Error(j.error||r.status);return j}
async function refresh(sel){files=await api('/api/files');$('img').innerHTML=files.map(f=>`<option value="${f.id}">${f.name.replace(/[<&]/g,'')}</option>`).join('');
 if(sel)$('img').value=sel;if(files.length)await load()}
async function load(){const f=files.find(f=>f.id===$('img').value);if(!f)return;reset();bar=null;$('barinfo').textContent='';
 if(f.px)$('px').value=+f.px.toPrecision(5);else $('px').value='';
 const j=await api('/api/image?id='+f.id);img=new Image();img.src='data:image/png;base64,'+j.png;await img.decode();
 scale=img.width/j.w;const cv=$('cv');cv.width=img.width;cv.height=img.height;draw()}
const HUE=['#00e5ff','#ffd400','#ff4fd8','#5dff6a','#ff8a3d','#b18cff'];
// Smallest rectangle around the outline: the length and width that were measured.
function box(o){let best=null;for(let d=0;d<180;d++){const a=d*Math.PI/180,ux=Math.cos(a),uy=Math.sin(a);let p0=1e9,p1=-1e9,q0=1e9,q1=-1e9;
  for(const [x,y] of o){const p=x*ux+y*uy,q=-x*uy+y*ux;if(p<p0)p0=p;if(p>p1)p1=p;if(q<q0)q0=q;if(q>q1)q1=q}
  const A=(p1-p0+1)*(q1-q0+1);if(!best||A<best.A)best={A,ux,uy,p0,p1,q0,q1}}return best}
const at=(b,p,q)=>[(p*b.ux-q*b.uy+.5)*scale,(p*b.uy+q*b.ux+.5)*scale];
const round1=m=>m.shape==='sphere / disc';
const size=v=>v>=10000?(v/1000).toFixed(1)+' µm':v>=1000?(v/1000).toFixed(2)+' µm':v.toFixed(1)+' nm';
function object(c,m,i,lw){const col=HUE[i%HUE.length];c.beginPath();const mx=m.outline.reduce((s,p)=>s+p[0],0)/m.outline.length,my=m.outline.reduce((s,p)=>s+p[1],0)/m.outline.length;
  m.outline.forEach((p,k)=>{const dx=p[0]-mx,dy=p[1]-my,d=Math.hypot(dx,dy)||1;c[k?'lineTo':'moveTo']((p[0]+.5+.6*dx/d)*scale,(p[1]+.5+.6*dy/d)*scale)});c.closePath();
  c.fillStyle=col+'38';c.fill();c.lineJoin='round';c.strokeStyle='#000';c.lineWidth=lw*2.6;c.stroke();c.strokeStyle=col;c.lineWidth=lw*1.4;c.stroke();
  const b=box(m.outline),pm=(b.p0+b.p1)/2,qm=(b.q0+b.q1)/2;
  const axes=round1(m)?[[at(b,b.p0,qm),at(b,b.p1,qm)]]:[[at(b,b.p0,qm),at(b,b.p1,qm)],[at(b,pm,b.q0),at(b,pm,b.q1)]];
  for(const [s,e] of axes){for(const [w,k] of [[lw*2.2,'#000'],[lw,'#fff']]){c.lineWidth=w;c.strokeStyle=k;c.beginPath();c.moveTo(...s);c.lineTo(...e);c.stroke()}}
  c.lineWidth=lw}
function label(c,m,i){const cv=$('cv'),k=cv.width/Math.max(300,cv.clientWidth),b=box(m.outline),[x,y]=at(b,(b.p0+b.p1)/2,(b.q0+b.q1)/2);
  const text=round1(m)?['⌀ '+size(m.value_nm)]:[size(Math.max(m.length_nm,m.width_nm)),'× '+size(Math.min(m.length_nm,m.width_nm))];
  const wide=Math.max(...m.outline.map(p=>p[0]))-Math.min(...m.outline.map(p=>p[0]));
  const f=Math.max(9,Math.min(13,wide*scale/k/6))*k;c.font=`600 ${f}px system-ui,sans-serif`;
  const rows=[String(i+1),...(wide*scale/k>=55?text:[])],h=f*1.15,w=Math.max(...rows.map(r=>c.measureText(r).width))+f*.6;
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
  const stroke=path=>{for(const [w,k] of [[lw*2.4,'#000'],[lw*1.2,col]]){c.lineWidth=w;c.strokeStyle=k;c.beginPath();path();c.stroke()}};
  const poly=close=>()=>{P.forEach((p,i)=>c[i?'lineTo':'moveTo'](...p));if(close)c.closePath()};
  if(m.centre){const x=m.centre[0]*scale,y=m.centre[1]*scale,r=m.radius_px*scale;stroke(()=>c.arc(x,y,r,0,7));stroke(()=>{c.moveTo(x,y);c.lineTo(...P[0])});stroke(()=>{c.moveTo(x-lw*4,y);c.lineTo(x+lw*4,y);c.moveTo(x,y-lw*4);c.lineTo(x,y+lw*4)})}
  else if(P.length>1)stroke(poly(m.kind==='polygon'));
  P.forEach(([x,y])=>{for(const [w,k] of [[lw*2.4,'#000'],[lw,col]]){c.lineWidth=w;c.strokeStyle=k;c.beginPath();c.moveTo(x-lw*4,y);c.lineTo(x-lw,y);c.moveTo(x+lw,y);c.lineTo(x+lw*4,y);c.moveTo(x,y-lw*4);c.lineTo(x,y-lw);c.moveTo(x,y+lw);c.lineTo(x,y+lw*4);c.stroke()}})}
function tag(c,x,y,text){const cv=$('cv'),f=12*cv.width/Math.max(300,cv.clientWidth);c.font=`600 ${f}px system-ui,sans-serif`;const w=c.measureText(text).width+f*.6;x=Math.min(Math.max(x,w/2),cv.width-w/2);y=Math.min(Math.max(y,f),cv.height-f);
  c.fillStyle='rgba(0,0,0,.75)';c.fillRect(x-w/2,y-f*.75,w,f*1.5);c.fillStyle='#fff';c.textAlign='center';c.textBaseline='middle';c.fillText(text,x,y);c.textAlign='start'}
function drawPoints(c,lw){meas.forEach((m,i)=>shape(c,m,HUE[i%HUE.length],lw));if(cur.length)shape(c,{kind:'path',points:cur},'#ffffff',lw);
  meas.forEach((m,i)=>{const n=m.points.length,x=m.points.reduce((s,p)=>s+p[0],0)/n*scale,y=m.points.reduce((s,p)=>s+p[1],0)/n*scale,v=m.values[0];tag(c,x,y,`${i+1}: ${v.name==='radius'?'R ':''}${show(v).split(' ± ')[0]} ${v.value>=1000&&v.unit==='nm'?'µm':v.unit}`)});
  $('count').textContent=cur.length?cur.length+' punto(s) en la medida actual':meas.length+' medida(s)'}
function table(){if(!meas.length){$('ptres').innerHTML='';return}
  $('ptres').innerHTML='<table style="margin-top:8px"><tr><td>#</td><td>medida</td><td>píxeles</td><td>valor (U, k=2)</td></tr>'+meas.map((m,i)=>m.values.map((v,k)=>`<tr><td>${k?'':i+1}</td><td>${NAMES[v.name]||v.name}</td><td>${inpx(v)}</td><td>${m.ref?m.ref+' (referencia de escala)':show(v)}</td></tr>`).join('')+(m.arc_degrees!==undefined?`<tr><td></td><td colspan="3" style="color:var(--mut)">arco marcado ${m.arc_degrees.toFixed(0)}°, los puntos se apartan ${m.rms_residual_px.toFixed(2)} px del círculo</td></tr>`:'')).join('')+'</table>'
   +`<p style="color:var(--mut)">1 px = ${meas[meas.length-1].pixel_size_nm} nm</p><button id="csv">Guardar CSV</button>`;
  $('csv').onclick=()=>{const rows=[['n','tipo','magnitud','pixeles','valor','unidad','U_k2','nm_por_pixel','puntos_x_y']];meas.forEach((m,i)=>m.values.forEach(v=>rows.push([i+1,m.kind,NAMES[v.name]||v.name,v.pixels,v.value,v.unit,v.expanded_uncertainty,m.pixel_size_nm,m.points.map(p=>p.map(n=>n.toFixed(2)).join(' ')).join('; ')])));
   const a=document.createElement('a');a.href=URL.createObjectURL(new Blob(['\ufeff'+rows.map(r=>r.join(',')).join('\r\n')],{type:'text/csv'}));a.download='medidas_puntos.csv';a.click()}}
async function calc(kind,points){return api('/api/points',{method:'POST',body:JSON.stringify({kind,points,pixel_size_nm:+$('px').value||null,point_u_px:+$('pu').value||1,pixel_size_u:calrel})})}
async function finish(){const kind=$('kind').value;if(cur.length<NEED[kind][0]){$('res').textContent=`Faltan puntos: ${NEED[kind][0]} como mínimo.`;return}
  const points=cur;
  if(kind==='distance'){offer(points);if(!+$('px').value){cur=[];$('res').textContent='Escribe cuánto vale esa distancia para fijar la escala.';draw();return}}
  try{const m=await calc(kind,points);cur=[];meas.push(m);$('res').textContent='';table();draw()}catch(e){$('res').textContent=e.message.includes('pixel size')?'Primero define la escala (tamaño de píxel o barra de escala).':e.message.includes('straight line')?'Los puntos están en línea recta: no definen un círculo.':e.message}}
// Two points on a scale bar or a ruler of ticks give the pixel size.
function offer(points){const n=Math.hypot(points[1][0]-points[0][0],points[1][1]-points[0][1]);cal={points,n};$('calbox').hidden=false;$('caltext').textContent=`La última distancia mide ${n.toFixed(1)} px. Si es la barra o la regla de la imagen, vale:`}
async function useScale(){const v=+$('calv').value,u=+$('calu').value;if(!cal||!(v>0)||cal.n<2){$('res').textContent='Marca dos puntos sobre la escala y escribe cuánto vale.';return}
  $('px').value=+(v*u/cal.n).toPrecision(5);
  // calibration of the microscope (2 %) and placing of the two points
  calrel=Math.hypot(.02,Math.SQRT2*(+$('pu').value||1)/cal.n);
  if(!meas.some(m=>m.points===cal.points||JSON.stringify(m.points)===JSON.stringify(cal.points)))meas.push({kind:'distance',points:cal.points});
  for(let i=0;i<meas.length;i++)meas[i]=await calc(meas[i].kind,meas[i].points);
  const ref=meas.find(m=>JSON.stringify(m.points)===JSON.stringify(cal.points));if(ref)ref.ref=`${v} ${$('calu').selectedOptions[0].text}`;
  $('calbox').hidden=true;table();draw();$('res').textContent=`Escala fijada: ${cal.n.toFixed(1)} px = ${v} ${$('calu').selectedOptions[0].text} → ${$('px').value} nm por píxel (±${(200*calrel).toFixed(1)} %).`}
async function redo(i){try{meas[i]=await calc(meas[i].kind,meas[i].points);table();draw()}catch(e){$('res').textContent=e.message}}
function grab(p){const tol=8*$('cv').width/$('cv').getBoundingClientRect().width/scale;for(const [i,pts] of [[-1,cur],...meas.map((m,i)=>[i,m.points])])for(let k=0;k<pts.length;k++)if(Math.hypot(pts[k][0]-p[0],pts[k][1]-p[1])<tol)return{i,pts,k};return null}
function loupe(p){const l=$('loupe'),g=l.getContext('2d');l.hidden=false;g.imageSmoothingEnabled=false;const n=21,z=l.width/n;g.fillStyle='#000';g.fillRect(0,0,l.width,l.height);
  g.drawImage(img,p[0]*scale-n/2,p[1]*scale-n/2,n,n,0,0,l.width,l.height);g.strokeStyle='#00e5ff';g.lineWidth=1;g.beginPath();const m=l.width/2;g.moveTo(m,0);g.lineTo(m,m-z/2);g.moveTo(m,m+z/2);g.lineTo(m,l.width);g.moveTo(0,m);g.lineTo(m-z/2,m);g.moveTo(m+z/2,m);g.lineTo(l.width,m);g.stroke()}
$('finish').onclick=finish;$('caluse').onclick=useScale;$('px').oninput=()=>{calrel=null};$('kind').onchange=()=>{cur=[];$('res').textContent='';draw()};
document.addEventListener('keydown',e=>{const d={ArrowLeft:[-.5,0],ArrowRight:[.5,0],ArrowUp:[0,-.5],ArrowDown:[0,.5]}[e.key];
  if(!pointing()||/INPUT|SELECT/.test(e.target.tagName))return;if(e.key==='Enter'){finish();return}if(!d)return;e.preventDefault();
  const i=cur.length?-1:meas.length-1,pts=i<0?cur:meas[i]&&meas[i].points;if(!pts||!pts.length)return;const q=pts[pts.length-1];q[0]+=d[0];q[1]+=d[1];loupe(q);if(i<0)draw();else redo(i)});
function draw(){const cv=$('cv'),c=cv.getContext('2d');if(!img)return;c.drawImage(img,0,0);const lw=Math.max(1,cv.width/Math.max(300,cv.clientWidth)*1.5);c.lineWidth=lw;
 const seg=(l,col)=>{c.strokeStyle=col;c.beginPath();c.moveTo(l[0]*scale,l[1]*scale);c.lineTo(l[2]*scale,l[3]*scale);c.stroke()};
 if(bar){c.strokeStyle='#ff3df5';c.beginPath();[[bar.x0,bar.x1],[bar.x0,bar.x0],[bar.x1,bar.x1]].forEach(([p,q],i)=>{const y=(bar.y+.5)*scale,t=i?6*lw:0;c.moveTo(p*scale,y-t);c.lineTo((q+(i?0:1))*scale,y+t)});c.stroke()}
 if(scaling()){if(drag)seg([...drag.a,...drag.b],'#ff3df5');$('count').textContent='';return}
 if(pointing()){drawPoints(c,lw);return}
 if(areas()){fitted.forEach((m,i)=>m&&object(c,m,i,lw));
  // points still waiting for their outline
  c.fillStyle='#00c7ff';lines.slice(done).forEach(p=>{c.beginPath();c.arc(p[0]*scale,p[1]*scale,lw*2.5,0,7);c.fill()});
  fitted.forEach((m,i)=>m&&label(c,m,i));
  out.forEach(o=>cross(c,o,lw));
  $('count').textContent=fitted.length?fitted.length+' objeto(s) delineado(s)':lines.length+' clic(s)';return}
 lines.forEach((l,i)=>seg(l,fitted[i]?'rgba(255,255,255,.45)':'#00c7ff'));
 fitted.forEach(m=>m&&seg(m.line,m.used?'#ffd400':'#ff4040'));if(drag)seg([...drag.a,...drag.b],'#00c7ff');
 $('count').textContent=lines.length+' línea(s)'}
const pt=e=>{const r=$('cv').getBoundingClientRect();return[(e.clientX-r.left)*$('cv').width/r.width/scale,(e.clientY-r.top)*$('cv').height/r.height/scale]};
$('cv').onpointerleave=()=>{$('loupe').hidden=true};
$('cv').onpointerdown=e=>{if(!img)return;if(pointing()){const p=pt(e);held=grab(p);$('cv').setPointerCapture(e.pointerId);if(!held){cur.push(p);held={i:-1,pts:cur,k:cur.length-1,fresh:true}}loupe(p);draw();return}if(areas()){lines.push(pt(e).map(v=>Math.round(v)));draw();later();return}$('cv').setPointerCapture(e.pointerId);drag={a:pt(e),b:pt(e)}};
$('cv').onpointermove=e=>{if(img&&(pointing()||scaling()))loupe(pt(e));if(held){held.pts[held.k]=pt(e);draw();return}if(drag){drag.b=pt(e);draw()}};
$('barv').oninput=applyBar;$('baru').onchange=applyBar;
$('cv').onpointerup=async e=>{if(held){const h=held;held=null;if(h.i>=0)redo(h.i);else{const n=NEED[$('kind').value][1];if(n&&cur.length===n)finish()}return}if(!drag)return;const b=pt(e),a=drag.a;drag=null;
 if(scaling()){try{bar=await api('/api/scalebar',{method:'POST',body:JSON.stringify({id:$('img').value,line:[...a,...b]})});applyBar()}catch(err){bar=null;$('barinfo').textContent=err.message}draw();return}if(Math.hypot(b[0]-a[0],b[1]-a[1])>2){lines.push([...a,...b].map(v=>Math.round(v*100)/100));fitted.push(null)}draw()};
$('undo').onclick=()=>{if(pointing()){if(cur.length)cur.pop();else meas.pop();table();draw();return}lines.pop();if(areas()){turn++;fitted=[];out=[];done=0;draw();if(lines.length)later();else{reset();draw()}}else{fitted.pop();draw()}};$('clear').onclick=()=>{reset();draw()};
$('img').onchange=load;
$('pick').onchange=async()=>{const f=$('pick').files[0];if(!f)return;try{const j=await api('/api/upload?name='+encodeURIComponent(f.name),{method:'POST',body:f});await refresh(j.id)}catch(e){$('res').textContent=e.message}};
function later(){clearTimeout(timer);$('res').textContent='Delineando…';timer=setTimeout(run,500)}
async function run(){clearTimeout(timer);if(busy){again=true;return}busy=true;const mine=turn,sent=lines.length;$('res').textContent=areas()?'Delineando…':'Calculando…';$('run').disabled=true;try{const j=await api('/api/manual',{method:'POST',body:JSON.stringify({id:$('img').value,tool:$('tool').value,shape:$('shape').value,edge_level:+$('edge').value,lines:areas()?[]:lines,points:areas()?lines:[],pixel_size_nm:+$('px').value||null,across:$('across').checked,snap:$('snap').checked})});
 if(mine!==turn)return;fitted=j.measurements;out=j.left_out||[];done=sent;draw();const r=j.result,f=v=>v.toFixed(1);
 $('res').textContent=(r.certified?'Certificado. ':'NO certificado (menos de 30 medidas). ')+`${areas()?'Diámetro equivalente medio':'Media'}: ${f(r.mean_nm)} ± ${f(r.expanded_uncertainty_nm)} nm (k = ${r.coverage_factor.toFixed(2)}), ${r.n} ${areas()?'objetos':'medidas'}. Mediana ${f(r.median_nm)}, DE ${f(r.sd_nm)} nm.`
  +(areas()?` Área media: ${(j.measurements.reduce((s,m)=>s+m.area_nm2,0)/r.n).toPrecision(4)} nm².`:'');
 if(areas())$('res').insertAdjacentHTML('beforeend','<table style="font-weight:400;margin-top:8px"><tr><td>#</td><td>forma</td><td>largo × ancho (nm)</td><td>adentro / pared</td></tr>'+j.measurements.map((m,i)=>`<tr><td>${i+1}</td><td>${ES[m.shape]||m.shape}</td><td>${f(m.length_nm)} × ${f(m.width_nm)}</td><td>${m.inner?f(m.inner.diameter_nm)+' / '+f(m.inner.wall_nm):'-'}</td></tr>`).join('')+'</table>');
 $('warn').innerHTML=j.warnings.map(w=>'<li>'+w.replace(/[<&]/g,'')+'</li>').join('');
 const b=`/run/${j.run}/`,q='?t='+encodeURIComponent(TOKEN);$('dl').innerHTML=`<a href="${b}report.html${q}" target="_blank" rel="noopener">Reporte</a> · <a href="${b}measurements.csv${q}">CSV</a> · <a href="${b}certificate.json${q}">JSON</a>`}
 catch(e){if(mine===turn){$('res').textContent=e.message;$('warn').innerHTML='';if(areas()){fitted=[];draw()}}}
 finally{busy=false;$('run').disabled=false;if(again){again=false;if(lines.length)run()}}}
$('run').onclick=run;
refresh();
</script></body></html>
"""
