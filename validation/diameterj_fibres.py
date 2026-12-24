"""Line widths on the DiameterJ validation set (Hotaling et al., Data in Brief
2015, CC BY 4.0, supplementary mmc1.zip of PMC4556745): synthetic fibres of
known diameter and SEM of steel wires measured by hand. A simulated user draws
lines roughly perpendicular (+-10 deg) at random points.

Usage: python diameterj_fibres.py DIR     (DIR holds f1/ and f3/, the unzipped
"Data Folder 1.zip" and "Data Folder 3.zip")
"""

import glob
import os
import re
import sys
import warnings

import numpy as np
import openpyxl
from PIL import Image
from scipy import ndimage as ndi
from skimage.morphology import skeletonize

import particert.manual as M

warnings.filterwarnings('ignore')
ROOT = sys.argv[1]
rng=np.random.default_rng(6)
def lines_for(mask, d, n=12):
    dist=ndi.distance_transform_edt(mask); sk=skeletonize(mask)
    ys,xs=np.nonzero(sk & (np.abs(2*dist-d)<=max(2,0.12*d)))
    out=[]; H,W=mask.shape
    for i in rng.permutation(len(ys)):
        x,y=xs[i],ys[i]
        r=int(max(1.5*d,8))
        if min(x,y,W-1-x,H-1-y)<0.8*d+4: continue
        y0,y1,x0,x1=max(y-r,0),min(y+r+1,H),max(x-r,0),min(x+r+1,W)
        py,px=np.nonzero(sk[y0:y1,x0:x1]); px=px+x0-x; py=py+y0-y
        near=(px**2+py**2)<=r*r
        if near.sum()<5: continue
        C=np.cov(np.vstack([px[near],py[near]])); w,v=np.linalg.eigh(C)
        if w[0]>0.08*w[1]: continue          # a crossing or a bend: a user would not click there
        t=v[:,1]; ang=np.arctan2(t[0],-t[1])+np.deg2rad(rng.uniform(-10,10))
        u=np.array([np.cos(ang),np.sin(ang)]); half=0.75*d+3
        out.append([x-u[0]*half,y-u[1]*half,x+u[0]*half,y+u[1]*half])
        if len(out)==n: break
    return out
def measure(path, lines):
    try: c=M.measure_lines(path,lines,1.0)
    except ValueError: return []
    return [m["value_nm"] for m in c["measurements"] if m["used"]]
files=sorted(f for f in glob.glob(ROOT + "/f1/*/Tiffs/*.tif") if re.fullmatch(r"\d{3}-\d\.tif",os.path.basename(f)))
res={}
for f in files:
    d=int(os.path.basename(f)[:3]); a=np.asarray(Image.open(f).convert("L"),float)
    mask=a>(a.min()+a.max())/2
    ls=lines_for(mask,d)
    v=measure(f,ls) if ls else []
    res.setdefault(d,[0,[]]); res[d][0]+=len(ls); res[d][1]+=v
for d,(n,v) in sorted(res.items()):
    if not n: print(f"d={d:3d}px: no hubo tramos rectos libres"); continue
    e=np.array(v)-d
    print(f"d={d:3d}px: líneas {n:2d} usadas {len(v):2d}  media {np.mean(v) if v else 0:7.2f}  error mediano {np.median(e) if v else 0:+6.2f}px  |e| mediano {100*np.median(abs(e))/d if v else 0:5.1f}%  peor {100*np.max(abs(e))/d if v else 0:5.0f}%",flush=True)

B = ROOT + '/f3/Data Folder 3/'
ws=openpyxl.load_workbook(B+'Human Data/Human Data_All Samples.xlsx',data_only=True).worksheets[0]
rows=list(ws.iter_rows(values_only=True)); human={}
for i,row in enumerate(rows):
    for j,v in enumerate(row):
        if isinstance(v,str) and re.fullmatch(r"\d\dg(_2)?_m\d\d",v):
            vals=[]
            for r in rows[i+1:]:
                if isinstance(r[j],str) and r[j] not in("Mag","Units",'150x','200x','nm'): break
                if isinstance(r[j],(int,float)) and r[j]>1000: vals.append(r[j])
                if r[j] is None and vals: break
            human.setdefault(v,[]).extend(vals)
tot={}
for name,h in sorted(human.items()):
    f=B+'Tiffs/'+name+'.tif'
    if not os.path.exists(f) or not h: continue
    px=300000/454 if name.startswith('48') else 200000/403
    hm=np.mean(h); d=hm/px
    a=np.asarray(Image.open(f).convert("L"),float)[:860]
    bw=np.asarray(Image.open(B+'Tiffs/'+name+'_BW.tif').convert("L"))[:860]>127
    ls=lines_for(bw,d,20)
    v=measure(f,ls)
    g=name[:2]; t=tot.setdefault(g,[[],[],0,0]); t[2]+=len(ls); t[3]+=len(v)
    if v: t[0].append(np.median(v)*px); t[1].append(hm)
    print(f"{name:10s} mano {hm/1000:5.2f} µm | app {np.median(v)*px/1000 if v else 0:5.2f} µm (mediana de {len(v)}/{len(ls)})  dif {100*(np.median(v)*px/hm-1) if v else 0:+5.1f}%",flush=True)
for g,(a,h,n,u) in tot.items():
    print(f"== calibre {g}: app {np.mean(a)/1000:.2f} µm, mano {np.mean(h)/1000:.2f} µm, diferencia {100*(np.mean(a)/np.mean(h)-1):+.1f}%, líneas usadas {u}/{n}")
