"""At which contrast level do expert annotators put the particle edge?

For every expert instance (not touching the border, area >= 8 px) of the 153
expert-verified SEM scans (Possart et al., Zenodo 10.5281/zenodo.23770920,
CC BY 4.0), the image is smoothed as PartiCert does (Gaussian sigma 1 px) and
normalised locally, n = (I - bg) / (peak - bg), with PartiCert's definitions:
bg = median of the non-particle pixels in a ring around the particle, peak =
median of the core (pixels within half the equivalent radius of the centroid).

The equivalent edge level f* is the threshold on n at which the particle's
area equals the expert's traced area: the A-th largest n among the pixels of
the expert mask dilated by 3 px (other particles excluded), A = expert area.
f* = 0.5 means the expert traced at half the contrast (PartiCert's default
edge); smaller f* means a larger, outer outline.

Scans are split into two halves by a hash of their id (calibration /
validation) so that anything chosen from this study can be tested on data
it was not chosen on.

Usage: python edge_level_study.py
"""

import csv
import hashlib
import sys
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage as ndi

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from expert_masks_compare import bar_top, MIN_AREA  # noqa: E402

DATA = HERE / "data" / "zenodo_23770920"
RES = HERE / "results"


def half(scan_id: str) -> str:
    return "cal" if hashlib.sha256(scan_id.encode()).digest()[0] % 2 == 0 else "val"


def study_scan(gray, lab):
    img = ndi.gaussian_filter(gray.astype(np.float64), 1.0)
    h, w = lab.shape
    out = []
    objs = ndi.find_objects(lab)
    for l, sl in enumerate(objs, 1):
        if sl is None:
            continue
        ys, xs = sl
        if ys.start == 0 or xs.start == 0 or ys.stop == h or xs.stop == w:
            continue
        m = lab[sl] == l
        area = int(m.sum())
        if area < MIN_AREA:
            continue
        r = np.sqrt(area / np.pi)
        mg = int(np.ceil(r)) + 6
        y0, y1 = max(0, ys.start - mg), min(h, ys.stop + mg)
        x0, x1 = max(0, xs.start - mg), min(w, xs.stop + mg)
        L = lab[y0:y1, x0:x1]
        I = img[y0:y1, x0:x1]
        me = L == l
        # core: within half the equivalent radius of the centroid
        yy, xx = np.nonzero(me)
        cy, cx = yy.mean(), xx.mean()
        d2 = (yy - cy) ** 2 + (xx - cx) ** 2
        order = np.argsort(d2)
        n_core = min(len(order), max(5, int((d2 <= (0.5 * r) ** 2).sum())))
        peak = np.median(I[yy[order[:n_core]], xx[order[:n_core]]])
        # background: unlabelled pixels outside the box grown by half the margin
        near = np.zeros_like(me)
        hm = mg // 2
        near[max(0, ys.start - y0 - hm): ys.stop - y0 + hm, max(0, xs.start - x0 - hm): xs.stop - x0 + hm] = True
        bgpix = I[(L == 0) & ~near]
        if len(bgpix) < 8:
            continue
        bg = np.median(bgpix)
        contrast = peak - bg
        sigma = 1.4826 * np.median(np.abs(bgpix - bg))
        if abs(contrast) < 1e-6:
            continue
        n = (I - bg) / contrast
        allowed = ndi.binary_dilation(me, iterations=3) & ((L == 0) | me)
        vals = np.sort(n[allowed])[::-1]
        if area > len(vals):
            continue
        f_star = float(vals[area - 1])
        out.append(dict(ecd_px=2 * r, f_star=f_star, contrast=float(contrast),
                        rose=float(abs(contrast) / sigma * np.sqrt(area)) if sigma > 0 else np.inf))
    return out


def main():
    meta = [m for m in csv.DictReader(open(DATA / "metadata.csv", encoding="utf-8")) if m["tier"] == "expert-verified"]
    rows = []
    for m in meta:
        gray = np.asarray(Image.open(DATA / m["image_path"]).convert("L"))
        lab = np.asarray(Image.open(DATA / m["mask_path"])).astype(np.int32)
        y = bar_top(gray)
        crop = (y - 1) if y else gray.shape[0]
        for p in study_scan(gray[:crop], lab[:crop]):
            rows.append(dict(scan_id=m["scan_id"], half=half(m["scan_id"]), **p))
    RES.mkdir(exist_ok=True)
    with open(RES / "edge_level_particles.csv", "w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    f = np.array([r["f_star"] for r in rows])
    d = np.array([r["ecd_px"] for r in rows])
    lines = [f"{len(rows)} expert particles in {len({r['scan_id'] for r in rows})} scans",
             f"equivalent edge level f*: median {np.median(f):.3f}, IQR {np.percentile(f, 25):.3f}..{np.percentile(f, 75):.3f}"]
    per_scan = {}
    for r in rows:
        per_scan.setdefault((r["half"], r["scan_id"]), []).append(r["f_star"])
    for hname in ("cal", "val"):
        s = [np.median(v) for (hh, _), v in per_scan.items() if hh == hname]
        lines.append(f"  {hname}: {len(s)} scans, per-scan median f*: median {np.median(s):.3f}, "
                     f"IQR {np.percentile(s, 25):.3f}..{np.percentile(s, 75):.3f}, 5-95 % {np.percentile(s, 5):.3f}..{np.percentile(s, 95):.3f}")
    for lo, hi in [(0, 10), (10, 20), (20, 40), (40, 80), (80, 1e9)]:
        k = (d >= lo) & (d < hi)
        if k.sum():
            lines.append(f"  ECD {lo:>3}-{hi if hi < 1e9 else 'inf'} px: n {k.sum():5d}, f* median {np.median(f[k]):.3f}, "
                         f"IQR {np.percentile(f[k], 25):.3f}..{np.percentile(f[k], 75):.3f}")
    txt = "\n".join(lines)
    print(txt)
    (RES / "edge_level_summary.txt").write_text(txt + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
