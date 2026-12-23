"""Benchmark of the manual mode against expert masks on real micrographs.

A simulated user clicks once inside each sampled expert particle (near, not at,
its centre), or draws one line across it. The result is compared with the
expert mask of that particle, and with what a global Otsu threshold followed by
a distance watershed (the usual automatic ImageJ workflow) gives for the same
particle. ImageJ is emulated with scikit-image, and is told the polarity.

Datasets (see validation/data, not committed): BAM TiO2 SEM and TSEM (CC BY-NC-ND,
analysed locally), SEM nanoparticles of Zenodo 23770920 (CC BY 4.0), BBBC039
nuclei, nNPipe HRTEM. Per-particle rows go to WORKDIR only.

Usage:  python manual_benchmark.py WORKDIR [images_per_set] [particles_per_image] [set name part] [all]\n"all": the user also clicks the other particles (as needed to split clusters).
"""

import csv
import math
import sys
import time
from pathlib import Path

import numpy as np
import tifffile
from PIL import Image
from scipy import ndimage as ndi
from skimage import draw, filters, measure, segmentation
from skimage.feature import peak_local_max

from particert.manual import measure_areas, measure_lines
from particert.report import load_gray

D = Path(__file__).resolve().parent / "data"
BAM = D / "bam_tio2" / "Datasets"
NN = D / "nnpipe" / "nNPipe_resources" / "experimental_images"


def labelled(m):
    return measure.label(m, connectivity=1)


def png(p):
    return np.asarray(Image.open(p))


def bam_pairs(kind, masks):
    out = []
    for f in sorted((BAM / "Electron Microscopy Images" / kind).glob("*.tif")):
        m = BAM / "Electron Microscopy Image Masks" / masks / f"{f.stem}_m.tif"
        if m.exists():
            out.append((f, lambda m=m: labelled(tifffile.imread(m) > 0)))
    return out


def sem_np():
    base = D / "zenodo_23770920" / "expert-verified"

    def lab(p):
        a = png(p)
        a = a if a.ndim == 2 else a[..., 0] * 65536 + a[..., 1] * 256 + a[..., 2]
        return a.astype(np.int64) if len(np.unique(a)) > 2 else labelled(a > 0)

    return [(f, lambda f=f: lab(base / "masks" / f"{f.stem}_mask.png")) for f in sorted((base / "images").glob("*.jpg"))]


def bbbc():
    base = D / "bbbc039"

    def lab(p):  # as bbbc039_compare.py: red channel 1 = nucleus, 0 = boundary
        r = png(p)[..., 0]
        out = segmentation.expand_labels(ndi.label(r == 1)[0], distance=2)
        out[r == 0] = 0
        return out

    return [(f, lambda f=f: lab(base / "masks" / f"{f.stem}.png")) for f in sorted((base / "images").glob("*.tif"))
            if (base / "masks" / f"{f.stem}.png").exists()]


def nnpipe(sub):
    out = []
    for f in sorted((NN / sub).rglob("*.tif")):
        if "img" not in f.parts:
            continue
        parts = list(f.parts)
        parts[parts.index("img")] = "gt"
        gt = Path(*parts)
        if not gt.exists():
            found = sorted(gt.parent.glob(f.stem.split(".")[0] + "*"))
            if not found:
                continue
            gt = found[0]

        def lab(p=gt):
            a = tifffile.imread(p)
            return labelled((a if a.ndim == 2 else a[..., 0]) > 0)

        out.append((f, lab))
    return out


CLICK_ALL = False

SETS = {"BAM TiO2 SEM": lambda: bam_pairs("SEM", "TiO2_Masks_Manual_4connected"),
        "BAM TiO2 TSEM": lambda: bam_pairs("TSEM", "TiO2_Masks_TSEM"),
        "SEM nanoparticles (Zenodo)": sem_np,
        "Fluorescence nuclei (BBBC039)": bbbc,
        "HRTEM Au/Ge (nNPipe)": lambda: nnpipe("au_ge"),
        "HRTEM Pd/C (nNPipe)": lambda: nnpipe("pd_c")}


def ecd(area):
    return 2 * math.sqrt(area / math.pi)


def iou(a, b):
    u = np.logical_or(a, b).sum()
    return float(np.logical_and(a, b).sum() / u) if u else 0.0


def min_feret(mask):
    y, x = np.nonzero(mask)
    best = (1e9, 0.0)
    for d in range(0, 180, 3):
        t = math.radians(d)
        p = x * math.cos(t) + y * math.sin(t)
        w = float(p.max() - p.min()) + 1
        if w < best[0]:
            best = (w, t)
    return best


def otsu_labels(a, bright):
    g = filters.gaussian(a, 1, preserve_range=True)
    fg = g > filters.threshold_otsu(g) if bright else g < filters.threshold_otsu(g)
    fg = ndi.binary_fill_holes(fg)
    dist = ndi.distance_transform_edt(fg)
    pk = peak_local_max(dist, min_distance=5, labels=measure.label(fg), exclude_border=False)
    markers = np.zeros(a.shape, int)
    for k, (r, c) in enumerate(pk, 1):
        markers[r, c] = k
    markers = ndi.grey_dilation(markers, size=3)
    return segmentation.watershed(-dist, markers, mask=fg)


def sample(lab, rows, n, rng):
    props = [p for p in measure.regionprops(lab[:rows])
             if p.area >= 80 and p.bbox[0] > 1 and p.bbox[1] > 1 and p.bbox[2] < rows - 1 and p.bbox[3] < lab.shape[1] - 1]
    if len(props) > n:
        props = [props[i] for i in sorted(rng.choice(len(props), n, replace=False))]
    out = []
    for p in props:
        r0, c0, r1, c1 = p.bbox
        m = np.pad(p.image, 1)
        dist = ndi.distance_transform_edt(m)
        # a click anywhere in the inner part of the particle, as a person would
        ys, xs = np.nonzero(dist >= 0.5 * dist.max())
        i = rng.integers(len(ys))
        out.append((p, m[1:-1, 1:-1], (int(xs[i]) - 1 + c0, int(ys[i]) - 1 + r0)))
    return out


def run_set(name, pairs, n_img, n_part, rng):
    if len(pairs) > n_img:
        pairs = [pairs[i] for i in sorted(rng.choice(len(pairs), n_img, replace=False))]
    areas, lines, images, errors = [], [], [], []
    seconds, clicks = 0.0, 0
    for path, get in pairs:
        try:
            a = np.asarray(load_gray(str(path))[0], float)
            lab = get()
        except Exception as e:
            errors.append(f"{path.name}: {e}")
            continue
        if lab.shape[1] != a.shape[1] or lab.shape[0] < a.shape[0]:
            errors.append(f"{path.name}: mask {lab.shape} does not fit image {a.shape}")
            continue
        rows = a.shape[0]
        lab = lab[:rows]
        parts = sample(lab, rows, n_part, rng)
        if not parts:
            continue
        inside, outside = a[lab > 0], a[lab == 0]
        bright = bool(np.median(inside) >= np.median(outside)) if outside.size else True
        base = otsu_labels(a, bright)
        pts = [list(p[2]) for p in parts]
        if CLICK_ALL:  # the user also clicks every other particle (the nearest 80 in total)
            have = {p[0].label for p in parts}
            centres = np.array([p[2] for p in parts], float).mean(axis=0)
            rest = [q for q in measure.regionprops(lab) if q.label not in have and q.area >= 40]
            rest.sort(key=lambda q: math.hypot(q.centroid[1] - centres[0], q.centroid[0] - centres[1]))
            for q in rest[:max(0, 80 - len(pts))]:
                d = ndi.distance_transform_edt(np.pad(q.image, 1))
                r, c = np.unravel_index(int(np.argmax(d)), d.shape)
                pts.append([int(c) - 1 + q.bbox[1], int(r) - 1 + q.bbox[0]])
        # which particles touch another one (within 2 px)
        grown = ndi.grey_dilation(lab, size=(5, 5))
        low = ndi.grey_erosion(np.where(lab > 0, lab, lab.max() + 1), size=(5, 5))
        touching = set(np.unique(lab[(lab > 0) & ((grown != lab) | (low < lab))]).tolist())
        t = time.time()
        try:
            res = measure_areas(str(path), pts, 1.0)
            meas = res["measurements"]
        except ValueError as e:
            res, meas = None, []
            errors.append(f"{path.name}: {e}")
        seconds += time.time() - t
        clicks += len(pts)
        drawn = []
        for m in meas:
            o = np.asarray(m["outline"], float)
            mask = np.zeros(a.shape, bool)
            rr, cc = draw.polygon(o[:, 1], o[:, 0], a.shape)
            mask[rr, cc] = True
            mask[o[:, 1].astype(int), o[:, 0].astype(int)] = True
            drawn.append(mask)
        pc_means = []
        for p, m, (x, y) in parts:
            truth = np.zeros(a.shape, bool)
            truth[p.slice] = p.image
            true = ecd(p.area)
            row = dict(set=name, image=path.name, true_px=true, pc=None, pc_iou=0.0, ij=None, ij_iou=0.0,
                       solidity=p.solidity, touching=int(p.label in touching), flagged=0)
            k = next((i for i, d in enumerate(drawn) if d[y, x]), None)
            if k is not None:
                row.update(pc=meas[k]["value_nm"], pc_iou=iou(drawn[k], truth), flagged=int(meas[k]["check"]))
                pc_means.append((meas[k]["value_nm"], true))
            if base[y, x]:
                reg = base == base[y, x]
                row.update(ij=ecd(reg.sum()), ij_iou=iou(reg, truth))
            areas.append(row)
        if res and len(pc_means) >= 2:
            pm, tm = np.mean([v for v, _ in pc_means]), np.mean([v for _, v in pc_means])
            images.append(dict(set=name, image=path.name, pc_mean=pm, true_mean=tm,
                               U=res["result"]["expanded_uncertainty_nm"]))
        # one line across the narrowest direction of each compact particle
        ln, truth_w = [], []
        for p, m, _ in parts:
            if p.solidity < 0.9:
                continue
            w, th = min_feret(p.image)
            cy, cx = p.centroid
            h = 0.85 * w
            ln.append([cx - h * math.cos(th), cy - h * math.sin(th), cx + h * math.cos(th), cy + h * math.sin(th)])
            truth_w.append(w)
        if ln:
            try:
                r = measure_lines(str(path), ln, 1.0)
                for m, w in zip(r["measurements"], truth_w):
                    lines.append(dict(set=name, image=path.name, true_px=w, pc=m["value_nm"] if m["used"] else None))
            except ValueError as e:
                errors.append(f"{path.name} (lines): {e}")
    return areas, lines, images, errors, seconds / max(clicks, 1)


def stats(rows, key, iou_key=None):
    got = [r for r in rows if r[key] is not None]
    err = np.array([r[key] / r["true_px"] - 1 for r in got]) * 100
    s = dict(n=len(rows), found=100 * len(got) / len(rows) if rows else 0)
    if len(got):
        s.update(bias=float(np.median(err)), mae=float(np.median(np.abs(err))), w10=100 * float(np.mean(np.abs(err) <= 10)) * len(got) / len(rows))
    if iou_key:
        good = [r for r in got if r[iou_key] >= 0.5]
        s["right"] = 100 * len(good) / len(rows) if rows else 0
        if good:
            e2 = np.array([r[key] / r["true_px"] - 1 for r in good]) * 100
            s.update(good_bias=float(np.median(e2)), good_mae=float(np.median(np.abs(e2))),
                     iou=float(np.median([r[iou_key] for r in good])))
    return s


def fmt(s):
    return " ".join(f"{k}={v:.1f}" if isinstance(v, float) else f"{k}={v}" for k, v in s.items())


def main():
    work = Path(sys.argv[1])
    work.mkdir(parents=True, exist_ok=True)
    n_img = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    n_part = int(sys.argv[3]) if len(sys.argv) > 3 else 12
    only = sys.argv[4] if len(sys.argv) > 4 else ""
    global CLICK_ALL
    CLICK_ALL = len(sys.argv) > 5 and sys.argv[5] == "all"
    all_a, all_l, all_i, report = [], [], [], []
    for name, pairs in SETS.items():
        if only not in name:
            continue
        areas, lines, images, errors, sec = run_set(name, pairs(), n_img, n_part, np.random.default_rng(7))
        all_a += areas
        all_l += lines
        all_i += images
        block = [f"== {name}: {len({r['image'] for r in areas})} images, {len(areas)} particles, {sec:.2f} s per click"]
        if areas:
            block.append("  area, PartiCert : " + fmt(stats(areas, "pc", "pc_iou")))
            block.append("  area, Otsu (IJ) : " + fmt(stats(areas, "ij", "ij_iou")))
            got = [r for r in areas if r["pc"] is not None]
            if got:
                clean = [r for r in got if not r["flagged"]]
                block.append(f"  flagged to review: {100 * (1 - len(clean) / len(got)):.0f} % of measured; not flagged: "
                             + fmt(stats(clean, "pc", "pc_iou")))
            for label, flag in (("isolated", 0), ("touching", 1)):
                sub = [r for r in areas if r["touching"] == flag]
                if sub:
                    block.append(f"  {label:8s} PartiCert: " + fmt(stats(sub, "pc", "pc_iou")))
                    block.append(f"  {label:8s} Otsu (IJ): " + fmt(stats(sub, "ij", "ij_iou")))
        if lines:
            block.append("  line, PartiCert : " + fmt(stats(lines, "pc")))
        if images:
            d = np.array([100 * (i["pc_mean"] / i["true_mean"] - 1) for i in images])
            cov = np.mean([abs(i["pc_mean"] - i["true_mean"]) <= i["U"] for i in images])
            block.append(f"  per image mean  : median |error| {np.median(np.abs(d)):.1f} %, worst {np.abs(d).max():.0f} %, "
                         f"expert mean inside mean +- U in {100 * cov:.0f} % of {len(images)} images")
        block += [f"  problem: {e}" for e in errors[:5]]
        print("\n".join(block), flush=True)
        report += block
    for fname, rows in (("areas", all_a), ("lines", all_l), ("images", all_i)):
        if rows:
            with open(work / f"{fname}.csv", "w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, rows[0].keys())
                w.writeheader()
                w.writerows(rows)
    (work / "summary.txt").write_text("\n".join(report) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
