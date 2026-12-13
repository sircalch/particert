"""Prototype: size-selection bias from a spike-in recovery experiment.

Real particles accepted by PartiCert are cut out (with their soft edge),
rescaled to random target sizes and pasted into the same images so that they
touch existing agglomerates. PartiCert is run again; the fraction of spikes
recovered as included particles of the right size gives the capture
probability p(D). The sample mean is then corrected by inverse-probability
weighting (Horvitz-Thompson) and compared with the expert's manual tracing.

BAM data stay local. Usage: python spikein.py [image_list] [rounds]
"""

from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from scipy import ndimage as ndi
from skimage import measure

import particert

HERE = Path(__file__).resolve().parent
SEM = HERE / "data/bam_tio2/Datasets/Electron Microscopy Images/SEM"
MASK = HERE / "data/bam_tio2/Datasets/Electron Microscopy Image Masks/TiO2_Masks_Manual_4connected"
SPIKES_PER_IMAGE = 12
D_RANGE = (40.0, 450.0)          # nm, log-uniform target sizes
import os
OV = tuple(float(v) for v in os.environ.get("SPIKE_OV", "0.05,0.35").split(","))
FAST = dict(bootstrap=200, neck_range=0.0, include_definitional=False)


def load_gray(path, h, w):
    im = Image.open(path)
    im = im.convert("L") if im.mode == "P" else im
    a = np.asarray(im, dtype=np.float64)
    if a.ndim == 3:
        a = a[..., :3].mean(axis=2)
    return a[:h, :w]


def base_run(names, out):
    res = particert.analyze([SEM / n for n in names], out_dir=out, save_masks=True, **FAST)
    return res


def donors_for(gray, lab, parts, bg, fg):
    """Cut-outs (intensity, alpha) of clean included particles."""
    out = []
    for p in parts.itertuples():
        if not p.included or p.solidity < 0.97:
            continue
        own = lab == p.label
        ys, xs = np.nonzero(own)
        y0, y1, x0, x1 = ys.min() - 4, ys.max() + 5, xs.min() - 4, xs.max() + 5
        if y0 < 0 or x0 < 0 or y1 > lab.shape[0] or x1 > lab.shape[1]:
            continue
        sub_own = own[y0:y1, x0:x1]
        others = (lab[y0:y1, x0:x1] > 0) & ~sub_own
        reach = ndi.binary_dilation(sub_own, iterations=3) & ~ndi.binary_dilation(others, iterations=1)
        I = gray[y0:y1, x0:x1]
        alpha = np.clip((I - bg) / max(fg - bg, 1e-6), 0, 1) * reach
        alpha[sub_own] = np.maximum(alpha[sub_own], 0.5)
        out.append((I.copy(), alpha, p.ecd_nm))
    return out


def resize(a, s, order=1):
    return ndi.zoom(a, s, order=order, prefilter=False)


def spike_image(gray, fgmask, donors, px, rng, n):
    img = gray.copy()
    H, W = img.shape
    taken = np.zeros_like(fgmask)
    spikes = []
    for _ in range(n):
        for _try in range(300):
            I, A, d0 = donors[rng.integers(len(donors))]
            dt = float(np.exp(rng.uniform(*np.log(D_RANGE))))
            s = dt / d0
            if not (0.15 < s < 4.0):
                continue
            k = rng.integers(4)
            I2, A2 = np.rot90(resize(I, s), k), np.clip(np.rot90(resize(A, s), k), 0, 1)
            if rng.random() < 0.5:
                I2, A2 = I2[:, ::-1], A2[:, ::-1]
            h, w = A2.shape
            if h < 5 or w < 5 or h > H - 4 or w > W - 4:
                continue
            y, x = rng.integers(2, H - h - 2), rng.integers(2, W - w - 2)
            core = A2 >= 0.5
            area = core.sum()
            if area < 12:
                continue
            ov = fgmask[y:y + h, x:x + w][core].mean()
            if not (OV[0] <= ov <= OV[1]) or taken[y:y + h, x:x + w][core].any():
                continue
            img[y:y + h, x:x + w] = A2 * I2 + (1 - A2) * img[y:y + h, x:x + w]
            taken[y:y + h, x:x + w] |= ndi.binary_dilation(core, iterations=4)
            cy, cx = np.argwhere(core).mean(axis=0)
            spikes.append({"y": y + cy, "x": x + cx, "d_true_nm": 2 * np.sqrt(area / np.pi) * px})
            break
    return img, spikes


def recovered(spikes, parts, px):
    inc = parts[parts.included]
    out = []
    for s in spikes:
        r = 0.5 * s["d_true_nm"] / px
        d = np.hypot(inc.x_px - s["x"], inc.y_px - s["y"])
        ok = (d <= max(0.35 * r, 1.5)) & (np.abs(inc.ecd_nm / s["d_true_nm"] - 1) <= 0.30)
        out.append(bool(ok.any()))
    return out


def fit_logistic(x, y, l2=1e-3):
    """p = 1/(1+exp(-(a + b*log D))) by Newton iterations."""
    X = np.column_stack([np.ones_like(x), x])
    beta = np.zeros(2)
    for _ in range(50):
        p = 1 / (1 + np.exp(-X @ beta))
        g = X.T @ (y - p) - l2 * beta
        Hm = -(X.T * (p * (1 - p))) @ X - l2 * np.eye(2)
        step = np.linalg.solve(Hm, g)
        beta -= step
        if np.abs(step).max() < 1e-8:
            break
    return beta


def expert_mean(names, cert):
    vals = []
    for i in cert["inputs"]:
        if i["file"] not in names:
            continue
        h = i["height_px_analyzed"]
        E = measure.label(np.asarray(Image.open(MASK / (i["file"][:-4] + "_m.tif")))[:h] > 0, connectivity=1)
        H, W = E.shape
        for r in measure.regionprops(E):
            if r.area < 20 or r.bbox[0] == 0 or r.bbox[1] == 0 or r.bbox[2] == H or r.bbox[3] == W:
                continue
            vals.append(2 * np.sqrt(r.area / np.pi) * i["pixel_size_nm"])
    return np.mean(vals), len(vals)


def main():
    names = (HERE / (sys.argv[1] if len(sys.argv) > 1 else "results/manual20_images.txt")).read_text().split()
    rounds = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    rng = np.random.default_rng(7)
    tmp = Path(tempfile.mkdtemp(prefix="pc_spike_"))
    base = base_run(names, tmp / "base")
    cert, parts = base.certificate, base.particles()
    info = {i["file"]: i for i in cert["inputs"]}
    ctx = {}
    for n in names:
        i = info[n]
        lab = np.asarray(Image.open(tmp / "base" / f"{n[:-4]}_labels.tif")).astype(np.int64)
        gray = load_gray(SEM / n, *lab.shape)
        bg, fg = i["background_level"], i["particle_level"]
        fgmask = ndi.gaussian_filter(gray, 1.0) > 0.5 * (bg + fg)
        ctx[n] = (gray, fgmask, donors_for(gray, lab, parts[parts.image == n], bg, fg), i["pixel_size_nm"])
    all_donors = [d for n in names for d in ctx[n][2]]
    rows = []
    for k in range(rounds):
        d = tmp / f"r{k}"
        d.mkdir()
        spiked = {}
        for n in names:
            gray, fgmask, don, px = ctx[n]
            img, sp = spike_image(gray, fgmask, don or all_donors, px, rng, SPIKES_PER_IMAGE)
            Image.fromarray(np.clip(img, 0, 255).astype(np.uint8)).save(d / n)
            spiked[n] = sp
        # analyse each image with its own calibration (metadata is lost when re-saving)
        for n in names:
            r = particert.analyze([d / n], pixel_size_nm=ctx[n][3], **FAST)
            P = r.particles()
            for s, ok in zip(spiked[n], recovered(spiked[n], P, ctx[n][3])):
                rows.append({**s, "image": n, "round": k, "recovered": ok})
        print(f"round {k + 1}/{rounds}: {len(rows)} spikes", flush=True)
    S = pd.DataFrame(rows)
    S.to_csv(HERE / "results/spikein_rows.csv", index=False)

    bins = [40, 80, 120, 160, 200, 250, 300, 400, 460]
    S["bin"] = pd.cut(S.d_true_nm, bins)
    print("\nrecovery by true size (nm):")
    print(S.groupby("bin", observed=True).recovered.agg(["mean", "size"]).to_string())
    beta = fit_logistic(np.log(S.d_true_nm.values), S.recovered.values.astype(float))
    inc = parts[parts.included]
    p = 1 / (1 + np.exp(-(beta[0] + beta[1] * np.log(inc.ecd_nm.values))))
    w = 1 / np.clip(p, 0.02, 1)
    m_raw, m_cor = inc.ecd_nm.mean(), np.sum(w * inc.ecd_nm) / np.sum(w)
    em, en = expert_mean(names, cert)
    print(f"\nlogistic p(D): a={beta[0]:.2f} b={beta[1]:.2f}")
    print(f"PartiCert raw mean   {m_raw:6.1f} nm (n={len(inc)})")
    print(f"PartiCert corrected  {m_cor:6.1f} nm  (effective n={w.sum() ** 2 / (w ** 2).sum():.0f})")
    print(f"expert mean          {em:6.1f} nm (n={en})")
    json.dump({"beta": beta.tolist(), "raw": m_raw, "corrected": m_cor, "expert": em},
              open(HERE / "results/spikein_summary.json", "w"), indent=1)


if __name__ == "__main__":
    main()
