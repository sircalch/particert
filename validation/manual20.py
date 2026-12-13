"""Manual-style validation of PartiCert on 20 BAM TiO2 SEM images.

Three checks, independent of PartiCert's own edge code:

1. Line-profile calipers (the microscopist's line tool, ISO 21363 style): for a
   random sample of included particles, four intensity profiles through the
   centre (0, 45, 90, 135 deg); the width is read where the profile crosses 50 %
   between local background and particle plateau. The same four lines are also
   read on PartiCert's mask and on the expert's manual mask, so all three widths
   refer to exactly the same chords.
2. Contact sheets (raw crop | PartiCert outline) for a visual audit of each
   sampled particle, including some objects flagged as aggregates.
3. Agreement with the expert's manual tracing (BAM, 4-connected masks).

The BAM data are CC BY-NC-ND: everything here stays local (results/manual20/
is git-ignored). Run:  python manual20.py
"""

from __future__ import annotations

import csv
import json
import random
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi
from skimage import measure

import particert

HERE = Path(__file__).resolve().parent
SEM = HERE / "data/bam_tio2/Datasets/Electron Microscopy Images/SEM"
MASK = HERE / "data/bam_tio2/Datasets/Electron Microscopy Image Masks/TiO2_Masks_Manual_4connected"
OUT = HERE / "results/manual20"
N_INCLUDED = 10      # sampled included particles per image
N_OTHER = 4          # sampled aggregates / filtered objects per image (visual audit only)
ANGLES = (0.0, 45.0, 90.0, 135.0)
STEP = 0.25          # px along each profile


def load_gray(path: Path, h: int, w: int) -> np.ndarray:
    im = Image.open(path)
    im = im.convert("L") if im.mode == "P" else im
    a = np.asarray(im, dtype=np.float64)
    if a.ndim == 3:
        a = a[..., :3].mean(axis=2)
    return a[:h, :w]


def chord(img, cy, cx, ang, half):
    t = np.arange(-half, half + STEP, STEP)
    th = np.deg2rad(ang)
    ys, xs = cy + t * np.sin(th), cx + t * np.cos(th)
    return t, ys, xs


def mask_width(mask, cy, cx, ang, half):
    """Width of the connected run of `mask` containing the centre along one chord."""
    t, ys, xs = chord(mask, cy, cx, ang, half)
    v = ndi.map_coordinates(mask.astype(np.float32), [ys, xs], order=0, mode="constant") > 0.5
    c = len(t) // 2
    if not v[c]:
        return np.nan
    lo = c
    while lo > 0 and v[lo - 1]:
        lo -= 1
    hi = c
    while hi < len(v) - 1 and v[hi + 1]:
        hi += 1
    if lo == 0 or hi == len(v) - 1:
        return np.nan
    return (hi - lo + 1) * STEP


def profile_width(smooth, bg, cy, cx, ang, half, r_est):
    """Width at 50 % between background and the profile's central plateau."""
    t, ys, xs = chord(smooth, cy, cx, ang, half)
    p = ndi.map_coordinates(smooth, [ys, xs], order=1, mode="nearest")
    core = np.abs(t) <= 0.5 * r_est
    plateau = np.median(p[core])
    if plateau <= bg:
        return np.nan
    lvl = 0.5 * (bg + plateau)
    c = len(t) // 2
    ends = []
    for direction in (-1, 1):
        i = c
        while 0 < i < len(p) - 1 and p[i] >= lvl:
            i += direction
        if i in (0, len(p) - 1):
            return np.nan
        j = i - direction                     # last sample above the level
        f = (p[j] - lvl) / (p[j] - p[i])      # linear interpolation between j and i
        ends.append(t[j] + direction * f * STEP)
    return ends[1] - ends[0]


def local_background(img, cy, cx, r, other):
    yy, xx = np.ogrid[: img.shape[0], : img.shape[1]]
    d = np.hypot(yy - cy, xx - cx)
    ring = (d >= 1.5 * r) & (d <= 1.5 * r + 8) & ~other
    vals = img[ring]
    if vals.size < 30:
        return np.nan
    return float(np.percentile(vals, 25))


def crop_tile(gray, lab, label, cy, cx, r, size=128):
    half = int(max(12, 1.6 * r))
    y0, x0 = int(round(cy)) - half, int(round(cx)) - half
    pad = half + 2
    g = np.pad(gray, pad, mode="edge")[y0 + pad:y0 + pad + 2 * half, x0 + pad:x0 + pad + 2 * half]
    L = np.pad(lab, pad)[y0 + pad:y0 + pad + 2 * half, x0 + pad:x0 + pad + 2 * half]
    lo, hi = np.percentile(gray, [0.5, 99.5])
    g8 = np.clip((g - lo) / max(hi - lo, 1) * 255, 0, 255).astype(np.uint8)
    raw = Image.fromarray(g8).resize((size, size), Image.NEAREST).convert("RGB")
    over = np.stack([g8] * 3, axis=-1)
    own = L == label
    edge = own & ~ndi.binary_erosion(own)
    others = (L > 0) & ~own
    oedge = others & ~ndi.binary_erosion(others)
    over[oedge] = (90, 90, 255)
    over[edge] = (0, 230, 0)
    ov = Image.fromarray(over).resize((size, size), Image.NEAREST)
    tile = Image.new("RGB", (2 * size + 4, size + 16), "white")
    tile.paste(raw, (0, 16))
    tile.paste(ov, (size + 4, 16))
    return tile


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    names = (HERE / "results/manual20_images.txt").read_text().split()
    paths = [SEM / n for n in names]
    res = particert.analyze(paths, out_dir=OUT, save_masks=True)
    (OUT / "headline.txt").write_text(res.summary, encoding="utf-8")
    parts = res.particles()
    px_of = {i["file"]: i["pixel_size_nm"] for i in res.certificate["inputs"]}

    rng = random.Random(20261212)
    rows, audit = [], []
    for name in names:
        stem = name[:-4]
        lab = np.asarray(Image.open(OUT / f"{stem}_labels.tif")).astype(np.int64)
        h, w = lab.shape
        gray = load_gray(SEM / name, h, w)
        smooth = ndi.gaussian_filter(gray, 1.0)
        exp = measure.label(np.asarray(Image.open(MASK / f"{stem}_m.tif"))[:h, :w] > 0, connectivity=1)
        px = px_of[name]
        P = parts[parts.image == name]
        inc = P[P.included].to_dict("records")
        oth = P[~P.included & ~P.touches_border].to_dict("records")
        sample = rng.sample(inc, min(N_INCLUDED, len(inc)))
        other = rng.sample(oth, min(N_OTHER, len(oth)))
        tiles = []
        for kind, group in (("included", sample), ("other", other)):
            for p in group:
                cy, cx, l = p["y_px"], p["x_px"], int(p["label"])
                r = 0.5 * p["ecd_nm"] / px
                tiles.append((kind, p, crop_tile(gray, lab, l, cy, cx, r)))
                if kind != "included":
                    continue
                half = 1.6 * r + 10
                bg = local_background(smooth, cy, cx, r, lab > 0)
                e_lab = exp[int(round(cy)), int(round(cx))]
                rec = {"image": name, "label": l, "px_nm": px, "ecd_particert_nm": p["ecd_nm"],
                       "feret_mean_particert_nm": 0.5 * (p["feret_max_nm"] + p["feret_min_nm"]),
                       "solidity": p["solidity"], "expert_label": int(e_lab)}
                if e_lab:
                    rec["ecd_expert_nm"] = 2 * np.sqrt((exp == e_lab).sum() / np.pi) * px
                for a in ANGLES:
                    rec[f"w{int(a)}_profile"] = profile_width(smooth, bg, cy, cx, a, half, r) * px
                    rec[f"w{int(a)}_particert"] = mask_width(lab == l, cy, cx, a, half) * px
                    rec[f"w{int(a)}_expert"] = (mask_width(exp == e_lab, cy, cx, a, half) * px
                                                if e_lab else np.nan)
                for src in ("profile", "particert", "expert"):
                    ws = [rec[f"w{int(a)}_{src}"] for a in ANGLES]
                    rec[f"mean_chord_{src}_nm"] = float(np.mean(ws)) if np.all(np.isfinite(ws)) else np.nan
                rows.append(rec)
        # contact sheet: two tiles per row
        cols, tw, th = 2, tiles[0][2].width if tiles else 0, tiles[0][2].height if tiles else 0
        if tiles:
            sheet = Image.new("RGB", (cols * (tw + 10), ((len(tiles) + 1) // 2) * (th + 6)), "white")
            dr = ImageDraw.Draw(sheet)
            for i, (kind, p, t) in enumerate(tiles):
                x, y = (i % cols) * (tw + 10), (i // cols) * (th + 6)
                sheet.paste(t, (x, y))
                tag = "INC" if kind == "included" else ("AGG" if p["aggregate"] else "FRAG" if p.get("fragment") else "FILT")
                dr.text((x + 2, y + 2), f"{i + 1:02d} {tag} #{int(p['label'])} ECD {p['ecd_nm']:.0f} nm sol {p['solidity']:.2f}",
                        fill="black")
                audit.append({"image": name, "tile": i + 1, "label": int(p["label"]), "kind": tag,
                              "ecd_nm": p["ecd_nm"], "solidity": p["solidity"], "verdict": ""})
            sheet.save(OUT / f"sheet_{stem}.png")

    keys = sorted({k for r in rows for k in r}, key=lambda k: (k not in ("image", "label"), k))
    with open(OUT / "chords.csv", "w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=keys)
        wr.writeheader()
        wr.writerows(rows)
    with open(OUT / "audit.csv", "w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(audit[0]))
        wr.writeheader()
        wr.writerows(audit)
    summarize(rows)


def rel(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    ok = np.isfinite(a) & np.isfinite(b) & (b > 0)
    d = 100 * (a[ok] - b[ok]) / b[ok]
    return d, ok.sum()


def line(label, d, n):
    q = np.percentile(d, [25, 50, 75])
    return f"{label:<46} n={n:<4} median {q[1]:+6.2f} %   IQR {q[0]:+6.2f} .. {q[2]:+6.2f} %   mean {d.mean():+6.2f} %"


def summarize(rows):
    g = lambda k: [r.get(k, np.nan) for r in rows]
    out = ["Manual-style validation, 20 BAM TiO2 SEM images", ""]
    out.append(line("PartiCert mask chord vs line-profile 50 % chord", *rel(g("mean_chord_particert_nm"), g("mean_chord_profile_nm"))))
    out.append(line("Expert mask chord vs line-profile 50 % chord", *rel(g("mean_chord_expert_nm"), g("mean_chord_profile_nm"))))
    out.append(line("PartiCert mask chord vs expert mask chord", *rel(g("mean_chord_particert_nm"), g("mean_chord_expert_nm"))))
    out.append(line("PartiCert ECD vs expert ECD (same particle)", *rel(g("ecd_particert_nm"), g("ecd_expert_nm"))))
    a, b = np.array(g("mean_chord_particert_nm"), float), np.array(g("mean_chord_profile_nm"), float)
    ok = np.isfinite(a) & np.isfinite(b)
    out.append(f"\nr (PartiCert chord, profile chord) = {np.corrcoef(a[ok], b[ok])[0, 1]:.3f}")
    a2 = np.array(g("mean_chord_expert_nm"), float)
    ok2 = np.isfinite(a2) & np.isfinite(b)
    out.append(f"r (expert chord, profile chord)    = {np.corrcoef(a2[ok2], b[ok2])[0, 1]:.3f}")
    nomatch = sum(1 for r in rows if not r["expert_label"])
    out.append(f"sampled included particles: {len(rows)}; centre not inside any expert particle: {nomatch}")
    text = "\n".join(out)
    (OUT / "chords_summary.txt").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
