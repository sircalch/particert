"""One click on real gold nanorods (TEM) and CsPbBr3 nanocrystals (STEM).

Images (CC BY 4.0, not in this repository), under data/banks_014/dev:
  rods/     .dm4 of Figures 3g and 5d of zenodo.org/records/5720202
  cspbbr3/x .dm3 (Rhombic, Frame) and ImageJ masks of zenodo.org/records/14911318
These images were used to improve the program: this is not the final check.
Figures S7 and S8 and the Rectangular images are kept unseen for it.

Rods are compared with a plain threshold (Otsu) of the same particle, which is
reliable on these images; the published means are of other particles. Crystals
are compared with the ImageJ mask of the authors, itself a threshold after a
band-pass filter, not a hand tracing.

    python real_rods_crystals.py rods|crystals [part of 4]
"""
import glob
import re
import sys
import warnings
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi

from particert.manual import _open, _solidity, measure_areas

warnings.filterwarnings("ignore")
DEV = Path(__file__).parent / "data" / "banks_014" / "dev"


def otsu(v):
    h, b = np.histogram(v, 256)
    m, n = (b[1:] + b[:-1]) / 2, h.cumsum()
    s = (h * m).cumsum()
    with np.errstate(all="ignore"):
        return m[np.nanargmax(n * (n[-1] - n) * (s / n - (s[-1] - s) / (n[-1] - n)) ** 2)]


def drawn(outline, shape):
    im = Image.new("1", shape[::-1])
    ImageDraw.Draw(im).polygon([tuple(p) for p in outline], fill=1, outline=1)
    return np.asarray(im)


def separate(lab, least, solid, longest=99):
    for i, sl in enumerate(ndi.find_objects(lab), 1):
        g = lab[sl] == i
        h, w = g.shape
        if g.sum() < least or min(sl[0].start, sl[1].start) < 8 or sl[0].stop > lab.shape[0] - 8 \
                or sl[1].stop > lab.shape[1] - 8 or _solidity(g) < solid or max(h, w) > longest * min(h, w):
            continue
        yield i, sl, g


def click(path, x, y, truth):
    """(certificate row or None, overlap with the reference)"""
    try:
        m = measure_areas(path, [[x, y]])["measurements"][0]
    except ValueError:
        return None, 0.0
    d = drawn(m["outline"], truth.shape)
    return m, float((d & truth).sum() / (d | truth).sum())


def length_width(g):
    ys, xs = np.nonzero(g)
    p = np.stack([xs - xs.mean(), ys - ys.mean()], 1)
    u = p @ np.linalg.eigh(np.cov(p.T))[1][:, 1]
    half = (u.max() - u.min()) / 2
    return 2 * half + 1, (np.abs(u - (u.max() + u.min()) / 2) < 0.4 * half).sum() / (0.8 * half)


def main(kind, part):
    rng = np.random.default_rng(0)
    rows = []
    if kind == "rods":
        for f in sorted(glob.glob(str(DEV / "rods" / "Figure_[35]*.dm4")))[part]:
            a, px, *_ = _open(f, None)
            s = ndi.gaussian_filter(np.asarray(a, float), 2)
            lab = ndi.label(ndi.binary_fill_holes(s < otsu(s)))[0]
            found = list(separate(lab, 5000, 0.95))
            usual = np.median([g.sum() for _, _, g in found])
            found = [q for q in found if 0.6 < q[2].sum() / usual < 1.6]  # not two rods joined
            for k in rng.permutation(len(found))[:6]:
                i, sl, g = found[k]
                d = ndi.distance_transform_edt(np.pad(g, 1))[1:-1, 1:-1]
                ys, xs = np.nonzero(d > 0.5 * d.max())
                j = rng.integers(len(ys))
                m, o = click(f, int(xs[j]) + sl[1].start, int(ys[j]) + sl[0].start, lab == i)
                ln, wd = length_width(g)
                rows.append((o, m and m["check"], m and m["length_nm"] / (ln * px), m and m["width_nm"] / (wd * px)))
    else:
        for f in sorted(glob.glob(str(DEV / "cspbbr3" / "x" / "*.dm3")))[part]:
            mask = glob.glob(str(DEV / "cspbbr3" / "x" / "**" / "Measurements" / (Path(f).stem + "-2.tif")), recursive=True)
            if not mask:
                continue
            px = _open(f, None)[1]
            ref = np.asarray(Image.open(mask[0]).convert("L")) > 127
            lab = ndi.label(ref if ref.mean() < 0.6 else ~ref)[0]
            found = list(separate(lab, 300, 0.92, 1.5))
            for k in rng.permutation(len(found))[:6]:
                i, sl, g = found[k]
                y, x = ndi.center_of_mass(g)
                m, o = click(f, x + sl[1].start, y + sl[0].start, lab == i)
                r = m and m["value_nm"] / px / (2 * np.sqrt(g.sum() / np.pi))
                rows.append((o, m and m["check"], r, None))
    for r in rows:
        print(kind, *("-" if v is None else f"{v:.3f}" if not isinstance(v, bool) else v for v in r))


def summary(lines):
    for kind in ("rods", "crystals"):
        r = [q.split()[1:] for q in lines if q.startswith(kind + " ")]
        if not r:
            continue
        got = [q for q in r if q[1] != "-"]
        right = [q for q in got if float(q[0]) >= 0.5]
        plain = [q for q in got if q[1] == "False"]
        print(f"{kind}: {len(r)} clicks, {len(got)} measured, {len(right)} on the right object; "
              f"{len(plain)} without a mark, {sum(float(q[0]) >= 0.5 for q in plain)} of them right")
        for name, k in (("length", 2), ("width", 3)) if kind == "rods" else (("diameter", 2),):
            v = np.array([float(q[k]) for q in right])
            print(f"  {name} / reference: median {np.median(v):.3f}, 5-95 % {np.percentile(v, 5):.3f}-{np.percentile(v, 95):.3f}")


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary(sys.stdin.read().splitlines())
    else:
        i = int(sys.argv[2]) if len(sys.argv) > 2 else None
        main(sys.argv[1], slice(i, None, 4) if i is not None else slice(None))
