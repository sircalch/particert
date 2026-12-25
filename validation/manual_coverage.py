"""Does the uncertainty of the one-click area tool cover the reference value?

For each image, objects of the public annotation are clicked once and the mean
equivalent diameter is compared with the mean of the annotation for the same
objects. Sampling and calibration terms are removed from the stated budget (the
objects are the same and the pixel size is exact here), so what is tested is the
measurement itself: edge, repeatability and segmentation. The annotation has its
own error, which counts against the tool.

Usage:  python manual_coverage.py BANKS_DIR OUT.pkl [images_per_bank] [bank ...]
BANKS_DIR holds emps/x/EMPS, afm/x/SyntheticAFM Datasets and bbbc038/x.
Banks: emps, afm_geometric, afm_bacteria, bbbc038.
"""

import collections
import glob
import json
import math
import pickle
import sys
import warnings

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi

import particert.cellpose_click as C
import particert.manual as M
from particert.report import load_gray

warnings.filterwarnings("ignore")


def pick(rng, seq, n):
    return [seq[i] for i in rng.permutation(len(seq))[:n]]


def images(root, bank, rng, n):
    """(path, list of reference masks) for n images of a bank."""
    if bank == "emps":
        for f in pick(rng, sorted(glob.glob(f"{root}/emps/x/EMPS/*/images/*")), n):
            m = np.asarray(Image.open(f.replace("images", "masks")))
            objs = []
            for v in np.unique(m):
                if v:
                    lab, k = ndi.label(m == v)
                    objs += [lab == i for i in range(1, k + 1)]
            yield f, objs
    elif bank == "bbbc038":
        for d in pick(rng, sorted(glob.glob(f"{root}/bbbc038/x/*")), n):
            f = glob.glob(f"{d}/images/*")
            if f:
                yield f[0], [np.asarray(Image.open(g).convert("L")) > 0 for g in glob.glob(f"{d}/masks/*")]
    else:
        kind = "geometric" if bank == "afm_geometric" else "bacillus_coccus"
        d = f"{root}/afm/x/SyntheticAFM Datasets/real_labeled/real_{kind}"
        with open(f"{d}/_annotations.coco.json", encoding="utf-8") as h:
            j = json.load(h)
        anns = collections.defaultdict(list)
        for a in j["annotations"]:
            anns[a["image_id"]].append(a)
        for i in pick(rng, j["images"], n):
            objs = []
            for a in anns[i["id"]]:
                im = Image.new("1", (i["width"], i["height"]), 0)
                dr = ImageDraw.Draw(im)
                for s in a["segmentation"]:
                    dr.polygon(s, fill=1, outline=1)
                objs.append(np.asarray(im, bool))
            yield f"{d}/{i['file_name']}", objs


def main():
    root, out = sys.argv[1], sys.argv[2]
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    banks = sys.argv[4:] or ["emps", "afm_geometric", "afm_bacteria", "bbbc038"]
    rows = []
    for bank in banks:
        rng = np.random.default_rng(11)
        for k, (f, objs) in enumerate(images(root, bank, rng, n)):
            shape = load_gray(f)[0].shape
            h = shape[0]
            cand = []
            for o in objs:
                if o.shape[1] != shape[1] or o.shape[0] < h:
                    continue
                o = o[:h]
                if o.sum() >= 150 and not (o[0].any() or o[-1].any() or o[:, 0].any() or o[:, -1].any()):
                    cand.append(o)
            if not cand:
                continue
            sel = pick(rng, cand, 6)
            pts = []
            for o in sel:
                d = ndi.distance_transform_edt(o)
                y, x = np.unravel_index(d.argmax(), o.shape)
                pts.append([int(x), int(y)])
            for name, fn in (("classic", M.measure_areas), ("cellpose", C.measure_areas_cellpose)):
                try:
                    cert = fn(f, pts, 1.0)
                except ValueError:
                    continue
                got, ref, good = [], [], 0
                for o, (x, y) in zip(sel, pts):
                    q = next((m for m in cert["measurements"] if m["point"] == [x, y]), None)
                    if q is None or not q.get("used", True):
                        continue
                    mask = C._raster(q["outline"], shape)
                    good += (mask & o).sum() >= 0.5 * (mask | o).sum()
                    got.append(q["value_nm"])
                    ref.append(math.sqrt(4 * o.sum() / math.pi))
                if not got:
                    continue
                terms = {t["source"]: t["u_nm"] for t in cert["uncertainty_budget"] if t["source"] not in ("sampling", "calibration")}
                rows.append({"bank": bank, "method": name, "image": k, "n": len(got), "correct": good,
                             "mean": float(np.mean(got)), "ref": float(np.mean(ref)), "terms": terms})
            if k % 10 == 9:
                print(bank, k + 1, flush=True)
                with open(out, "wb") as h_:
                    pickle.dump(rows, h_)
    with open(out, "wb") as h_:
        pickle.dump(rows, h_)
    report(rows)


def report(rows):
    for bank in dict.fromkeys(r["bank"] for r in rows):
        for name in ("classic", "cellpose"):
            g = [r for r in rows if r["bank"] == bank and r["method"] == name]
            if not g:
                continue
            err = np.array([abs(r["mean"] - r["ref"]) / r["ref"] for r in g])
            u = np.array([2 * math.sqrt(sum(v * v for v in r["terms"].values())) / r["ref"] for r in g])
            print(f"{bank:14s} {name:8s} images={len(g):3d} covered={100 * np.mean(err <= u):3.0f}% "
                  f"median error={100 * np.median(err):.1f}% 95th={100 * np.percentile(err, 95):.0f}% "
                  f"median U={100 * np.median(u):.1f}%")


if __name__ == "__main__":
    main()
# Results, 40 images per bank (2026-12-25), in results/manual_coverage.txt.
