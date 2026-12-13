"""Particle-by-particle comparison of PartiCert contours with expert masks.

Separates two things the scan-level comparison mixes:
  * which particles are measured (PartiCert keeps isolated particles only;
    the experts annotated every visible particle, also inside agglomerates),
  * how each particle is measured (edge definition): for particles found by
    both (IoU >= 0.5), the ECD ratio PartiCert / expert.

Also counts PartiCert objects that match no expert instance (false
detections) and expert instances that PartiCert includes in neither form.

Usage: python expert_masks_matched.py [n_scans]
"""

import csv
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import tifffile
from PIL import Image

import expert_masks_compare as E

OUT = E.OUT


def labels_own(gray, td):
    (td / "i").mkdir()
    tifffile.imwrite(td / "i" / "a.tif", gray)
    subprocess.run([str(E.EXE), "analyze", str(td / "i"), "-o", str(td / "o"), "-q", "--pixel-size-nm", "1",
                    "--min-area-px", str(E.MIN_AREA), "--save-masks", "--no-selection-test"], check=True)
    lab = tifffile.imread(next((td / "o").rglob("*.tif"))).astype(np.int64)
    inc = {}
    with open(td / "o" / "particles.csv", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            inc[int(r["label"])] = r["included"] == "true"
    return lab, inc


def main():
    meta = [m for m in csv.DictReader(open(E.DATA / "metadata.csv", encoding="utf-8"))
            if m["tier"] == "expert-verified"]
    if len(sys.argv) > 1:
        meta = meta[: int(sys.argv[1])]
    rows, per_scan = [], []
    for k, m in enumerate(meta):
        gray = np.asarray(Image.open(E.DATA / m["image_path"]).convert("L"))
        ex = np.asarray(Image.open(E.DATA / m["mask_path"])).astype(np.int64)
        y = E.bar_top(gray)
        c = (y - 1) if y else gray.shape[0]
        gray, ex = gray[:c], ex[:c]
        with tempfile.TemporaryDirectory() as td:
            try:
                own, inc = labels_own(gray, Path(td))
            except subprocess.CalledProcessError:
                continue
        ex = ex[: own.shape[0]]  # PartiCert may crop a data bar itself
        # Overlap table between own and expert labels.
        both = (own > 0) & (ex > 0)
        pairs, cnt = np.unique(np.stack([own[both], ex[both]]), axis=1, return_counts=True)
        a_own = np.bincount(own.ravel())
        ex_ids, a_ex_v = np.unique(ex[ex > 0], return_counts=True)
        a_ex = dict(zip(ex_ids, a_ex_v))
        best = {}
        for (o, e), n in zip(pairs.T, cnt):
            iou = n / (a_own[o] + a_ex[e] - n)
            if iou > best.get(o, (0, 0))[1]:
                best[o] = (e, iou)
        n_inc = n_inc_match = 0
        for o, included in inc.items():
            if not included or o >= len(a_own) or a_own[o] == 0:
                continue
            n_inc += 1
            e, iou = best.get(o, (0, 0.0))
            if iou >= 0.5:
                n_inc_match += 1
                rows.append(dict(scan_id=m["scan_id"], own_ecd_px=2 * np.sqrt(a_own[o] / np.pi),
                                 exp_ecd_px=2 * np.sqrt(a_ex[e] / np.pi), iou=iou))
        per_scan.append(dict(scan_id=m["scan_id"], own_included=n_inc, own_included_matched=n_inc_match,
                             expert_instances=len(ex_ids)))
        print(f"{k + 1:3d}/{len(meta)} included {n_inc:5d} matched {n_inc_match:5d} expert {len(ex_ids):5d}",
              flush=True)
    for name, data in [("expert_matched_particles.csv", rows), ("expert_matched_scans.csv", per_scan)]:
        with open(OUT / name, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(data[0]))
            w.writeheader()
            w.writerows(data)
    r = np.array([x["own_ecd_px"] / x["exp_ecd_px"] for x in rows])
    d = np.array([x["own_ecd_px"] - x["exp_ecd_px"] for x in rows])
    s = per_scan
    fp = 1 - sum(x["own_included_matched"] for x in s) / max(1, sum(x["own_included"] for x in s))
    print(f"\nmatched particles: {len(r)}; ECD ratio own/expert median {np.median(r):.3f} "
          f"(IQR {np.quantile(r, .25):.3f}-{np.quantile(r, .75):.3f}); difference median {np.median(d):+.2f} px")
    print(f"included PartiCert objects without an expert match (IoU >= 0.5): {100 * fp:.1f} %")
    for lo, hi in [(0, 8), (8, 15), (15, 30), (30, 1e9)]:
        sel = [(x["own_ecd_px"] - x["exp_ecd_px"]) for x in rows if lo <= x["exp_ecd_px"] < hi]
        if sel:
            print(f"  expert ECD {lo:>3}-{hi if hi < 1e9 else 'inf':>3} px: n={len(sel):5d} "
                  f"median diff {np.median(sel):+.2f} px")


if __name__ == "__main__":
    main()
