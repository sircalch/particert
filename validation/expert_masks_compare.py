"""PartiCert's own segmentation vs expert-verified instance masks.

Data: Possart et al., "SEM Nanoparticle Instance Segmentation Reference
Data" (Zenodo 10.5281/zenodo.23770920, CC BY 4.0), expert-verified tier:
153 SEM scans (from Aversa et al. 2018) with double-annotated, adjudicated
instance masks.

For every scan the image and its mask are cropped above the microscope's
data bar (an opaque overlay that hides part of the field), then PartiCert is
run twice with identical settings:
  * own:    PartiCert's segmentation and full uncertainty budget,
  * expert: the same pipeline measuring the expert instances (--masks).
Sizes are in pixels (--pixel-size-nm 1): no scale is needed to compare two
segmentations of the same image.

Questions:
  1. Does mean ± U of the own segmentation contain the expert mean?
  2. When it does not, did PartiCert refuse to certify (selection test,
     incomplete budget) — i.e. does it know when it fails?

Usage: python expert_masks_compare.py [data_dir]
"""

import csv
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import tifffile
from PIL import Image

HERE = Path(__file__).resolve().parent
EXE = HERE.parent / "particert" / "target" / "release" / "particert.exe"
DATA = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "data" / "zenodo_23770920"
OUT = HERE / "results"
MIN_AREA = 8


def bar_top(gray):
    """First row (below mid-height) of the opaque white data bar, or None."""
    white = (gray > 235).mean(axis=1)
    rows = np.nonzero(white > 0.4)[0]
    rows = rows[rows > gray.shape[0] // 2]
    return int(rows[0]) if len(rows) else None


def run(img_dir, out, masks=None):
    cmd = [str(EXE), "analyze", str(img_dir), "--out", str(out), "--quiet",
           "--pixel-size-nm", "1", "--min-area-px", str(MIN_AREA), "--bootstrap", "1000"]
    if masks:
        cmd += ["--masks", str(masks)]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        return None, p.stderr.strip().splitlines()[-1] if p.stderr.strip() else f"exit {p.returncode}"
    return json.loads((out / "certificate.json").read_text(encoding="utf-8")), None


def main():
    meta = list(csv.DictReader(open(DATA / "metadata.csv", encoding="utf-8")))
    meta = [m for m in meta if m["tier"] == "expert-verified"]
    if len(sys.argv) > 2:
        meta = meta[: int(sys.argv[2])]
    rows = []
    for i, m in enumerate(meta):
        gray = np.asarray(Image.open(DATA / m["image_path"]).convert("L"))
        mask = np.asarray(Image.open(DATA / m["mask_path"])).astype(np.uint16)
        y = bar_top(gray)
        crop = (y - 1) if y else gray.shape[0]
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            (td / "img").mkdir()
            (td / "msk").mkdir()
            tifffile.imwrite(td / "img" / f"{m['scan_id']}.tif", gray[:crop])
            tifffile.imwrite(td / "msk" / f"{m['scan_id']}.tif", mask[:crop])
            own, e1 = run(td / "img", td / "o1")
            exp, e2 = run(td / "img", td / "o2", td / "msk")
        r = dict(scan_id=m["scan_id"], stage=m["stage"], n_instances_full=int(m["n_instances"]),
                 crop_rows=crop, own_error=e1, expert_error=e2)
        if own:
            R = own["result"]
            terms = {t["source"]: t["u_nm"] for t in own["uncertainty_budget"]}
            r.update(own_mean=R["mean_ecd_nm"], own_U=R["expanded_uncertainty_nm"], own_k=R["coverage_factor"],
                     own_n=R["n_particles"], own_certified=R["certified"],
                     own_budget_complete=R["budget_complete"],
                     own_selective=bool((own.get("selection_test") or {}).get("size_selective", False)),
                     own_range=R["population_mean_range_nm"], own_dominant=own["dominant_source"],
                     own_excluded_aggregates=own["excluded"]["aggregates"],
                     own_agg_area_frac=own.get("unresolved_aggregates", {}).get("area_fraction"),
                     own_median_px=own["distribution_nm"]["nominal"]["median"],
                     **{f"u_{k}": v for k, v in terms.items()})
        if exp:
            R = exp["result"]
            r.update(exp_mean=R["mean_ecd_nm"], exp_U=R["expanded_uncertainty_nm"], exp_n=R["n_particles"])
        if own and exp:
            d = r["own_mean"] - r["exp_mean"]
            r["diff_rel"] = d / r["exp_mean"]
            r["covered"] = abs(d) <= r["own_U"]
            # Covered by the combined interval of the two measurements.
            r["covered_joint"] = abs(d) <= np.hypot(r["own_U"], r["exp_U"])
            if r["own_range"]:
                lo, hi = r["own_range"]
                r["in_range"] = lo <= r["exp_mean"] <= hi
        rows.append(r)
        print(f"{i + 1:3d}/{len(meta)} {m['scan_id'][:14]} own "
              f"{r.get('own_mean', float('nan')):6.2f}±{r.get('own_U', float('nan')):5.2f} "
              f"(n={r.get('own_n', 0)}, {'cert' if r.get('own_certified') else 'NOT'}) "
              f"expert {r.get('exp_mean', float('nan')):6.2f} (n={r.get('exp_n', 0)}) "
              f"{'' if 'covered' not in r else ('ok' if r['covered'] else 'MISS')} {e1 or ''} {e2 or ''}",
              flush=True)
    OUT.mkdir(exist_ok=True)
    keys = sorted({k for r in rows for k in r})
    with open(OUT / f"expert_masks_rows{os.environ.get('PC_TAG', '')}.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
