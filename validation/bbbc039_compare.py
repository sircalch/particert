"""PartiCert on fluorescence light microscopy: own segmentation vs expert
instance masks (BBBC039).

Data: BBBC039v1, Caicedo et al. (2019), Broad Bioimage Benchmark
Collection (Ljosa et al., Nat. Methods 2012), CC0: 200 fields of
Hoechst-stained U2OS nuclei (16-bit, 520 x 696 px) with manually
annotated instance masks. Red channel of the mask PNG: 1 = nucleus,
2 and 3 = boundary pixels separating touching nuclei; the nuclei are
labelled from 1 and then grown back into the boundary pixels (<= 2 px).

Each field is one sample; sizes in pixels (--pixel-size-nm 1). PartiCert
runs with its defaults (nothing fitted on these images): own segmentation
vs the same pipeline measuring the expert nuclei (--masks).

Usage: python bbbc039_compare.py [max_images]
Writes results/bbbc039_rows.csv.
"""

import csv
import sys
import tempfile
from pathlib import Path

import numpy as np
import tifffile
from PIL import Image
from scipy import ndimage as ndi
from skimage.segmentation import expand_labels

from tem_nnpipe_compare import EXE, OUT  # noqa: F401  (same binary and output folder)
import json
import subprocess

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "bbbc039"


def labels(png):
    r = np.asarray(Image.open(png))[..., 0]
    lab, _ = ndi.label(r == 1)
    lab = expand_labels(lab, distance=2)
    lab[r == 0] = 0
    return lab.astype(np.uint16)


def run(img_dir, out, masks=None):
    cmd = [str(EXE), "analyze", str(img_dir), "--out", str(out), "--quiet",
           "--pixel-size-nm", "1", "--bootstrap", "1000"]
    if masks:
        cmd += ["--masks", str(masks)]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        return None, (p.stderr.strip().splitlines() or [f"exit {p.returncode}"])[-1]
    return json.loads((out / "certificate.json").read_text(encoding="utf-8")), None


def main():
    files = sorted((DATA / "images").glob("*.tif"))
    if len(sys.argv) > 1:
        files = files[: int(sys.argv[1])]
    rows = []
    for i, f in enumerate(files):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            (td / "img").mkdir()
            (td / "msk").mkdir()
            tifffile.imwrite(td / "img" / f.name, tifffile.imread(f))
            tifffile.imwrite(td / "msk" / f.name, labels(DATA / "masks" / (f.stem + ".png")))
            own, e1 = run(td / "img", td / "o")
            exp, e2 = run(td / "img", td / "e", td / "msk")
        r = dict(image=f.name, own_error=e1, expert_error=e2)
        if exp:
            R = exp["result"]
            r.update(exp_mean=R["mean_ecd_nm"], exp_U=R["expanded_uncertainty_nm"], exp_n=R["n_particles"])
        if own:
            R = own["result"]
            r.update(own_mean=R["mean_ecd_nm"], own_U=R["expanded_uncertainty_nm"], own_n=R["n_particles"],
                     own_certified=R["certified"], own_range=R["population_mean_range_nm"],
                     own_dominant=own["dominant_source"],
                     own_agg_area_frac=own.get("unresolved_aggregates", {}).get("area_fraction"))
        if own and exp:
            d = r["own_mean"] - r["exp_mean"]
            r["diff_rel"] = d / r["exp_mean"]
            r["covered"] = abs(d) <= r["own_U"]
            if r["own_range"]:
                lo, hi = r["own_range"]
                r["in_range"] = lo <= r["exp_mean"] <= hi
        rows.append(r)
        print(f"{i + 1:3d}/{len(files)} {f.name[:16]} own "
              f"{r.get('own_mean', float('nan')):6.2f}+-{r.get('own_U', float('nan')):5.2f} "
              f"(n={r.get('own_n', 0)}, {'cert' if r.get('own_certified') else 'NOT'}) "
              f"expert {r.get('exp_mean', float('nan')):6.2f} (n={r.get('exp_n', 0)}) "
              f"{'' if 'covered' not in r else ('ok' if r['covered'] else 'MISS')} {e1 or ''} {e2 or ''}",
              flush=True)
    OUT.mkdir(exist_ok=True)
    keys = sorted({k for r in rows for k in r})
    with open(OUT / "bbbc039_rows.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
