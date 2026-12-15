"""PartiCert on real TEM: own segmentation vs expert masks (nNPipe data).

Data: Treder et al., "nNPipe: a neural network pipeline for automated
analysis of morphologically diverse catalyst systems", npj Comput. Mater. 9
(2023), doi:10.1038/s41524-022-00949-7; data Zenodo 10.5281/zenodo.7024893,
CC BY 4.0. Aberration-corrected
HRTEM (JEOL ARM300CF, Gatan OneView) of Au/Ge (93 images) and Pd/C (96
images) with manually annotated binary particle masks. Pixel size from the
dataset description: 0.0824 nm (300 kX), 0.0618 nm (400 kX).

A sample is a group of 5 consecutive images of one system (as a user
measures a sample from several fields; one image holds 3-50 particles,
below the 30 needed for a certificate). PartiCert runs twice per sample
with identical settings:
  own    - its own segmentation and full uncertainty budget,
  expert - the same pipeline measuring the expert particles (--masks).
Nothing in PartiCert was fitted on TEM. Samples are split by hash
(sha256 of "<system>/g<k>", first byte even = calibration, odd =
held-out); only the smoothing (--sigma, given here in nm and converted
per magnification) is chosen on the calibration half.

The expert masks are selective (no particles cut by the border, no rods,
not every faint particle on the support); that is part of what is tested.

Usage: python tem_nnpipe_compare.py cal|val sigma_nm[,sigma_nm...] [max_samples]
Writes results/tem_nnpipe_rows_<phase>.csv (no images or masks).
"""

import csv
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
EXE = HERE.parent / "particert" / "target" / "release" / "particert.exe"
DATA = HERE / "data" / "nnpipe" / "nNPipe_resources" / "experimental_images"
OUT = HERE / "results"
MIN_AREA = 150
GROUP = 5
SETS = [("au_ge", "au_ge/img", "au_ge/gt", 0.0824),
        ("pd_c_300kX", "pd_c/img/300kX", "pd_c/gt/300kX", 0.0824),
        ("pd_c_400kX", "pd_c/img/400kX", "pd_c/gt/400kX", 0.0618)]


def half(key):
    return "cal" if hashlib.sha256(key.encode()).digest()[0] % 2 == 0 else "val"


def run(img_dir, out, px, sigma, masks=None):
    cmd = [str(EXE), "analyze", str(img_dir), "--out", str(out), "--quiet",
           "--pixel-size-nm", str(px), "--min-area-px", str(MIN_AREA),
           "--sigma", str(sigma), "--bootstrap", "1000"]
    if masks:
        cmd += ["--masks", str(masks)]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        return None, (p.stderr.strip().splitlines() or [f"exit {p.returncode}"])[-1]
    return json.loads((out / "certificate.json").read_text(encoding="utf-8")), None


def main():
    phase, sigmas = sys.argv[1], [float(s) for s in sys.argv[2].split(",")]
    limit = int(sys.argv[3]) if len(sys.argv) > 3 else None
    samples = []
    for name, idir, gdir, px in SETS:
        fs = [f for f in sorted((DATA / idir).glob("*.tif"))
              if (DATA / gdir / f.name.replace(".tif", "_gt.tif")).exists()]
        for k in range(0, len(fs), GROUP):
            sid = f"{name}/g{k // GROUP}"
            if half(sid) == phase:
                samples.append((sid, name, fs[k:k + GROUP], gdir, px))
    samples = samples[:limit]
    rows = []
    for i, (sid, name, fs, gdir, px) in enumerate(samples):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            (td / "img").mkdir()
            (td / "msk").mkdir()
            for f in fs:
                tifffile.imwrite(td / "img" / f.name, tifffile.imread(f))
                g = DATA / gdir / f.name.replace(".tif", "_gt.tif")
                m = tifffile.imread(g)
                if m.ndim == 3:  # some masks are stored as RGB(A): identical channels
                    m = m[..., 0]
                tifffile.imwrite(td / "msk" / f.name, (m > 0).astype(np.uint8) * 255)
            exp, e2 = run(td / "img", td / "e", px, 1.0, td / "msk")
            for s_nm in sigmas:
                own, e1 = run(td / "img", td / f"o{s_nm}", px, round(s_nm / px, 2))
                r = dict(sample=sid, system=name, images=" ".join(f.name for f in fs), phase=phase,
                         sigma_nm=s_nm, px_nm=px, own_error=e1, expert_error=e2)
                if exp:
                    R = exp["result"]
                    r.update(exp_mean=R["mean_ecd_nm"], exp_U=R["expanded_uncertainty_nm"], exp_n=R["n_particles"])
                if own:
                    R = own["result"]
                    r.update(own_mean=R["mean_ecd_nm"], own_U=R["expanded_uncertainty_nm"],
                             own_n=R["n_particles"], own_certified=R["certified"],
                             own_statement=R["statement"][:90],
                             own_range=R["population_mean_range_nm"], own_dominant=own["dominant_source"],
                             own_agg_area_frac=own.get("unresolved_aggregates", {}).get("area_fraction"))
                if own and exp:
                    d = r["own_mean"] - r["exp_mean"]
                    r["diff_rel"] = d / r["exp_mean"]
                    r["covered"] = abs(d) <= r["own_U"]
                    if r["own_range"]:
                        lo, hi = r["own_range"]
                        r["in_range"] = lo <= r["exp_mean"] <= hi
                rows.append(r)
                print(f"{i + 1:3d}/{len(samples)} {sid:16s} s={s_nm:g}nm own "
                      f"{r.get('own_mean', float('nan')):6.2f}+-{r.get('own_U', float('nan')):5.2f} "
                      f"(n={r.get('own_n', 0)}, {'cert' if r.get('own_certified') else 'NOT'}) "
                      f"expert {r.get('exp_mean', float('nan')):6.2f} (n={r.get('exp_n', 0)}) "
                      f"{'' if 'covered' not in r else ('ok' if r['covered'] else 'MISS')} {e1 or ''} {e2 or ''}",
                      flush=True)
    OUT.mkdir(exist_ok=True)
    keys = sorted({k for r in rows for k in r})
    with open(OUT / f"tem_nnpipe_rows_{phase}.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
