"""Coverage test for PartiCert on synthetic SEM-like images with known truth.

For each scenario, many independent "samples" are simulated. Each sample:
  * particle diameters drawn from a lognormal population (known mean),
  * rendered with anti-aliased edges, Gaussian PSF blur and noise,
  * the pixel size given to the software carries a random calibration error
    (sd = 2 %), as a real microscope would.
The test asks: does the interval mean ± U (k = 2) contain the true population
mean ~95 % of the time? It also scores the "naive" practice: mean ± 2·SD/√N.

Usage:  python coverage_test.py [n_datasets_per_scenario]
"""

import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import tifffile
from scipy.ndimage import gaussian_filter

HERE = Path(__file__).resolve().parent
EXE = HERE.parent / "particert" / "target" / "release" / "particert.exe"
OUT = HERE / "results"

SCENARIOS = {
    # name: (median D nm, gsd, particles/img, pixel nm, blur px, noise, overlap, min_area_px)
    "clean_20px": dict(d_med=40.0, gsd=1.20, n=120, px=2.0, blur=1.0, noise=10.0, overlap=False, min_area=20),
    "blurry_20px": dict(d_med=40.0, gsd=1.20, n=120, px=2.0, blur=2.5, noise=10.0, overlap=False, min_area=20),
    "small_7px": dict(d_med=14.0, gsd=1.20, n=200, px=2.0, blur=1.0, noise=10.0, overlap=False, min_area=8),
    "touching_20px": dict(d_med=40.0, gsd=1.20, n=450, px=2.0, blur=1.0, noise=10.0, overlap=0.8, min_area=20),
    "overlapping_20px": dict(d_med=40.0, gsd=1.20, n=450, px=2.0, blur=1.0, noise=10.0, overlap=0.0, min_area=20),
}
L = 1024
N_IMG = 3
CAL_SD = 0.02
BG, FG = 50.0, 190.0
SS = 4  # supersampling for anti-aliased edges


def render(rng, s):
    sigma_ln = np.log(s["gsd"])
    d_px_all = []
    img = np.zeros((L, L), np.float64)
    centers = []
    tries = 0
    while len(d_px_all) < s["n"] and tries < 50 * s["n"]:
        tries += 1
        d = rng.lognormal(np.log(s["d_med"]), sigma_ln) / s["px"]
        r = d / 2
        cx, cy = rng.uniform(-r, L + r, 2)
        # overlap=False: separated by >= 2 px; overlap=a: centre distance >= a*(r1+r2)
        ov = s["overlap"]
        if ov is False:
            if any((cx - x) ** 2 + (cy - y) ** 2 < (r + rr + 2) ** 2 for x, y, rr in centers):
                continue
        elif ov > 0:
            if any((cx - x) ** 2 + (cy - y) ** 2 < (ov * (r + rr)) ** 2 for x, y, rr in centers):
                continue
        centers.append((cx, cy, r))
        d_px_all.append(d)
        x0, x1 = int(max(0, np.floor(cx - r - 1))), int(min(L, np.ceil(cx + r + 2)))
        y0, y1 = int(max(0, np.floor(cy - r - 1))), int(min(L, np.ceil(cy + r + 2)))
        if x1 <= x0 or y1 <= y0:
            continue
        ys = (np.arange(y0 * SS, y1 * SS) + 0.5) / SS - 0.5
        xs = (np.arange(x0 * SS, x1 * SS) + 0.5) / SS - 0.5
        inside = ((xs[None, :] - cx) ** 2 + (ys[:, None] - cy) ** 2) <= r * r
        cov = inside.reshape(y1 - y0, SS, x1 - x0, SS).mean(axis=(1, 3))
        img[y0:y1, x0:x1] = np.maximum(img[y0:y1, x0:x1], cov)
    img = BG + (FG - BG) * img
    img = gaussian_filter(img, s["blur"])
    img += rng.normal(0, s["noise"], img.shape)
    return np.clip(img, 0, 255).astype(np.uint8)


def run_particert(folder, px_nominal, min_area, out):
    cmd = [str(EXE), "analyze", str(folder), "--out", str(out), "--quiet",
           "--pixel-size-nm", f"{px_nominal:.9f}", "--min-area-px", str(min_area),
           "--bootstrap", "1000"]
    subprocess.run(cmd, check=True)
    return json.loads((out / "certificate.json").read_text(encoding="utf-8"))


def main():
    n_sets = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    OUT.mkdir(exist_ok=True)
    rows = []
    for si, (name, s) in enumerate(SCENARIOS.items()):
        truth = s["d_med"] * np.exp(np.log(s["gsd"]) ** 2 / 2)
        for k in range(n_sets):
            rng = np.random.default_rng(1000 * si + k)
            cal_err = rng.normal(0, CAL_SD)
            with tempfile.TemporaryDirectory() as td:
                td = Path(td)
                imgs = td / "imgs"
                imgs.mkdir()
                for i in range(N_IMG):
                    tifffile.imwrite(imgs / f"img{i}.tif", render(rng, s))
                c = run_particert(imgs, s["px"] * (1 + cal_err), s["min_area"], td / "out")
            r = c["result"]
            dist = c["distribution_nm"]["nominal"]
            m, U = r["mean_ecd_nm"], r["expanded_uncertainty_nm"]
            u = r["combined_standard_uncertainty_nm"]
            naive_U = 2 * dist["sd"] / np.sqrt(r["n_particles"])
            terms = {t["source"]: t["u_nm"] for t in c["uncertainty_budget"]}
            sel = c.get("selection_test") or {}
            rows.append(dict(scenario=name, k=k, truth=truth, mean=m, U=U, u=u,
                             n=r["n_particles"], naive_U=naive_U, cal_err=cal_err,
                             covered=abs(m - truth) <= U, naive_covered=abs(m - truth) <= naive_U,
                             z=(m - truth) / u, dominant=c["dominant_source"],
                             selective=bool(sel.get("size_selective", False)),
                             capture_ratio=sel.get("capture_ratio_d90_d10", float("nan")), **{f"u_{a}": b for a, b in terms.items()}))
        sub = [r for r in rows if r["scenario"] == name]
        z = np.array([r["z"] for r in sub])
        bias = np.mean([(r["mean"] - truth) / truth for r in sub]) * 100
        print(f"{name:14s} N~{np.mean([r['n'] for r in sub]):5.0f}  "
              f"coverage PartiCert {np.mean([r['covered'] for r in sub])*100:5.1f} %  "
              f"naive {np.mean([r['naive_covered'] for r in sub])*100:5.1f} %  "
              f"rel.U {np.mean([r['U']/truth for r in sub])*100:4.1f} %  "
              f"naive rel.U {np.mean([r['naive_U']/truth for r in sub])*100:4.1f} %  "
              f"bias {bias:+5.2f} %  z-sd {z.std(ddof=1):4.2f}  "
              f"selection flagged {np.mean([r['selective'] for r in sub])*100:4.1f} %  "
              f"capture ratio {np.nanmedian([r['capture_ratio'] for r in sub]):.2f}", flush=True)
    import csv
    with open(OUT / "coverage_rows.csv", "w", newline="", encoding="utf-8") as f:
        keys = sorted({k for r in rows for k in r})
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
