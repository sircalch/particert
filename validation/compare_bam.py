"""Compare PartiCert with expert manual segmentation on real SEM images.

Data: Rühle, Krumrey & Hodoroaba (2021) Sci. Rep. 11:4942, Zenodo
10.5281/zenodo.4563942 (CC BY-NC-ND 4.0) — TiO2 particles, Zeiss SEM,
manual 4-connected masks. The data are analysed locally; no images or
derived masks are redistributed.

Outputs (validation/results/):
  bam_per_image.csv      PartiCert mean ± U vs expert mean, per image
  bam_matched.csv        particle-by-particle ECD pairs
  bam_summary.txt        headline numbers
"""

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from skimage import measure

HERE = Path(__file__).resolve().parent
EXE = HERE.parent / "particert" / "target" / "release" / "particert.exe"
DATA = HERE / "data" / "bam_tio2" / "Datasets"
IMG = DATA / "Electron Microscopy Images" / "SEM"
MASK = DATA / "Electron Microscopy Image Masks" / "TiO2_Masks_Manual_4connected"
OUT = HERE / "results"


def run(paths, out, extra=()):
    cmd = [str(EXE), "analyze", *map(str, paths), "--out", str(out), "--quiet", "--bootstrap", "1000", *extra]
    subprocess.run(cmd, check=True)
    cert = json.loads((out / "certificate.json").read_text(encoding="utf-8"))
    parts = pd.read_csv(out / "particles.csv")
    return cert, parts


def expert(name, rows, px):
    m = tifffile.imread(MASK / f"{name}_m.tif")[:rows] > 0
    lab = measure.label(m, connectivity=1)
    props = measure.regionprops(lab)
    h, w = lab.shape
    keep = [p for p in props
            if p.bbox[0] > 0 and p.bbox[1] > 0 and p.bbox[2] < h and p.bbox[3] < w and p.area >= 20]
    ecd = {p.label: 2 * np.sqrt(p.area / np.pi) * px for p in keep}
    # Expert particles with a neighbouring particle within 2 px.
    from scipy.ndimage import grey_dilation
    dil = grey_dilation(lab, size=(5, 5))
    ero = -grey_dilation(-np.where(lab > 0, lab, 10**9), size=(5, 5))
    touching = {int(l) for l in np.unique(lab[(lab > 0) & ((dil != lab) | (ero != lab))])}
    ecd_touch = {k: (k in touching) for k in ecd}
    return lab, ecd, ecd_touch


def in_statement(r, truth):
    """Truth inside mean ± U, or inside the stated range when not certified."""
    if r.get("certified", True):
        return float(abs(r["mean_ecd_nm"] - truth) <= r["expanded_uncertainty_nm"])
    rng = r.get("population_mean_range_nm")
    if rng is None:  # e.g. too few particles: no claim is made
        return np.nan
    lo, hi = rng
    return float(lo <= truth <= hi)


def main():
    extra = sys.argv[1:]
    OUT.mkdir(exist_ok=True)
    images = sorted(IMG.glob("*.tif"))
    per_image, matched = [], []
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        for f in images:
            cert, parts = run([f], td / f.stem, extra)
            inp = cert["inputs"][0]
            px, rows = inp["pixel_size_nm"], inp["height_px_analyzed"]
            lab, e_ecd, e_touch = expert(f.stem, rows, px)
            r = cert["result"]
            e_mean = np.mean(list(e_ecd.values())) if e_ecd else np.nan
            per_image.append(dict(image=f.stem, pixel_nm=px, n_particert=r["n_particles"], n_expert=len(e_ecd),
                                  mean_particert=r["mean_ecd_nm"], U=r["expanded_uncertainty_nm"],
                                  mean_expert=e_mean, covered=abs(r["mean_ecd_nm"] - e_mean) <= r["expanded_uncertainty_nm"],
                                  certified=r.get("certified", True),
                                  in_statement=in_statement(r, e_mean),
                                  dominant=cert["dominant_source"], notes="; ".join(inp["notes"])))
            inc = parts[parts["included"]]
            used = set()
            for _, q in inc.iterrows():
                el = lab[int(round(q.y_px)), int(round(q.x_px))]
                if el in e_ecd and el not in used:
                    used.add(el)
                    matched.append(dict(image=f.stem, ecd_particert=q.ecd_nm, ecd_expert=e_ecd[el], expert_touching=e_touch[el]))
        cert_all, _ = run(images, td / "all", extra)

    pi = pd.DataFrame(per_image)
    pi["in_statement"] = pi.in_statement.astype(float)
    mt = pd.DataFrame(matched)
    pi.to_csv(OUT / f"bam_per_image{os.environ.get('PC_TAG', '')}.csv", index=False)
    mt.to_csv(OUT / f"bam_matched{os.environ.get('PC_TAG', '')}.csv", index=False)

    e_total = []
    for f in images:
        inp = [i for i in cert_all["inputs"] if i["file"] == f.name][0]
        _, e, _ = expert(f.stem, inp["height_px_analyzed"], inp["pixel_size_nm"])
        e_total += list(e.values())
    ra = cert_all["result"]
    rel = (mt.ecd_particert - mt.ecd_expert) / mt.ecd_expert
    lines = [
        f"Images: {len(images)}   options: {' '.join(extra) or '(defaults)'}",
        f"Pooled PartiCert: {ra['statement']}",
        f"Pooled expert mean ECD: {np.mean(e_total):.2f} nm (N = {len(e_total)})",
        f"Pooled difference: {ra['mean_ecd_nm'] - np.mean(e_total):+.2f} nm "
        f"({100 * (ra['mean_ecd_nm'] / np.mean(e_total) - 1):+.2f} %); within U: {abs(ra['mean_ecd_nm'] - np.mean(e_total)) <= ra['expanded_uncertainty_nm']}",
        f"Pooled certified: {ra.get('certified', True)}; expert inside the stated result (mean ± U or range): {in_statement(ra, np.mean(e_total))}",
        f"Per-image: certified {100 * pi.certified.mean():.0f} %; no claim (no interval stated) {int(pi.in_statement.isna().sum())}; expert inside the stated result {100 * pi.in_statement.mean():.0f} %; "
        f"inside it among certified images {100 * pi[pi.certified].in_statement.mean():.0f} % (n={int(pi.certified.sum())})",
        f"Budget: " + ", ".join(f"{t['source']} {t['u_nm']:.2f}" for t in cert_all["uncertainty_budget"]),
        f"Dominant source: {cert_all['dominant_source']}",
        f"Particles found / expert: {pi.n_particert.sum()} / {pi.n_expert.sum()}",
        f"Per-image coverage of expert mean by PartiCert ± U: {100 * pi.covered.mean():.0f} %",
        f"Matched particles: {len(mt)}  ECD rel. diff median {100 * rel.median():+.2f} %, "
        f"IQR {100 * rel.quantile(.25):+.1f} .. {100 * rel.quantile(.75):+.1f} %, r = {np.corrcoef(mt.ecd_particert, mt.ecd_expert)[0, 1]:.3f}",
        "Matched isolated particles: median ECD diff "
        f"{100 * rel[~mt.expert_touching].median():+.2f} % (n={int((~mt.expert_touching).sum())}); "
        f"touching: {100 * rel[mt.expert_touching].median():+.2f} % (n={int(mt.expert_touching.sum())})",
        "Warnings: " + " | ".join(cert_all["warnings"]),
    ]
    txt = "\n".join(lines)
    (OUT / f"bam_summary{os.environ.get('PC_TAG', '')}.txt").write_text(txt, encoding="utf-8")
    print(txt)


if __name__ == "__main__":
    main()
