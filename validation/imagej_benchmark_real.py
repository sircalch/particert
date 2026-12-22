"""PartiCert vs the standard ImageJ/Fiji workflow on the real datasets that
imagej_benchmark.py does not cover: BAM TiO2 SEM, nNPipe HRTEM, BBBC039
fluorescence nuclei.

ImageJ gets what a careful user would give it: the same crop (data bar
removed, as PartiCert analysed), the same pixel size, the same minimum area,
the same grouping of images into samples; then the two workflows of
imagej_benchmark.py (IJ-default: IsoData; IJ-otsu: Gaussian 1 px + Otsu;
both Fill Holes, Watershed, Analyze Particles excluding edges). Its interval
is mean ± 2·SEM, as usually reported.

Reference (same as each dataset's own comparison script):
  BAM      mean ECD of the expert particles (4-connected manual masks, not
           touching the border, area >= 20 px) — compare_bam.py;
  nNPipe   PartiCert's pipeline measuring the expert masks (--masks), groups
           of 5 images, both halves — tem_nnpipe_compare.py (sigma 0.82 nm);
  BBBC039  the same for the expert nuclei, one field per sample.

PartiCert's own results are read from the rows its comparison scripts wrote
(nNPipe, BBBC039) or computed here (BAM, which also gives the crop).

BAM data are CC BY-NC-ND: images, crops and per-image rows stay in WORKDIR;
only the summary goes to results/.

Usage
  python imagej_benchmark_real.py prep  WORKDIR
  python imagej_benchmark_real.py run   WORKDIR FIJI_EXE
  python imagej_benchmark_real.py score WORKDIR
  python imagej_benchmark_real.py heldout WORKDIR CPWORK

"heldout" compares PartiCert (default segmentation), PartiCert with Cellpose
(rows of cellpose_validate.py in CPWORK) and ImageJ on the BAM images that
were NOT used to calibrate CELLPOSE_U (half() == "val").
"""

import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import compare_bam as cb  # noqa: E402
import tem_nnpipe_compare as tn  # noqa: E402
from imagej_benchmark import MACRO, VARIANTS, ecds  # noqa: E402

RES = HERE / "results"
BBBC = HERE / "data" / "bbbc039" / "images"
NN_SIGMA = 0.82


def jobs_for(img, prefix, dark, min_area):
    return [f"{img}|{prefix}.{v}|{int(dark)}|{min_area}|{o['blur']}|{o['method']}" for v, o in VARIANTS.items()]


def prep(work: Path):
    work.mkdir(parents=True, exist_ok=True)
    jobs, meta = [], {"bam": [], "nnpipe": [], "bbbc039": []}
    # --- BAM: PartiCert per image (fresh, 0.9.x) also gives crop + pixel size.
    d = work / "bam"
    d.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as td:
        for f in sorted(cb.IMG.glob("*.tif")):
            cert, _ = cb.run([f], Path(td) / f.stem)
            inp, r = cert["inputs"][0], cert["result"]
            px, rows = inp["pixel_size_nm"], inp["height_px_analyzed"]
            _, e_ecd, _ = cb.expert(f.stem, rows, px)
            img = tifffile.imread(f)
            if img.ndim == 3:
                img = img[..., 0]
            p = d / f"{f.stem}.tif"
            tifffile.imwrite(p, img[:rows])
            jobs += jobs_for(p, d / f.stem, False, 20)
            meta["bam"].append(dict(sample=f.stem, px=px, files=[f.stem], ref=float(np.mean(list(e_ecd.values()))) if e_ecd else None,
                                    ref_n=len(e_ecd), pc_mean=r["mean_ecd_nm"], pc_U=r["expanded_uncertainty_nm"],
                                    pc_cert=bool(r.get("certified", True))))
    print("bam prepared", flush=True)
    # --- nNPipe: groups of 5, reference and PartiCert from the rows files.
    d = work / "nnpipe"
    d.mkdir(exist_ok=True)
    for phase in ("cal", "val"):
        for r in csv.DictReader(open(RES / f"tem_nnpipe_rows_{phase}.csv", encoding="utf-8")):
            if abs(float(r["sigma_nm"]) - NN_SIGMA) > 1e-9 or not r.get("exp_mean"):
                continue
            idir = next(i for n, i, _, _ in tn.SETS if n == r["system"])
            stems = []
            for name in r["images"].split():
                stem = f"{r['system']}_{name[:-4]}"
                img = tifffile.imread(tn.DATA / idir / name)
                if img.ndim == 3:
                    img = img[..., 0]
                p = d / f"{stem}.tif"
                if not p.exists():
                    tifffile.imwrite(p, img)
                    jobs += jobs_for(p, d / stem, True, tn.MIN_AREA)
                stems.append(stem)
            own = r.get("own_mean")
            meta["nnpipe"].append(dict(sample=r["sample"], px=float(r["px_nm"]), files=stems, ref=float(r["exp_mean"]),
                                       ref_n=int(r["exp_n"]), pc_mean=float(own) if own else None,
                                       pc_U=float(r["own_U"]) if own else None, pc_cert=r.get("own_certified") == "True"))
    print("nnpipe prepared", flush=True)
    # --- BBBC039: one field per sample, sizes in pixels.
    for r in csv.DictReader(open(RES / "bbbc039_rows.csv", encoding="utf-8")):
        if not r.get("exp_mean"):
            continue
        stem = r["image"][:-4]
        own = r.get("own_mean")
        meta["bbbc039"].append(dict(sample=stem, px=1.0, files=[stem], ref=float(r["exp_mean"]), ref_n=int(r["exp_n"]),
                                    pc_mean=float(own) if own else None, pc_U=float(r["own_U"]) if own else None,
                                    pc_cert=r.get("own_certified") == "True"))
        # Fiji reads the original 16-bit file directly; outputs go to WORKDIR.
        (work / "bbbc039").mkdir(exist_ok=True)
        jobs += jobs_for(BBBC / r["image"], work / "bbbc039" / stem, False, 20)
    print("bbbc039 prepared", flush=True)
    (work / "jobs.txt").write_text("\n".join(jobs).replace("\\", "/") + "\n", encoding="utf-8")
    (work / "particles.ijm").write_text(MACRO, encoding="utf-8")
    (work / "meta.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")


def heldout(work: Path, cpwork: Path):
    import particert

    u = 0.18  # CELLPOSE_U, calibrated on the other half
    cp = {r["sample"]: r for r in map(json.loads, (cpwork / "rows.jsonl").read_text(encoding="utf-8").splitlines())
          if r["dataset"] == "bam" and r["half"] == "val" and "mean" in r}
    ij = {r["sample"]: r for r in csv.DictReader(open(work / "rows_bam.csv", encoding="utf-8")) if r["sample"] in cp}
    assert len(ij) == len(cp), "run score first"
    methods = {"PartiCert default": [], "PartiCert + Cellpose": [], "ImageJ default": []}
    for s, r in sorted(cp.items()):
        ref = r["ref"]
        R = particert.analyze(cb.IMG / f"{s}.tif", bootstrap=1000).certificate["result"]
        methods["PartiCert default"].append((R["mean_ecd_nm"] / ref - 1, R["certified"],
                                             abs(R["mean_ecd_nm"] - ref) <= R["expanded_uncertainty_nm"],
                                             R["expanded_uncertainty_nm"] / R["mean_ecd_nm"]))
        U = r["k"] * np.hypot(r["uc"], u * r["mean"])
        methods["PartiCert + Cellpose"].append((r["mean"] / ref - 1, r["certified"], abs(r["mean"] - ref) <= U, U / r["mean"]))
        m, um = float(ij[s]["IJ-default_mean"]), float(ij[s]["IJ-default_U"])
        methods["ImageJ default"].append((m / ref - 1, True, abs(m - ref) <= um, um / m))
    lines = [f"BAM TiO2, {len(cp)} images not used to calibrate CELLPOSE_U; error = sample mean ECD / expert reference - 1",
             "  interval: PartiCert mean ± U (k~2), only certified images; ImageJ mean ± 2 SEM", ""]
    for name, v in methods.items():
        rel = np.array([x[0] for x in v])
        cert = [x for x in v if x[1]]
        cov = f"covers {100 * np.mean([x[2] for x in cert]):.0f} %, median U {100 * np.median([x[3] for x in cert]):.0f} %" if cert else "no interval"
        lines.append(f"  {name:22s} median |err| {100 * np.median(np.abs(rel)):5.1f} %  median bias {100 * np.median(rel):+5.1f} %  "
                     f"certified {len(cert):2d}/{len(v)}  {cov}")
    txt = "\n".join(lines)
    print(txt)
    (RES / "imagej_benchmark_bam_heldout.txt").write_text(txt + "\n", encoding="utf-8")


def run(work: Path, fiji: str):
    cmd = [fiji, "--console", "-batch", str(work / "particles.ijm"), str(work / "jobs.txt")]
    p = subprocess.run(cmd, capture_output=True, text=True)
    (work / "fiji.log").write_text(p.stdout + "\n" + p.stderr, encoding="utf-8")
    print("fiji exit", p.returncode, flush=True)


def score(work: Path):
    meta = json.loads((work / "meta.json").read_text(encoding="utf-8"))
    lines = ["PartiCert vs ImageJ on real data with expert references",
             "  error = sample mean ECD / expert reference - 1; interval: PartiCert mean ± U (k~2), ImageJ mean ± 2 SEM",
             "  PartiCert: 'covers' counts only samples it certifies with an interval; not-certified samples carry no interval",
             ""]
    for ds, rows in meta.items():
        rows = [r for r in rows if r["ref"] and r["ref_n"] >= 2]
        out = []
        for r in rows:
            row = dict(dataset=ds, sample=r["sample"], ref=r["ref"], ref_n=r["ref_n"],
                       pc_mean=r["pc_mean"], pc_U=r["pc_U"], pc_cert=r["pc_cert"])
            for v in VARIANTS:
                parts = [ecds(work / ds / f"{s}.{v}_particles.csv") for s in r["files"]]
                if any(x is None for x in parts):
                    continue
                e = np.concatenate(parts) * r["px"]
                row[f"{v}_n"] = len(e)
                if len(e) > 1:
                    row[f"{v}_mean"], row[f"{v}_U"] = e.mean(), 2 * e.std(ddof=1) / np.sqrt(len(e))
            out.append(row)
        dest = work / f"rows_{ds}.csv" if ds == "bam" else RES / f"imagej_benchmark_{ds}.csv"
        keys = sorted({k for r in out for k in r})
        with open(dest, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            w.writerows(out)
        lines.append(f"{ds}: {len(out)} samples with >= 2 reference particles")
        for t, k in [("PartiCert", "pc")] + [(v, v) for v in VARIANTS]:
            ok = [r for r in out if r.get(f"{k}_mean") is not None and np.isfinite(r[f"{k}_mean"])]
            if not ok:
                lines.append(f"  {t:10s} no result")
                continue
            rel = np.array([r[f"{k}_mean"] / r["ref"] - 1 for r in ok])
            if k == "pc":
                c = [r for r in ok if r["pc_cert"]]
                cov = np.mean([abs(r["pc_mean"] - r["ref"]) <= r["pc_U"] for r in c]) if c else np.nan
                rc = np.array([r["pc_mean"] / r["ref"] - 1 for r in c])
                extra = (f"certified {len(c)}/{len(ok)}: median |err| {100 * np.median(np.abs(rc)):.1f} %, interval covers {100 * cov:.0f} %"
                         if c else "none certified")
            else:
                wu = [r for r in ok if np.isfinite(r.get(f"{k}_U", np.nan))]
                cov = np.mean([abs(r[f"{k}_mean"] - r["ref"]) <= r[f"{k}_U"] for r in wu])
                extra = f"interval covers {100 * cov:.0f} %"
            lines.append(f"  {t:10s} n {len(ok):3d}  median |err| {100 * np.median(np.abs(rel)):5.1f} %  "
                         f"within 5 % {100 * np.mean(np.abs(rel) <= .05):3.0f} %  within 10 % {100 * np.mean(np.abs(rel) <= .10):3.0f} %  "
                         f"median bias {100 * np.median(rel):+5.1f} %  | {extra}")
        lines.append("")
    txt = "\n".join(lines)
    print(txt)
    (RES / "imagej_benchmark_real_summary.txt").write_text(txt, encoding="utf-8")


if __name__ == "__main__":
    cmd, work = sys.argv[1], Path(sys.argv[2])
    {"prep": lambda: prep(work), "run": lambda: run(work, sys.argv[3]), "score": lambda: score(work),
     "heldout": lambda: heldout(work, Path(sys.argv[3]))}[cmd]()
