"""Head-to-head benchmark: PartiCert vs the standard ImageJ/Fiji workflow.

ImageJ workflow (what most particle-size papers do), run headless in Fiji on
exactly the images PartiCert was evaluated on:
  IJ-default : Default (IsoData) threshold, Convert to Mask, Fill Holes,
               Watershed, Analyze Particles (exclude edges, min area).
  IJ-otsu    : the same with a Gaussian blur (sigma 1 px) and Otsu threshold.
Reported interval for ImageJ: mean ± 2·SEM of the measured ECDs (the usual
practice). ECD = 2·sqrt(area/pi).

Data
  * synthetic: the 10 coverage scenarios x 40 samples of coverage_test.py,
    regenerated with the same seeds, so PartiCert's results are the rows in
    results/coverage_rows_final.csv (true mean known);
  * expert: the 153 expert-verified SEM scans of Possart et al. (Zenodo
    10.5281/zenodo.23770920, CC BY 4.0), cropped above the data bar as in
    expert_masks_compare.py; PartiCert's results are
    results/expert_masks_rows.csv.

Usage
  python imagej_benchmark.py prep  WORKDIR          # write images + job lists
  python imagej_benchmark.py run   WORKDIR FIJI_EXE # PartiCert + Fiji headless
  python imagej_benchmark.py pc    WORKDIR          # PartiCert only (new version)
  python imagej_benchmark.py score WORKDIR          # metrics + summary
  (PC_ROWS=<file in results/> picks PartiCert's expert rows, default
  expert_masks_rows.csv)
"""

import csv
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import tifffile
from PIL import Image

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import coverage_test as ct  # noqa: E402
from expert_masks_compare import bar_top, MIN_AREA as EXPERT_MIN_AREA  # noqa: E402

DATA = HERE / "data" / "zenodo_23770920"
RES = HERE / "results"
VARIANTS = {
    "IJ-default": dict(blur=0.0, method="Default"),
    "IJ-otsu": dict(blur=1.0, method="Otsu"),
}
N_SETS = 40

MACRO = r"""
// Standard ImageJ particle analysis, one job per line of the job file:
// image | out_prefix | dark(0/1) | min_area_px | blur_sigma | method
args = getArgument();
lines = split(File.openAsString(args), "\n");
setBatchMode(true);
for (i = 0; i < lines.length; i++) {
  f = split(lines[i], "|");
  if (f.length < 6) continue;
  t0 = getTime();
  open(f[0]);
  run("8-bit");
  run("Properties...", "unit=pixel pixel_width=1 pixel_height=1 voxel_depth=1");
  if (parseFloat(f[4]) > 0) run("Gaussian Blur...", "sigma=" + f[4]);
  setOption("BlackBackground", true);
  if (f[2] == "1") setAutoThreshold(f[5]); else setAutoThreshold(f[5] + " dark");
  run("Convert to Mask");
  run("Fill Holes");
  run("Watershed");
  run("Set Measurements...", "area centroid redirect=None decimal=4");
  run("Analyze Particles...", "size=" + f[3] + "-Infinity pixel show=[Count Masks] exclude clear");
  ms = getTime() - t0;
  csv = "Area,X,Y" + fromCharCode(10);
  for (r = 0; r < nResults; r++)
    csv = csv + getResult("Area", r) + "," + getResult("X", r) + "," + getResult("Y", r) + fromCharCode(10);
  File.saveString(csv, f[1] + "_particles.csv");
  selectImage(nImages);
  saveAs("Tiff", f[1] + "_labels.tif");
  File.saveString("" + ms, f[1] + "_ms.txt");
  run("Close All");
}
File.saveString("done", args + ".done");
eval("script", "System.exit(0);");
"""


def prep(work: Path):
    work.mkdir(parents=True, exist_ok=True)
    jobs = {v: [] for v in VARIANTS}
    # Synthetic scenarios, same seeds as coverage_test.py.
    for si, (name, s) in enumerate(ct.SCENARIOS.items()):
        for k in range(N_SETS):
            rng = np.random.default_rng(1000 * si + k)
            rng.normal(0, ct.CAL_SD)  # calibration error draw, as in coverage_test
            d = work / "syn" / name / f"k{k:02d}"
            d.mkdir(parents=True, exist_ok=True)
            for i in range(s.get("n_img", ct.N_IMG)):
                p = d / f"img{i}.tif"
                tifffile.imwrite(p, ct.render(rng, s))
                for v, o in VARIANTS.items():
                    jobs[v].append(f"{p}|{d / f'img{i}.{v}'}|{int(s.get('dark', False))}|{s['min_area']}|{o['blur']}|{o['method']}")
        print(name, flush=True)
    # Expert scans.
    meta = [m for m in csv.DictReader(open(DATA / "metadata.csv", encoding="utf-8")) if m["tier"] == "expert-verified"]
    for m in meta:
        gray = np.asarray(Image.open(DATA / m["image_path"]).convert("L"))
        mask = np.asarray(Image.open(DATA / m["mask_path"])).astype(np.uint16)
        y = bar_top(gray)
        crop = (y - 1) if y else gray.shape[0]
        d = work / "expert"
        d.mkdir(exist_ok=True)
        p = d / f"{m['scan_id']}.tif"
        tifffile.imwrite(p, gray[:crop])
        tifffile.imwrite(d / f"{m['scan_id']}.expert.tif", mask[:crop])
        for v, o in VARIANTS.items():
            jobs[v].append(f"{p}|{d / (m['scan_id'] + '.' + v)}|0|{EXPERT_MIN_AREA}|{o['blur']}|{o['method']}")
    for v, j in jobs.items():
        (work / f"jobs_{v}.txt").write_text("\n".join(j).replace("\\", "/") + "\n", encoding="utf-8")
    (work / "particles.ijm").write_text(MACRO, encoding="utf-8")


def run(work: Path, fiji: str):
    run_pc(work)
    run_fiji(work, fiji)


def run_pc(work: Path):
    # PartiCert on the expert scans, with label images and timing (same
    # settings as expert_masks_compare.py).
    (work / "pc_labels").mkdir(exist_ok=True)
    times = {}
    for img in sorted((work / "expert").glob("*.tif")):
        if img.name.count(".") > 1:
            continue
        one = work / "pc_one"
        one.mkdir(exist_ok=True)
        for f in one.glob("*"):
            f.unlink()
        (one / img.name).write_bytes(img.read_bytes())
        t0 = time.perf_counter()
        subprocess.run([str(ct.EXE), "analyze", str(one), "--out", str(work / "pc_labels"), "--quiet",
                        "--pixel-size-nm", "1", "--min-area-px", str(EXPERT_MIN_AREA), "--bootstrap", "1000",
                        "--save-masks"], capture_output=True)
        times[img.stem] = 1000 * (time.perf_counter() - t0)
    (work / "pc_ms.json").write_text(json.dumps(times))
    print("PartiCert expert runs done", flush=True)


def run_fiji(work: Path, fiji: str):
    # Fiji (-batch: no GUI; '--headless' breaks Analyze Particles).
    for v in VARIANTS:
        t0 = time.time()
        cmd = [fiji, "--console", "-batch", str(work / "particles.ijm"), str(work / f"jobs_{v}.txt")]
        p = subprocess.run(cmd, capture_output=True, text=True)
        (work / f"fiji_{v}.log").write_text(p.stdout + "\n" + p.stderr, encoding="utf-8")
        print(v, f"{time.time() - t0:.0f} s wall, exit {p.returncode}", flush=True)


def ecds(csv_path: Path):
    if not csv_path.exists():
        return None
    a = [float(r["Area"]) for r in csv.DictReader(open(csv_path, encoding="utf-8"))]
    return 2 * np.sqrt(np.asarray(a) / np.pi)


def instance_ecds(lab, min_area):
    """ECDs of label instances not touching the border (ImageJ 'exclude')."""
    border = set(np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]])))
    ids, area = np.unique(lab, return_counts=True)
    keep = [(i, a) for i, a in zip(ids, area) if i and i not in border and a >= min_area]
    return np.array([2 * np.sqrt(a / np.pi) for _, a in keep])


def clean(lab, min_area=EXPERT_MIN_AREA):
    """Drop instances touching the border or smaller than min_area."""
    lab = lab.astype(np.int64)
    border = np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]]))
    area = np.bincount(lab.ravel())
    drop = area < min_area
    drop[border] = True
    drop[0] = True
    return np.where(drop[lab], 0, lab)


def match_f1(pred, ref, thr=0.5):
    """Instance F1 at IoU >= thr, on non-border instances >= min area."""
    h = min(pred.shape[0], ref.shape[0])  # PartiCert may crop a data bar
    p, r = clean(pred[:h]).ravel(), clean(ref[:h]).ravel()
    np_, nr = int(p.max()) + 1, int(r.max()) + 1
    both = (p > 0) & (r > 0)
    pairs, inter = np.unique(p[both] * nr + r[both], return_counts=True)
    ap = np.bincount(p, minlength=np_)
    ar = np.bincount(r, minlength=nr)
    pi, ri = pairs // nr, pairs % nr
    iou = inter / (ap[pi] + ar[ri] - inter)
    tp = int((iou >= thr).sum())  # IoU > 0.5 matches are unique
    n_p, n_r = int((ap[1:] > 0).sum()), int((ar[1:] > 0).sum())
    return 2 * tp / max(1, n_p + n_r), tp, n_p, n_r


def score(work: Path):
    out = {}
    # --- synthetic --------------------------------------------------------
    pc = list(csv.DictReader(open(RES / "coverage_rows_final.csv", encoding="utf-8")))
    syn_rows = []
    for si, (name, s) in enumerate(ct.SCENARIOS.items()):
        for k in range(N_SETS):
            rng = np.random.default_rng(1000 * si + k)
            px = s["px"] * (1 + rng.normal(0, ct.CAL_SD))
            truth = ct.process_truth(name, s)
            row = dict(scenario=name, k=k, truth=truth)
            p = next(r for r in pc if r["scenario"] == name and int(r["k"]) == k)
            row.update(pc_mean=float(p["mean"]), pc_U=float(p["U"]), pc_cert=p["certified"] == "True")
            d = work / "syn" / name / f"k{k:02d}"
            for v in VARIANTS:
                parts = [ecds(d / f"img{i}.{v}_particles.csv") for i in range(s.get("n_img", ct.N_IMG))]
                if any(x is None for x in parts):
                    continue
                e = np.concatenate(parts) * px
                ms = sum(float((d / f"img{i}.{v}_ms.txt").read_text()) for i in range(len(parts)))
                if len(e) > 1:
                    row.update({f"{v}_mean": e.mean(), f"{v}_U": 2 * e.std(ddof=1) / np.sqrt(len(e)),
                                f"{v}_n": len(e), f"{v}_ms": ms})
            syn_rows.append(row)
    out["synthetic"] = syn_rows
    # --- expert -----------------------------------------------------------
    pc_ms = json.loads((work / "pc_ms.json").read_text())
    pe = {r["scan_id"]: r for r in csv.DictReader(open(RES / os.environ.get("PC_ROWS", "expert_masks_rows.csv"), encoding="utf-8"))}
    ex_rows = []
    for ref_p in sorted((work / "expert").glob("*.expert.tif")):
        sid = ref_p.name[: -len(".expert.tif")]
        ref = tifffile.imread(ref_p)
        ref_e = instance_ecds(ref, EXPERT_MIN_AREA)
        row = dict(scan_id=sid, ref_mean=ref_e.mean() if len(ref_e) else np.nan, ref_n=len(ref_e))
        p = pe.get(sid, {})
        if p.get("own_mean"):
            row.update(pc_mean=float(p["own_mean"]), pc_U=float(p["own_U"]), pc_cert=p["own_certified"] == "True",
                       pc_expert_mean=float(p["exp_mean"]) if p.get("exp_mean") else np.nan)
        for v in VARIANTS:
            e = ecds(work / "expert" / f"{sid}.{v}_particles.csv")
            lab_p = work / "expert" / f"{sid}.{v}_labels.tif"
            if e is None or not lab_p.exists():
                continue
            f1, tp, n_p, n_r = match_f1(tifffile.imread(lab_p), ref)
            row.update({f"{v}_mean": e.mean() if len(e) else np.nan,
                        f"{v}_U": 2 * e.std(ddof=1) / np.sqrt(len(e)) if len(e) > 1 else np.nan,
                        f"{v}_n": len(e), f"{v}_f1": f1,
                        f"{v}_ms": float((work / "expert" / f"{sid}.{v}_ms.txt").read_text())})
        pl = work / "pc_labels" / f"{sid}_labels.tif"
        if pl.exists():
            row["pc_f1"] = match_f1(tifffile.imread(pl), ref)[0]
        row["pc_ms"] = pc_ms.get(sid)
        ex_rows.append(row)
    out["expert"] = ex_rows
    for key, rows in out.items():
        keys = sorted({k for r in rows for k in r})
        with open(RES / f"imagej_benchmark_{key}.csv", "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
    summarize(out)


def summarize(out):
    tools = [("PartiCert", "pc")] + [(v, v) for v in VARIANTS]
    lines = ["Synthetic scenarios (40 samples each, true mean known)",
             "  scenario              | " + " | ".join(f"{t:>22s}" for t, _ in tools),
             "                        | " + " | ".join(f"{'|err| med  cover':>22s}" for _ in tools)]
    syn = out["synthetic"]
    for name in ct.SCENARIOS:
        rs = [r for r in syn if r["scenario"] == name]
        cells = []
        for _, k in tools:
            ok = [r for r in rs if f"{k}_mean" in r]
            if not ok:
                cells.append(f"{'–':>22s}")
                continue
            err = np.median([abs(r[f"{k}_mean"] / r["truth"] - 1) for r in ok])
            cov = np.mean([abs(r[f"{k}_mean"] - r["truth"]) <= r[f"{k}_U"] for r in ok])
            cells.append(f"{100 * err:8.2f} % {100 * cov:6.0f} %   ")
        lines.append(f"  {name:22s}| " + " | ".join(cells))
    ex = [r for r in out["expert"] if r.get("ref_n", 0) >= 2]
    lines += ["", f"Expert-verified SEM scans (n = {len(ex)} with >= 2 reference particles)",
              "  reference: mean ECD of the expert instances not touching the border (area >= 8 px)"]
    for t, k in tools:
        ok = [r for r in ex if np.isfinite(r.get(f"{k}_mean", np.nan))]
        if not ok:
            continue
        rel = np.array([r[f"{k}_mean"] / r["ref_mean"] - 1 for r in ok])
        f1 = np.array([r[f"{k}_f1"] for r in ok if f"{k}_f1" in r])
        ms = np.array([r[f"{k}_ms"] for r in ok if r.get(f"{k}_ms") is not None])
        cov = np.mean([abs(r[f"{k}_mean"] - r["ref_mean"]) <= r[f"{k}_U"] for r in ok if np.isfinite(r.get(f"{k}_U", np.nan))])
        lines.append(f"  {t:10s} scans {len(ok):3d}  median |error| {100 * np.median(np.abs(rel)):5.1f} %  "
                     f"within 5 % {100 * np.mean(np.abs(rel) <= 0.05):4.0f} %  within 10 % {100 * np.mean(np.abs(rel) <= 0.10):4.0f} %  "
                     f"median bias {100 * np.median(rel):+5.1f} %  F1(IoU>=0.5) median {np.median(f1):.2f}  "
                     f"stated interval covers {100 * cov:4.0f} %  time/scan median {np.median(ms) / 1000:.2f} s")
        if k == "pc":
            c = [r for r in ok if r.get("pc_cert")]
            rc = np.array([r["pc_mean"] / r["ref_mean"] - 1 for r in c])
            lines.append(f"  {'':10s} certified only: {len(c)} scans, median |error| {100 * np.median(np.abs(rc)):.1f} %, "
                         f"within 10 % {100 * np.mean(np.abs(rc) <= 0.10):.0f} %, interval covers "
                         f"{100 * np.mean([abs(r['pc_mean'] - r['ref_mean']) <= r['pc_U'] for r in c]):.0f} %")
    txt = "\n".join(lines)
    print(txt)
    (RES / "imagej_benchmark_summary.txt").write_text(txt + "\n", encoding="utf-8")


if __name__ == "__main__":
    cmd, work = sys.argv[1], Path(sys.argv[2])
    {"prep": lambda: prep(work), "run": lambda: run(work, sys.argv[3]), "pc": lambda: run_pc(work), "score": lambda: score(work)}[cmd]()
