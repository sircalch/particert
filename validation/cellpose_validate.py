"""Validation of the optional Cellpose segmenter (particert[cellpose]) and
calibration of its segmentation uncertainty CELLPOSE_U.

Data (both with expert instance annotation):
  expert  the 153 expert-verified SEM scans of Possart et al. (Zenodo
          10.5281/zenodo.23770920, CC BY 4.0), crops as in
          imagej_benchmark.py (WORKDIR/expert), sizes in px, min area 8 px;
          reference: mean ECD of the expert instances not touching the border;
  bam     40 TiO2 SEM images of Rühle et al. (Zenodo 10.5281/zenodo.4563942,
          CC BY-NC-ND; local only), crops of imagej_benchmark_real.py;
          reference as compare_bam.py.
Every sample is split by hash into a calibration and a held-out half (the
same half() as edge_level_study.py).

Step 1 (run): PartiCert with segmenter="cellpose" and masks_u = 0 on every
sample; Cellpose labels are kept in WORKDIR/cp_<dataset>/<sample>.
Step 2 (score): CELLPOSE_U is the smallest relative standard uncertainty for
which at least 95 % of the calibration samples (both datasets) hold the
reference inside mean ± k·sqrt(uc0² + (u·mean)²); coverage is then reported
on the held-out half, per dataset. BAM per-sample rows stay in WORKDIR.

Usage
  python cellpose_validate.py run   WORKDIR IJBENCH IJREAL
  python cellpose_validate.py score WORKDIR [IJREAL]
"""

import csv
import json
import sys
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from edge_level_study import half  # noqa: E402
from expert_masks_compare import MIN_AREA  # noqa: E402
from imagej_benchmark import instance_ecds  # noqa: E402

RES = HERE / "results"


def samples(ijbench: Path, ijreal: Path):
    for p in sorted((ijbench / "expert").glob("*.tif")):
        if p.name.count(".") != 1:
            continue
        ref = instance_ecds(tifffile.imread(p.with_name(p.stem + ".expert.tif")), MIN_AREA)
        if len(ref) >= 2:
            yield dict(dataset="expert", sample=p.stem, path=p, px=1.0, min_area=MIN_AREA, ref=float(ref.mean()))
    for m in json.loads((ijreal / "meta.json").read_text(encoding="utf-8"))["bam"]:
        if m["ref"] and m["ref_n"] >= 2:
            yield dict(dataset="bam", sample=m["sample"], path=ijreal / "bam" / f"{m['sample']}.tif", px=m["px"],
                       min_area=20, ref=m["ref"])


def run(work: Path, ijbench: Path, ijreal: Path):
    import particert

    work.mkdir(parents=True, exist_ok=True)
    done = {}
    out = work / "rows.jsonl"
    if out.exists():
        for line in out.read_text(encoding="utf-8").splitlines():
            r = json.loads(line)
            done[(r["dataset"], r["sample"])] = r
    with open(out, "a", encoding="utf-8") as fh:
        for s in samples(ijbench, ijreal):
            key = (s["dataset"], s["sample"])
            if key in done:
                continue
            row = dict(dataset=s["dataset"], sample=s["sample"], half=half(s["sample"]), ref=s["ref"])
            try:
                res = particert.analyze(s["path"], segmenter="cellpose", masks_u=0.0, pixel_size_nm=s["px"],
                                        min_area_px=s["min_area"], bootstrap=1000,
                                        masks_out=work / f"cp_{s['dataset']}" / s["sample"])
                R = res.certificate["result"]
                row.update(mean=R["mean_ecd_nm"], uc=R["combined_standard_uncertainty_nm"], k=R["coverage_factor"],
                           U=R["expanded_uncertainty_nm"], certified=R["certified"], n=R["n_particles"],
                           split=next((t["u_nm"] for t in res.certificate["uncertainty_budget"]
                                       if t["source"] == "particle_splitting"), None))
            except Exception as e:  # noqa: BLE001 - record and go on
                row["error"] = str(e)[:200]
            fh.write(json.dumps(row) + "\n")
            fh.flush()
            print(s["dataset"], s["sample"], row.get("mean"), row.get("ref"), row.get("error", ""), flush=True)


def covers(r, u):
    U = r["k"] * np.hypot(r["uc"], u * r["mean"])
    return abs(r["mean"] - r["ref"]) <= U


def score(work: Path, ijreal: Path | None = None):
    rows = [json.loads(x) for x in (work / "rows.jsonl").read_text(encoding="utf-8").splitlines()]
    ok = [r for r in rows if "mean" in r and r["certified"]]
    cal = [r for r in ok if r["half"] == "cal"]
    grid = np.round(np.arange(0, 0.301, 0.005), 3)
    u_cal = next((u for u in grid if np.mean([covers(r, u) for r in cal]) >= 0.95), None)
    lines = [f"Cellpose segmenter (cyto3, diameter from PartiCert's isolated particles, splitting term x0.8/x1.2)",
             f"samples: {len(rows)}; analysed {sum('mean' in r for r in rows)}; certified {len(ok)}",
             f"CELLPOSE_U (smallest u with >= 95 % coverage on the calibration half, {len(cal)} samples): {u_cal}", ""]
    for ds in ("expert", "bam"):
        for h in ("cal", "val"):
            rs = [r for r in ok if r["dataset"] == ds and r["half"] == h]
            if not rs:
                continue
            rel = np.array([r["mean"] / r["ref"] - 1 for r in rs])
            c0 = np.mean([covers(r, 0.0) for r in rs])
            cu = np.mean([covers(r, u_cal) for r in rs]) if u_cal is not None else float("nan")
            lines.append(f"  {ds:6s} {h}: n {len(rs):3d}  median |err| {100 * np.median(np.abs(rel)):5.1f} %  "
                         f"within 10 % {100 * np.mean(np.abs(rel) <= .1):3.0f} %  median bias {100 * np.median(rel):+5.1f} %  "
                         f"covers: u=0 {100 * c0:3.0f} %, u={u_cal} {100 * cu:3.0f} %")
    if ijreal is not None:
        lines += size_check(rows, ok, u_cal, ijreal)
    txt = "\n".join(lines)
    print(txt)
    (RES / "cellpose_validation_summary.txt").write_text(txt + "\n", encoding="utf-8")
    ex = [r for r in rows if r["dataset"] == "expert"]
    if ex:
        keys = sorted({k for r in ex for k in r})
        with open(RES / "cellpose_validation_expert.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            w.writerows(ex)


def size_check(rows, ok, u_cal, ijreal: Path):
    """Bias against particle size in px (mean ECD / pixel size), per dataset:
    whether a size-dependent correction could replace part of CELLPOSE_U."""
    px = {m["sample"]: m["px"] for m in json.loads((ijreal / "meta.json").read_text(encoding="utf-8"))["bam"]}
    an = [r for r in rows if "mean" in r]

    def dpx(r):
        return r["mean"] / (1.0 if r["dataset"] == "expert" else px[r["sample"]])

    out = ["", "Bias against particle size (all analysed samples; size = mean ECD in px):"]
    for ds in ("expert", "bam"):
        for lo, hi in ((0, 8), (8, 15), (15, 20), (20, 40), (40, np.inf)):
            rel = [r["mean"] / r["ref"] - 1 for r in an if r["dataset"] == ds and lo <= dpx(r) < hi]
            if rel:
                out.append(f"  {ds:6s} {lo:>3}-{hi:<4} px: n {len(rel):3d}  median bias {100 * np.median(rel):+5.1f} %")
    small = [r for r in ok if dpx(r) < 15]
    if small and u_cal is not None:
        out.append(f"  certified samples below 15 px: {len(small)}, covered at u={u_cal}: "
                   f"{100 * np.mean([covers(r, u_cal) for r in small]):.0f} % (the certificate warns below 15 px)")
    out.append("  At the same size (20-40 px) the two datasets have opposite bias: it depends on the image")
    out.append("  type and annotation, not on size, so no size correction is applied (one fitted on the")
    out.append("  calibration half improved the expert set but worsened BAM on the held-out half).")
    return out


if __name__ == "__main__":
    cmd, work = sys.argv[1], Path(sys.argv[2])
    if cmd == "run":
        run(work, Path(sys.argv[3]), Path(sys.argv[4]))
    else:
        score(work, Path(sys.argv[3]) if len(sys.argv) > 3 else None)
