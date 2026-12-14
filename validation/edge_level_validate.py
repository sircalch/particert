"""Validate --edge-level against the expert's traced outlines.

The edge level 0.20 was chosen from the calibration half of the expert set
(edge_level_study.py: per-scan median of the equivalent edge level 0.199).
Here PartiCert (own segmentation, full budget, same settings as
expert_masks_compare.py) is run on every expert-verified scan at edge level
0.5 (default) and 0.2, and its mean ± U is compared with the plain mean ECD
of the expert instances as traced (not touching the border, area >= 8 px).
Results are reported separately for the calibration and the held-out
validation half.

Needs the cropped scans written by `imagej_benchmark.py prep WORKDIR`.
Usage: python edge_level_validate.py WORKDIR
"""

import csv
import json
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from edge_level_study import half  # noqa: E402
from expert_masks_compare import EXE, MIN_AREA  # noqa: E402
from imagej_benchmark import instance_ecds  # noqa: E402

RES = HERE / "results"
# (edge level, edge-level standard uncertainty); 0.10 = robust SD of the
# per-scan expert edge level in the calibration half (0.106).
LEVELS = [(0.5, 0.0), (0.2, 0.0), (0.2, 0.1)]


def one(img: Path, level):
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        (td / "i").mkdir()
        (td / "i" / img.name).write_bytes(img.read_bytes())
        p = subprocess.run([str(EXE), "analyze", str(td / "i"), "--out", str(td / "o"), "--quiet",
                            "--pixel-size-nm", "1", "--min-area-px", str(MIN_AREA), "--bootstrap", "1000",
                            "--edge-level", str(level[0]), "--edge-level-u", str(level[1])], capture_output=True, text=True)
        if p.returncode:
            return None
        return json.loads((td / "o" / "certificate.json").read_text(encoding="utf-8"))


def main():
    work = Path(sys.argv[1]) / "expert"
    scans = sorted(p for p in work.glob("*.tif") if p.name.count(".") == 1)
    jobs = [(s, lv) for s in scans for lv in LEVELS]
    with ThreadPoolExecutor(4) as ex:
        certs = list(ex.map(lambda j: one(*j), jobs))
    rows = []
    for (s, lv), c in zip(jobs, certs):
        ref = instance_ecds(tifffile.imread(work / f"{s.stem}.expert.tif"), MIN_AREA)
        if c is None or len(ref) < 2:
            continue
        R = c["result"]
        rows.append(dict(scan_id=s.stem, half=half(s.stem), edge_level=lv[0], edge_level_u=lv[1], ref_mean=ref.mean(),
                         mean=R["mean_ecd_nm"], U=R["expanded_uncertainty_nm"], certified=R["certified"],
                         rel=R["mean_ecd_nm"] / ref.mean() - 1,
                         covered=abs(R["mean_ecd_nm"] - ref.mean()) <= R["expanded_uncertainty_nm"]))
    with open(RES / "edge_level_validation.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    lines = ["PartiCert vs the expert's traced outlines (plain mean ECD of the expert instances)"]
    for hname in ("cal", "val"):
        for lv in LEVELS:
            rs = [r for r in rows if r["half"] == hname and (r["edge_level"], r["edge_level_u"]) == lv]
            ce = [r for r in rs if r["certified"]]
            rel = np.array([r["rel"] for r in rs])
            lines.append(
                f"  {hname} half, edge level {lv[0]:.2f} ± {lv[1]:.2f}: {len(rs)} scans, median error {100 * np.median(rel):+.1f} %, "
                f"median |error| {100 * np.median(np.abs(rel)):.1f} %, within 10 % {100 * np.mean(np.abs(rel) <= 0.1):.0f} % | "
                f"certified {len(ce)}, interval contains expert mean {sum(r['covered'] for r in ce)}/{len(ce)}"
                + (f" = {100 * np.mean([r['covered'] for r in ce]):.1f} %" if ce else ""))
    txt = "\n".join(lines)
    print(txt)
    (RES / "edge_level_validation_summary.txt").write_text(txt + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
