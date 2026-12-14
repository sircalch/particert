"""Classify segmentation errors against the expert instances.

For every expert-verified scan (Possart et al., Zenodo 10.5281/zenodo.23770920,
CC BY 4.0) a predicted label image is compared with the expert instances
(both without border-touching instances and instances < 8 px):

  matched      IoU >= 0.5 with one expert instance
  merged       expert instance whose best-overlapping prediction covers it
               (>= 50 % of it) but also >= 50 % of another expert instance
  over-split   expert instance covered >= 50 % by two or more predictions
               together but by no single one at IoU >= 0.5
  missed       expert instance with < 20 % of its area under any prediction
  shape        other unmatched expert instances (outline too different)
  false pos.   prediction with < 20 % of its area on any expert instance

measured_precision() reruns PartiCert per scan and scores only the objects it
measures (results/segmentation_precision_summary.txt).

Usage: python segmentation_errors.py WORKDIR [labels_subdir_or_suffix ...]
  WORKDIR from imagej_benchmark.py; default predictions: pc_labels and the
  ImageJ Otsu labels.
"""

import sys
from collections import Counter
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from edge_level_study import half  # noqa: E402
from imagej_benchmark import clean  # noqa: E402


def classify(pred, ref):
    h = min(pred.shape[0], ref.shape[0])
    p, r = clean(pred[:h]), clean(ref[:h])
    pf, rf = p.ravel(), r.ravel()
    np_, nr = int(pf.max()) + 1, int(rf.max()) + 1
    ap = np.bincount(pf, minlength=np_)
    ar = np.bincount(rf, minlength=nr)
    both = (pf > 0) & (rf > 0)
    pairs, inter = np.unique(pf[both] * nr + rf[both], return_counts=True)
    pi, ri = pairs // nr, pairs % nr
    iou = inter / (ap[pi] + ar[ri] - inter)
    c = Counter()
    refs = [i for i in range(1, nr) if ar[i] > 0]
    preds = [i for i in range(1, np_) if ap[i] > 0]
    matched_r = set(ri[iou >= 0.5])
    matched_p = set(pi[iou >= 0.5])
    # per-ref and per-pred overlap tables
    by_r, by_p = {}, {}
    for a, b, n in zip(pi, ri, inter):
        by_r.setdefault(b, []).append((a, n))
        by_p.setdefault(a, []).append((b, n))
    for i in refs:
        if i in matched_r:
            c["matched"] += 1
            continue
        ov = by_r.get(i, [])
        covered = sum(n for _, n in ov) / ar[i]
        if covered < 0.2:
            c["missed"] += 1
            continue
        best = max(ov, key=lambda t: t[1])[0]
        others = [b for b, n in by_p[best] if b != i and n >= 0.5 * ar[b]]
        if best and max(n for _, n in ov) >= 0.5 * ar[i] and others:
            c["merged"] += 1
        elif covered >= 0.5 and len([1 for _, n in ov if n >= 0.1 * ar[i]]) >= 2:
            c["over-split"] += 1
        else:
            c["shape"] += 1
    for j in preds:
        if j in matched_p:
            continue
        if sum(n for _, n in by_p.get(j, [])) / ap[j] < 0.2:
            c["false pos."] += 1
    c["n_ref"] = len(refs)
    c["n_pred"] = len(preds)
    return c


def main():
    work = Path(sys.argv[1])
    srcs = sys.argv[2:] or ["pc_labels", "IJ-otsu"]
    cats = ["matched", "merged", "over-split", "missed", "shape", "false pos."]
    for src in srcs:
        tot = {"cal": Counter(), "val": Counter()}
        for ref_p in sorted((work / "expert").glob("*.expert.tif")):
            sid = ref_p.name[: -len(".expert.tif")]
            pl = (work / src / f"{sid}_labels.tif") if (work / src).is_dir() else (work / "expert" / f"{sid}.{src}_labels.tif")
            if not pl.exists():
                continue
            tot[half(sid)] += classify(tifffile.imread(pl), tifffile.imread(ref_p))
        for hname, c in tot.items():
            nr, npd = c["n_ref"], c["n_pred"]
            f1 = 2 * c["matched"] / max(1, nr + npd)
            print(f"{src:12s} {hname}: expert {nr:6d} pred {npd:6d} F1(pooled) {f1:.3f} | "
                  + "  ".join(f"{k} {100 * c[k] / max(1, nr if k != 'false pos.' else npd):4.1f} %" for k in cats))



def measured_precision(work: Path, tag: str, extra=()):
    """Run PartiCert per scan and score only the objects it measures."""
    import csv
    import shutil
    import subprocess
    from concurrent.futures import ThreadPoolExecutor

    from expert_masks_compare import EXE, MIN_AREA

    runs = work / f"pc_runs{tag}"
    runs.mkdir(exist_ok=True)
    scans = sorted(p for p in (work / "expert").glob("*.tif") if p.name.count(".") == 1)

    def go(img):
        d = runs / img.stem
        (d / "i").mkdir(parents=True, exist_ok=True)
        shutil.copy(img, d / "i" / img.name)
        subprocess.run([str(EXE), "analyze", str(d / "i"), "--out", str(d / "o"), "--quiet", "--pixel-size-nm", "1",
                        "--min-area-px", str(MIN_AREA), "--bootstrap", "200", "--no-selection-test", "--save-masks",
                        *extra], capture_output=True)

    with ThreadPoolExecutor(4) as ex:
        list(ex.map(go, scans))
    tot = {}
    for img in scans:
        o = runs / img.stem / "o"
        lp = o / f"{img.stem}_labels.tif"
        if not lp.exists():
            continue
        lab = tifffile.imread(lp).astype(np.int64)
        inc = np.zeros(lab.max() + 1, bool)
        for r in csv.DictReader(open(o / "particles.csv", encoding="utf-8")):
            if r["included"] == "true":
                inc[int(r["label"])] = True
        c = classify(np.where(inc[lab], lab, 0), tifffile.imread(work / "expert" / f"{img.stem}.expert.tif"))
        tot.setdefault(half(img.stem), Counter()).update(c)
    out = []
    for h, c in sorted(tot.items()):
        nr, npd = c["n_ref"], c["n_pred"]
        out.append(f"measured objects{tag} {h}: expert {nr} measured {npd}  precision {c['matched'] / max(1, npd):.3f}  "
                   f"recall {c['matched'] / max(1, nr):.3f}  false pos {100 * c['false pos.'] / max(1, npd):.1f} %  "
                   f"merged {100 * c['merged'] / nr:.1f} %  missed {100 * c['missed'] / nr:.1f} %")
    print("\n".join(out))
    return out



def fates(work: Path, tag: str):
    """What happened to every expert particle in the PartiCert run pc_runs{tag}."""
    import csv
    from imagej_benchmark import clean
    tot, sizes, ratio = {}, {}, {}
    for d in sorted((work / f"pc_runs{tag}").iterdir()):
        o = d / "o"
        lp = o / f"{d.name}_labels.tif"
        if not lp.exists():
            continue
        lab = tifffile.imread(lp).astype(np.int64)
        ref = clean(tifffile.imread(work / "expert" / f"{d.name}.expert.tif"))
        h = min(lab.shape[0], ref.shape[0])
        lab, ref = lab[:h], ref[:h]
        st = {}
        for r in csv.DictReader(open(o / "particles.csv", encoding="utf-8")):
            st[int(r["label"])] = ("measured" if r["included"] == "true" else "border" if r["touches_border"] == "true"
                                   else "aggregate" if r["aggregate"] == "true" else "fragment" if r["fragment"] == "true"
                                   else "excluded (other)")
        rf, lf = ref.ravel(), lab.ravel()
        nr, nl = rf.max() + 1, lf.max() + 1
        ar, al = np.bincount(rf, minlength=nr), np.bincount(lf, minlength=nl)
        m = (rf > 0) & (lf > 0)
        pairs, inter = np.unique(rf[m] * nl + lf[m], return_counts=True)
        best = {}
        for p, n in zip(pairs, inter):
            i, j = p // nl, p % nl
            iou = n / (ar[i] + al[j] - n)
            if i not in best or iou > best[i][1]:
                best[i] = (j, iou, n / ar[i])
        c = tot.setdefault(half(d.name), Counter())
        for i in range(1, nr):
            if ar[i] == 0:
                continue
            j, iou, cov = best.get(i, (0, 0, 0))
            if j == 0 or cov < 0.2:
                k = "not detected"
            else:
                k = f"{st.get(j, 'rejected (Rose/texture/min area)')}, IoU {'>=' if iou >= 0.5 else '<'} 0.5"
            c[k] += 1
            sizes.setdefault(k, []).append(2 * np.sqrt(ar[i] / np.pi))
            if k.startswith("measured"):
                ratio.setdefault(half(d.name), []).append(np.sqrt(al[j] / ar[i]))
    out = []
    for h, c in sorted(tot.items()):
        n = sum(c.values())
        rr = np.array(ratio.get(h, [np.nan]))
        out.append(f"expert particles{tag} {h}: {n}; measured/traced ECD of measured matches: median "
                   f"{np.median(rr):.3f}, IQR {np.percentile(rr, 25):.3f}..{np.percentile(rr, 75):.3f}")
        out += [f"   {k:42s} {v:6d} {100 * v / n:5.1f} %  traced ECD median {np.median(sizes[k]):.0f} px"
                for k, v in c.most_common()]
    print("\n".join(out))
    return out


if __name__ == "__main__":
    main()
