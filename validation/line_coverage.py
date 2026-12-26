"""Does the uncertainty of the line tool cover the reference width?

For each image, one line is drawn across each of up to six annotated objects:
along the short axis, with the sloppiness of a hand (each end off by up to 10 %
of the width, the direction by up to 7 degrees). The reference of a line is the
shortest chord of the annotation through its middle within +/-20 degrees, which
is what the tool looks for. Sampling and calibration terms are removed from the
stated budget. The annotation has its own error, which counts against the tool.

Usage:  python line_coverage.py BANKS_DIR OUT.pkl [images_per_bank]
"""

import math
import pickle
import sys
import warnings

import numpy as np
from scipy import ndimage as ndi

import particert.manual as M
from manual_coverage import images, pick
from particert.report import load_gray

warnings.filterwarnings("ignore")
T = np.arange(-400, 400.1, 0.25)


def chord(mask, x, y, angle):
    """(start, end) along the direction through (x, y) of the run of mask holding the point."""
    s = ndi.map_coordinates(mask, [y + T * math.sin(angle), x + T * math.cos(angle)], order=1) >= 0.5
    i = j = len(T) // 2
    if not s[i]:
        return None
    while i > 0 and s[i - 1]:
        i -= 1
    while j < len(T) - 1 and s[j + 1]:
        j += 1
    return T[i] - 0.125, T[j] + 0.125


def draw(mask, rng):
    """A hand-drawn line across the short axis of the object, and its reference width."""
    d = ndi.distance_transform_edt(mask)
    y, x = np.unravel_index(d.argmax(), mask.shape)
    yy, xx = np.nonzero(mask)
    w, v = np.linalg.eigh(np.cov(np.vstack([xx, yy])))
    angle = math.atan2(v[1, 0], v[0, 0]) + math.radians(rng.uniform(-7, 7))
    m = mask.astype(np.float32)
    c = chord(m, x, y, angle)
    if c is None or c[1] - c[0] < 8:
        return None
    n = c[1] - c[0]
    t0, t1 = c[0] + rng.uniform(-.1, .1) * n, c[1] + rng.uniform(-.1, .1) * n
    ux, uy = math.cos(angle), math.sin(angle)
    line = (x + ux * t0, y + uy * t0, x + ux * t1, y + uy * t1)
    mx, my = x + ux * (t0 + t1) / 2, y + uy * (t0 + t1) / 2
    widths = [c2[1] - c2[0] for deg in range(-20, 21, 2) if (c2 := chord(m, mx, my, angle + math.radians(deg)))]
    return (line, min(widths)) if widths else None


def main():
    root, out = sys.argv[1], sys.argv[2]
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    rows = []
    for bank in ("emps", "afm_geometric", "afm_bacteria", "bbbc038"):
        rng, hand = np.random.default_rng(11), np.random.default_rng(5)
        for k, (f, objs) in enumerate(images(root, bank, rng, n)):
            shape = load_gray(f)[0].shape
            cand = [o[:shape[0]] for o in objs if o.shape[1] == shape[1] and o.shape[0] >= shape[0]]
            cand = [o for o in cand if o.sum() >= 150 and not (o[0].any() or o[-1].any() or o[:, 0].any() or o[:, -1].any())]
            drawn = [d for o in pick(rng, cand, 6) if (d := draw(o, hand))]
            if not drawn:
                continue
            try:
                cert = M.measure_lines(f, [d[0] for d in drawn], 1.0)
            except ValueError:
                rows.append({"bank": bank, "image": k, "drawn": len(drawn), "n": 0})
                continue
            used = [(q, ref) for q, (_, ref) in zip(cert["measurements"], drawn) if q["used"]]
            terms = {t["source"]: t["u_nm"] for t in cert["uncertainty_budget"] if t["source"] not in ("sampling", "calibration")}
            rows.append({"bank": bank, "image": k, "drawn": len(drawn), "n": len(used), "terms": terms,
                         "mean": float(np.mean([q["value_nm"] for q, _ in used])), "ref": float(np.mean([r for _, r in used])),
                         "each": [(q["value_nm"], r, q["expanded_uncertainty_nm"]) for q, r in used]})
        print(bank, "done", flush=True)
    with open(out, "wb") as h:
        pickle.dump(rows, h)
    report(rows)


def report(rows):
    for bank in dict.fromkeys(r["bank"] for r in rows):
        g = [r for r in rows if r["bank"] == bank]
        u_ = [r for r in g if r["n"]]
        each = np.array([e for r in u_ for e in r["each"]])
        err = np.array([abs(r["mean"] - r["ref"]) / r["ref"] for r in u_])
        u = np.array([2 * math.sqrt(sum(v * v for v in r["terms"].values())) / r["ref"] for r in u_])
        rel = (each[:, 0] - each[:, 1]) / each[:, 1]
        print(f"{bank:14s} images={len(u_):3d} lines kept={len(each)}/{sum(r['drawn'] for r in g)} "
              f"covered={100 * np.mean(err <= u):3.0f}% median error={100 * np.median(err):.1f}% 95th={100 * np.percentile(err, 95):.0f}% "
              f"median U={100 * np.median(u):.1f}% | lines within 10%={100 * np.mean(np.abs(rel) <= .1):.0f}% "
              f"median bias={100 * np.median(rel):+.1f}%")


if __name__ == "__main__":
    main()
