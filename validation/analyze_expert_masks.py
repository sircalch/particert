"""Summary of expert_masks_compare.py (results/expert_masks_rows.csv)."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
f = sys.argv[1] if len(sys.argv) > 1 else HERE / "results" / "expert_masks_rows.csv"
d = pd.read_csv(f)
both = d.dropna(subset=["own_mean", "exp_mean"]).copy()
print(f"scans: {len(d)}; own analysis failed: {d.own_mean.isna().sum()}; "
      f"expert analysis failed: {d.exp_mean.isna().sum()}; compared: {len(both)}")
both["covered"] = both.covered.astype(bool)
both["own_certified"] = both.own_certified.astype(bool)
cert = both[both.own_certified]
notc = both[~both.own_certified]
pct = lambda x: f"{100 * np.mean(x):5.1f} %"
print(f"\ncertified: {len(cert)} ({pct(both.own_certified)} of compared)")
print(f"  expert mean inside mean ± U: {cert.covered.sum()}/{len(cert)} = {pct(cert.covered)}")
print(f"  CONFIDENT ERRORS (certified, expert outside ± U): {(~cert.covered).sum()}")
print(f"  difference own - expert: median {100 * cert.diff_rel.median():+.1f} %, "
      f"IQR {100 * cert.diff_rel.quantile(.25):+.1f} .. {100 * cert.diff_rel.quantile(.75):+.1f} %")
print(f"  |diff| / U: median {np.median(np.abs(cert.own_mean - cert.exp_mean) / cert.own_U):.2f}")
print(f"\nnot certified: {len(notc)}")
print(f"  selective capture: {notc.own_selective.astype(bool).sum()}, "
      f"incomplete budget: {(~notc.own_budget_complete.astype(bool)).sum()}, "
      f"mostly unresolved aggregates: {(notc.get('own_agg_area_frac', pd.Series(dtype=float)) > 0.5).sum()}, "
      f"fewer than 30 particles: {(notc.own_n < 30).sum()}")
print(f"  expert mean inside mean ± U: {pct(notc.covered)}")
if "in_range" in notc:
    r = notc.dropna(subset=["in_range"])
    print(f"  expert mean inside the reported population range: {r.in_range.astype(bool).sum()}/{len(r)}")
print("\nconfident errors:")
cols = ["scan_id", "own_mean", "own_U", "own_k", "own_n", "exp_mean", "exp_n", "diff_rel", "own_dominant", "own_median_px"]
print(cert[~cert.covered][cols].round(3).to_string(index=False))
print("\nparticle count ratio own/expert (certified): median "
      f"{(cert.own_n / cert.exp_n).median():.2f}, IQR {(cert.own_n / cert.exp_n).quantile(.25):.2f}"
      f"..{(cert.own_n / cert.exp_n).quantile(.75):.2f}")
