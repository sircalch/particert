"""Publication figures from the committed validation results.

Reads only aggregate results that are in the repository:
  results/coverage_rows_final.csv   synthetic coverage study (10 scenarios x 40)
  results/expert_masks_rows.csv     expert set (Zenodo 10.5281/zenodo.23770920, CC BY 4.0)
No BAM TiO2 data is used (CC BY-NC-ND: analysed locally, never redistributed).

Writes figures/fig1_coverage.{png,pdf}, fig2_normalized_error.{png,pdf},
fig3_expert_set.{png,pdf}.

Usage: python figures.py
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import binom

HERE = Path(__file__).resolve().parent
RES, OUT = HERE / "results", HERE / "figures"

BLUE, ORANGE, GRAY, INK, MUTE, GRID = "#257de0", "#f47230", "#9aa3ad", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": MUTE, "axes.labelcolor": INK,
    "xtick.color": MUTE, "ytick.color": MUTE, "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "legend.frameon": False,
    "savefig.dpi": 300, "svg.fonttype": "none", "pdf.fonttype": 42,
})

LABELS = {
    "clean_20px": "clean, ~20 px", "blurry_20px": "blurry (PSF σ 2.5 px)", "small_7px": "small, ~7 px",
    "touching_20px": "touching", "overlapping_20px": "heavily overlapping", "tem_dark_20px": "dark particles (TEM)",
    "polydisperse_gsd1.5": "polydisperse (GSD 1.5)", "noisy_lowcontrast": "noisy, low contrast",
    "one_image": "one image only", "ten_sparse_images": "ten sparse images",
}


def save(fig, name):
    OUT.mkdir(exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{name}.{ext}", bbox_inches="tight")
    plt.close(fig)


def fig_coverage(d):
    """Coverage of the true mean by mean ± U vs the usual mean ± 2·SEM."""
    order = list(LABELS)
    g = d.groupby("scenario")
    n = int(g.size().min())
    lo = binom.ppf(0.025, n, 0.95) / n * 100  # 95 % acceptance range for a true 95 %
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    y = np.arange(len(order))[::-1]
    ax.axvspan(lo, 100, color=BLUE, alpha=0.08, lw=0,
               label=f"consistent with a true 95 % ({int(round(lo * n / 100))}–{n} of {n})")
    ax.axvline(95, color=MUTE, lw=0.8, ls=(0, (3, 2)))
    pc = [100 * g.get_group(s).covered.mean() for s in order]
    nv = [100 * g.get_group(s).naive_covered.mean() for s in order]
    for yi, a, b in zip(y, nv, pc):
        ax.plot([a, b], [yi, yi], color=GRID, lw=1.6, zorder=1)
    ax.scatter(nv, y, s=34, facecolor="white", edgecolor=GRAY, lw=1.4, zorder=2, label="mean ± 2·SEM (usual report)")
    ax.scatter(pc, y, s=38, color=BLUE, edgecolor="white", lw=1.0, zorder=3, label="PartiCert mean ± U")
    ax.set_yticks(y, [LABELS[s] for s in order])
    ax.set_xlim(0, 103)
    ax.set_xlabel(f"samples whose interval contains the true mean (%, n = {n} per scenario)")
    ax.text(95, 1.01, "95 %", transform=ax.get_xaxis_transform(), ha="center", va="bottom", color=MUTE, fontsize=7.5)
    ax.grid(axis="x", color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    ax.set_ylim(-0.6, len(order) - 0.4)
    ax.legend(loc="upper left", bbox_to_anchor=(-0.45, -0.16), ncol=2, handletextpad=0.4, columnspacing=1.2)
    save(fig, "fig1_coverage")


def fig_normalized_error(d):
    """(mean − truth) / U for every synthetic sample: |e| ≤ 1 means covered."""
    order = list(LABELS)
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    rng = np.random.default_rng(0)
    ax.axvspan(-1, 1, color=BLUE, alpha=0.08, lw=0)
    for x in (-1, 1):
        ax.axvline(x, color=MUTE, lw=0.8, ls=(0, (3, 2)))
    ax.axvline(0, color=GRID, lw=0.8)
    for i, s in enumerate(order[::-1]):
        e = ((d[d.scenario == s]["mean"] - d[d.scenario == s].truth) / d[d.scenario == s].U).to_numpy()
        yy = i + rng.uniform(-0.22, 0.22, len(e))
        inside = np.abs(e) <= 1
        ax.scatter(e[inside], yy[inside], s=9, color=BLUE, alpha=0.75, lw=0)
        ax.scatter(e[~inside], yy[~inside], s=22, color=ORANGE, marker="^", lw=0)
    ax.set_yticks(range(len(order)), [LABELS[s] for s in order[::-1]])
    lim = max(1.6, float(np.nanmax(np.abs((d["mean"] - d.truth) / d.U))) * 1.08)
    ax.set_xlim(-lim, lim)
    ax.set_xlabel("normalized error  (mean − true mean) / U")
    ax.text(1.03, len(order) - 0.45, "outside ± U", color=MUTE, fontsize=7.5, va="center")
    ax.text(0, len(order) - 0.45, "inside ± U", color=MUTE, fontsize=7.5, ha="center", va="center")
    ax.set_ylim(-0.7, len(order) - 0.1)
    ax.grid(axis="x", color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    save(fig, "fig2_normalized_error")


def fig_expert(d):
    """Own segmentation vs expert masks on 153 real SEM scans."""
    d = d[d.own_mean.notna() & d.exp_mean.notna()].copy()
    cert = d.own_certified.astype(str).str.lower() == "true"
    cov = d.covered.astype(str).str.lower() == "true"
    fig, ax = plt.subplots(figsize=(4.2, 4.0))
    lo, hi = 2.5, 120
    ax.plot([lo, hi], [lo, hi], color=MUTE, lw=0.8, ls=(0, (3, 2)), zorder=1)
    w = d[~cert]
    ax.scatter(w.exp_mean, w.own_mean, s=12, color=GRAY, alpha=0.6, lw=0, zorder=2,
               label=f"withheld, no certificate ({len(w)})")
    for mask, col, mk, lab in [(cert & cov, BLUE, "o", "certified, expert mean inside ± U"),
                               (cert & ~cov, ORANGE, "^", "certified, expert mean outside ± U")]:
        s = d[mask]
        ax.errorbar(s.exp_mean, s.own_mean, yerr=s.own_U, fmt="none", ecolor=col, elinewidth=0.8, alpha=0.7, zorder=3)
        ax.scatter(s.exp_mean, s.own_mean, s=22 if mk == "o" else 30, color=col, marker=mk, edgecolor="white", lw=0.6,
                   zorder=4, label=f"{lab} ({len(s)})")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ticks = [3, 5, 10, 20, 50, 100]
    ax.set_xticks(ticks, [str(t) for t in ticks])
    ax.set_yticks(ticks, [str(t) for t in ticks])
    ax.minorticks_off()
    ax.set_xlabel("mean ECD from the expert masks (px)")
    ax.set_ylabel("PartiCert mean ECD, own segmentation (px)")
    ax.grid(color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    ax.legend(loc="upper left", bbox_to_anchor=(0, -0.14), handletextpad=0.3)
    save(fig, "fig3_expert_set")


def main():
    cov = pd.read_csv(RES / "coverage_rows_final.csv")
    fig_coverage(cov)
    fig_normalized_error(cov)
    fig_expert(pd.read_csv(RES / "expert_masks_rows.csv"))
    print("written to", OUT)


if __name__ == "__main__":
    main()
