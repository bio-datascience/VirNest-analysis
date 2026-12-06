#!/usr/bin/env python3
"""
plot_contig_length_distribution.py

Reproducible comparison of viral contig-length distributions between the
CAMISIM_600genomes simulation and the real IBD virome, supporting the
Methods claim that the simulated contigs were length-matched to the IBD data.

Two panels: (a) kernel-density estimate, (b) empirical cumulative distribution
(ECDF) -- the near-perfect ECDF overlap is the crispest evidence of matching.
Colour-blind-safe Okabe-Ito palette (blue = simulated, vermillion = real).

Inputs (contig tables with a 'Size (Kb)' column; overridable via env vars):
  CAMISIM : data/input/simulation/camisim600_contigs.nucl.parquet   [CAMISIM_CONTIGS]
  IBD     : data/input/ibd/ibd_contigs.nucl.parquet                 [IBD_CONTIGS]
Output (vector PDF + raster PNG):
  results/figures/contig_length_distribution.{pdf,png}              [FIG_OUT]

Run:
  VIRNEST_ROOT=$(pwd) python src/simulation/plot_contig_length_distribution.py
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(os.environ.get("VIRNEST_ROOT", os.getcwd()))
CAMISIM = Path(os.environ.get(
    "CAMISIM_CONTIGS", ROOT / "data/input/simulation/camisim600_contigs.nucl.parquet"))
IBD = Path(os.environ.get(
    "IBD_CONTIGS", ROOT / "data/input/ibd/ibd_contigs.nucl.parquet"))
FIG_OUT = Path(os.environ.get(
    "FIG_OUT", ROOT / "results/figures/contig_length_distribution"))

# --- Okabe-Ito colour-blind-safe palette -------------------------------------
CAM_COL = "#0072B2"   # blue     -> simulated (CAMISIM)
IBD_COL = "#D55E00"   # vermilion -> real (IBD)
INK, GRID = "#1A1A1A", "#E4E4E4"
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "axes.linewidth": 0.8, "axes.edgecolor": INK,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out",
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.major.size": 3, "ytick.major.size": 3,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "figure.dpi": 150,
})


def load_len_kb(path):
    """Contig lengths (kb) from a parquet with a 'Size'/'size' column."""
    df = pd.read_parquet(path)
    col = next(c for c in df.columns if "size" in c.lower())
    return df[col].to_numpy(dtype=float)


def log_density(vals, grid_log):
    """Gaussian KDE on log10(length); histogram fallback if SciPy is absent."""
    x = np.log10(vals)
    try:
        from scipy.stats import gaussian_kde
        return gaussian_kde(x)(grid_log)
    except Exception:
        counts, edges = np.histogram(x, bins=60, density=True)
        centers = 0.5 * (edges[:-1] + edges[1:])
        return np.interp(grid_log, centers, counts)


def ecdf(vals):
    x = np.sort(vals)
    return x, np.arange(1, len(x) + 1) / len(x)


def _style(ax, grid):
    ax.set_xscale("log")
    ax.set_xlim(grid[0], grid[-1])
    ax.set_xlabel("Contig length (kb)")
    ax.grid(axis="y", color=GRID, lw=0.6, alpha=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(colors=INK)


def main():
    cam, ibd = load_len_kb(CAMISIM), load_len_kb(IBD)
    lo = np.log10(min(cam.min(), ibd.min()))
    hi = np.log10(max(cam.max(), ibd.max()))
    grid_log = np.linspace(lo, hi, 512)
    grid = 10 ** grid_log

    series = [
        (ibd, IBD_COL, f"IBD virome  (n = {len(ibd):,})"),
        (cam, CAM_COL, f"CAMISIM  (n = {len(cam):,})"),
    ]

    fig, (axL, axR) = plt.subplots(1, 2, figsize=(6.7, 2.5), constrained_layout=True)

    # (a) density
    for vals, col, label in series:
        d = log_density(vals, grid_log)
        axL.fill_between(grid, d, color=col, alpha=0.14, linewidth=0)
        axL.plot(grid, d, color=col, lw=1.8, label=label, solid_capstyle="round")
        axL.axvline(np.median(vals), color=col, lw=0.8, ls=(0, (3, 2)), alpha=0.85)
    _style(axL, grid)
    axL.set_ylim(bottom=0)
    axL.set_ylabel("Density")
    leg = axL.legend(frameon=False, loc="upper right", handlelength=1.3, borderaxespad=0.2)
    for t in leg.get_texts():
        t.set_color(INK)
    axL.text(0.02, 0.02, "dashed = median", transform=axL.transAxes,
             fontsize=6.5, color="#8A8A8A", va="bottom")

    # (b) cumulative
    for vals, col, label in series:
        x, y = ecdf(vals)
        axR.plot(x, y, color=col, lw=1.8, solid_capstyle="round")
    axR.axhline(0.5, color=INK, lw=0.6, ls=(0, (2, 2)), alpha=0.35)
    _style(axR, grid)
    axR.set_ylim(0, 1)
    axR.set_ylabel("Cumulative probability")

    # panel labels
    for ax, lab in ((axL, "a"), (axR, "b")):
        ax.text(-0.20, 1.03, lab, transform=ax.transAxes,
                fontsize=10, fontweight="bold", va="top", ha="left", color=INK)

    FIG_OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_OUT.with_suffix(".pdf"))
    fig.savefig(FIG_OUT.with_suffix(".png"), dpi=400)
    print(f"CAMISIM n={len(cam)} median={np.median(cam):.2f}kb | "
          f"IBD n={len(ibd)} median={np.median(ibd):.2f}kb")
    print(f"saved -> {FIG_OUT.with_suffix('.pdf')} (+ .png)")


if __name__ == "__main__":
    main()
