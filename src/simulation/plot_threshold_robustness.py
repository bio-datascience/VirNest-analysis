import os
# plot_threshold_robustness.py
#
# Reproduces manuscript Fig. robustness_parameter (fig:supp_threshold_robustness):
# two threshold x threshold AMI heatmaps (a: VirNest, b: VirNest-MG) showing
# pairwise agreement between the lev0 partitions inferred at different
# graph-construction thresholds. Diagonal = 1 (self); nearby thresholds highly
# concordant, distant thresholds progressively less. CAMISIM_600 benchmark.
#
# Data: ami_threshold_robustness_{virnest,virnestmg}_camisim600.csv (NxN matrix,
# written by threshold_robustness.py).

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "config"))
import paths as _cfg  # single source of truth: INPUT_DIR/VOTUS_DIR/DOWNSTREAM_DIR/FIGURES_DIR
PAPER_CODE = _cfg.ROOT
DS = PAPER_CODE / "data/downstream/simulation"   # input AMI matrices
SIM = "camisim600"
FIG = _cfg.FIGURES_DIR / "simulation"            # publication figure -> results/figures
FIG.mkdir(parents=True, exist_ok=True)
OUT = FIG / "robustness_parameter.pdf"

cmap = LinearSegmentedColormap.from_list("ami", ["#f7fbfc", "#7fb8bf", "#1f5f73", "#0c2c3a"])
VMIN, VMAX = 0.5, 1.0

fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
mats = {}
for ax, (tag, method) in zip(axes, [("virnest", "VirNest"), ("virnestmg", "VirNest-MG")]):
    p = DS / f"ami_threshold_robustness_{tag}_{SIM}.csv"
    m = pd.read_csv(p, index_col=0)
    mats[method] = m
    im = ax.imshow(m.values.astype(float), cmap=cmap, vmin=VMIN, vmax=VMAX, aspect="equal")
    labs = [str(c) for c in m.columns]
    ax.set_xticks(range(len(labs))); ax.set_xticklabels(labs, rotation=45, ha="right", fontsize=7)
    ax.set_yticks(range(len(labs))); ax.set_yticklabels(labs, fontsize=7)
    ax.set_xlabel("Threshold"); ax.set_ylabel("Threshold")
    ax.set_title(method, fontsize=13, fontweight="bold")

for ax, letter in zip(axes, "ab"):
    ax.text(-0.18, 1.06, letter, transform=ax.transAxes, fontsize=15, fontweight="bold", va="top")

cbar = fig.colorbar(im, ax=axes, fraction=0.035, pad=0.04)
cbar.set_label("AMI")
plt.savefig(OUT, bbox_inches="tight")
print("saved ->", OUT,
      "| VirNest off-diag range %.3f-%.3f" % (
          mats["VirNest"].where(~np.eye(len(mats["VirNest"]), dtype=bool)).min().min(),
          mats["VirNest"].where(~np.eye(len(mats["VirNest"]), dtype=bool)).max().max()))
