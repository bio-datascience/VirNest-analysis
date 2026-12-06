# Draws a figure of the manuscript (make paper; docs/PROJECT_MAP.md maps figures to scripts).
"""v3: ICTV reference lines = direct means over all known ICTV families and orders (MSL41).
"""
"""TEST figure v2: pseudo-ranks by group size, full hierarchies, method means +/- SD.

Reads data/downstream/simulation/family_scale/rule_b_size.json (figS6_family_scale_size.py, mode "all sequences": study contigs
plus the reference genomes each hierarchy is built on). Per method (VirNest, VirNest-MG) and level,
the mean and SD of n0 / nk over the three datasets (CAMISIM, IBD, CRC), drawn only at levels present
in all three. Reference: ICTV MSL41, 7.65 genera per family and 25.12 genera per order
(direct means over all ICTV families and orders). Shaded: pseudo-family V-R 3 (both means first reach 7.6 there) and pseudo-order
V-R 5 (neither mean reaches 22; V-R 5 is where both curves level off just below it).
Output: results/figures/paper/family_scale_levels.{pdf,png} (Additional file 1: Fig. S6).
"""
import json
import os
ROOT = os.environ.get("VIRNEST_ROOT", os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import statistics

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

W = ROOT
OUT = os.path.join(W, "results", "figures", "paper")
SRC = os.path.join(W, "data", "downstream", "simulation", "family_scale", "rule_b_size.json")
# direct means over ALL known ICTV families / orders (MSL41 v1, 2025):
# 3265 genera in 427 families -> 7.65; 2638 genera in 105 orders -> 25.12. Not Caudoviricetes-only, no product.
ICTV_FAMILY = 7.65
ICTV_ORDER = 25.12
DATASETS = ("CAMISIM", "IBD", "CRC")
COL = {"VirNest": "#2166AC", "VirNest-MG": "#1B7837"}
SHADE = ((0, "Genus level\nV-R 0"), (3, "Family level\nV-R 3"), (5, "Order level\nV-R 5"))   # sentence case


def method_stats(res, method):
    curves = [res[f"all sequences | {d} | {method}"]["ratio"] for d in DATASETS]
    n_levels = min(len(c) for c in curves)
    mean = [statistics.mean(c[k] for c in curves) for k in range(n_levels)]
    sd = [statistics.stdev([c[k] for c in curves]) for k in range(n_levels)]
    return mean, sd


def main():
    if not os.path.exists(SRC):
        raise FileNotFoundError(f"{SRC}: run fig_rule_b_size.py first")
    res = json.load(open(SRC))
    plt.rcParams.update({"font.family": "Helvetica", "font.size": 11})
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    for x, lab in SHADE:
        ax.axvspan(x - 0.35, x + 0.35, color="0.9", zorder=-2)
        ax.text(x, 1.01, lab, transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                fontsize=10, fontweight="bold")
    ax.axhline(ICTV_FAMILY, color="0.2", ls=(0, (6, 3)), lw=1.3, zorder=0)
    ax.axhline(ICTV_ORDER, color="0.2", ls=(0, (6, 3)), lw=1.3, zorder=0)
    ax.text(8.3, ICTV_FAMILY / 1.06, "ICTV: 7.7 genera per family (mean)", ha="right", va="top", fontsize=9.5, color="0.2")
    ax.text(-0.2, ICTV_ORDER * 1.06, "ICTV: 25 genera per order (mean)", ha="left", va="bottom", fontsize=9.5,
            color="0.2")
    for m in ("VirNest", "VirNest-MG"):
        mean, sd = method_stats(res, m)
        x = list(range(len(mean)))
        lo = [max(a - b, 0.5) for a, b in zip(mean, sd)]
        hi = [a + b for a, b in zip(mean, sd)]
        ax.fill_between(x, lo, hi, color=COL[m], alpha=0.15, lw=0)
        ax.plot(x, mean, color=COL[m], lw=2.4, marker="o", ms=6, mfc="white" if m == "VirNest" else COL[m],
                label=f"{m} (mean ± SD, CAMISIM / IBD / CRC)")
    ax.set_yscale("log")
    ax.set_yticks([1, 2, 5, 10, 20])
    ax.set_yticklabels(["1", "2", "5", "10", "20"])
    ax.set_ylim(0.9, 34)
    ax.set_xlim(-0.45, 8.4)
    ax.set_xticks(range(9))
    ax.set_xticklabels([f"V-R {k}" for k in range(9)], fontsize=9.5)
    ax.set_xlabel("VirNest rank level")
    ax.set_ylabel("Mean number of vOTUs per group")   # v7: no n (n = samples elsewhere)
    ax.grid(axis="y", color="0.93", lw=0.8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(frameon=False, fontsize=9, loc="lower right")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"family_scale_levels.{ext}"), dpi=200, bbox_inches="tight")


if __name__ == "__main__":
    main()
