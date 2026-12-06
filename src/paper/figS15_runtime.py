# Draws a figure of the manuscript (make paper; docs/PROJECT_MAP.md maps figures to scripts).
"""Fig. S15 (legend: only "linear fit" line entry): runtime and peak memory against the number of contigs, thicker lines.

Reproduces the design of the paper's Fig. S15 (runtime_noref_scatter.pdf):
  (a) runtime (s): vConTACT2 / vConTACT3 with dashed least-squares fits; VirNest / VirNest-MG points
      joined by solid lines (their runtime grows faster than linearly); R^2 listed for the two fits.
  (b) peak memory (GB): dashed least-squares fit for every tool; R^2 listed for all four.
Style: thicker lines and larger points, as in Figs. 4, S7, S8, S11, S12; VirNest-MG drawn
with open markers and a lighter line over VirNest so the two stay visible where they overlap (b);
legend shows the line types; R^2 text larger.

Data: the original loader and fit of runtime/src/summarise_results.py (imported, not edited),
reading runtime/results/<n>_contigs/<tool>.json. Output: results/figures/paper/runtime_noref_scatter.{pdf,png}.
"""
import os
ROOT = os.environ.get("VIRNEST_ROOT", os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

RUNTIME_DIR = os.path.join(ROOT, "runtime")
OUT = os.path.join(ROOT, "results", "figures", "paper")
LW, MS = 2.2, 7.5
JOINED_IN_A = ("VirNest", "VirNest-MG")   # solid joined points in (a), no fit


def main():
    sys.path.insert(0, os.path.join(RUNTIME_DIR, "src"))
    os.chdir(RUNTIME_DIR)   # the loader reads the relative path results/
    from summarise_results import COLOUR, LABEL, TOOLS, linfit, load
    runs, _ = load()
    os.makedirs(OUT, exist_ok=True)

    plt.rcParams.update({"font.size": 10.5, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(1, 2, figsize=(9.6, 4.1))
    r2_text = {0: [], 1: []}
    for tool in TOOLS:
        rr = [r for r in runs if r["tool"] == tool]
        x = [r["contigs"] for r in rr]
        ys = ([sum(s["wall_s"] for s in r["steps"]) for r in rr],
              [max(s["peak_rss_gb"] for s in r["steps"]) for r in rr])
        is_mg = tool == "VirNest-MG"
        mk = dict(marker="o", ms=MS, color=COLOUR[tool], mfc="white" if is_mg else COLOUR[tool],
                  mew=1.8, ls="none", zorder=4 if is_mg else 3)
        for k, y in enumerate(ys):
            ax[k].plot(x, y, **mk)
            if k == 0 and tool in JOINED_IN_A:
                ax[k].plot(x, y, color=COLOUR[tool], lw=LW, zorder=2)
                continue
            a0, b, r2 = linfit(x, y)
            ax[k].plot([min(x), max(x)], [a0 + b * min(x), a0 + b * max(x)], color=COLOUR[tool],
                       lw=LW * (0.8 if is_mg else 1), ls=(0, (4, 2.5)), alpha=0.9 if is_mg else 1, zorder=2)
            r2_text[k].append(f"{LABEL[tool]}  {r2:.2f}")

    ax[0].set_ylabel("Runtime (s)")
    ax[1].set_ylabel("Peak memory (GB)")
    for k, (a, tag) in enumerate(zip(ax, "ab")):
        a.set_xlabel("Number of sequences (contigs)")
        a.text(-0.14, 1.04, tag, transform=a.transAxes, fontweight="bold", fontsize=13)
        x0, y0 = ((0.03, 0.97), (0.62, 0.62))[k]
        a.text(x0, y0, "linear fit $R^2$\n" + "\n".join(r2_text[k]), transform=a.transAxes,
               va="top", fontsize=9.5, color="0.25")

    tool_handles = [Line2D([], [], marker="o", ms=MS, mew=1.8, ls="none", color=COLOUR[t],
                           mfc="white" if t == "VirNest-MG" else COLOUR[t], label=LABEL[t]) for t in TOOLS]
    style_handles = [Line2D([], [], color="0.3", lw=LW, ls=(0, (4, 2.5)), label="linear fit")]   # v3: no "points joined"
    fig.legend(handles=tool_handles + style_handles, loc="lower center", ncol=5, frameon=False,
               bbox_to_anchor=(0.5, -0.03), handlelength=2.6, columnspacing=1.4)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"runtime_noref_scatter.{ext}"), dpi=300, bbox_inches="tight")
    print("saved", os.path.join(OUT, "runtime_noref_scatter.{pdf,png}"))


if __name__ == "__main__":
    main()
