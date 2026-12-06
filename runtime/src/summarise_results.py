"""Summarise the reference-free runtime run: tables and figure, from results/ only.

Run locally, from runtime_noref/, after copying the Colab results here:
    python src/summarise_results.py

Reads   results/<n>_contigs/<tool>.json   (tools: vcontact2, vcontact3, VirNest, VirNest-MG)
Writes  results/tools.tsv         one row per size and tool: total minutes, peak GB, slowest step,
                                  proteins, filtered MMseqs2 hits (VirNest), references
        results/steps.tsv         every step of every run, minutes and peak GB
        results/runtime_noref.pdf / .png
            (a) wall-clock time against contigs, one line per tool
            (b) peak memory against contigs
            (c) VirNest steps against contigs: the protein nSBM fit against the rest
        results/runtime_noref_scatter.pdf / .png   (Fig. S12)
            (a) time (s) against number of sequences, with a linear fit and R^2 per tool
            (b) peak memory (GB) against number of sequences, with a linear fit and R^2 per tool
The study protein count per size is VirNest's Prodigal count (vConTACT2 runs the same
Prodigal on the same contigs; vConTACT3 calls genes itself and is not counted).
It refuses to mix machines: every result must come from the same CPU and session.
"""
import csv
import json
import sys
from pathlib import Path

RESULTS = Path("results")
TOOLS = ("vcontact2", "vcontact3", "VirNest", "VirNest-MG")
LABEL = {"vcontact2": "vConTACT2", "vcontact3": "vConTACT3", "VirNest": "VirNest", "VirNest-MG": "VirNest-MG"}
LINEAR_RUNTIME = ("vcontact2", "vcontact3")   # tools whose runtime a straight line describes (Fig. S12a)
COLOUR = {"VirNest": "#2C5AA0", "VirNest-MG": "#2E7D32", "vcontact2": "#D62728", "vcontact3": "#E08214"}


def load():
    runs = []
    for d in sorted(RESULTS.glob("*_contigs"), key=lambda p: int(p.name.split("_")[0])):
        for tool in TOOLS:
            f = d / f"{tool}.json"
            if not f.exists():
                raise SystemExit(f"missing {f}")
            r = json.loads(f.read_text())
            runs.append({"tool": tool, **r})
    machines = {(r["cpu_model"], r["session_started_utc"]) for r in runs}
    if len(machines) != 1:
        raise SystemExit(f"results come from more than one machine or session: {machines}")
    return runs, machines.pop()


def write_tables(runs):
    with open(RESULTS / "steps.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["contigs", "tool", "step", "minutes", "peak_gb", "shared"])
        for r in runs:
            for s in r["steps"]:
                w.writerow([r["contigs"], r["tool"], s["step"], round(s["wall_s"] / 60, 2),
                            s["peak_rss_gb"], s.get("shared", False)])
    proteins = {r["contigs"]: r["n_proteins"] for r in runs if r["tool"] == "VirNest"}
    rows = []
    for r in runs:
        slow = max(r["steps"], key=lambda s: s["wall_s"])
        rows.append({"contigs": r["contigs"], "tool": LABEL[r["tool"]],
                     "total_min": round(sum(s["wall_s"] for s in r["steps"]) / 60, 1),
                     "peak_gb": round(max(s["peak_rss_gb"] for s in r["steps"]), 1),
                     "slowest_step": slow["step"], "slowest_min": round(slow["wall_s"] / 60, 1),
                     "study_proteins": proteins[r["contigs"]],
                     "filtered_hits": r.get("n_filtered_hits", ""),
                     "references": r.get("references", "none")})
    with open(RESULTS / "tools.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return rows


def plot(runs, machine):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.2))
    for tool in TOOLS:
        rr = [r for r in runs if r["tool"] == tool]
        n = [r["contigs"] for r in rr]
        kw = dict(color=COLOUR[tool], marker="o", ms=3, lw=1.4, label=LABEL[tool])
        ax[0].plot(n, [sum(s["wall_s"] for s in r["steps"]) / 60 for r in rr], **kw)
        ax[1].plot(n, [max(s["peak_rss_gb"] for s in r["steps"]) for r in rr], **kw)
    vn = [r for r in runs if r["tool"] == "VirNest"]
    n = [r["contigs"] for r in vn]
    fit = [next(s["wall_s"] for s in r["steps"] if s["step"] == "protein_nsbm_fit") / 60 for r in vn]
    rest = [sum(s["wall_s"] for s in r["steps"]) / 60 - f for r, f in zip(vn, fit)]
    ax[2].plot(n, fit, color="#2C5AA0", marker="o", ms=3, lw=1.4, label="protein nSBM fit")
    ax[2].plot(n, rest, color="#2C5AA0", marker="o", ms=3, lw=1.4, ls=":", label="all other steps")
    for a, yl, tag in zip(ax, ["Wall-clock time (min)", "Peak memory (GB)", "VirNest time (min)"], "abc"):
        a.set_xlabel("Contigs")
        a.set_ylabel(yl)
        a.text(-0.16, 1.05, tag, transform=a.transAxes, fontweight="bold", fontsize=11)
    ax[0].legend(frameon=False)
    ax[2].legend(frameon=False)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(RESULTS / f"runtime_noref.{ext}", dpi=200, bbox_inches="tight")


def linfit(x, y):
    """Least-squares line and its R^2 (1 - residual sum of squares / total sum of squares)."""
    mx, my = sum(x) / len(x), sum(y) / len(y)
    b = sum((a - mx) * (c - my) for a, c in zip(x, y)) / sum((a - mx) ** 2 for a in x)
    a0 = my - b * mx
    r2 = 1 - sum((c - (a0 + b * a)) ** 2 for a, c in zip(x, y)) / sum((c - my) ** 2 for c in y)
    return a0, b, r2


def scatter(runs):
    """Fig. S12: (a) time (s) and (b) peak memory (GB) against the number of sequences, one
    colour per tool, each with a dashed least-squares line; the R^2 of each line is listed in
    its panel, as in vConTACT2's Supplementary Fig. 7. One legend, below both panels.
    In (a), VirNest and VirNest-MG grow faster than linearly (the protein nSBM fit), so a line
    would misdescribe them (it falls below 0 s at the smallest size): their points are joined
    by solid lines instead, and only the comparators get a fit and an R^2."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(1, 2, figsize=(9.6, 3.9))
    r2_text = {0: [], 1: []}
    for tool in TOOLS:
        rr = [r for r in runs if r["tool"] == tool]
        x = [r["contigs"] for r in rr]
        ys = ([sum(s["wall_s"] for s in r["steps"]) for r in rr],
              [max(s["peak_rss_gb"] for s in r["steps"]) for r in rr])
        for k, y in enumerate(ys):
            ax[k].scatter(x, y, s=22, color=COLOUR[tool], label=LABEL[tool], zorder=3)
            if k == 0 and tool not in LINEAR_RUNTIME:
                ax[k].plot(x, y, color=COLOUR[tool], lw=0.9)
                continue
            a0, b, r2 = linfit(x, y)
            ax[k].plot([min(x), max(x)], [a0 + b * min(x), a0 + b * max(x)], color=COLOUR[tool], lw=0.9, ls="--")
            r2_text[k].append(f"{LABEL[tool]}  {r2:.2f}")
    ax[0].set_ylabel("Runtime (s)")
    ax[1].set_ylabel("Peak memory (GB)")
    for k, (a, tag) in enumerate(zip(ax, "ab")):
        a.set_xlabel("Number of sequences (contigs)")
        a.text(-0.14, 1.04, tag, transform=a.transAxes, fontweight="bold", fontsize=11)
        # top left in (a); in (b) the empty band between the comparators' lines
        x0, y0 = ((0.03, 0.97), (0.62, 0.62))[k]
        a.text(x0, y0, "linear fit $R^2$\n" + "\n".join(r2_text[k]), transform=a.transAxes,
               va="top", fontsize=7.5, color="0.3")
    handles, labels = ax[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    for ext in ("pdf", "png"):
        fig.savefig(RESULTS / f"runtime_noref_scatter.{ext}", dpi=200, bbox_inches="tight")

def main():
    runs, machine = load()
    rows = write_tables(runs)
    plot(runs, machine)
    scatter(runs)
    for r in rows:
        print(r)
    print("machine:", machine)


if __name__ == "__main__":
    sys.exit(main())
