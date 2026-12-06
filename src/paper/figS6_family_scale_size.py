# Draws a figure of the manuscript (make paper; docs/PROJECT_MAP.md maps figures to scripts).
"""TEST figure: rule B (label-free pseudo-ranks from group size), with and without reference genomes.

Rule B: pseudo-family = lowest V-R level whose groups contain, on average, >= 7.65 V-R 0 groups
(ICTV MSL41 genera per family); pseudo-order = lowest level reaching >= 25.12 (genera per order). "On average" = n0 / nk, the number of V-R 0 groups divided by the
number of groups at level k, counted on the sequences kept.

Two countings per hierarchy:
  all sequences   - the hierarchy file as it is (study contigs + ~4,400 reference genomes)
  contigs only    - study contigs only: cohort contigs carry "_NODE_", CAMISIM contigs "_from_";
                    reference genomes (named "<host> phage <name>") are dropped before counting.
No labels are used. Inputs read only; output in results/pseudo_ranks/.
"""
import csv
import gzip
import json
import os
ROOT = os.environ.get("VIRNEST_ROOT", os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

W = ROOT
V = os.path.join(W, "data", "votus")
OUT = os.path.join(W, "data", "downstream", "simulation", "family_scale")
os.makedirs(OUT, exist_ok=True)

ICTV_FAMILY = 7.65   # ICTV MSL41: 3265 genera in 427 families (as figS6_family_scale.py)
ICTV_ORDER = 25.12   # ICTV MSL41: 2638 genera in 105 orders
HIER = {
    ("CAMISIM", "VirNest"):    f"{V}/simulation/camisim600/virnest_unifrac/hierarchy/vOTU_DF_treshold_0.8.csv.gz",
    ("CAMISIM", "VirNest-MG"): f"{V}/simulation/camisim600/virnestmg_unifrac/hierarchy/vOTU_DF_treshold_0.1.csv.gz",
    ("IBD", "VirNest"):        f"{V}/ibd/vcontact2_pronet_reuse_full/VirNest/vOTU/hierarchy/vOTU_DF_treshold_0.8.csv.gz",
    ("IBD", "VirNest-MG"):     f"{V}/ibd/vcontact2_pronet_reuse_full/VirNestMG/vOTU/hierarchy/vOTU_DF_treshold_0.1.csv.gz",
    ("CRC", "VirNest"):        f"{V}/crc/vcontact2_pronet_reuse_full/VirNest/vOTU/hierarchy/vOTU_DF_treshold_0.8.csv.gz",
    ("CRC", "VirNest-MG"):     f"{V}/crc/vcontact2_pronet_reuse_full/VirNestMG/vOTU/hierarchy/vOTU_DF_treshold_0.1.csv.gz",
}
COL = {"VirNest": "#2166AC", "VirNest-MG": "#1B7837"}
MARK = {"CAMISIM": "o", "IBD": "s", "CRC": "^"}
LTY = {"CAMISIM": "-", "IBD": "--", "CRC": ":"}


def is_contig(name):
    return "_NODE_" in name or "_from_" in name


def load(path):
    with gzip.open(path, "rt") as f:
        reader = csv.reader(f)
        head = next(reader)
        rows = list(reader)
    levels = sorted((h for h in head[1:] if h.startswith("lev") and h != "lev_root"), key=lambda s: int(s[3:]))
    col = {h: i for i, h in enumerate(head)}
    return {r[0]: tuple(r[col[l]] for l in levels) for r in rows}, len(levels)


def ratios(hier, n_levels, keep):
    seqs = [s for s in hier if keep(s)]
    if not seqs:
        raise ValueError("no sequences kept")
    n = [len({hier[s][k] for s in seqs}) for k in range(n_levels)]
    return len(seqs), n, [n[0] / x for x in n]


def first_level(r, target):
    return next((k for k, v in enumerate(r) if v >= target), None)


def main():
    res = {}
    for key, path in HIER.items():
        if not os.path.exists(path):
            raise FileNotFoundError(path)
        hier, L = load(path)
        for mode, keep in (("all sequences", lambda s: True), ("contigs only", is_contig)):
            n_seq, n, r = ratios(hier, L, keep)
            res[(mode,) + key] = dict(n_seq=n_seq, groups=n, ratio=r,
                                      fam=first_level(r, ICTV_FAMILY), ord=first_level(r, ICTV_ORDER))

    lines = []
    for (mode, ds, m), d in res.items():
        lines.append(f"{mode:13s} {ds:7s} {m:10s} n={d['n_seq']:5d}  fam=V-R {d['fam']}  ord=V-R {d['ord']}  "
                     + " ".join(f"{v:.1f}" for v in d["ratio"]))
    print("\n".join(lines))
    open(os.path.join(OUT, "rule_b_size.txt"), "w").write("\n".join(lines) + "\n")
    json.dump({" | ".join(k): v for k, v in res.items()}, open(os.path.join(OUT, "rule_b_size.json"), "w"), indent=1)

    draw(res, ("all sequences", "contigs only"), "fig_rule_b_size")
    draw(res, ("all sequences",), "fig_rule_b_size_a")


def draw(res, modes, stem):
    plt.rcParams.update({"font.family": "Helvetica", "font.size": 10.5})
    fig, axes = plt.subplots(1, len(modes), figsize=(5.8 * len(modes) - 0.6 * (len(modes) - 1), 4.6),
                             sharey=True, squeeze=False)
    axes = axes[0]
    for ax, mode, tag in zip(axes, modes, "ab"):
        for (md, ds, m), d in res.items():
            if md != mode:
                continue
            ax.plot(range(len(d["ratio"])), d["ratio"], color=COL[m], ls=LTY[ds], lw=2, marker=MARK[ds], ms=5,
                    mfc="white", label=f"{m}, {ds}")
            for lev in (d["fam"], d["ord"]):
                if lev is not None:
                    ax.plot(lev, d["ratio"][lev], marker=MARK[ds], ms=9, color=COL[m], zorder=5)
        if len(modes) == 1:   # single-panel version: shade the pseudo-family level (no order box: not supported)
            ax.axvspan(2.65, 3.35, color="0.9", zorder=-2)
            ax.text(3, 1.01, "family-scale\nV-R 3", transform=ax.get_xaxis_transform(), ha="center",
                    va="bottom", fontsize=9.5, fontweight="bold")
        for y, lab in ((ICTV_FAMILY, "ICTV genera per family (7.7)"), (ICTV_ORDER, "ICTV genera per order (25)")):
            ax.axhline(y, color="0.25", ls=(0, (6, 3)), lw=1.2, zorder=0)
            below = y == ICTV_FAMILY   # family label under its line at the right, where no curve runs
            ax.text(9.1 if below else -0.2, y / 1.06 if below else y * 1.06, lab,
                    ha="right" if below else "left", va="top" if below else "bottom",
                    fontsize=9, color="0.25")
        ax.set_yscale("log")
        ax.set_yticks([1, 2, 5, 10, 20, 50])
        ax.set_yticklabels(["1", "2", "5", "10", "20", "50"])
        ax.set_xticks(range(10))
        ax.set_xticklabels([f"V-R {k}" for k in range(10)], fontsize=9, rotation=30)
        ax.set_xlim(-0.3, 9.3)
        ax.set_title("With reference genomes" if mode == "all sequences" else "Study contigs only",
                     fontweight="bold", pad=30 if len(modes) == 1 else 6)
        if len(modes) > 1:
            ax.text(-0.08, 1.04, tag, transform=ax.transAxes, fontweight="bold", fontsize=14)
        ax.grid(axis="y", color="0.92", lw=0.8)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axes[0].set_ylabel("V-R 0 groups per group at level k (n₀ / n_k)")
    axes[-1].legend(frameon=False, fontsize=8.5, loc="lower right" if len(modes) == 1 else "upper left", ncol=1 if len(modes) == 1 else 2)
    fig.text(0.5, -0.02, "Filled marker = level chosen by rule B (first level reaching the ICTV line)",
             ha="center", fontsize=9.5)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"{stem}.{ext}"), dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
