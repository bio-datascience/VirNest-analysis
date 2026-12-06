#!/usr/bin/env python3
"""
How the VirNest gene-sharing graph changes with the threshold t_v (Additional file 1, Fig. S2).

Reads the UniFrac distance matrices of the paper's VirNest runs: IBD and CRC (vConTACT2 protein
network) and the CAMISIM benchmark (run A). The files store each pair once, in the lower triangle;
the upper triangle and the diagonal are 1.0. An edge joins two contigs whose distance is below t,
as in the pipeline (np.where(dist < t)). No nSBM is refitted: these are properties of the graph
handed to the nSBM, not of the vOTUs.

For each t: edges, edge density (share of all pairs), mean degree, share of isolated contigs (no
edge), and the share of contigs in the largest connected component; for all nodes and for the
study contigs only (the rest are vConTACT2's RefSeq references).

The three matrices are not in git (about 300 MB together); they are in the data deposit (see
data/README.md). The resulting table is committed, so the figure can be redrawn without them:

    python src/simulation/graph_vs_threshold.py              # recompute table + draw Fig. S2
    python src/simulation/graph_vs_threshold.py --plot-only  # redraw Fig. S2 from the table
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from config.paths import FIGURES_DIR, INPUT_DIR, RESULTS, VOTUS_DIR  # noqa: E402

UNIFRAC = "Unifrac_DF_Presence_absence_treshold_2.csv.gz"
MATRICES = {
    "ibd": VOTUS_DIR / "ibd/vcontact2_pronet_reuse_full/VirNest/vOTU/intermediate/unifrac" / UNIFRAC,
    "crc": VOTUS_DIR / "crc/vcontact2_pronet_reuse_full/VirNest/vOTU/intermediate/unifrac" / UNIFRAC,
    "camisim": VOTUS_DIR / "simulation/camisim600/virnest_unifrac/unifrac_unweighted_results" / UNIFRAC,
}
STUDY_FASTA = {"ibd": INPUT_DIR / "ibd/IBD_virus.fasta", "crc": INPUT_DIR / "crc/CRC_virus.fasta"}
TABLE = RESULTS / "tables/simulation/graph_vs_threshold.csv"
FIGURE = FIGURES_DIR / "simulation/threshold_network_diagnostics"
THRESHOLDS = np.round(np.arange(0.05, 1.0, 0.05), 2)
CHOSEN_T = 0.8


def load(study):
    path = MATRICES[study]
    if not path.exists():
        raise SystemExit(f"{study}: {path} not found. It is in the data deposit (data/README.md); "
                         "use --plot-only to redraw the figure from the committed table.")
    df = pd.read_csv(path, index_col=0)
    if list(df.index) != list(df.columns):
        raise SystemExit(f"{study}: rows and columns differ")
    # float64, as written: with float32, NumPy 2 counts a distance equal to t as below t (it
    # compares float32(t) < t in float64), NumPy 1 does not, so the edge counts at a few
    # thresholds depended on the NumPy version. The pipeline links pairs with dist < t.
    return df.values.astype(np.float64), list(df.index)


def study_contigs(study, ids):
    if study == "camisim":  # simulated contigs are named "<accession>_from_..._total_<len>"
        return {i for i in ids if "_from_" in i}
    with open(STUDY_FASTA[study]) as fasta:
        return {line[1:].split()[0].strip() for line in fasta if line.startswith(">")}


def measures(m, ids, study_ids):
    n = len(ids)
    rows, cols = np.tril_indices(n, -1)
    dist = m[rows, cols]
    is_study = np.array([i in study_ids for i in ids])
    out = []
    for t in THRESHOLDS:
        keep = dist < t
        r, c = rows[keep], cols[keep]
        deg = np.bincount(np.concatenate([r, c]), minlength=n)
        g = coo_matrix((np.ones(len(r), dtype=np.int8), (r, c)), shape=(n, n))
        _, lab = connected_components(g, directed=False)
        lcc = np.bincount(lab).max()
        out.append({"t": t, "nodes": n, "edges": int(keep.sum()), "density": keep.mean(),
                    "mean_degree": deg.mean(), "isolated_share": (deg == 0).mean(),
                    "isolated_share_study": (deg[is_study] == 0).mean(), "lcc_share": lcc / n})
    return pd.DataFrame(out)


def plot(res):
    """Fig. S2: mean degree, its growth per step, contigs with no edge, largest component."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter
    colours = {"ibd": "#1b9e77", "crc": "#d95f02", "camisim": "#7570b3"}  # datasets, not methods
    names = {"ibd": "IBD", "crc": "CRC", "camisim": "CAMISIM benchmark"}
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.2))
    axes = axes.ravel()
    for study in ["ibd", "crc", "camisim"]:
        d = res[res.study == study].sort_values("t")
        kw = dict(color=colours[study], marker="o", ms=2.5, lw=1.4, label=names[study])
        axes[0].plot(d.t, d.mean_degree, **kw)
        growth = d.mean_degree.values[1:] / d.mean_degree.values[:-1]
        axes[1].plot(d.t.values[1:], growth, **kw)
        axes[2].plot(d.t, 100 * d.isolated_share_study, **kw)
        axes[3].plot(d.t, 100 * d.lcc_share, **kw)
    axes[0].set_yscale("log")
    titles = ["Mean degree", "Growth of the mean degree\nper 0.05 step (fold)",
              "Study contigs with no edge", "Contigs in the largest\nconnected component"]
    ylabels = ["Mean degree", "Fold growth per 0.05", "Study contigs without an edge",
               "Contigs in the largest component"]
    for i, (ax, title) in enumerate(zip(axes, titles)):
        ax.axvline(CHOSEN_T, ls="--", color="0.45", lw=0.9)
        ax.set_title(title, fontsize=9)
        ax.set_xlabel("threshold $t_v$")
        ax.set_ylabel(ylabels[i])
        ax.set_xticks([0.2, 0.4, 0.6, 0.8, 1.0])
        ax.text(-0.16, 1.07, "abcd"[i], transform=ax.transAxes, fontweight="bold", fontsize=11)
    for ax in axes[2:]:
        ax.yaxis.set_major_formatter(PercentFormatter(decimals=0))
    axes[0].text(CHOSEN_T - 0.02, axes[0].get_ylim()[1] * 0.5, "$t_v = 0.8$", ha="right", fontsize=8, color="0.35")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    FIGURE.parent.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(FIGURE.with_suffix(f".{ext}"), dpi=200, bbox_inches="tight")


def main():
    tables = []
    for study in MATRICES:
        m, ids = load(study)
        d = measures(m, ids, study_contigs(study, ids))
        d.insert(0, "study", study)
        tables.append(d)
        print(d.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    res = pd.concat(tables)
    TABLE.parent.mkdir(parents=True, exist_ok=True)
    res.to_csv(TABLE, index=False)
    plot(res)


if __name__ == "__main__":
    if "--plot-only" in sys.argv:
        plot(pd.read_csv(TABLE))
    else:
        main()
