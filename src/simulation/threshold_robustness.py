import os
# threshold_robustness.py
#
# Reproduces the paper's supplementary threshold-robustness analysis
# (fig:supp_threshold_robustness): pairwise Adjusted Mutual Information
# (AMI) between the lev0 vOTU partitions inferred at different
# graph-construction thresholds, for VirNest and VirNest-MG. The claim
# being quantified is "nearby thresholds yield highly concordant
# partitions, whereas more distant thresholds show progressively lower
# agreement" -- i.e. the inferred vOTU structure changes smoothly with
# graph resolution rather than abruptly.
#
# Uses the SIMULATION threshold sweeps (fullgenome / camisim600), which --
# unlike the CRC/IBD real-data runs (a single chosen operating threshold
# each) -- carry the full threshold ladder. For each (simulation, method),
# every pair of thresholds is compared on the contigs common to both, and
# the resulting NxN AMI matrix is written out. AMI (not ARI) matches the
# paper and is the more appropriate index here (robust to the many-small-
# clusters regime).
#
# Output: ami_threshold_robustness_<method>_<sim>.csv under
# data/downstream/simulation/ (one NxN matrix per combo,
# rows/cols labeled by threshold).

import re
from pathlib import Path

import pandas as pd
from sklearn.metrics import adjusted_mutual_info_score

import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "config"))
import paths as _cfg  # single source of truth: INPUT_DIR/VOTUS_DIR/DOWNSTREAM_DIR/FIGURES_DIR
PAPER_CODE = _cfg.ROOT
_sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils_ari_ami_evaluation import hierarchy_dir as _hierarchy_dir
OUT_DIR = PAPER_CODE / "data/downstream/simulation"

# method -> (hierarchy subdir name, threshold ladder). Thresholds match the
# evaluate_*.py sweeps: VirNest 0.20-0.80, VirNest-MG 0.05-0.65.
methods = {
    "virnest":   ("VirNest",   [0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80]),
    "virnestmg": ("VirNestMG", [0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65]),
}
simulations = ["fullgenome", "camisim600"]


def load_lev0(hierarchy_dir, threshold):
    p = hierarchy_dir / f"vOTU_DF_treshold_{threshold}.csv.gz"
    if not p.exists():
        return None
    df = pd.read_csv(p, index_col=0, compression="gzip")
    return df["lev0"]


def pairwise_ami_matrix(hierarchy_dir, thresholds):
    partitions = {t: load_lev0(hierarchy_dir, t) for t in thresholds}
    partitions = {t: p for t, p in partitions.items() if p is not None}
    ts = sorted(partitions)
    mat = pd.DataFrame(index=ts, columns=ts, dtype=float)
    for i, ti in enumerate(ts):
        for tj in ts[i:]:
            common = partitions[ti].index.intersection(partitions[tj].index)
            ami = adjusted_mutual_info_score(
                partitions[ti].loc[common], partitions[tj].loc[common])
            mat.loc[ti, tj] = ami
            mat.loc[tj, ti] = ami
    return mat


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for sim_key in simulations:
        for method_key, (method_label, thresholds) in methods.items():
            hierarchy_dir = _hierarchy_dir(PAPER_CODE, sim_key, method_label)
            if not hierarchy_dir.exists():
                print(f"[{method_key}/{sim_key}] SKIPPED (no hierarchy dir: {hierarchy_dir})")
                continue
            print(f"[{method_key}/{sim_key}] computing pairwise AMI over {len(thresholds)} thresholds...")
            mat = pairwise_ami_matrix(hierarchy_dir, thresholds)
            out_path = OUT_DIR / f"ami_threshold_robustness_{method_key}_{sim_key}.csv"
            mat.to_csv(out_path)
            # diagonal is 1.0 (self); report the min off-diagonal (most distant pair)
            off = mat.where(~pd.DataFrame(
                [[i == j for j in range(mat.shape[1])] for i in range(mat.shape[0])],
                index=mat.index, columns=mat.columns))
            print(f"[{method_key}/{sim_key}] saved -> {out_path}  "
                  f"(AMI range off-diagonal: {off.min().min():.3f} - {off.max().max():.3f})")


if __name__ == "__main__":
    main()
