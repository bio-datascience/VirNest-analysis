#!/usr/bin/env python3
"""ARI/AMI of each method's clustering vs ground-truth genus & family.

For each method (VirNest, VirNest-MG, vConTACT2, vConTACT3) reads a 2-column
contig->cluster CSV. Ground truth: a taxonomy table mapping source accession ->
genus, family. Contig names encode the accession (`<ACC>_from_..`). Scored on
the set of contigs common to a method and the ground truth; unclustered contigs
become their own singleton (substitute-unclassified, so non-coverage is
penalised) -- matching the paper's utils_ari_ami_evaluation.

Usage:
  python evaluate_ari_ami.py --taxonomy taxa_lineage.tsv \
      VirNest=virnest_clusters.csv VirNest-MG=virnestmg_clusters.csv \
      vConTACT2=vc2_clusters.csv   vConTACT3=vc3_clusters.csv
"""
import argparse, re
import pandas as pd
from sklearn.metrics import adjusted_rand_score, adjusted_mutual_info_score

ACC_RE = re.compile(r"_from_\d+_to_\d+_total_\d+.*$")
VER_RE = re.compile(r"\.\d+$")               # GenBank version suffix (e.g. ".1")
UNCLASSIFIED = {"", "unclassified", "unassigned", "na", "nan", "none"}


def accession(contig):
    # strip the windowing suffix, then the version so EU734174.1 == EU734174.2
    return VER_RE.sub("", ACC_RE.sub("", str(contig)))


def load_map(path):
    d = pd.read_csv(path)
    return dict(zip(d.iloc[:, 0].astype(str), d.iloc[:, 1].astype(str)))


def score(cluster_map, truth, rank):
    pred, true = [], []
    for contig, cl in cluster_map.items():
        t = truth.get(accession(contig))
        if not t:
            continue
        val = t.get(rank)
        if pd.isna(val) or str(val).strip().lower() in UNCLASSIFIED:
            continue
        pred.append(str(cl))
        true.append(str(val))
    if not true:
        return None
    return adjusted_rand_score(true, pred), adjusted_mutual_info_score(true, pred), len(true)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--taxonomy", required=True, help="table: accession(col1), genus, family")
    ap.add_argument("methods", nargs="+", metavar="NAME=clusters.csv")
    a = ap.parse_args()

    tax = pd.read_csv(a.taxonomy, sep=None, engine="python")
    acc_col = tax.columns[0]
    truth = {VER_RE.sub("", str(r[acc_col])): {"genus": r.get("genus"), "family": r.get("family")}
             for _, r in tax.iterrows()}

    print(f"{'method':<12}{'rank':<8}{'ARI':>8}{'AMI':>8}{'n':>9}")
    print("-" * 45)
    for spec in a.methods:
        name, path = spec.split("=", 1)
        cm = load_map(path)
        for rank in ("genus", "family"):
            r = score(cm, truth, rank)
            if r is None:
                print(f"{name:<12}{rank:<8}{'--':>8}{'--':>8}{0:>9}")
            else:
                print(f"{name:<12}{rank:<8}{r[0]:>8.3f}{r[1]:>8.3f}{r[2]:>9}")


if __name__ == "__main__":
    main()
