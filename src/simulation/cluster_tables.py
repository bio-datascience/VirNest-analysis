#!/usr/bin/env python3
"""Table 2, Table S2 and the unclustered-scoring comparison of the paper.

    python3 src/simulation/cluster_tables.py

These three outputs were previously assembled by hand from the scoring CSVs,
which is how Table 2 and Table S2 came to disagree after a rescoring: nothing
regenerated them together. They share one definition of every quantity here.

WHAT "CLUSTERED" MEANS. A contig is clustered when the group it was assigned to
holds at least two contigs. The definition is a property of the predicted
partition alone, so it applies identically to a VirNest rank level, to a
vConTACT2 VC and to a vConTACT3 rank prediction, and no method needs a private
rule for what counts as a refusal to cluster. Table 2 reports the number of such
groups and the percentage of scored contigs inside them; the singletons are the
remainder. Note that this is NOT the cluster count in length_sweep_levels.csv,
which is the whole partition, singletons included.

WHY THE UNCLUSTERED-SCORING TABLE EXISTS. Every index in the paper scores an
unclustered contig as a singleton, so a method is charged for what it declines
to group. The alternative -- drop those contigs and score only what a method
chose to cluster -- measures agreement CONDITIONAL on having produced an
assignment, and therefore pays a method in proportion to how much of the data it
walks away from. The table quantifies that: it is the size of the effect, not a
second result.

Scoring comes from score_length_sweep.py, so these tables cannot disagree with
Figure 4 or Table S1 about who was compared, on what contigs, or under which
ground-truth rule.
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path

import pandas as pd
from sklearn.metrics import adjusted_mutual_info_score, adjusted_rand_score

import score_length_sweep as sls

ORDER = [("VirNest", "UniFrac"), ("VirNest", "Jaccard"),
         ("VirNest-MG", "UniFrac"), ("VirNest-MG", "Jaccard"),
         ("vConTACT2", "UniFrac"), ("vConTACT3", "UniFrac")]

HIERARCHY_METHODS = {"VirNest": "virnest", "VirNest-MG": "virnestmg"}

MIN_GROUP_SIZE = 2  # a group of one contig is a singleton, not a cluster

TABLE2 = sls.OUT / "table2_fixed_levels.csv"
TABLE_S2 = sls.OUT / "table_s2_levels.csv"
UNCLUSTERED = sls.OUT / "unclustered_scoring.csv"


def ground_truth(rank, universe, lineage):
    """{contig -> taxon} over the contigs whose source genome resolves at rank."""
    raw = {c: lineage.reindex([sls.source_accession(c)])[rank.lower()].iloc[0]
           for c in universe}
    return {c: str(v) for c, v in raw.items() if sls.is_known_taxon(v)}


def level_assignment(method, distance, level):
    """{contig -> label} at one V-R level of one hierarchy.

    load_hierarchy() returns only the two fixed levels; Table S2 also needs the
    neighbouring one, so the table is read here rather than widening that loader
    and changing what every other caller receives.
    """
    path = (sls.VOTUS / f"{HIERARCHY_METHODS[method]}_{distance.lower()}" / "hierarchy"
            / f"vOTU_DF_treshold_{sls.SEL_THRESH[HIERARCHY_METHODS[method]]}.csv.gz")
    df = pd.read_csv(path, index_col=0)
    df.index = df.index.astype(str)
    df = df.loc[[i for i in df.index if sls.is_fragment(i)]]
    return df[level].to_dict()


def score(truth, assignment):
    """Both indices, the clustered counts, and the same indices excluding singletons."""
    contigs = sorted(truth)
    labels = [truth[c] for c in contigs]
    pred = [str(assignment.get(c, f"_singleton_{c}")) for c in contigs]

    sizes = Counter(pred)
    clustered = [i for i, p in enumerate(pred) if sizes[p] >= MIN_GROUP_SIZE]

    kept_true = [labels[i] for i in clustered]
    kept_pred = [pred[i] for i in clustered]
    # An index over an empty or single-class input is undefined, not zero.
    scorable = len(set(kept_true)) > 1

    return dict(
        n=len(contigs),
        votus=len({p for p, k in sizes.items() if k >= MIN_GROUP_SIZE}),
        n_clustered=len(clustered),
        pct_clustered=100.0 * len(clustered) / len(contigs),
        ari=adjusted_rand_score(labels, pred),
        ami=adjusted_mutual_info_score(labels, pred),
        ari_excl=adjusted_rand_score(kept_true, kept_pred) if scorable else float("nan"),
        ami_excl=adjusted_mutual_info_score(kept_true, kept_pred) if scorable else float("nan"),
    )


def rows_for(levels_by_rank, truths, parts):
    """One row per (method, distance, rank), at the level that rank names."""
    rows = []
    for method, distance in ORDER:
        for rank, level in levels_by_rank.items():
            is_comparator = method.startswith("vConTACT")
            if is_comparator:
                # A flat partition has no neighbouring level to move to.
                if level != sls.RANK_LEVEL[rank]:
                    continue
                assignment = parts[(method, distance)][rank]
            else:
                assignment = level_assignment(method, distance, level)
            rows.append(dict(
                rank=rank, method=method,
                distance="--" if is_comparator else distance,
                level="--" if is_comparator else int(level[3:]),
                **score(truths[rank], assignment)))
    return rows


def show(rows, title):
    print(f"\n=== {title} ===")
    print(f"  {'rank':<7} {'method':<12} {'dist':<8} {'V-R':>3} {'vOTUs':>6}"
          f" {'clust%':>7} {'ARI':>7} {'AMI':>7} {'ARI-ex':>7} {'AMI-ex':>7}")
    for r in rows:
        print(f"  {r['rank']:<7} {r['method']:<12} {r['distance']:<8} {str(r['level']):>3}"
              f" {r['votus']:>6} {r['pct_clustered']:>6.0f}% {r['ari']:>7.3f}"
              f" {r['ami']:>7.3f} {r['ari_excl']:>7.3f} {r['ami_excl']:>7.3f}")


def write(rows, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(path, index=False)
    print(f"wrote {path}")


def sort_key(row):
    distance = "UniFrac" if row["distance"] == "--" else row["distance"]
    return (row["rank"], ORDER.index((row["method"], distance)), str(row["level"]))


def main() -> None:
    parts = sls.load_partitions()
    lineage = sls.load_lineage()
    universe = sorted({c for p in parts.values() for c in p["Genus"]})
    truths = {rank: ground_truth(rank, universe, lineage) for rank in sls.RANK_LEVEL}
    for rank, truth in truths.items():
        print(f"[{rank}]  n = {len(truth)}, {len(set(truth.values()))} true taxa")

    fixed = rows_for(sls.RANK_LEVEL, truths, parts)
    alt = rows_for(sls.ALT_LEVEL, truths, parts)

    show(fixed, "Table 2 -- fixed levels (V-R 0 genus, V-R 3 family)")
    show(alt, "Table S2 -- neighbouring levels (V-R 1 genus, V-R 4 family)")

    write(fixed, TABLE2)
    write(sorted(fixed + alt, key=sort_key), TABLE_S2)
    write(fixed, UNCLUSTERED)


if __name__ == "__main__":
    main()
