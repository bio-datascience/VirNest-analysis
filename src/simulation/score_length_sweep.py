import os
# score_length_sweep.py
#
# Clustering accuracy against CONTIG LENGTH on the CAMISIM_600 benchmark: the
# same ARI/AMI comparison as ari_ami_*_camisim600.csv, but recomputed on the
# subset of contigs at or above a series of minimum lengths, so the figure can
# show how each method degrades with fragmentation rather than at one cutoff.
#
# Writes two tidy tables for plot_length_sweep.R to draw; the R side does no
# scoring, so AMI/ARI have exactly ONE implementation (scikit-learn, here).
#
# Two things to know before changing this file:
#
#   1. CONTIG LENGTH IS `to - from + 1`, NOT `_total_`. CAMISIM fragment ids look
#      like ACC_from_16351_to_32474_total_16124. In this benchmark `_total_`
#      happens to equal the window length, but in other CAMISIM outputs it is the
#      SOURCE GENOME length instead -- reading it gives every fragment of one
#      genome the same "length" and flattens every curve here to a straight line.
#      Always derive the length from the coordinates.
#
#   2. UNCLUSTERED SEQUENCES BECOME SINGLETONS ("substitute unclassified"), the
#      convention Table 2 uses. Each such contig gets its own label below; pooling
#      them under one shared name collapses ~1,700 fragments into a single cluster
#      and drops vConTACT2's genus ARI from 0.066 to 0.001.
#
#      vConTACT2 marks them by leaving VC EMPTY and putting the word in VC Status
#      -- confirmed on both cohort overviews, where VC == "singleton" occurs 0
#      times in 9303 and 7425 rows. An earlier version of this note claimed the
#      opposite; it was describing stage_camisim.py's rebuilt simulation file,
#      which used to write the string into VC and no longer does. The string test
#      below is kept only to stay correct against any such file left in the wild.

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score, adjusted_mutual_info_score

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "config"))
import paths as _cfg  # single source of truth: INPUT_DIR/VOTUS_DIR/DOWNSTREAM_DIR/FIGURES_DIR

SIM = "camisim600"
IN = _cfg.INPUT_DIR / "simulation" / SIM
VOTUS = _cfg.VOTUS_DIR / "simulation" / SIM
OUT = _cfg.DOWNSTREAM_DIR / "simulation"
OUT.mkdir(parents=True, exist_ok=True)

TAXA_LINEAGE = IN / "taxa_lineage.tsv"
VC2_OVERVIEW = IN / "vcontact2_network" / "genome_by_genome_overview.csv"

# Selected downstream thresholds, matching plot_simulation_panel.py.
SEL_THRESH = {"virnest": "0.8", "virnestmg": "0.1"}
# VirNest hierarchy levels standing in for the two ranks.
RANK_LEVEL = {"Genus": "lev0", "Family": "lev3"}
# The next level of aggregation, swept alongside the reported one. Agreement peaks
# here rather than at the finest partition, and the text needs the length sweep at
# this level to say that the crossover with vConTACT3 belongs to the level reported
# rather than to the method. NEVER a substitute for RANK_LEVEL in a headline
# number: this level is identified by maximising agreement against the very labels
# being scored, which real data does not come with.
ALT_LEVEL = {"Genus": "lev1", "Family": "lev4"}
# 5-25 kb in 2 kb steps, plus 10 kb: that is vConTACT3's stated minimum contig
# length for genus-level assignment and the reference line in the figure, so it
# has to be an evaluated cutoff and not a mark the text can only quote around.
MIN_LENGTHS = sorted(set(range(5000, 26000, 2000)) | {10000})

FRAGMENT_COORDS = re.compile(r"_from_(\d+)_to_(\d+)")


def contig_length(contig_id):
    """Window length from the fragment id's coordinates -- see note 1 above."""
    m = FRAGMENT_COORDS.search(contig_id)
    return int(m.group(2)) - int(m.group(1)) + 1


ACCESSION_VERSION = re.compile(r"\.\d+$")


def strip_version(accession):
    """KX664695.2 -> KX664695. GenBank version suffixes are not identity.

    The CAMISIM fragments carry the accession version the genomes were simulated
    from, while taxa_lineage.tsv carries whatever version was curated. For one
    genome these disagree -- fragments say KX664695.2, the lineage says
    KX664695.3 -- and an exact match then loses its 11 fragments to "no resolved
    genus" even though the record is present and is Phapecoctavirus. Matching on
    the stem resolves 602 of 602 source genomes instead of 601.
    """
    return ACCESSION_VERSION.sub("", str(accession))


def source_accession(contig_id):
    return strip_version(contig_id.split("_from_")[0])


def load_lineage(path=None):
    """The taxonomy table, indexed by version-stripped accession."""
    df = pd.read_csv(path or TAXA_LINEAGE, sep="\t", index_col=0)
    df.index = [strip_version(i) for i in df.index]
    return df


def is_fragment(contig_id):
    return "_from_" in contig_id


def is_known_taxon(value):
    return isinstance(value, str) and value != "" and not value.startswith("unclassified")


def load_hierarchy(method, distance):
    """{contig -> label} per rank, from one vOTU hierarchy table."""
    path = (VOTUS / f"{method}_{distance}" / "hierarchy"
            / f"vOTU_DF_treshold_{SEL_THRESH[method]}.csv.gz")
    df = pd.read_csv(path, index_col=0)
    df.index = df.index.astype(str)
    df = df.loc[[i for i in df.index if is_fragment(i)]]
    return {rank: df[level].to_dict() for rank, level in RANK_LEVEL.items()}


def load_vcontact2():
    """Same partition at both ranks: vConTACT2 emits one flat VC level."""
    df = pd.read_csv(VC2_OVERVIEW, index_col=0)
    df.index = df.index.astype(str)
    labels = {}
    for contig in (i for i in df.index if is_fragment(i)):
        vc = df.at[contig, "VC"]
        # NaN and the literal "singleton" both mean unclustered -- see note 2.
        unclustered = pd.isna(vc) or str(vc) == "singleton"
        labels[contig] = f"_singleton_{contig}" if unclustered else vc
    return {rank: labels for rank in RANK_LEVEL}


def load_vcontact3():
    df = pd.read_csv(VOTUS / "vcontact3" / "final_assignments.csv")
    df = df[df["Reference"] == False]  # noqa: E712 -- drop reference genomes
    return {"Genus": {str(r.Genome): r.genus_prediction for r in df.itertuples()},
            "Family": {str(r.Genome): r.family_prediction for r in df.itertuples()}}


def load_partitions():
    parts = {}
    for method, label in (("virnest", "VirNest"), ("virnestmg", "VirNest-MG")):
        for distance, pretty in (("unifrac", "UniFrac"), ("jaccard", "Jaccard")):
            parts[(label, pretty)] = load_hierarchy(method, distance)
    parts[("vConTACT2", "UniFrac")] = load_vcontact2()
    parts[("vConTACT3", "UniFrac")] = load_vcontact3()
    return parts


def score_levels(contigs, truth):
    """Agreement at every V-R level, on all contigs (no length cutoff).

    BOTH metrics are written. The level panels must plot the same index as the
    rest of their figure: emitting only AMI made the ARI figure's level panels
    show AMI under an ARI label, which matters because the two disagree -- at
    family V-R 3 the two VirNest-MG configurations are identical under AMI
    (0.811) and 0.116 apart under ARI (0.697 vs 0.581).

    Reported alongside the fixed levels of Table 2, never in place of them: the
    level that best matches a named rank can only be identified with the answer
    key, which real data does not come with. The cluster count is carried so the
    "V-R 0 is finer than genus" argument can be made from partition granularity
    (200 genera against 505-822 groups) rather than from the score.
    """
    level_rows, baseline_rows = [], []
    for method, label in (("virnest", "VirNest"), ("virnestmg", "VirNest-MG")):
        for distance, pretty in (("unifrac", "UniFrac"), ("jaccard", "Jaccard")):
            path = (VOTUS / f"{method}_{distance}" / "hierarchy"
                    / f"vOTU_DF_treshold_{SEL_THRESH[method]}.csv.gz")
            df = pd.read_csv(path, index_col=0)
            df.index = df.index.astype(str)
            df = df.loc[[i for i in df.index if is_fragment(i)]]
            levels = sorted((c for c in df.columns if re.fullmatch(r"lev\d+", c)),
                            key=lambda c: int(c[3:]))
            for rank in RANK_LEVEL:
                kept = [c for c in contigs if is_known_taxon(truth[rank][c])]
                labels_true = [truth[rank][c] for c in kept]
                for level in levels:
                    assignment = df[level].to_dict()
                    labels_pred = [assignment.get(c, f"_singleton_{c}") for c in kept]
                    level_rows.append(dict(
                        rank=rank, method=label, distance=pretty, level=int(level[3:]),
                        ami=adjusted_mutual_info_score(labels_true, labels_pred),
                        ari=adjusted_rand_score(labels_true, labels_pred),
                        n_clusters=int(df[level].nunique())))

    # The baselines return one partition and have no levels to move between.
    for (method, _), partition in (
            ((k, d), v) for (k, d), v in load_partitions().items()
            if k.startswith("vConTACT")):
        for rank in RANK_LEVEL:
            kept = [c for c in contigs if is_known_taxon(truth[rank][c])]
            labels_true = [truth[rank][c] for c in kept]
            labels_pred = [partition[rank].get(c, f"_singleton_{c}") for c in kept]
            baseline_rows.append(dict(
                rank=rank, method=method,
                ami=adjusted_mutual_info_score(labels_true, labels_pred),
                ari=adjusted_rand_score(labels_true, labels_pred),
                n_clusters=len(set(labels_pred))))

    return pd.DataFrame(level_rows), pd.DataFrame(baseline_rows)


# Thresholds swept for the aggregation profile, matching the figure that used to
# live in plot_simulation_panel.py.
AGG_THRESH = {"virnest": ["0.2", "0.3", "0.4", "0.5", "0.6", "0.7", "0.8"],
              "virnestmg": ["0.1", "0.2", "0.3", "0.4", "0.5", "0.6"]}


def score_aggregation():
    """How fast each hierarchy merges its groups, per graph-construction threshold.

    Groups at level k divided by groups at V-R 0. No ground truth enters this, which
    is why it belongs in a different figure from everything else in the section.
    """
    rows = []
    for method, label in (("virnest", "VirNest"), ("virnestmg", "VirNest-MG")):
        for thr in AGG_THRESH[method]:
            path = (VOTUS / f"{method}_unifrac" / "hierarchy"
                    / f"vOTU_DF_treshold_{thr}.csv.gz")
            if not path.exists():
                raise SystemExit(f"missing hierarchy for the aggregation profile: {path}")
            df = pd.read_csv(path, index_col=0)
            levels = sorted((c for c in df.columns if re.fullmatch(r"lev\d+", c)),
                            key=lambda c: int(c[3:]))
            n = [df[c].nunique() for c in levels]
            for i, v in enumerate(n):
                rows.append(dict(method=label, threshold=float(thr), level=i,
                                 relative=v / n[0]))
    return pd.DataFrame(rows)


def score_alt_level_curves(contigs, lengths, truth, partitions):
    """The length sweep repeated at ALT_LEVEL, with the comparators alongside.

    Separate file, separate schema: length_sweep_curves.csv is what the main
    figure reads, and adding a level column there would silently change every
    curve it draws unless the R side also learned to filter.
    """
    rows = []
    metrics = {"AMI": adjusted_mutual_info_score, "ARI": adjusted_rand_score}
    for rank, level in ALT_LEVEL.items():
        alt = {}
        for method, label in (("virnest", "VirNest"), ("virnestmg", "VirNest-MG")):
            for distance, pretty in (("unifrac", "UniFrac"), ("jaccard", "Jaccard")):
                path = (VOTUS / f"{method}_{distance}" / "hierarchy"
                        / f"vOTU_DF_treshold_{SEL_THRESH[method]}.csv.gz")
                df = pd.read_csv(path, index_col=0)
                df.index = df.index.astype(str)
                df = df.loc[[i for i in df.index if is_fragment(i)]]
                alt[(label, pretty)] = df[level].to_dict()
        # the comparators have no levels; they are carried through unchanged so
        # the margin can be read off one table instead of two.
        for key, partition in partitions.items():
            if key[0].startswith("vConTACT"):
                alt[key] = partition[rank]
        for min_length in MIN_LENGTHS:
            kept = [c for c in contigs
                    if lengths[c] >= min_length and is_known_taxon(truth[rank][c])]
            labels_true = [truth[rank][c] for c in kept]
            for (method, distance), assignment in alt.items():
                labels_pred = [assignment.get(c, f"_singleton_{c}") for c in kept]
                for metric_name, metric in metrics.items():
                    rows.append(dict(metric=metric_name, rank=rank, level=int(level[3:]),
                                     method=method, distance=distance, minlen=min_length,
                                     value=metric(labels_true, labels_pred), n=len(kept)))
    return pd.DataFrame(rows)


def main():
    lineage = load_lineage()

    partitions = load_partitions()
    contigs = sorted({c for p in partitions.values() for c in p["Genus"]})
    lengths = {c: contig_length(c) for c in contigs}
    truth = {rank: {c: lineage.reindex([source_accession(c)])[rank.lower()].iloc[0]
                    for c in contigs}
             for rank in RANK_LEVEL}

    metrics = {"AMI": adjusted_mutual_info_score, "ARI": adjusted_rand_score}
    rows = []
    for rank in RANK_LEVEL:
        for min_length in MIN_LENGTHS:
            kept = [c for c in contigs
                    if lengths[c] >= min_length and is_known_taxon(truth[rank][c])]
            labels_true = [truth[rank][c] for c in kept]
            for (method, distance), partition in partitions.items():
                # A contig absent from a method's output is unclustered by it.
                labels_pred = [partition[rank].get(c, f"_singleton_{c}") for c in kept]
                for metric_name, metric in metrics.items():
                    rows.append(dict(metric=metric_name, rank=rank, method=method,
                                     distance=distance, minlen=min_length,
                                     value=metric(labels_true, labels_pred),
                                     n=len(kept)))

    curves = pd.DataFrame(rows)
    curves.to_csv(OUT / "length_sweep_curves.csv", index=False)
    # Lengths are written PER RANK, over the contigs actually scored at that rank.
    # The density strip on each panel of the length-sweep figure should describe
    # the contigs that panel scores: 4758 carry a resolved genus but only 2530 a
    # resolved family, so one distribution over all 4769 describes the family
    # panel only approximately. The two subsets happen to be nearly identical in
    # length (medians 9022 vs 8947 bp, KS p = 0.48), so this changes the picture
    # very little -- but the figure is then right by construction rather than by
    # coincidence.
    length_rows = [
        {"rank": rank, "length": lengths[c]}
        for rank in RANK_LEVEL
        for c in contigs if is_known_taxon(truth[rank][c])
    ]
    pd.DataFrame(length_rows).to_csv(OUT / "length_sweep_lengths.csv", index=False)

    alt = score_alt_level_curves(contigs, lengths, truth, partitions)
    alt.to_csv(OUT / "length_sweep_curves_altlevel.csv", index=False)

    score_aggregation().to_csv(OUT / "length_sweep_aggregation.csv", index=False)
    levels, baselines = score_levels(contigs, truth)
    levels.to_csv(OUT / "length_sweep_levels.csv", index=False)
    baselines.to_csv(OUT / "length_sweep_baselines.csv", index=False)

    print(f"{len(contigs)} contigs, median length {np.median(list(lengths.values())):.0f} bp")
    print(f"wrote {OUT/'length_sweep_curves.csv'} ({len(curves)} rows)")
    print(f"wrote {OUT/'length_sweep_lengths.csv'}")
    print(f"wrote {OUT/'length_sweep_levels.csv'} ({len(levels)} rows)")
    print(f"wrote {OUT/'length_sweep_baselines.csv'}")
    print(f"wrote {OUT/'length_sweep_aggregation.csv'}")
    print(f"wrote {OUT/'length_sweep_curves_altlevel.csv'} ({len(alt)} rows)")


if __name__ == "__main__":
    main()
