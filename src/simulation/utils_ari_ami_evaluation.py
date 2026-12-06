# utils_ari_ami_evaluation.py
#
# Shared preprocessing and scoring for the simulation vOTU-estimation-accuracy
# benchmark (ARI/AMI against known genus-level ground truth). Every
# evaluate_*.py script sources this module and calls the same functions the
# same way -- no per-study, per-method copy-pasted evaluation logic.
#
# Ported from the legacy Simulation_full_genomes_05a_performance_evaluation.ipynb
# (make_evaluation_tab / make_comprehensive_tab), generalized to: (a) work
# against our current pipeline's single merged vOTU_DF_treshold_*.csv.gz per
# threshold (lev0..levN columns) instead of the legacy per-component multi-file
# layout, (b) loop across every hierarchy level, not just one fixed lev_virn,
# and (c) support CAMISIM_600genomes' self-referential ground truth (see
# load_ground_truth_camisim600).

import re
from pathlib import Path

import pandas as pd
import sklearn.metrics


# --- where the fitted hierarchies live -------------------------------------
# src/organize_data.py restaged the hierarchies from
#     <sim>_vcontact2_pronet_reuse_{full,jaccard}/<MethodLabel>/vOTU/hierarchy
# to
#     <sim>/<method>_<distance>/hierarchy
# but the evaluate_*.py scripts and threshold_robustness.py kept addressing the old
# names, so `make simulation` either raised FileNotFoundError or silently skipped
# every study. Resolving the path in one place keeps the five callers in step with
# whatever organize_data.py actually writes.
HIERARCHY_SUBDIR = {
    ("VirNest", "unifrac"): "virnest_unifrac",
    ("VirNestMG", "unifrac"): "virnestmg_unifrac",
    ("VirNest", "jaccard"): "virnest_jaccard",
    ("VirNestMG", "jaccard"): "virnestmg_jaccard",
}


def hierarchy_dir(root, simulation, method_label, distance="unifrac"):
    """<root>/data/votus/simulation/<simulation>/<method>_<distance>/hierarchy

    `simulation` is "camisim600" or "fullgenome"; `method_label` is the
    METHOD_LABEL the calling script already defines ("VirNest" or "VirNestMG").
    """
    try:
        subdir = HIERARCHY_SUBDIR[(method_label, distance)]
    except KeyError:
        raise ValueError(
            f"no hierarchy directory for method {method_label!r} and distance "
            f"{distance!r}; expected one of {sorted(HIERARCHY_SUBDIR)}") from None
    return Path(root) / "data/votus/simulation" / simulation / subdir / "hierarchy"


def normalize_genome_id(genome_id):
    """vConTACT2's own files use '~' as a space substitute in genome names
    (e.g. "Acholeplasma~phage~MV-L51"), but our vOTU_DF_treshold_*.csv.gz
    hierarchy files use plain spaces for the same reference-genome-named
    contigs ("Acholeplasma phage MV-L51") -- fragment-coordinate-named
    contigs (e.g. "AB008550.1_from_16351_to_32474_total_16124") are
    unaffected either way. Without normalizing, naive index intersection
    silently drops every space-containing genome from evaluation (confirmed
    2026-07-30: for CAMISIM_600genomes this cut real coverage from 10,073 to
    5,539 contigs; for FullGenome, vConTACT2-side coverage from 6,346 down
    to 1,948). Canonical form here is plain spaces, matching our own
    hierarchy files' convention.
    """
    return genome_id.replace("~", " ")


def _normalize_index(df):
    return df.rename(index=normalize_genome_id)


CAMISIM_FRAGMENT_PATTERN = re.compile(r"_from_\d+_to_\d+_total_\d+$")


def is_camisim_fragment(genome_id):
    """True if genome_id follows CAMISIM's simulated-read-fragment naming
    convention (ACCESSION_from_START_to_END_total_LENGTH). vConTACT2's
    protein network additionally carries its own reference-genome database
    for taxonomy/network context (plain names, no fragment coordinates,
    e.g. "Acholeplasma phage MV-L51") -- those were never part of the
    actual CAMISIM_600genomes simulation output and must be excluded from
    evaluation (confirmed 2026-07-30: 4,534 of our 10,073 CAMISIM "contigs"
    are such reference padding, not simulated reads).
    """
    return bool(CAMISIM_FRAGMENT_PATTERN.search(genome_id))


def restrict_to_camisim_fragments(df):
    return df.loc[[i for i in df.index if is_camisim_fragment(i)]]


CAMISIM_SOURCE_ACCESSION_PATTERN = re.compile(r"^(.+?)_from_\d+_to_\d+_total_\d+$")


def camisim_source_accession(fragment_id):
    """The reference accession a CAMISIM fragment was simulated from, e.g.
    "AB008550.1" from "AB008550.1_from_16351_to_32474_total_16124". None if
    fragment_id isn't a fragment (see is_camisim_fragment)."""
    m = CAMISIM_SOURCE_ACCESSION_PATTERN.match(fragment_id)
    return m.group(1) if m else None


UNKNOWN_TAXON_PATTERN = re.compile(r"unclassified|unassigned", re.IGNORECASE)


def is_unknown_taxon(value):
    """True for a missing/placeholder taxonomy call at any rank. Two
    conventions coexist in our data: vConTACT2's own annotation uses
    "Unassigned" (e.g. CAMISIM's per-fragment Genus, ruled out entirely --
    see load_ground_truth_camisim600), while taxa_lineage.tsv
    uses "unclassified <clade> <rank>" (e.g. "unclassified Caudoviricetes
    family"). Confirmed 2026-08-02: family-level ground truth is far more
    incomplete than genus-level -- 1,063 of 1,957 FullGenome genomes
    (54%) are "unclassified ... family" vs. only 7 "unclassified ... genus"
    -- so this must be checked per lev_true, not assumed negligible like at
    genus level, and NaN alone (the earlier genus-only assumption) doesn't
    catch it.
    """
    return pd.isna(value) or bool(UNKNOWN_TAXON_PATTERN.search(str(value)))


# ---------------------------------------------------------------------------
# Ground truth loaders (one explicit, documented decision per study -- every
# method's evaluation for a given study calls the SAME function here, so the
# ground-truth definition can never silently drift between scripts)
# ---------------------------------------------------------------------------

def load_ground_truth_fullgenome(taxa_lineage_path):
    """FullGenome ground truth: a separately curated taxonomy lineage table
    (taxa_lineage.tsv), genus-level column already named 'genus'.
    Index is pure accessions (no '~'/space genome names), so normalization
    is a no-op here -- applied anyway for consistency/safety.
    """
    return _normalize_index(pd.read_csv(taxa_lineage_path, sep="\t", index_col=0))


def load_ground_truth_camisim600(taxa_lineage_path, vcontact2_df):
    """CAMISIM_600genomes ground truth.

    Decision history: first tried vConTACT2's own Genus column on CAMISIM's
    simulated fragments (matching the legacy SimulationJL notebook's
    approach) -- ruled out 2026-07-30 because vConTACT2 marks 100% of
    fragments "Unassigned" (fragments are too short/incomplete for its
    protein-based classification to call taxonomy at all).

    Fixed 2026-07-30: each CAMISIM fragment's ID embeds its source
    accession (ACCESSION_from_START_to_END_total_LENGTH). 601 of 602
    unique source accessions (99.8%) are found in FullGenome's own curated
    taxa_lineage.tsv -- reuse that file and propagate each
    source genome's real genus down to every fragment simulated from it,
    instead of relying on vConTACT2's per-fragment call.

    @param vcontact2_df  CAMISIM's genome_by_genome_overview.csv (used only
        to enumerate which fragment IDs exist, via load_vcontact2_clusters)
    """
    taxa_lineage = pd.read_csv(taxa_lineage_path, sep="\t", index_col=0)
    fragment_ids = [i for i in vcontact2_df.index if is_camisim_fragment(i)]
    rows = {}
    for fragment_id in fragment_ids:
        accession = camisim_source_accession(fragment_id)
        if accession in taxa_lineage.index:
            rows[fragment_id] = {
                "genus": taxa_lineage.loc[accession, "genus"],
                "family": taxa_lineage.loc[accession, "family"],
            }
    return pd.DataFrame.from_dict(rows, orient="index")


def load_vcontact2_clusters(vcontact2_overview_path):
    """vConTACT2's own genome_by_genome_overview.csv -- used both as the
    vConTACT2 baseline method and (for CAMISIM_600genomes) as the
    ground-truth source above."""
    return _normalize_index(pd.read_csv(vcontact2_overview_path, index_col=0))


def list_hierarchy_levels(votu_hierarchy_path):
    """All real hierarchy levels present in a vOTU_DF_treshold_*.csv.gz file,
    finest to coarsest, excluding lev_root (matches the convention used in
    the CRC/IBD by-level prediction scripts)."""
    header = pd.read_csv(votu_hierarchy_path, index_col=0, compression="gzip", nrows=1)
    levs = [c for c in header.columns if re.match(r"^lev[0-9]+$", c)]
    return sorted(levs, key=lambda l: int(l[3:]))


# ---------------------------------------------------------------------------
# Core scoring (ported from make_evaluation_tab, same logic)
# ---------------------------------------------------------------------------

def evaluate_one_level(vcontact2_df, virnest_df, ground_truth_df,
                        name_virnest="VirNest", name_vcontact2="vconTACTv2",
                        with_vcontactv2=True, lev_virn="lev0", lev_true="genus"):
    """ARI/AMI of one VirNest hierarchy level and (optionally) vConTACT2's own
    VC clustering, against ground truth, restricted to genomes vConTACT2
    actually processed (same restriction the legacy notebook applied).

    Two variants per method, matching the legacy convention:
      - "remove unclassified": drop genomes the method left unclustered
        before scoring (a method can't be penalized for genomes it declined
        to cluster).
      - "substitute unclassified": keep every ground-truth genome, giving
        unclustered ones their own singleton cluster (their own genome ID)
        so a method IS penalized for leaving genomes unclustered -- the
        more honest of the two.

    Returns a DataFrame: one row per method, columns = ["ARI remove
    unclassified", "AMI remove unclassified", "ARI substitute unclassified",
    "AMI substitute unclassified", "tot unclassified"].
    """
    # Drop genomes with an unknown/placeholder call at the requested rank
    # BEFORE any scoring -- required generically per lev_true, not just at
    # genus level: family-level ground truth is far more incomplete (see
    # is_unknown_taxon's docstring). Without this, "unclassified ... family"
    # entries would be silently treated as their own valid class, corrupting
    # the score.
    ground_truth_df = ground_truth_df[~ground_truth_df[lev_true].apply(is_unknown_taxon)]

    ground_truth = ground_truth_df.loc[
        list(set(vcontact2_df.index).intersection(ground_truth_df.index))
    ]

    vcontact2 = vcontact2_df.copy()
    vcontact2_dropna = vcontact2[["Genus", "VC"]].dropna()
    vcontact2_dropna = vcontact2_dropna.loc[
        list(set(vcontact2_dropna.index).intersection(ground_truth_df.index))
    ]

    vcontact2_vc_or_own_id = [
        vcontact2.loc[i, "VC"] if isinstance(vcontact2.loc[i, "VC"], str) else i
        for i in vcontact2.index
    ]
    vcontact2_substituted = vcontact2.copy()
    vcontact2_substituted["VC"] = vcontact2_vc_or_own_id

    virnest = virnest_df.copy()
    virnest_substituted_rows = {}
    for i in vcontact2_substituted.index:
        if i in virnest.index:
            virnest_substituted_rows[i] = virnest.loc[i].tolist()
        else:
            virnest_substituted_rows[i] = [i] * virnest.shape[1]
    virnest_substituted = pd.DataFrame.from_dict(virnest_substituted_rows, orient="index")
    virnest_substituted.columns = virnest.columns

    tot_unclassified_vcontact2 = len(ground_truth.index) - len(
        set(ground_truth.index).intersection(vcontact2_dropna.index))
    tot_unclassified_virnest = len(ground_truth.index) - len(
        set(ground_truth.index).intersection(virnest.index))

    remove_vcontact2_idx = list(set(ground_truth.index).intersection(vcontact2_dropna.index))
    ari_remove_vcontact2 = sklearn.metrics.adjusted_rand_score(
        ground_truth[lev_true].loc[remove_vcontact2_idx], vcontact2_dropna["VC"].loc[remove_vcontact2_idx])
    ami_remove_vcontact2 = sklearn.metrics.adjusted_mutual_info_score(
        ground_truth[lev_true].loc[remove_vcontact2_idx], vcontact2_dropna["VC"].loc[remove_vcontact2_idx])

    remove_virnest_idx = list(set(ground_truth.index).intersection(virnest.index))
    ari_remove_virnest = sklearn.metrics.adjusted_rand_score(
        ground_truth[lev_true].loc[remove_virnest_idx], virnest[lev_virn].loc[remove_virnest_idx])
    ami_remove_virnest = sklearn.metrics.adjusted_mutual_info_score(
        ground_truth[lev_true].loc[remove_virnest_idx], virnest[lev_virn].loc[remove_virnest_idx])

    sub_vcontact2_idx = list(set(ground_truth.index).intersection(vcontact2_substituted.index))
    ari_sub_vcontact2 = sklearn.metrics.adjusted_rand_score(
        ground_truth[lev_true].loc[sub_vcontact2_idx], vcontact2_substituted["VC"].loc[sub_vcontact2_idx])
    ami_sub_vcontact2 = sklearn.metrics.adjusted_mutual_info_score(
        ground_truth[lev_true].loc[sub_vcontact2_idx], vcontact2_substituted["VC"].loc[sub_vcontact2_idx])

    sub_virnest_idx = list(set(ground_truth.index).intersection(virnest_substituted.index))
    ari_sub_virnest = sklearn.metrics.adjusted_rand_score(
        ground_truth[lev_true].loc[sub_virnest_idx], virnest_substituted[lev_virn].loc[sub_virnest_idx])
    ami_sub_virnest = sklearn.metrics.adjusted_mutual_info_score(
        ground_truth[lev_true].loc[sub_virnest_idx], virnest_substituted[lev_virn].loc[sub_virnest_idx])

    rows = {}
    if with_vcontactv2:
        rows[name_vcontact2] = [ari_remove_vcontact2, ami_remove_vcontact2,
                                 ari_sub_vcontact2, ami_sub_vcontact2, tot_unclassified_vcontact2]
    rows[name_virnest] = [ari_remove_virnest, ami_remove_virnest,
                           ari_sub_virnest, ami_sub_virnest, tot_unclassified_virnest]

    result = pd.DataFrame.from_dict(rows, orient="index")
    result.columns = ["ARI remove unclassified", "AMI remove unclassified",
                       "ARI substitute unclassified", "AMI substitute unclassified",
                       "tot unclassified"]
    return result


def evaluate_all_thresholds_and_levels(vcontact2_df, ground_truth_df, hierarchy_paths,
                                        method_label, contig_filter=None, lev_true="genus"):
    """Loop evaluate_one_level() over every (threshold file, hierarchy level)
    pair. vConTACT2's own score is computed once (identical every iteration,
    since it doesn't depend on the VirNest threshold/level) and included only
    on the first row, matching the legacy make_comprehensive_tab convention.

    @param hierarchy_paths dict: {threshold_value: path_to_vOTU_DF_treshold_X.csv.gz}
    @param contig_filter   optional DataFrame -> DataFrame, applied to
        vcontact2_df, ground_truth_df, and every loaded virnest_df right
        after loading (e.g. restrict_to_camisim_fragments, to drop
        vConTACT2's own reference-genome padding from CAMISIM_600genomes).
    @param lev_true        ground-truth rank to score against ("genus" or
        "family") -- passed through to evaluate_one_level().
    @return DataFrame, one row per (threshold, level), index labeled
            "{method_label} {threshold} {level}" (+ one "vconTACTv2" row)
    """
    if contig_filter is not None:
        vcontact2_df = contig_filter(vcontact2_df)
        ground_truth_df = contig_filter(ground_truth_df)

    rows = []
    first = True
    for threshold in sorted(hierarchy_paths):
        path = hierarchy_paths[threshold]
        virnest_df = _normalize_index(pd.read_csv(path, index_col=0, compression="gzip"))
        if contig_filter is not None:
            virnest_df = contig_filter(virnest_df)
        levels = [c for c in virnest_df.columns if re.match(r"^lev[0-9]+$", c)]
        levels = sorted(levels, key=lambda l: int(l[3:]))

        for level in levels:
            name = f"{method_label} {threshold} {level}"
            res = evaluate_one_level(
                vcontact2_df, virnest_df, ground_truth_df,
                name_virnest=name, with_vcontactv2=first, lev_virn=level, lev_true=lev_true)
            rows.append(res)
            first = False

    return pd.concat(rows, axis=0)
