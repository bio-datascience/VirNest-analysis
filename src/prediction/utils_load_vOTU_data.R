# utils_load_vOTU_data.R
#
# Shared preprocessing for VirNest downstream prediction analyses (log-contrast
# and trac). Every log_contrast_*.R / trac_*.R script sources this file and
# calls load_votu_prediction_data() the same way -- no per-study, per-method
# copy-pasted preprocessing.
#
# Pipeline: vOTU_DF_treshold_*.csv.gz (contig -> lev0..levN) + raw contig-level
# abundance + sample metadata  ->  filtered, labeled sample x vOTU matrix
# (+ pruned phylo tree, for trac).

library(dplyr)
library(readr)
library(tibble)
library(ape)

# ---------------------------------------------------------------------------
# Generic building blocks (study- and method-agnostic)
# ---------------------------------------------------------------------------

#' Aggregate raw contig-level abundance to vOTU level, for every hierarchy
#' level in votu_df. Reimplements the logic of the package's own
#' virnest.annotation.aggregate_votu_abundance() natively in R, so this
#' pipeline has no Python/reticulate dependency.
#'
#' @param votu_df       data.frame, contig_id as rownames, columns lev0..levN
#' @param raw_abundance data.frame, either contigs x samples or samples x contigs
#' @return named list, one samples x vOTUs data.frame per hierarchy level
aggregate_votu_abundance = function(votu_df, raw_abundance) {
  level_cols = grep("^lev[0-9]+$", colnames(votu_df), value = TRUE)
  contig_ids = rownames(votu_df)

  # auto-detect orientation: rows of `abund` should be contigs
  match_rows = length(intersect(contig_ids, rownames(raw_abundance)))
  match_cols = length(intersect(contig_ids, colnames(raw_abundance)))
  abund = if (match_cols > match_rows) as.data.frame(t(raw_abundance)) else raw_abundance

  results = list()
  for (level in level_cols) {
    mapping = setNames(votu_df[[level]], contig_ids)
    common = intersect(names(mapping), rownames(abund))
    if (length(common) == 0) next
    sub = abund[common, , drop = FALSE]
    sub$.votu = mapping[common]
    agg = sub %>%
      group_by(.votu) %>%
      summarise(across(everything(), sum), .groups = "drop")
    agg_mat = as.data.frame(t(agg %>% select(-.votu)))
    colnames(agg_mat) = agg$.votu
    results[[level]] = agg_mat  # samples x vOTUs
  }
  results
}

#' Aggregate raw contig-level abundance by vConTACT2's own VC (viral cluster)
#' assignment, read directly from vConTACT2's genome_by_genome_overview.csv
#' (the "Genome"/"VC" columns -- NOT the protein-cluster-level files under
#' data/{study}/vcontact2_network/protein_*.csv used by the reuse pipeline).
#' vConTACT2's network also carries reference-database genomes for taxonomy
#' context; those never appear in raw_abundance and are dropped by the join.
#' Unclustered contigs (VC status Outlier/Singleton, empty VC) keep their own
#' contig ID as a singleton group, matching the legacy notebook's "strategy2"
#' (set_contigs()) for handling un-clustered nodes.
#'
#' @param overview_path path to genome_by_genome_overview.csv (vConTACT2 output)
#' @param raw_abundance data.frame, either contigs x samples or samples x contigs
#' @return samples x VC-group data.frame
aggregate_vcontact2_vc_abundance = function(overview_path, raw_abundance) {
  overview = read_csv(overview_path, show_col_types = FALSE)

  match_rows = length(intersect(overview$Genome, rownames(raw_abundance)))
  match_cols = length(intersect(overview$Genome, colnames(raw_abundance)))
  abund = if (match_cols > match_rows) as.data.frame(t(raw_abundance)) else raw_abundance

  overview = overview %>% filter(Genome %in% rownames(abund))
  vc_group = ifelse(is.na(overview$VC) | overview$VC == "", overview$Genome, overview$VC)
  mapping = setNames(vc_group, overview$Genome)

  common = intersect(names(mapping), rownames(abund))
  sub = abund[common, , drop = FALSE]
  sub$.votu = mapping[common]
  agg = sub %>%
    group_by(.votu) %>%
    summarise(across(everything(), sum), .groups = "drop")
  agg_mat = as.data.frame(t(agg %>% select(-.votu)))
  colnames(agg_mat) = agg$.votu
  agg_mat  # samples x VC-groups
}

#' One-call loader for vConTACT2's own VC clusters, mirroring
#' load_votu_prediction_data() below but reading genome_by_genome_overview.csv
#' instead of a VirNest vOTU_DF hierarchy. No tree/level argument -- vConTACT2
#' doesn't export a usable nested hierarchy, so this is log-contrast-only (see
#' trac_virnest.R for why there's no trac_vcontact2.R).
#'
#' @param overview_path,raw_abundance_path,clean_metadata,positive_labels,
#'   negative_labels,min_samples -- same meaning as load_votu_prediction_data()
#' @return list(X, y, label, level, n_samples, n_votus)
load_vcontact2_prediction_data = function(overview_path, raw_abundance_path, clean_metadata,
                                           positive_labels, negative_labels, min_samples = 4,
                                           min_prevalence = 0.05) {

  raw_abundance = if (grepl("\\.tsv", raw_abundance_path)) {
    read_tsv(raw_abundance_path, show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])
  } else {
    read_csv(raw_abundance_path, show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])
  }

  clean_metadata = clean_metadata %>% filter(label %in% c(positive_labels, negative_labels))

  abundance = aggregate_vcontact2_vc_abundance(overview_path, raw_abundance)

  common_samples = intersect(rownames(abundance), clean_metadata$sample_id)
  if (length(common_samples) == 0) {
    stop("No overlap between abundance-matrix sample IDs and metadata sample_id column -- check the join key.")
  }
  abundance = abundance[common_samples, , drop = FALSE]
  clean_metadata = clean_metadata[match(common_samples, clean_metadata$sample_id), ]

  y = ifelse(clean_metadata$label %in% positive_labels, 1, 0)
  names(y) = clean_metadata$sample_id
  label = clean_metadata$label
  names(label) = clean_metadata$sample_id

  # Feature filter: keep vOTUs present (non-zero) in at least `min_samples`
  # samples. When `min_prevalence` is set (default 5%), the threshold is
  # DERIVED from the study's own sample count -- round(prevalence * n_samples)
  # -- so it self-scales and is identical across cohorts (IBD n=113 -> 6,
  # CRC n=57 -> 3), instead of a hard-coded, cohort-inconsistent count.
  if (!is.null(min_prevalence)) min_samples = round(min_prevalence * nrow(abundance))
  # Report the threshold ACTUALLY applied. Callers used to pass a min_samples
  # constant that the line above silently overrides, and then print their own
  # constant -- so the log read "5" while the filter was 6.
  message(sprintf("  [filter] keep vOTUs present in >= %d of %d samples%s",
                  min_samples, nrow(abundance),
                  if (!is.null(min_prevalence))
                    sprintf(" (%g%% prevalence rule)", 100 * min_prevalence) else ""))
  keep_votus = colSums(abundance > 0) >= min_samples
  abundance = abundance[, keep_votus, drop = FALSE]

  list(X = as.matrix(abundance), y = y, label = label, level = "VC",
       n_samples = nrow(abundance), n_votus = ncol(abundance))
}

#' Prune a vOTU_Tree_treshold_*.nwk tree down to the tip labels actually
#' present in the (filtered) abundance matrix -- required by trac.
build_votu_tree = function(newick_path, keep_tips) {
  tree = ape::read.tree(newick_path)
  drop_tips = setdiff(tree$tip.label, keep_tips)
  if (length(drop_tips) > 0) tree = ape::drop.tip(tree, drop_tips)
  tree
}

# ---------------------------------------------------------------------------
# vConTACT3: build the SAME vOTU_DF / tree interface as the hierarchy methods,
# directly from final_assignments.csv (lev0 = genus_prediction). Lets vConTACT3
# run through load_votu_prediction_data() -- i.e. the shared harness -- exactly
# like VirNest/VirNest-MG, for every dataset, with the same 5% prevalence filter.
# ---------------------------------------------------------------------------
.VC3_RANKS = c("realm","kingdom","phylum","class","order","family","subfamily","genus")

.vc3_tax = function(fa_path) {
  fa = read_csv(fa_path, show_col_types = FALSE) %>% filter(Reference == FALSE, !is.na(Genome))
  tax = fa[, c("Genome", paste0(.VC3_RANKS, "_prediction"))]; colnames(tax) = c("Genome", .VC3_RANKS)
  for (r in .VC3_RANKS) tax[[r]] = vapply(strsplit(as.character(tax[[r]]), "\\|"), `[`, character(1), 1)
  for (i in seq_along(.VC3_RANKS)) {
    r = .VC3_RANKS[i]; na = is.na(tax[[r]]) | tax[[r]] %in% c("", "nan", "NA")
    if (any(na)) tax[[r]][na] = paste0("unassigned_", r, "_of_", if (i > 1) tax[[.VC3_RANKS[i-1]]][na] else "root")
    tax[[r]] = gsub("[^A-Za-z0-9_]", "_", tax[[r]])
  }
  tax
}

# persist + return a vOTU_DF (contig, lev0..lev7) with lev0 = genus (finest).
build_vc3_votu_df = function(fa_path, out_path) {
  tax = .vc3_tax(fa_path)
  ftc = rev(.VC3_RANKS); df = data.frame(row.names = tax$Genome, check.names = FALSE)
  for (i in seq_along(ftc)) df[[paste0("lev", i - 1)]] = tax[[ ftc[i] ]]
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  df %>% rownames_to_column("contig") %>% write_csv(gzfile(out_path))
  out_path
}

# persist + return a Newick taxonomy tree (tips = genus == vOTU_DF lev0) for trac.
# Built directly as a phylo edge matrix (read.tree crashes on many long labels).
build_vc3_tree = function(fa_path, out_nwk) {
  tax = .vc3_tax(fa_path); RANKS = .VC3_RANKS
  keyl = list(); cum = rep("", nrow(tax))
  for (r in RANKS) { cum = ifelse(cum == "", tax[[r]], paste0(cum, tax[[r]])); keyl[[r]] = cum }
  keydf = as.data.frame(keyl, stringsAsFactors = FALSE)
  keep  = !duplicated(tax$genus); keydf = keydf[keep, , drop = FALSE]; labdf = tax[keep, RANKS, drop = FALSE]
  tip_key = keydf$genus; tip_lab = labdf$genus; ntip = length(tip_key)
  int_key = "__root__"; int_lab = "root"
  for (i in 1:(length(RANKS) - 1)) {
    u = !duplicated(keydf[[RANKS[i]]]); int_key = c(int_key, keydf[[RANKS[i]]][u]); int_lab = c(int_lab, labdf[[RANKS[i]]][u])
  }
  id = c(setNames(seq_len(ntip), tip_key), setNames(ntip + seq_along(int_key), int_key))
  edges = list(cbind(id[keydf$subfamily], id[tip_key]))
  for (i in 1:(length(RANKS) - 1)) {
    u = !duplicated(keydf[[RANKS[i]]]); ck = keydf[[RANKS[i]]][u]
    pk = if (i == 1) rep("__root__", length(ck)) else keydf[[RANKS[i-1]]][u]
    edges[[i + 1]] = cbind(id[pk], id[ck])
  }
  edge = do.call(rbind, edges)
  tree = structure(list(edge = matrix(as.integer(edge), ncol = 2), tip.label = tip_lab,
                        Nnode = length(int_key), node.label = int_lab, edge.length = rep(1, nrow(edge))),
                   class = "phylo")
  tree = reorder(tree)
  dir.create(dirname(out_nwk), recursive = TRUE, showWarnings = FALSE)
  ape::write.tree(tree, out_nwk)
  out_nwk
}

#' One-call loader: hierarchy + raw abundance + already-cleaned metadata ->
#' filtered, labeled abundance matrix at the requested level, ready for
#' log_contrast_analysis_1() / Trac_analysis_1().
#'
#' @param votu_hierarchy_path path to vOTU_DF_treshold_*.csv.gz
#' @param raw_abundance_path  path to raw contig x sample (or sample x contig)
#'                            abundance matrix (.csv/.tsv, optionally .gz)
#' @param clean_metadata      data.frame(sample_id, label) -- already resolved
#'                            to the exact case/control definition for this
#'                            study (see get_clean_metadata_crc / _ibd below).
#'                            No exclusion/merging logic belongs here -- that's
#'                            a study-specific decision, made once, upstream.
#' @param positive_labels     label value(s) treated as the disease class (y = 1)
#' @param negative_labels     label value(s) treated as the control class (y = 0)
#' @param min_samples         drop vOTUs present (non-zero) in fewer samples than this
#' @param level               which hierarchy level's abundance to return (default "lev0")
#' @param newick_path         path to vOTU_Tree_treshold_*.nwk; NULL if not needed
#'                            (log-contrast doesn't use the tree, trac does)
#' @return list(X, y, tree, level, n_samples, n_votus)
load_votu_prediction_data = function(votu_hierarchy_path, raw_abundance_path, clean_metadata,
                                      positive_labels, negative_labels,
                                      min_samples = 4, level = "lev0", newick_path = NULL,
                                      min_prevalence = 0.05) {

  votu_df = read_csv(votu_hierarchy_path, show_col_types = FALSE) %>%
    column_to_rownames(var = colnames(.)[1])

  raw_abundance = if (grepl("\\.tsv", raw_abundance_path)) {
    read_tsv(raw_abundance_path, show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])
  } else {
    read_csv(raw_abundance_path, show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])
  }

  clean_metadata = clean_metadata %>% filter(label %in% c(positive_labels, negative_labels))

  votu_abundance_by_level = aggregate_votu_abundance(votu_df, raw_abundance)
  if (!level %in% names(votu_abundance_by_level)) {
    stop(sprintf("Level '%s' not found in vOTU hierarchy (available: %s)",
                 level, paste(names(votu_abundance_by_level), collapse = ", ")))
  }
  abundance = votu_abundance_by_level[[level]]

  common_samples = intersect(rownames(abundance), clean_metadata$sample_id)
  if (length(common_samples) == 0) {
    stop("No overlap between abundance-matrix sample IDs and metadata sample_id column -- check the join key.")
  }
  abundance = abundance[common_samples, , drop = FALSE]
  clean_metadata = clean_metadata[match(common_samples, clean_metadata$sample_id), ]

  y = ifelse(clean_metadata$label %in% positive_labels, 1, 0)
  names(y) = clean_metadata$sample_id
  label = clean_metadata$label
  names(label) = clean_metadata$sample_id

  # Feature filter: keep vOTUs present (non-zero) in at least `min_samples`
  # samples. When `min_prevalence` is set (default 5%), the threshold is
  # DERIVED from the study's own sample count -- round(prevalence * n_samples)
  # -- so it self-scales and is identical across cohorts (IBD n=113 -> 6,
  # CRC n=57 -> 3), instead of a hard-coded, cohort-inconsistent count.
  if (!is.null(min_prevalence)) min_samples = round(min_prevalence * nrow(abundance))
  # Report the threshold ACTUALLY applied. Callers used to pass a min_samples
  # constant that the line above silently overrides, and then print their own
  # constant -- so the log read "5" while the filter was 6.
  message(sprintf("  [filter] keep vOTUs present in >= %d of %d samples%s",
                  min_samples, nrow(abundance),
                  if (!is.null(min_prevalence))
                    sprintf(" (%g%% prevalence rule)", 100 * min_prevalence) else ""))
  keep_votus = colSums(abundance > 0) >= min_samples
  abundance = abundance[, keep_votus, drop = FALSE]

  tree = NULL
  if (!is.null(newick_path)) {
    tree = build_votu_tree(newick_path, keep_tips = colnames(abundance))
  }

  # Both `y` (numeric 0/1, for general use) and `label` (the raw string, e.g.
  # "Healthy"/"Cancer") are returned: log_contrast_analysis_1()/Trac_analysis_1()
  # specifically require the raw string in a column named "disease", with
  # "Healthy" as the exact negative-class marker -- see their definitions in
  # utils_r_trac_log_contrast.R. Use `label`, not `y`, when building the data
  # frame passed to those functions.
  list(X = as.matrix(abundance), y = y, label = label, tree = tree, level = level,
       n_samples = nrow(abundance), n_votus = ncol(abundance))
}

# ---------------------------------------------------------------------------
# Study-specific metadata cleaning
#
# Each function encodes ONE explicit, documented case/control decision for
# that study. Every method's script for a given study (VirNest, VirNest-MG,
# vConTACT2 x log-contrast, trac) calls the SAME function here, so the
# case/control definition can never silently drift between scripts.
# ---------------------------------------------------------------------------

#' CRC case/control definition.
#' Decision (confirmed 2026-07-27): "Negative" (11 samples) is excluded
#' entirely, not merged into "Healthy" -- the legacy code had a commented-out
#' Negative->Healthy relabel that was never actually applied. Adenoma is also
#' excluded, matching the paper's binary CRC-vs-healthy classification.
get_clean_metadata_crc = function(metadata_path) {
  meta = readxl::read_excel(metadata_path)
  meta %>%
    transmute(sample_id = as.character(SampleID), label = as.character(Disease)) %>%
    filter(label %in% c("Healthy", "Cancer"))
}

#' IBD case/control definition.
#' Decision (confirmed 2026-07-27): "Household_control" is merged into
#' "Healthy" (both are non-IBD controls). The raw metadata is longitudinal
#' (multiple samples per patient), so one representative timepoint per
#' patient is kept -- matching the original paper's own dedup logic
#' (prepare_data_IBD in Plot_virnest_paper_functions.R, verified 2026-08-02):
#' loop over na.omit(unique(SubjectNo)) (i.e. DROP rows with no linked
#' SubjectNo entirely -- there's no way to confirm they aren't a repeat
#' measurement from a patient already in the cohort) and keep the run with
#' the highest Reads (sequencing depth) per subject. The previous
#' arrange(SubjectNo) %>% distinct(...) here relied on distinct() silently
#' collapsing all NA-SubjectNo rows into one arbitrary leftover row instead
#' of dropping them -- it happened to land on the same ~113-sample cohort
#' only because that leftover row's sample_id doesn't survive the later
#' intersection against the abundance matrix, and because zero real
#' SubjectNo values are actually duplicated in this dataset (so "first row"
#' and "max-Reads row" coincide). Made explicit here rather than relying on
#' either of those coincidences.
get_clean_metadata_ibd = function(metadata_path) {
  meta = read_csv(metadata_path, show_col_types = FALSE)
  meta %>%
    mutate(label = ifelse(Disease_Type %in% c("Healthy", "Household_control"),
                           "Healthy", Disease_Type)) %>%
    filter(label %in% c("Healthy", "Crohn's_disease", "Ulcerative_colitis")) %>%
    filter(!is.na(SubjectNo)) %>%
    group_by(SubjectNo) %>%
    slice_max(Reads, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(sample_id = as.character(Run), label)
}
