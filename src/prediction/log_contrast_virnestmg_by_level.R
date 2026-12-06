# log_contrast_virnestmg_by_level.R
#
# Sparse log-contrast (SLC) prediction, VirNest-MG (multigraph, threshold
# 0.1), repeated at EVERY real hierarchy level (lev0 = finest vOTUs, through
# the coarsest non-degenerate level) instead of just lev0 -- reproduces the
# paper's AUC-vs-aggregation-level (VN-Rank) sweep. Identical analysis to
# log_contrast_virnest_by_level.R -- only the vOTU-estimation method differs.
# lev_root is excluded: it collapses every vOTU into a single feature, a
# degenerate, uninformative aggregation-curve endpoint (confirmed with the
# user, 2026-07-28).
#
# No trac_*_by_level.R counterpart: trac already performs its own
# data-driven aggregation over the full finest-level tree in one shot, so
# running it again on top of each pre-aggregated level would double-aggregate.
#
# Preprocessing: utils_load_vOTU_data.R. Statistics: utils_r_trac_log_contrast.R
# (log_contrast_analysis_1_cv -- selects lambda via inner CV on the training
# fold, then reports test AUC at that single pre-committed lambda).

source("utils_load_vOTU_data.R")
source("utils_r_trac_log_contrast.R")

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PAPER_CODE = ROOT

studies = list(
  crc = list(
    votu_hierarchy = file.path(PAPER_CODE, "data/votus/crc/vcontact2_pronet_reuse_full/VirNestMG/vOTU/hierarchy/vOTU_DF_treshold_0.1.csv.gz"),
    raw_abundance  = file.path(PAPER_CODE, "data/input/crc/abundance_contigs.tsv"),
    metadata_path  = file.path(PAPER_CODE, "data/input/crc/metadata.xlsx"),
    get_metadata   = get_clean_metadata_crc,
    positive_labels = "Cancer",
    negative_labels = "Healthy",
    min_samples    = 4,
    output_dir     = file.path(PAPER_CODE, "data/downstream/crc/prediction")
  ),
  ibd = list(
    votu_hierarchy = file.path(PAPER_CODE, "data/votus/ibd/vcontact2_pronet_reuse_full/VirNestMG/vOTU/hierarchy/vOTU_DF_treshold_0.1.csv.gz"),
    raw_abundance  = file.path(PAPER_CODE, "data/input/ibd/abundance_contigs.tsv.gz"),
    metadata_path  = file.path(PAPER_CODE, "data/input/ibd/metadata.csv"),
    get_metadata   = get_clean_metadata_ibd,
    positive_labels = c("Crohn's_disease", "Ulcerative_colitis"),
    negative_labels = "Healthy",
    min_samples    = 5,
    output_dir     = file.path(PAPER_CODE, "data/downstream/ibd/prediction")
  )
)

METHOD_LABEL = "VirNestMG"

#' All real hierarchy levels present in a vOTU_DF_treshold_*.csv.gz file,
#' finest to coarsest, excluding lev_root.
list_hierarchy_levels = function(votu_hierarchy_path) {
  header = read.csv(votu_hierarchy_path, nrows = 1)
  levs = grep("^lev[0-9]+$", colnames(header), value = TRUE)
  levs[order(as.integer(sub("^lev", "", levs)))]
}

run_log_contrast_by_level_for_study = function(study_name, cfg) {
  clean_metadata = cfg$get_metadata(cfg$metadata_path)
  levels_to_run = list_hierarchy_levels(cfg$votu_hierarchy)

  message(sprintf("[%s-by-level] %s: %d levels (%s)",
                   METHOD_LABEL, study_name, length(levels_to_run), paste(levels_to_run, collapse = ", ")))

  results_by_level = list()
  for (lev in levels_to_run) {
    data = load_votu_prediction_data(
      votu_hierarchy_path = cfg$votu_hierarchy,
      raw_abundance_path  = cfg$raw_abundance,
      clean_metadata      = clean_metadata,
      positive_labels     = cfg$positive_labels,
      negative_labels     = cfg$negative_labels,
      min_samples         = cfg$min_samples,
      level               = lev
    )

    message(sprintf("[%s-by-level] %s %s: %d samples, %d vOTUs (>=%d-sample filter)",
                     METHOD_LABEL, study_name, lev, data$n_samples, data$n_votus, cfg$min_samples))

    df = as.data.frame(data$X)
    df$disease = data$label   # log_contrast_analysis_1_cv() requires the raw string label

    results_by_level[[lev]] = log_contrast_analysis_1_cv(df)
  }

  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
  out_path = file.path(cfg$output_dir, paste0("log_contrast_", tolower(METHOD_LABEL), "_by_level_", study_name, ".rds"))
  saveRDS(results_by_level, out_path)
  message(sprintf("[%s-by-level] %s: saved -> %s", METHOD_LABEL, study_name, out_path))

  results_by_level
}

# Not executed automatically -- run interactively or via:
#   Rscript log_contrast_virnestmg_by_level.R
if (sys.nframe() == 0) {
  results = lapply(names(studies), function(s) run_log_contrast_by_level_for_study(s, studies[[s]]))
  names(results) = names(studies)
}
