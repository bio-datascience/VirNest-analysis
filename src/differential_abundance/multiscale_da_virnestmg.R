# multiscale_da_virnestmg.R
#
# Multi-scale differential abundance sweep, VirNest-MG, CRC only. Identical
# analysis to multiscale_da_virnest.R -- only the vOTU-estimation method
# differs (multigraph hierarchy, threshold 0.1). See that file's header for
# the full rationale (reproduces Figure CRC_DA panel (d); a SEPARATE
# analysis from the "1 vOTU by all three methods" claim in panels a-c).
#
# Preprocessing: ../prediction/utils_load_vOTU_data.R. Statistics:
# utils_differential_abundance.R (run_da_all_methods_min_padj).

source("../prediction/utils_load_vOTU_data.R")
source("utils_differential_abundance.R")

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PAPER_CODE = ROOT

studies = list(
  crc = list(
    study_name = "crc",
    votu_hierarchy = file.path(PAPER_CODE, "data/votus/crc/vcontact2_pronet_reuse_full/VirNestMG/vOTU/hierarchy/vOTU_DF_treshold_0.1.csv.gz"),
    raw_abundance  = file.path(PAPER_CODE, "data/input/crc/abundance_contigs.tsv"),
    metadata_path  = file.path(PAPER_CODE, "data/input/crc/metadata.xlsx"),
    get_metadata   = get_clean_metadata_crc,
    positive_labels = "Cancer",
    negative_labels = "Healthy",
    min_samples    = 4,
    output_dir     = file.path(PAPER_CODE, "data/downstream/crc/differential_abundance")
  ),
  ibd = list(
    study_name = "ibd",
    votu_hierarchy = file.path(PAPER_CODE, "data/votus/ibd/vcontact2_pronet_reuse_full/VirNestMG/vOTU/hierarchy/vOTU_DF_treshold_0.1.csv.gz"),
    raw_abundance  = file.path(PAPER_CODE, "data/input/ibd/abundance_contigs.tsv.gz"),
    metadata_path  = file.path(PAPER_CODE, "data/input/ibd/metadata.csv"),
    get_metadata   = get_clean_metadata_ibd,
    positive_labels = c("Crohn's_disease", "Ulcerative_colitis"),
    negative_labels = "Healthy",
    min_samples    = 5,
    output_dir     = file.path(PAPER_CODE, "data/downstream/ibd/differential_abundance")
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

run_multiscale_da_for_study = function(cfg) {
  study = cfg$study_name
  clean_metadata = cfg$get_metadata(cfg$metadata_path)
  levels_to_run = list_hierarchy_levels(cfg$votu_hierarchy)

  message(sprintf("[multiscale-%s] %s: %d levels (%s)",
                   METHOD_LABEL, study, length(levels_to_run), paste(levels_to_run, collapse = ", ")))

  per_level_features = list()
  level_summary = data.frame(level = character(0), min_padj = numeric(0), n_votus = integer(0))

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

    message(sprintf("[multiscale-%s] %s %s: %d samples, %d vOTUs",
                     METHOD_LABEL, study, lev, data$n_samples, data$n_votus))

    per_feature = tryCatch(
      run_da_all_methods_min_padj(data$X, data$y),
      error = function(e) {
        message(sprintf("[multiscale-%s] %s %s: SKIPPED (%s)", METHOD_LABEL, study, lev, conditionMessage(e)))
        NULL
      }
    )
    if (is.null(per_feature)) next

    per_level_features[[lev]] = per_feature
    level_summary = rbind(level_summary, data.frame(
      level    = lev,
      min_padj = suppressWarnings(min(per_feature$min_padj, na.rm = TRUE)),
      n_votus  = data$n_votus
    ))
  }

  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
  out_path = file.path(cfg$output_dir, sprintf("multiscale_da_%s_%s.rds", tolower(METHOD_LABEL), study))
  saveRDS(list(per_level = per_level_features, summary = level_summary), out_path)
  message(sprintf("[multiscale-%s] %s: saved -> %s", METHOD_LABEL, study, out_path))
  print(level_summary)

  list(per_level = per_level_features, summary = level_summary)
}

# Not executed automatically -- run interactively or via:
#   Rscript multiscale_da_virnestmg.R
if (sys.nframe() == 0) {
  results = lapply(names(studies), function(s) run_multiscale_da_for_study(studies[[s]]))
  names(results) = names(studies)
}
