# multiscale_da_vcontact3.R
#
# Multi-scale differential abundance sweep for vConTACT3, the comparator
# counterpart to multiscale_da_virnest.R / multiscale_da_virnestmg.R.
#
# WHY THIS EXISTS. The multi-scale DA question is whether aggregating along an
# estimated hierarchy recovers signal the finest partition misses. Asking it of
# VirNest alone cannot answer it: any level-wise change could be a property of
# aggregation itself rather than of the hierarchy VirNest infers. vConTACT3 is
# the only comparator with a ladder to aggregate along -- vConTACT2 returns one
# flat partition -- so it is the control that makes the comparison interpretable.
#
# THE LADDER IS NOT THE SAME KIND OF OBJECT, and that has to be read into any
# comparison. VirNest's levels are inferred by the nested SBM and have no a
# priori meaning; vConTACT3's are the ICTV ranks, so lev0 = genus and lev7 =
# realm (utils_load_vOTU_data.R builds the vOTU_DF in that order). vConTACT3
# therefore has 8 fixed levels whatever the data, while VirNest's depth varies.
# Level k of one is not level k of the other.
#
# Everything else is held identical to the VirNest scripts: the same loader and
# prevalence filter, the same three methods and settings via
# run_da_all_methods_min_padj (DESeq2 sfType="poscounts", LinDA
# pseudocount=0.25/alpha=0.05, Wilcoxon-CLR defaults), the same per-level
# minimum adjusted p-value across methods, and the same output shape.

source("../prediction/utils_load_vOTU_data.R")
source("utils_differential_abundance.R")

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PAPER_CODE = ROOT

studies = list(
  crc = list(
    study_name = "crc",
    votu_hierarchy = file.path(PAPER_CODE, "data/votus/crc/vcontact3/vOTU_DF_vcontact3_crc.csv.gz"),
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
    votu_hierarchy = file.path(PAPER_CODE, "data/votus/ibd/vcontact3/vOTU_DF_vcontact3_ibd.csv.gz"),
    raw_abundance  = file.path(PAPER_CODE, "data/input/ibd/abundance_contigs.tsv.gz"),
    metadata_path  = file.path(PAPER_CODE, "data/input/ibd/metadata.csv"),
    get_metadata   = get_clean_metadata_ibd,
    positive_labels = c("Crohn's_disease", "Ulcerative_colitis"),
    negative_labels = "Healthy",
    min_samples    = 5,
    output_dir     = file.path(PAPER_CODE, "data/downstream/ibd/differential_abundance")
  )
)

METHOD_LABEL = "vConTACT3"

# ICTV rank behind each lev index, for the printed summary only. The stored
# output keeps the levN keys so it stacks with the VirNest results.
VC3_LEVEL_RANK = c(lev0 = "genus", lev1 = "subfamily", lev2 = "family",
                   lev3 = "order", lev4 = "class", lev5 = "phylum",
                   lev6 = "kingdom", lev7 = "realm")

#' All real hierarchy levels present in the vOTU_DF, finest to coarsest.
#' Same rule as the VirNest scripts: lev_root is excluded by the pattern,
#' since it collapses every vOTU into one degenerate feature.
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
  level_summary = data.frame(level = character(0), rank = character(0),
                             min_padj = numeric(0), n_votus = integer(0))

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

    message(sprintf("[multiscale-%s] %s %s (%s): %d samples, %d vOTUs",
                    METHOD_LABEL, study, lev, VC3_LEVEL_RANK[[lev]],
                    data$n_samples, data$n_votus))

    # A coarse rank can collapse to a single feature, which every DA method
    # rejects. Report and continue rather than aborting the sweep.
    per_feature = tryCatch(
      run_da_all_methods_min_padj(data$X, data$y),
      error = function(e) {
        message(sprintf("[multiscale-%s] %s %s: SKIPPED (%s)",
                        METHOD_LABEL, study, lev, conditionMessage(e)))
        NULL
      }
    )
    if (is.null(per_feature)) next

    per_level_features[[lev]] = per_feature
    level_summary = rbind(level_summary, data.frame(
      level    = lev,
      rank     = VC3_LEVEL_RANK[[lev]],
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
#   Rscript multiscale_da_vcontact3.R
if (sys.nframe() == 0) {
  results = lapply(names(studies), function(s) run_multiscale_da_for_study(studies[[s]]))
  names(results) = names(studies)
}
