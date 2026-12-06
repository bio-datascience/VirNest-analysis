# log_contrast_vcontact3_by_level.R
#
# Sparse log-contrast (SLC) prediction on the vConTACT3 vOTUs, repeated at every
# level of vConTACT3's own rank ladder -- the comparator counterpart of
# log_contrast_virnest_by_level.R and log_contrast_virnestmg_by_level.R.
#
# WHY THIS EXISTS. The multi-scale figure previously showed only VirNest and
# VirNest-MG, so it demonstrated that aggregating along a VirNest hierarchy helps
# without establishing that the hierarchy has to be VirNest's. vConTACT3 emits a
# FIXED taxonomic ladder (lev0 = genus up through lev7 = realm, written by
# build_vc3_votu_df() from the reversed .VC3_RANKS) in exactly the lev0..levN
# shape these scripts consume. Sweeping it alongside turns the figure into the
# comparison that matters: a data-driven multi-scale hierarchy against a fixed
# rank ladder, under the identical model, filter and splits.
#
# FILTERING IS APPLIED AFTER AGGREGATION, at each level, as in the VirNest
# scripts -- rescuing vOTUs too sparse to survive on their own is the point of
# aggregating, so filtering first would remove the effect being measured.
# load_votu_prediction_data() carries min_prevalence = 0.05 by default, so the
# 5% rule governs and the min_samples constants below are the documented
# fallback only (IBD 6, CRC 3).
#
# Preprocessing: utils_load_vOTU_data.R. Statistics: utils_r_trac_log_contrast.R
# (log_contrast_analysis_1_cv -- selects lambda by inner CV on the training fold,
# then reports test AUC at that single pre-committed lambda).

source("utils_load_vOTU_data.R")
source("utils_r_trac_log_contrast.R")

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PAPER_CODE = ROOT

studies = list(
  crc = list(
    votu_hierarchy = file.path(PAPER_CODE, "data/votus/crc/vcontact3/vOTU_DF_vcontact3_crc.csv.gz"),
    raw_abundance  = file.path(PAPER_CODE, "data/input/crc/abundance_contigs.tsv"),
    metadata_path  = file.path(PAPER_CODE, "data/input/crc/metadata.xlsx"),
    get_metadata   = get_clean_metadata_crc,
    positive_labels = "Cancer",
    negative_labels = "Healthy",
    min_samples    = 4,
    output_dir     = file.path(PAPER_CODE, "data/downstream/crc/prediction")
  ),
  ibd = list(
    votu_hierarchy = file.path(PAPER_CODE, "data/votus/ibd/vcontact3/vOTU_DF_vcontact3_ibd.csv.gz"),
    raw_abundance  = file.path(PAPER_CODE, "data/input/ibd/abundance_contigs.tsv.gz"),
    metadata_path  = file.path(PAPER_CODE, "data/input/ibd/metadata.csv"),
    get_metadata   = get_clean_metadata_ibd,
    positive_labels = c("Crohn's_disease", "Ulcerative_colitis"),
    negative_labels = "Healthy",
    min_samples    = 5,
    output_dir     = file.path(PAPER_CODE, "data/downstream/ibd/prediction")
  )
)

METHOD_LABEL = "vConTACT3"

#' All real hierarchy levels in the vOTU table, finest to coarsest.
#'
#' NO LEVEL IS DROPPED, matching the VirNest / VirNest-MG sibling scripts, which
#' select levels the same way and never dropped one. This function used to end
#' in `head(levs, -1)`, justified by the claim that vConTACT3's realm rank
#' "collapses nearly every contig into one feature -- the same degenerate
#' endpoint lev_root is for VirNest". Measured, that is false: among the
#' retained vOTUs lev7 holds THREE realms (IBD: Duplodnaviria 78,
#' Monodnaviria 42, default 10). The ^lev[0-9]+$ pattern below already excludes
#' lev_root where it exists, and vConTACT3's table has none at all -- so the
#' drop silently removed the realm point from its multi-scale curve and made the
#' comparator inconsistent with the methods it is compared against.
list_hierarchy_levels = function(votu_hierarchy_path) {
  header = read.csv(votu_hierarchy_path, nrows = 1)
  levs = grep("^lev[0-9]+$", colnames(header), value = TRUE)
  levs = levs[order(as.integer(sub("^lev", "", levs)))]
  levs
}

run_log_contrast_by_level_for_study = function(study_name, cfg) {
  clean_metadata = cfg$get_metadata(cfg$metadata_path)
  levels_to_run = list_hierarchy_levels(cfg$votu_hierarchy)

  message(sprintf("[%s-by-level] %s: %d levels (%s)",
                  METHOD_LABEL, study_name, length(levels_to_run),
                  paste(levels_to_run, collapse = ", ")))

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

    message(sprintf("[%s-by-level] %s %s: %d samples, %d vOTUs",
                    METHOD_LABEL, study_name, lev, data$n_samples, data$n_votus))

    # A level with fewer than three surviving features cannot support a
    # log-contrast fit -- the zero-sum constraint needs room to move. Skip rather
    # than fail, matching trac_by_level.R's behaviour at the coarse end.
    if (data$n_votus < 3) {
      message(sprintf("[%s-by-level] %s %s: <3 vOTUs, skip", METHOD_LABEL, study_name, lev))
      next
    }

    df = as.data.frame(data$X)
    df$disease = data$label   # log_contrast_analysis_1_cv() requires the raw string label

    results_by_level[[lev]] = log_contrast_analysis_1_cv(df)
  }

  dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)
  out_path = file.path(cfg$output_dir,
                       paste0("log_contrast_vcontact3_by_level_", study_name, ".rds"))
  saveRDS(results_by_level, out_path)
  message(sprintf("[%s-by-level] %s: saved -> %s", METHOD_LABEL, study_name, out_path))

  results_by_level
}

if (sys.nframe() == 0) {
  results = lapply(names(studies), function(s) run_log_contrast_by_level_for_study(s, studies[[s]]))
  names(results) = names(studies)
}
