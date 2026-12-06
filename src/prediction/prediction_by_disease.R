# prediction_by_disease.R
#
# Per-disease-vs-control classification for the manuscript UC_CD_ROC figure
# (fig:CR_UC_VCs_res): "CD classification" = Crohn's disease vs Healthy, and
# "UC classification" = Ulcerative colitis vs Healthy -- each disease against the
# healthy controls (NOT UC-vs-CD; that's prediction_uc_vs_cd.R). Same machinery
# as the standard disease-vs-Healthy prediction (SLC via log_contrast_analysis_1_cv,
# trac via Trac_analysis_1_cv), so ROC_points (per-fold y/yhat) are captured for
# the averaged ROC curves. SLC for all three vOTU methods; trac additionally for
# VirNest / VirNest-MG (vConTACT2 has no nested tree).
#
# Output: {log_contrast,trac}_<method>_ibd_<disease>.rds, disease in {cd, uc}.

source("utils_load_vOTU_data.R")
source("utils_r_trac_log_contrast.R")

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PAPER_CODE = ROOT
NEG = "Healthy"
# Feature filter = the loader's 5% prevalence rule, derived per comparison
# from that comparison's own sample count (CD vs healthy n=77 -> >=4,
# UC vs healthy n=86 -> >=4). A min_samples constant would be overridden.
OUT_DIR = file.path(PAPER_CODE, "data/downstream/ibd/prediction")
metadata_path = file.path(PAPER_CODE, "data/input/ibd/metadata.csv")
raw_abundance = file.path(PAPER_CODE, "data/input/ibd/abundance_contigs.tsv.gz")

diseases = list(cd = "Crohn's_disease", uc = "Ulcerative_colitis")
methods = list(
  list(key = "virnest",   dir = "VirNest",   thr = "0.8", trac = TRUE),
  list(key = "virnestmg", dir = "VirNestMG", thr = "0.1", trac = TRUE),
  list(key = "vcontact2", dir = NA,          thr = NA,    trac = FALSE),
  # vConTACT3 predicts ranks, so it has a tree and is trac-able. It was absent from
  # this comparison while present in the combined healthy-vs-IBD one, which left the
  # subtype analysis reporting three methods against the main text's four.
  list(key = "vcontact3", dir = NA,          thr = NA,    trac = TRUE)
)

# vConTACT3's vOTU_DF and taxonomy tree are built once by
# run_vcontact3_prediction_ibd.R from final_assignments.csv; this reads them rather
# than rebuilding, so both analyses score the identical vOTU definition.
VC3_DIR = file.path(PAPER_CODE, "data/votus/ibd/vcontact3")

load_data = function(m, POS) {
  clean_metadata = get_clean_metadata_ibd(metadata_path)
  if (m$key == "vcontact2") {
    return(load_vcontact2_prediction_data(
      overview_path = file.path(PAPER_CODE, "data/input/ibd/vcontact2_network/genome_by_genome_overview.csv"),
      raw_abundance_path = raw_abundance, clean_metadata = clean_metadata,
      positive_labels = POS, negative_labels = NEG))
  }
  if (m$key == "vcontact3") {
    votu_df = file.path(VC3_DIR, "vOTU_DF_vcontact3_ibd.csv.gz")
    tree    = file.path(VC3_DIR, "vOTU_Tree_vcontact3_ibd.nwk")
    for (p in c(votu_df, tree))
      if (!file.exists(p)) stop("missing vConTACT3 input: ", p,
                                "\n  run src/prediction/run_vcontact3_prediction_ibd.R first")
    return(load_votu_prediction_data(
      votu_hierarchy_path = votu_df, raw_abundance_path = raw_abundance,
      clean_metadata = clean_metadata, positive_labels = POS, negative_labels = NEG,
      level = "lev0", newick_path = tree))
  }
  hierarchy_path = file.path(PAPER_CODE, sprintf(
    "data/votus/ibd/vcontact2_pronet_reuse_full/%s/vOTU/hierarchy/vOTU_DF_treshold_%s.csv.gz", m$dir, m$thr))
  newick_path = file.path(PAPER_CODE, sprintf(
    "data/votus/ibd/vcontact2_pronet_reuse_full/%s/vOTU/virus_tree/vOTU_Tree_treshold_%s.nwk", m$dir, m$thr))
  load_votu_prediction_data(
    votu_hierarchy_path = hierarchy_path, raw_abundance_path = raw_abundance,
    clean_metadata = clean_metadata, positive_labels = POS, negative_labels = NEG,
    level = "lev0",
    newick_path = if (m$trac) newick_path else NULL)
}

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

for (dz in names(diseases)) {
  POS = diseases[[dz]]
  for (m in methods) {
    message(sprintf("[%s] %s: loading...", dz, m$key))
    data = load_data(m, POS)
    df = as.data.frame(data$X); df$disease = data$label
    slc = log_contrast_analysis_1_cv(df, negative_marker = NEG)   # NEG=Healthy is the default
    saveRDS(slc, file.path(OUT_DIR, sprintf("log_contrast_%s_ibd_%s.rds", m$key, dz)))
    message(sprintf("[%s] %s SLC: AUC=%.3f", dz, m$key, mean(slc$Out_lambda$AUC_result, na.rm = TRUE)))
    if (m$trac) {
      tr = Trac_analysis_1_cv(df, data$tree, negative_marker = NEG)
      saveRDS(tr, file.path(OUT_DIR, sprintf("trac_%s_ibd_%s.rds", m$key, dz)))
      message(sprintf("[%s] %s trac: AUC=%.3f", dz, m$key, mean(tr$Out_lambda$AUC_result, na.rm = TRUE)))
    }
  }
}
message("[by_disease] ALL DONE")
