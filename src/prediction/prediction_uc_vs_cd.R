# prediction_uc_vs_cd.R
#
# Ulcerative colitis vs Crohn's disease classification (both disease;
# Healthy excluded), reproducing the paper's UC_CD_ROC analysis. Same
# machinery as the disease-vs-Healthy prediction scripts (SLC via
# log_contrast_analysis_1_cv, trac via Trac_analysis_1_cv), but:
#   - metadata filtered to UC + CD only (Healthy dropped)
#   - negative_marker = "Ulcerative_colitis" so the CV functions treat UC as
#     the negative class (their default "Healthy" marker doesn't apply here --
#     neither class is Healthy, so without this both would map to y=+1).
#
# Runs all method x model combinations that have them: SLC for all three
# vOTU methods, trac additionally for VirNest / VirNest-MG (vConTACT2 has no
# nested tree). Outputs alongside the standard prediction .rds with an
# "_uc_cd" study suffix.

source("utils_load_vOTU_data.R")
source("utils_r_trac_log_contrast.R")

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PAPER_CODE = ROOT

NEG = "Ulcerative_colitis"   # negative class
POS = "Crohn's_disease"      # positive class
# Feature filter = the loader's 5% prevalence rule, derived from this
# comparison's own sample count. A min_samples constant would be overridden.
OUT_DIR = file.path(PAPER_CODE, "data/downstream/ibd/prediction")

metadata_path = file.path(PAPER_CODE, "data/input/ibd/metadata.csv")
raw_abundance = file.path(PAPER_CODE, "data/input/ibd/abundance_contigs.tsv.gz")

# vOTU (VirNest/VirNest-MG) methods carry a hierarchy + newick tree (trac-able);
# vConTACT2 is SLC-only (no nested tree).
methods = list(
  list(key = "virnest",   dir = "VirNest",   thr = "0.8", trac = TRUE),
  list(key = "virnestmg", dir = "VirNestMG", thr = "0.1", trac = TRUE),
  list(key = "vcontact2", dir = NA,          thr = NA,    trac = FALSE)
)

load_data = function(m) {
  clean_metadata = get_clean_metadata_ibd(metadata_path)
  if (m$key == "vcontact2") {
    return(load_vcontact2_prediction_data(
      overview_path = file.path(PAPER_CODE, "data/input/ibd/vcontact2_network/genome_by_genome_overview.csv"),
      raw_abundance_path = raw_abundance, clean_metadata = clean_metadata,
      positive_labels = POS, negative_labels = NEG))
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

for (m in methods) {
  message(sprintf("[uc_vs_cd] %s: loading...", m$key))
  data = load_data(m)
  message(sprintf("[uc_vs_cd] %s: %d samples, %d features", m$key, data$n_samples, data$n_votus))

  df = as.data.frame(data$X)
  df$disease = data$label

  # SLC (log-contrast) -- all methods
  slc = log_contrast_analysis_1_cv(df, negative_marker = NEG)
  slc_path = file.path(OUT_DIR, sprintf("log_contrast_%s_ibd_uc_cd.rds", m$key))
  saveRDS(slc, slc_path)
  message(sprintf("[uc_vs_cd] %s SLC: AUC=%.3f, saved -> %s",
                   m$key, mean(slc$Out_lambda$AUC_result), slc_path))

  # trac -- VirNest / VirNest-MG only
  if (m$trac) {
    tr = Trac_analysis_1_cv(df, data$tree, negative_marker = NEG)
    tr_path = file.path(OUT_DIR, sprintf("trac_%s_ibd_uc_cd.rds", m$key))
    saveRDS(tr, tr_path)
    message(sprintf("[uc_vs_cd] %s trac: AUC=%.3f, saved -> %s",
                     m$key, mean(tr$Out_lambda$AUC_result), tr_path))
  }
}
message("[uc_vs_cd] ALL DONE")
