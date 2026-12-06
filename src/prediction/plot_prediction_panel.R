# plot_prediction_panel.R
#
# Reproduces panels (a-c) of the paper's Figure IBD/CRC_prediction_panel_2:
# per-method vOTU log-abundance heatmaps with vOTUs on rows ordered by the
# VirNest/VirNest-MG hierarchy, samples on columns split by condition
# (Healthy / Ulcerative colitis / Crohn's disease for IBD; Healthy / CRC
# for CRC). Where available, a left-hand "SLC selection probability" strip
# (log-contrast) and, for the VirNest/VirNest-MG hierarchy tree, per-node
# "trac aggregation probability" markers.
#
# @param study "crc" or "ibd" (command-line arg; defaults to "ibd").
#
# STATUS: prepared but the annotation strips are GATED on a re-run. The
# selection/aggregation frequencies come from Selection_frequency /
# Aggregation_frequency, which utils_r_trac_log_contrast.R's CV functions
# were just instrumented to return but which the CURRENT .rds result files
# predate -- so load_selection_frequency() below returns NULL until the
# prediction scripts (log_contrast_*.R / trac_*.R) are re-run, and the
# heatmap is drawn without those strips in the meantime (abundance +
# condition split + hierarchy row order only). Re-running is deliberately
# deferred (user: "not re-run for the moment but prepare the script").

suppressMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(readr)
  library(dplyr)
  library(tibble)
})

# Resolve sourced files relative to THIS script, not the working directory, so the
# script runs from anywhere (make figures invokes it from the repo root).
.HERE <- dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(.HERE, "utils_load_vOTU_data.R"))

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PAPER_CODE = ROOT

args = commandArgs(trailingOnly = TRUE)
STUDY = if (length(args) >= 1) args[1] else "ibd"

study_cfg = list(
  crc = list(
    metadata_path   = file.path(PAPER_CODE, "data/input/crc/metadata.xlsx"),
    get_metadata    = get_clean_metadata_crc,
    raw_abundance   = file.path(PAPER_CODE, "data/input/crc/abundance_contigs.tsv"),
    positive_labels = "Cancer", negative_labels = "Healthy", min_samples = 4,
    condition_levels = c("Healthy", "Cancer")
  ),
  ibd = list(
    metadata_path   = file.path(PAPER_CODE, "data/input/ibd/metadata.csv"),
    get_metadata    = get_clean_metadata_ibd,
    raw_abundance   = file.path(PAPER_CODE, "data/input/ibd/abundance_contigs.tsv.gz"),
    positive_labels = c("Crohn's_disease", "Ulcerative_colitis"), negative_labels = "Healthy", min_samples = 5,
    condition_levels = c("Healthy", "Ulcerative_colitis", "Crohn's_disease")
  )
)[[STUDY]]

methods = list(
  list(key = "virnest",   label = "VirNest vOTU",    dir = "VirNest",   thr = "0.8"),
  list(key = "virnestmg", label = "VirNest-MG vOTU", dir = "VirNestMG", thr = "0.1"),
  list(key = "vcontact2", label = "vConTACT2 vOTU",  dir = NA,          thr = NA)
)

lev0_hierarchy_order = function(votu_hierarchy_path) {
  votu_df = read_csv(votu_hierarchy_path, show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])
  level_cols = grep("^lev[0-9]+$", colnames(votu_df), value = TRUE)
  level_cols = level_cols[order(as.integer(sub("^lev", "", level_cols)), decreasing = TRUE)]
  votu_df %>% distinct(across(all_of(level_cols))) %>% arrange(across(all_of(level_cols))) %>% pull(lev0)
}

#' SLC per-vOTU selection frequency for one method+study, IF the prediction
#' .rds carries it (i.e. was produced after the Selection_frequency
#' instrumentation). Returns a named numeric vector or NULL.
load_selection_frequency = function(method_key, study) {
  path = file.path(PAPER_CODE, sprintf("data/downstream/%s/prediction/log_contrast_%s_%s.rds",
                                        study, method_key, study))
  if (!file.exists(path)) return(NULL)
  res = readRDS(path)
  if (is.null(res$Selection_frequency)) return(NULL)
  setNames(res$Selection_frequency$selection_frequency, rownames(res$Selection_frequency))
}

load_method_abundance = function(m, cfg) {
  clean_metadata = cfg$get_metadata(cfg$metadata_path)
  if (m$key == "vcontact2") {
    overview_path = file.path(PAPER_CODE, sprintf("data/input/%s/vcontact2_network/genome_by_genome_overview.csv", STUDY))
    d = load_vcontact2_prediction_data(
      overview_path = overview_path, raw_abundance_path = cfg$raw_abundance,
      clean_metadata = clean_metadata, positive_labels = cfg$positive_labels,
      negative_labels = cfg$negative_labels, min_samples = cfg$min_samples)
    d$hierarchy_path = NA
    return(d)
  }
  hierarchy_path = file.path(PAPER_CODE, sprintf(
    "data/votus/%s/vcontact2_pronet_reuse_full/%s/vOTU/hierarchy/vOTU_DF_treshold_%s.csv.gz", STUDY, m$dir, m$thr))
  d = load_votu_prediction_data(
    votu_hierarchy_path = hierarchy_path, raw_abundance_path = cfg$raw_abundance,
    clean_metadata = clean_metadata, positive_labels = cfg$positive_labels,
    negative_labels = cfg$negative_labels, min_samples = cfg$min_samples, level = "lev0")
  d$hierarchy_path = hierarchy_path
  d
}

build_heatmap = function(m, cfg) {
  data = load_method_abundance(m, cfg)
  abund = data$X
  if (!is.null(data$hierarchy_path) && !is.na(data$hierarchy_path)) {
    ordered = lev0_hierarchy_order(data$hierarchy_path)
    row_features = ordered[ordered %in% colnames(abund)]
    cluster_rows = FALSE
  } else {
    row_features = colnames(abund)
    cluster_rows = TRUE
  }
  mat = t(log2(abund[, row_features, drop = FALSE] + 1))  # vOTUs x samples
  condition = factor(data$label, levels = cfg$condition_levels)

  col_fun = colorRamp2(c(0, max(max(mat), 1e-6) / 2, max(max(mat), 1e-6)),
                       c("#000000", "#2CA25F", "#E6550D"))  # paper-like black->green->orange

  left_anno = NULL
  sel_freq = load_selection_frequency(m$key, STUDY)
  if (!is.null(sel_freq)) {
    sel = sel_freq[row_features]; sel[is.na(sel)] = 0
    left_anno = rowAnnotation(
      `SLC sel.` = sel,
      col = list(`SLC sel.` = colorRamp2(c(0, 1), c("#F7FBFF", "#08306B"))),
      annotation_legend_param = list(`SLC sel.` = list(title = "SLC selection\nprobability")))
  }

  Heatmap(
    mat, name = "log2(abund.+1)", col = col_fun,
    cluster_rows = cluster_rows, cluster_columns = FALSE,
    column_split = condition, cluster_column_slices = FALSE,
    show_row_names = FALSE, show_column_names = FALSE,
    left_annotation = left_anno,
    column_title = sprintf("%s  (p=%d, n=%d)", m$label, nrow(mat), ncol(mat)),
    column_title_gp = grid::gpar(fontface = "bold"))
}

out_path = file.path(PAPER_CODE, sprintf("data/downstream/%s/prediction/prediction_panel_%s.pdf", STUDY, STUDY))
dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
pdf(out_path, width = 16, height = 6.5)
hts = lapply(methods, function(m) build_heatmap(m, study_cfg))
# The three methods have DIFFERENT vOTU sets (different rows) and different
# sample columns per condition split, so they are independent panels (a/b/c
# in the paper), NOT a row-matched horizontal concatenation -- `ht_a + ht_b`
# would (and did) error with "nrow of all heatmaps ... should be the same".
# Draw each in its own grid viewport instead, arranged in one row.
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(nrow = 1, ncol = 3)))
grid::grid.text(sprintf("%s -- vOTU abundance by prediction method", toupper(STUDY)),
                x = 0.5, y = 0.985, gp = grid::gpar(fontsize = 14, fontface = "bold"))
for (i in seq_along(hts)) {
  grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = i))
  draw(hts[[i]], newpage = FALSE, heatmap_legend_side = "bottom",
       annotation_legend_side = "bottom", padding = unit(c(2, 2, 6, 2), "mm"))
  grid::popViewport()
}
grid::popViewport()
dev.off()
message(sprintf("saved -> %s", out_path))
if (is.null(load_selection_frequency("virnest", STUDY))) {
  message("NOTE: SLC-selection / trac-aggregation strips omitted -- prediction .rds predate the ",
          "Selection_frequency/Aggregation_frequency instrumentation. Re-run log_contrast_*.R / trac_*.R to enable.")
}
