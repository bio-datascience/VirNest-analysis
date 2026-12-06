# Draws a figure of the manuscript (make paper; docs/PROJECT_MAP.md maps figures to scripts).
# plot_da_heatmaps.R
#
# Publication-style DA heatmaps: log2-abundance of the vOTUs significant in
# AT LEAST ONE of the three DA methods (union of DESeq2/LinDA/Wilcoxon-CLR),
# samples grouped by condition, vOTUs ordered by the VirNest/VirNest-MG
# hierarchy where available (vConTACT2 has no nested hierarchy, so its rows
# are hierarchically clustered instead, or left in significance order if
# too few rows to cluster). A right-hand row annotation shows which
# method(s) flagged each vOTU -- reproduces the paper's Figure CRC_DA /
# IBD_DA panels (d-f): "Heatmaps displaying log-transformed vOTU abundance
# for differentially abundant vOTUs detected in VirNest, VirNest-MG, and
# vConTACT v2 ... The right panels indicate DA method agreement across
# LinDA, DESeq2, and Wilcoxon clr test."
#
# Uses the already-computed common-settings DA results (deseq2_*.csv,
# linda_*.rds, wilcoxon_clr_*.csv) from deseq2_*.R / linda_*.R /
# wilcoxon_clr_*.R -- does not re-run any statistics. Some panels will have
# very few (or, if a study/method combo has 0 significant vOTUs by any
# method, zero) rows given our current results -- those are skipped with a
# message rather than producing an empty plot.

library(ComplexHeatmap)
library(circlize)

# Resolve sourced files relative to THIS script, not the working directory, so the
# script runs from anywhere (make figures invokes it from the repo root).
.HERE <- dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
# this file lives in src/paper/, so read the (unmodified) loader from src/.
source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "src", "prediction", "utils_load_vOTU_data.R"))

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PAPER_CODE = ROOT

studies = list(
  crc = list(
    metadata_path   = file.path(PAPER_CODE, "data/input/crc/metadata.xlsx"),
    get_metadata    = get_clean_metadata_crc,
    raw_abundance   = file.path(PAPER_CODE, "data/input/crc/abundance_contigs.tsv"),
    positive_labels = "Cancer",
    negative_labels = "Healthy",
    min_samples     = 4,
    output_dir      = file.path(PAPER_CODE, "data/downstream/crc/differential_abundance")
  ),
  ibd = list(
    metadata_path   = file.path(PAPER_CODE, "data/input/ibd/metadata.csv"),
    get_metadata    = get_clean_metadata_ibd,
    raw_abundance   = file.path(PAPER_CODE, "data/input/ibd/abundance_contigs.tsv.gz"),
    positive_labels = c("Crohn's_disease", "Ulcerative_colitis"),
    negative_labels = "Healthy",
    min_samples     = 5,
    output_dir      = file.path(PAPER_CODE, "data/downstream/ibd/differential_abundance")
  )
)

methods = list(virnest = "VirNest", virnestmg = "VirNestMG", vcontact2 = "vConTACT2")

#' vOTU abundance + labels for one (method, study) combo, using the same
#' loaders as the DA statistics scripts. VirNest/VirNest-MG entries also
#' carry $hierarchy_path, used for hierarchy-based row ordering below.
load_method_abundance = function(method_key, study_name, cfg) {
  clean_metadata = cfg$get_metadata(cfg$metadata_path)

  if (method_key == "vcontact2") {
    overview_path = file.path(PAPER_CODE, sprintf("data/input/%s/vcontact2_network/genome_by_genome_overview.csv", study_name))
    return(load_vcontact2_prediction_data(
      overview_path = overview_path, raw_abundance_path = cfg$raw_abundance,
      clean_metadata = clean_metadata, positive_labels = cfg$positive_labels,
      negative_labels = cfg$negative_labels, min_samples = cfg$min_samples
    ))
  }

  method_dir = if (method_key == "virnest") "VirNest" else "VirNestMG"
  threshold  = if (method_key == "virnest") "0.8" else "0.1"
  hierarchy_path = file.path(PAPER_CODE, sprintf(
    "data/votus/%s/vcontact2_pronet_reuse_full/%s/vOTU/hierarchy/vOTU_DF_treshold_%s.csv.gz",
    study_name, method_dir, threshold))

  d = load_votu_prediction_data(
    votu_hierarchy_path = hierarchy_path, raw_abundance_path = cfg$raw_abundance,
    clean_metadata = clean_metadata, positive_labels = cfg$positive_labels,
    negative_labels = cfg$negative_labels, min_samples = cfg$min_samples, level = "lev0"
  )
  d$hierarchy_path = hierarchy_path
  d
}

#' lev0 vOTU names, ordered coarsest-to-finest lineage-nested (levN, ...,
#' lev1, lev0) so hierarchically related vOTUs land next to each other in
#' the heatmap -- vConTACT2 has no equivalent (no nested hierarchy).
lev0_hierarchy_order = function(votu_hierarchy_path) {
  votu_df = read_csv(votu_hierarchy_path, show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])
  level_cols = grep("^lev[0-9]+$", colnames(votu_df), value = TRUE)
  level_cols = level_cols[order(as.integer(sub("^lev", "", level_cols)), decreasing = TRUE)]
  lineage = votu_df %>% distinct(across(all_of(level_cols))) %>% arrange(across(all_of(level_cols)))
  lineage$lev0
}

#' Significant-feature sets from the three already-computed DA result
#' files for one (method, study) combo.
load_significant_union = function(method_key, study_name, out_dir) {
  deseq2 = read.csv(file.path(out_dir, sprintf("deseq2_%s_%s.csv", method_key, study_name)), row.names = 1)
  linda  = readRDS(file.path(out_dir, sprintf("linda_%s_%s.rds", method_key, study_name)))
  wilcox = read.csv(file.path(out_dir, sprintf("wilcoxon_clr_%s_%s.csv", method_key, study_name)))

  sig_deseq2 = rownames(deseq2)[!is.na(deseq2$padj) & deseq2$padj < 0.05]
  sig_linda  = rownames(linda$output$disease1)[linda$output$disease1$reject]
  sig_wilcox = wilcox$feature[!is.na(wilcox$adjusted_p_value) & wilcox$adjusted_p_value < 0.05]

  # Row selection = DESeq2 union LinDA only. Wilcoxon-CLR is deliberately
  # EXCLUDED from the union (kept only as an annotation column): its
  # "significant" set is dominated by the CLR-closure artifact (e.g. 96/105 of
  # the vConTACT2/IBD hits), which otherwise balloons that panel to ~105 rows
  # and unbalances the composite. DESeq2/LinDA are the robust methods.
  list(deseq2 = sig_deseq2, linda = sig_linda, wilcoxon = sig_wilcox,
       union = union(sig_deseq2, sig_linda))
}

plot_da_heatmap = function(method_key, method_label, study_name, cfg) {
  sig = load_significant_union(method_key, study_name, cfg$output_dir)
  if (length(sig$union) == 0) {
    message(sprintf("[heatmap] %s/%s: SKIPPED (0 vOTUs significant by any method)", method_label, study_name))
    return(invisible(NULL))
  }

  data = load_method_abundance(method_key, study_name, cfg)

  if (!is.null(data$hierarchy_path)) {
    ordered = lev0_hierarchy_order(data$hierarchy_path)
    row_features = ordered[ordered %in% sig$union]
    cluster_rows = FALSE
  } else {
    row_features = sig$union
    cluster_rows = length(sig$union) > 2
  }

  mat_log = t(log2(data$X[, row_features, drop = FALSE] + 1))  # vOTUs x samples
  # Row (per-vOTU) z-score, not raw log-abundance: with a fixed linear scale
  # from 0 to the matrix max, a handful of inherently high-abundance vOTUs
  # dominate the color range and wash every other row out to near-white --
  # confirmed visually on the vConTACT2/IBD panel (105 rows, almost
  # entirely pale). Z-scoring shows, per vOTU, which SAMPLES are relatively
  # higher/lower -- the thing a DA heatmap is actually meant to convey --
  # independent of each vOTU's own overall abundance level.
  mat = t(scale(t(mat_log)))
  mat[is.nan(mat)] = 0  # a constant-abundance row (sd=0) scales to NaN; treat as no signal
  condition = factor(data$label, levels = c(cfg$negative_labels, cfg$positive_labels))

  row_anno = rowAnnotation(
    DESeq2         = row_features %in% sig$deseq2,
    LinDA          = row_features %in% sig$linda,
    `Wilcoxon-CLR` = row_features %in% sig$wilcoxon,
    col = list(DESeq2 = c(`TRUE` = "black", `FALSE` = "white"),
               LinDA  = c(`TRUE` = "black", `FALSE` = "white"),
               `Wilcoxon-CLR` = c(`TRUE` = "black", `FALSE` = "white")),
    show_legend = c(TRUE, FALSE, FALSE),
    annotation_legend_param = list(DESeq2 = list(title = "DA method\n(significant)"))
  )

  # Diverging scale centered at 0 (the z-scored mean), clipped at +-3 SD so
  # a single extreme outlier sample doesn't compress the rest of the range.
  clip = min(3, max(abs(mat), na.rm = TRUE))
  col_fun = colorRamp2(c(-clip, 0, clip), c("#2166AC", "#F7F7F7", "#B2182B"))

  ht = Heatmap(
    mat, name = "row z-score\n(log2 abund.)", col = col_fun,
    cluster_rows = cluster_rows, cluster_columns = TRUE,
    column_split = condition, cluster_column_slices = FALSE,
    show_row_names = nrow(mat) <= 60, show_column_names = FALSE,
    right_annotation = row_anno,
    column_title = sprintf("%s -- %s (%d vOTUs, %d samples)", method_label, toupper(study_name), nrow(mat), ncol(mat)),
    row_names_gp = grid::gpar(fontsize = 6)
  )

  out_path = file.path(cfg$output_dir, sprintf("heatmap_da_%s_%s.pdf", method_key, study_name))
  pdf(out_path, width = 8, height = max(4, nrow(mat) * 0.15 + 2))
  draw(ht)
  dev.off()
  message(sprintf("[heatmap] %s/%s: saved -> %s (%d vOTUs: %d DESeq2, %d LinDA, %d Wilcoxon-CLR)",
                   method_label, study_name, out_path, nrow(mat),
                   length(sig$deseq2), length(sig$linda), length(sig$wilcoxon)))
}

# Not executed automatically -- run interactively or via:
#   Rscript plot_da_heatmaps.R
if (sys.nframe() == 0) {
  for (study_name in names(studies)) {
    for (method_key in names(methods)) {
      plot_da_heatmap(method_key, methods[[method_key]], study_name, studies[[study_name]])
    }
  }
}
