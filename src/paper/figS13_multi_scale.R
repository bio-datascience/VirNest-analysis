# Draws a figure of the manuscript (make paper; docs/PROJECT_MAP.md maps figures to scripts).
# plot_multi_scale.R
#
# Reproduces manuscript Fig. multi_scale (fig:CRC_VCs_different_aggregation):
# mean out-of-sample AUC per VN-Rank (aggregation level) for IBD (a) and CRC (b),
# four lines each -- VirNest / VirNest-MG x SLC / trac -- with mean +/- SE bands
# over the 50 repetitions. Matches the paper's multiple-level prediction
# (predictions_virnest_mg_multiple_level): SLC from log_contrast_*_by_level.R,
# trac from trac_by_level.R.

suppressMessages({ library(ggplot2); library(dplyr); library(patchwork) })

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PAPER_CODE = ROOT
OUT = file.path(file.path(ROOT, "results/figures/paper"), "multi_scale.pdf")

# Page-size correction, same convention as simulation/plot_length_sweep.R and
# differential_abundance/plot_da_panel.R: point sizes are quoted at the Figures 5-7
# reference (a 13 in canvas) and scaled by this figure's own width, since all of
# them are placed at the same column width in the paper. Saved at 15 in below.
PAGE_SCALE <- 15 / 13
fs <- function(pt) pt * PAGE_SCALE

per_level = function(rds_path, method_analysis) {
  if (!file.exists(rds_path)) return(NULL)
  x = readRDS(rds_path)
  levs = names(x)[order(as.integer(sub("lev", "", names(x))))]
  do.call(rbind, lapply(levs, function(l) {
    a = x[[l]]$Out_lambda$AUC_result
    a = a[is.finite(a)]
    if (length(a) == 0) return(NULL)
    data.frame(rank = as.integer(sub("lev", "", l)),
               mean = mean(a), se = sd(a) / sqrt(length(a)),
               method_analysis = method_analysis)
  }))
}

collect = function(study) {
  d = file.path(PAPER_CODE, sprintf("data/downstream/%s/prediction", study))
  rbind(
    per_level(file.path(d, sprintf("log_contrast_virnest_by_level_%s.rds", study)),   "VirNest (SLC)"),
    per_level(file.path(d, sprintf("trac_virnest_by_level_%s.rds", study)),           "VirNest (trac)"),
    per_level(file.path(d, sprintf("log_contrast_virnestmg_by_level_%s.rds", study)), "VirNest-MG (SLC)"),
    per_level(file.path(d, sprintf("trac_virnestmg_by_level_%s.rds", study)),         "VirNest-MG (trac)"),
    per_level(file.path(d, sprintf("log_contrast_vcontact3_by_level_%s.rds", study)), "vConTACT3 (SLC)"),
    per_level(file.path(d, sprintf("trac_vcontact3_by_level_%s.rds", study)),         "vConTACT3 (trac)")
  )
}

# vConTACT3 in the paper's orange, matching Figures 4-6. It is on this figure to
# answer what the VirNest-only version could not: whether aggregating along a
# FIXED taxonomic ladder does as much as aggregating along a data-driven one.
# Its ladder runs genus -> realm and collapses to a handful of features within
# four steps, so its curve is expected to be short and to flatten early.
COLORS = c("VirNest (SLC)" = "#2c5aa0", "VirNest (trac)" = "#9ec3e6",
           "VirNest-MG (SLC)" = "#2e7d32", "VirNest-MG (trac)" = "#a5d66a",
           "vConTACT3 (SLC)" = "#E08214", "vConTACT3 (trac)" = "#f6c68f")
LEVELS = names(COLORS)

panel = function(study, title) {
  df = collect(study)
  df$method_analysis = factor(df$method_analysis, levels = LEVELS)
  maxr = max(df$rank)
  # Method-neutral tick labels: with vConTACT3 on the panel these are no longer
  # VirNest ranks. Level 0 is each method's own finest partition, and level k is
  # k steps up ITS OWN hierarchy -- VirNest's data-driven levels and vConTACT3's
  # taxonomic ranks are not the same objects, which is the point of the figure.
  labs = c("vOTU", paste0("+", seq_len(maxr)))
  ggplot(df, aes(rank, mean, color = method_analysis, fill = method_analysis)) +
    geom_ribbon(aes(ymin = mean - se, ymax = mean + se), alpha = 0.18, color = NA) +
    geom_line(linewidth = 1.8) + geom_point(size = 2.9) +  # as Fig. 4 (x2 line, x1.8 marker)
    scale_color_manual(values = COLORS, drop = FALSE) +
    scale_fill_manual(values = COLORS, drop = FALSE) +
    scale_x_continuous(breaks = 0:maxr, labels = labs) +
    labs(title = title, x = "Levels of aggregation above the finest partition",
         y = "Mean AUC", color = NULL, fill = NULL) +
    # Typography follows the repo's house reference, defined in
    # simulation/plot_length_sweep.R: every figure is normalised to the 13 in canvas
    # of Figures 5-7, at tags 15 pt, panel titles 15, axis titles 12.5, axis text 11,
    # legend titles 12.5, legend text 11.5. A figure saved at another width scales
    # those by width/13, because all of them are placed at the same column width and
    # a point size on a wider canvas shrinks further on the page.
    #
    # This figure is saved at 15 in, so the factor is 15/13 = 1.154. The previous
    # base_size = 12 was the raw reference with no scaling at all, which printed the
    # axis titles at 5.3 pt instead of 12.5.
    theme_minimal(base_size = fs(11), base_family = "Helvetica") +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = fs(15)),
          axis.title = element_text(size = fs(12.5)),
          axis.text = element_text(size = fs(11)),
          axis.text.x = element_text(angle = 30, hjust = 1, size = fs(11)),
          legend.text = element_text(size = fs(11.5)),
          legend.position = "bottom", panel.grid.minor = element_blank())
}

pA = panel("ibd", "mean AUC per level of aggregation (IBD)")
pB = panel("crc", "mean AUC per level of aggregation (CRC)")
fig = (pA + pB) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom")

ggsave(OUT, fig, width = 15, height = 6.5)
cat("saved ->", OUT, "\n")
