# Draws a figure of the manuscript (make paper; docs/PROJECT_MAP.md maps figures to scripts).
# Usage: Rscript src/paper/fig5_prediction.R <out_dir> <rows|transposed> [boxes_csv] [stem]
# Paper: Rscript src/paper/fig5_prediction.R results/figures/paper transposed config/fig5_boxes.csv
#   boxes_csv default <out_dir>/manual_boxes.csv (missing/empty -> no boxes);
#   stem default fig5_prediction. Columns panel,first,last: see utils_abundance_panel.R.
#
# Design:
#  * outline boxes on the heatmaps around the highlighted vOTUs (rule in
#    utils_abundance_panel.R: SLC selection freq >= 0.5, cyan; trac clades with
#    aggregation freq >= 0.7, yellow, clades > 25% of the vOTUs not boxed)
#  * thicker ROC curves (panels d, h) and matching swatches in the AUC table
#  * "p = ..." moved from the panel title onto the vOTU axis ("vOTU (p = ...)")
#  * optional transposed orientation: vOTUs on x, tree on top, samples on y
#
#
#
# One figure for both cohorts, replacing the two near-identical cohort figures
# (abundance_hierarchy_panel_ibd.pdf, abundance_hierarchy_panel_crc.pdf):
#
#            VirNest   VirNest-MG   vConTACT3   ROC curves
#     IBD      a           b            c           d
#     CRC      e           f            g           h
#
# Layout only. Every panel is drawn from the same data as the cohort figures:
# the hierarchy / SLC / heatmap panels through utils_abundance_panel.R (same
# loaders, 5% prevalence filter, hierarchy files, SLC and trac frequencies), the
# ROC panels through the shared builder in utils_roc_panel.R. Nothing is refit.
#
# Two deliberate presentation changes, both reported in the caption:
#  * one abundance colour scale for all six heatmaps (0 to the largest log2
#    abundance across them), so a colour means the same value in every panel; the
#    cohort figures scaled each heatmap to its own maximum.
#  * the IBD condition strips read "UC" and "CD" (ulcerative colitis, Crohn's
#    disease): the full names do not fit the narrower facets at this width.
#
# Usage:  Rscript src/prediction/plot_prediction_ibd_crc_combined.R [out_dir]
# Writes prediction_ibd_crc_combined.{pdf,svg,png} to out_dir (default
# results/figures/prediction).

suppressMessages({
  library(ape); library(ggplot2); library(ggtree)
  library(dplyr); library(tibble); library(tidyr)
  library(aplot); library(patchwork); library(ggplotify)
})
.HERE <- dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "src/prediction/utils_load_vOTU_data.R"))
source(file.path(.HERE, "utils_roc_panel.R"))
source(file.path(.HERE, "utils_abundance_panel.R"))  # v14 (23 Nov): one colour per box, matching trac_clade_balance.R
# source(file.path(.HERE, "utils_abundance_panel.R"))  # v7: sample title on panels a and e only
source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
REPO = ROOT
args = commandArgs(trailingOnly = TRUE)
OUT_DIR = if (length(args) >= 1) args[1] else file.path(REPO, "results/fig5")
VARIANT = if (length(args) >= 2) args[2] else "rows"
stopifnot(VARIANT %in% c("rows", "transposed"))
BOX_CSV = if (length(args) >= 3) args[3] else file.path(OUT_DIR, "manual_boxes.csv")
STEM = if (length(args) >= 4) args[4] else "prediction_ibd_crc_combined"
# Cohort rows to draw (5th argument, e.g. "ibd" for the README figure). The abundance colour
# scale is always shared by both cohorts, so a one-row figure uses the colours of the paper.
SHOW = if (length(args) >= 5) strsplit(args[5], ",")[[1]] else c("ibd", "crc")
MANUAL = read_manual_boxes(BOX_CSV)
TRANSPOSED = VARIANT == "transposed"
ROC_LWD = 2.1   # was 1.05

# Canvas and type. Authored on an 18 x 11 in canvas, placed at \hsize (6.60 in):
# printed = authored x 0.367, so 17-19 pt authored prints at ~6-7 pt.
SZ =list(base = 20, title = 20, strip = 18, strip_pad = 1.5, axis_title = 19, circle_range = c(1.4, 5.0))  # text ~6 pt at 6.7 in
HEAD_SIZE = 24; ROW_SIZE = 25; TAG_SIZE = 25
LEG_TITLE_SIZE = 20; LEG_TEXT_SIZE = 18

CFG = panel_study_cfg(REPO)
STRIPS = list(ibd = c(Healthy = "Healthy", Ulcerative_colitis = "UC", `Crohn's_disease` = "CD"),
              crc = c(Healthy = "Healthy", Cancer = "Cancer"))
STUDIES = c("ibd", "crc")
stopifnot(length(SHOW) >= 1, all(SHOW %in% STUDIES))
ROW_LAB = c(ibd = "IBD", crc = "CRC")
W = 18; H = 11 * (0.26 + length(SHOW) / 2) / 1.26   # 11 in for the two-row paper figure; same row and legend heights

# ---- data for the six hierarchy panels ------------------------------------
PD = list()
for (st in STUDIES) for (m in PANEL_METHODS)
  PD[[paste(st, m$key)]] = panel_data(m, CFG[[st]], st, REPO)
ab_max = max(sapply(PD, function(pd) max(pd$mat)))
LIMITS = c(0, ceiling(ab_max))
message("shared abundance scale: 0 to ", LIMITS[2], " (max log2 abundance ", round(ab_max, 2), ")")

# ---- panels ---------------------------------------------------------------
panels = list(); i = 0; BOXES = list()
for (st in SHOW) {
  for (m in PANEL_METHODS) {
    i = i + 1
    pd = PD[[paste(st, m$key)]]
    key = paste0(st, "_", m$key)
    bx = panel_boxes(pd, MANUAL, key)
    # Within each condition, order the samples by their mean log2
    # abundance over the boxed vOTUs (highest at the top), so the block stands out.
    # Panels without a box keep the data order.
    if (nrow(bx)) {
      drawn = drawn_votu_order(pd)
      blk = unique(unlist(lapply(seq_len(nrow(bx)), function(j) drawn[bx$first[j]:bx$last[j]])))
      score = colMeans(pd$mat[blk, , drop = FALSE])
      stopifnot(identical(names(score), rownames(pd$X)))
      pd$samp_order = order(pd$cond, score)
      message(sprintf("  %s: samples ordered by mean log2 abundance of %d boxed vOTUs", key, length(blk)))
    }
    BOXES[[key]] = bx
    message(sprintf("boxes %-14s: %d", key, nrow(bx)))
    first_in_row = identical(m$key, PANEL_METHODS[[1]]$key)
    panels[[i]] = panel_plot_v2(pd, CFG[[st]], LIMITS, SZ, STRIPS[[st]], boxes = bx,
                                transposed = TRANSPOSED,
                                show_sample_lab = !TRANSPOSED || first_in_row) + labs(tag = letters[i])
  }
  i = i + 1
  roc = build_roc_panel(st, REPO, NULL, base_size = SZ$base, title_size = SZ$title,
                        axis_title_size = SZ$axis_title, axis_text_size = SZ$axis_title * 0.86,
                        line_width = ROC_LWD) +
    theme(aspect.ratio = 1)
  # The builder's inset AUC table sits in a fixed box that does not fit a quarter-width
  # panel. It is removed here and replaced by one shared table (both cohorts) in the
  # legend row, built from the same roc_curve_for() values.
  roc$layers = Filter(function(l) !inherits(l$geom, "GeomCustomAnn"), roc$layers)
  panels[[i]] = ggplotify::as.ggplot(roc) + labs(tag = letters[i])
}

# ---- shared AUC table (replaces the two inset tables) ---------------------
auc_rows = list()
for (m in ROC_MODELS) {
  vals = sapply(SHOW, function(st) {
    c1 = roc_curve_for(file.path(REPO, sprintf("data/downstream/%s/prediction/%s_%s.rds", st, m$file, st)))
    if (is.null(c1)) return(c(NA, NA)) else return(c(c1$auc, c1$auc_se))
  })
  row = data.frame(vOTU = m$lab, Model = m$model, col = m$col, lty = m$lty)
  for (st in SHOW) { row[[st]] = vals[1, st]; row[[paste0(st, "_se")]] = vals[2, st] }
  auc_rows[[length(auc_rows) + 1]] = row
}
AUC = do.call(rbind, auc_rows)
fmt = function(a, s) ifelse(is.na(a), "", sprintf("%.2f \u00b1 %.2f", a, s))
tab_df = data.frame(` ` = "", vOTU = AUC$vOTU, Model = AUC$Model, check.names = FALSE)
ONE = length(SHOW) == 1   # one cohort: the column itself is headed "Mean AUC ± SE"
for (st in SHOW) tab_df[[if (ONE) "Mean AUC ± SE" else ROW_LAB[[st]]]] = fmt(AUC[[st]], AUC[[paste0(st, "_se")]])
n = nrow(tab_df); k = ncol(tab_df)
face = matrix("plain", n, k)
for (j in seq_along(SHOW)) face[which.max(AUC[[SHOW[j]]]), 3 + j] = "bold"
HJ = c(0.5, 0, 0, rep(1, length(SHOW))); XX = c(0.5, 0.05, 0.05, rep(0.95, length(SHOW)))
hj = matrix(rep(HJ, each = n), n, k); xx = matrix(rep(XX, each = n), n, k)
TAB_SIZE = 17
tg = gridExtra::tableGrob(tab_df, rows = NULL, theme = gridExtra::ttheme_minimal(
  base_size = TAB_SIZE, padding = unit(c(5, 2.2), "mm"),
  core = list(fg_params = list(fontface = as.vector(face), hjust = as.vector(hj), x = as.vector(xx),
                               fontfamily = "Helvetica")),
  colhead = list(fg_params = list(fontface = "bold", hjust = HJ,
                                  x = XX, fontfamily = "Helvetica"))))
if (!ONE) {
  tg = gtable::gtable_add_rows(tg, unit(1.4, "lines"), pos = 0)
  tg = gtable::gtable_add_grob(tg, grid::textGrob("Mean AUC \u00b1 SE", x = 0.98, hjust = 1,
         gp = grid::gpar(fontface = "bold", fontsize = TAB_SIZE, fontfamily = "Helvetica")), t = 1, l = 4, r = k)
}
for (r in seq_len(n)) tg = gtable::gtable_add_grob(tg,
  grid::linesGrob(x = unit(c(0.1, 0.9), "npc"), y = unit(c(0.5, 0.5), "npc"),
                  gp = grid::gpar(col = AUC$col[r], lwd = 4.2, lty = AUC$lty[r])),
  t = r + if (ONE) 1 else 2, l = 1, name = paste0("sw", r))
auc_table = ggplotify::as.ggplot(tg)

# ---- headings, row labels, shared legend ----------------------------------
txt = function(s, size, angle = 0) ggplot() + theme_void() +
  annotate("text", x = 0.5, y = 0.5, label = s, size = size / .pt, fontface = "bold",
           family = "Helvetica", angle = angle) + xlim(0, 1) + ylim(0, 1)
heads = lapply(c("VirNest", "VirNest-MG", "vConTACT3", "ROC curves"), txt, size = HEAD_SIZE)
rowlab = lapply(unname(ROW_LAB[SHOW]), txt, size = ROW_SIZE, angle = 90)

guide_of = function(pl, pad_bottom = 0) {
  g = ggplotGrob(pl + theme_void(base_family = "Helvetica") +
                   theme(legend.position = "bottom", legend.direction = "horizontal",
                         legend.title = element_text(size = LEG_TITLE_SIZE, hjust = 0.5,
                                                     margin = margin(b = 3)),
                         legend.text = element_text(size = LEG_TEXT_SIZE),
                         legend.title.position = "top",
                         legend.margin = margin(0, 18, pad_bottom, 18)))
  ggplotify::as.ggplot(g$grobs[[grep("guide-box", sapply(g$grobs, `[[`, "name"))[1]]])
}
BAR = guide_colourbar(title.position = "top", barwidth = unit(150, "pt"), barheight = unit(12, "pt"))
.d2 = data.frame(x = c(1, 2), y = c(1, 1))
leg_abund = guide_of(ggplot(.d2, aes(x, y, fill = LIMITS)) + geom_tile() +
  scale_fill_gradientn(colours = ABUND_COLORS, limits = LIMITS,
                       name = expression(log[2]~"vOTU abundance"), guide = BAR), pad_bottom = 10)
leg_slc = guide_of(ggplot(.d2, aes(x, y, fill = c(0, 1))) + geom_tile() +
  scale_fill_gradient(low = SLC_LOW, high = SLC_HIGH, limits = c(0, 1),
                      name = "SLC selection frequency", guide = BAR, breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")), pad_bottom = 10)
leg_agg = guide_of(ggplot(.d2, aes(x, y, size = c(TRAC_MIN, 1))) +
  geom_point(colour = "grey25", alpha = 0.55) +
  scale_size_continuous(range = SZ$circle_range, limits = c(TRAC_MIN, 1), breaks = TRAC_BREAKS,
                        name = "trac aggregation frequency", labels = c("0.25", "0.5", "0.75", "1"),
                        guide = guide_legend(title.position = "top", label.position = "bottom",
                                             nrow = 1, keywidth = unit(24, "pt"))))
leg_box = guide_of(ggplot(data.frame(x = 1, y = 1, type = "manual"), aes(x, y, colour = type)) +
  geom_tile(fill = NA, linewidth = 1.6, width = 0.8, height = 0.8) +
  scale_colour_manual(values = c(manual = "grey35"), name = NULL,
                      labels = c(manual = "Aggregated clade"),
                      guide = guide_legend(title.position = "top", ncol = 1,
                                           override.aes = list(fill = NA))), pad_bottom = 10)
guides_col = patchwork::wrap_plots(leg_abund, leg_slc, leg_agg, leg_box, ncol = 4, widths = c(1, 1.1, 1.15, 0.75))
legend_row = patchwork::wrap_plots(guides_col, auc_table, nrow = 1, widths = c(2.8, 1.45))

# ---- assembly -------------------------------------------------------------
blank = ggplot() + theme_void()
grid_cells = c(list(blank), heads)
for (j in seq_along(SHOW)) grid_cells = c(grid_cells, list(rowlab[[j]]), panels[(4 * j - 3):(4 * j)])
body = patchwork::wrap_plots(grid_cells, ncol = 5, widths = c(0.07, 1, 1, 1, 1.02),
                             heights = c(0.07, rep(1, length(SHOW))))
fig = (body / legend_row) + patchwork::plot_layout(heights = c(length(SHOW) / 2, 0.26)) &
  theme(plot.tag = element_text(face = "bold", size = TAG_SIZE, family = "Helvetica"),
        plot.background = element_rect(fill = "white", colour = NA))

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
stem = file.path(OUT_DIR, STEM)
box_tab = do.call(rbind, lapply(names(BOXES), function(k) if (nrow(BOXES[[k]])) cbind(panel = k, BOXES[[k]])))
if (!is.null(box_tab)) write.csv(box_tab, paste0(stem, "_boxes.csv"), row.names = FALSE)
ggsave(paste0(stem, ".pdf"), fig, width = W, height = H, dpi = 600, device = cairo_pdf)
ggsave(paste0(stem, ".png"), fig, width = W, height = H, dpi = 300, device = ragg::agg_png)
message("saved -> ", stem, ".{pdf,png}")
