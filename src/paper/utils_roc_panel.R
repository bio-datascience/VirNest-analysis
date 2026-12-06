# Draws a figure of the manuscript (make paper; docs/PROJECT_MAP.md maps figures to scripts).
# `line_width` argument (curve thickness), default as before.
#
# Shared builder for the averaged-ROC panel, used both by plot_roc_ibd_crc.R
# (standalone two-cohort figure) and by plot_abundance_hierarchy_panel.R, where
# it becomes panel (d) of each cohort figure. One implementation, so the two
# figures cannot drift apart.
#
# Encoding: HUE = vOTU method, LINETYPE = model (solid SLC / dashed trac). The
# two are independent dimensions, so the panel survives greyscale printing and
# colour-vision deficiency -- unlike a dark/light tone pair of one hue, where
# VirNest-MG SLC and trac become indistinguishable at print size.
#
# The inset table doubles as the legend: its first column carries a swatch drawn
# in the curve's own colour and linetype, so the panel needs no separate guide.
# The best AUC in each panel is set in bold.

suppressMessages({ library(ggplot2); library(grid); library(gridExtra); library(gtable) })

ROC_GRID = seq(0, 1, length.out = 101)

# One hue per method; SLC solid, trac dashed.
ROC_MODELS = list(
  list(lab = "VirNest",    model = "SLC",  file = "log_contrast_virnest",   col = "#2C5AA0", lty = "solid"),
  list(lab = "VirNest",    model = "trac", file = "trac_virnest",           col = "#2C5AA0", lty = "22"),
  list(lab = "VirNest-MG", model = "SLC",  file = "log_contrast_virnestmg", col = "#2E7D32", lty = "solid"),
  list(lab = "VirNest-MG", model = "trac", file = "trac_virnestmg",         col = "#2E7D32", lty = "22"),
  list(lab = "vConTACT2",  model = "SLC",  file = "log_contrast_vcontact2", col = "#D62728", lty = "solid"),
  list(lab = "vConTACT3",  model = "SLC",  file = "log_contrast_vcontact3", col = "#E08214", lty = "solid"),
  list(lab = "vConTACT3",  model = "trac", file = "trac_vcontact3",         col = "#E08214", lty = "22")
)

# TYPE SIZES HERE ARE AUTHORED, NOT PRINTED. These panels are drawn on a 15-16
# inch canvas and placed at \hsize in the manuscript, which is 477 pt = 6.60 in,
# so everything is shrunk by 0.41-0.44 on the page:
#
#     printed = authored x (6.60 / canvas_width_inches)
#
# A nominal 10.5 pt inset therefore printed at ~4.3 pt and the axis ticks at
# ~4.5 pt, both below what BMC production accepts. The sizes below are chosen so
# that AFTER that reduction the text lands at roughly 7.5-9 pt. Raising them
# without accounting for the scale factor is why the type kept coming out small;
# the same trap is documented in differential_abundance/plot_da_panel.R.
# NOT raised with the rest: the inset is placed by annotation_custom() into a
# FIXED box (xmin 0.44, xmax 1.02), so larger type overflows that frame and
# collides with the ROC curve. It stays at its original size; if this table ever
# needs to print larger, the box has to grow with it.
ROC_TABLE_SIZE = 10.5               # inset table type; was 7.5 and unreadable
RIBBON_ALPHA   = 0.13               # SE band: present, but no longer haze

roc_tpr = function(df) {            # -> TPR interpolated onto ROC_GRID for one fold
  o = order(-df$yhat); y = df$y[o]
  P = sum(y == 1); N = sum(y == -1)
  if (P == 0 || N == 0) return(NULL)
  tpr = c(0, cumsum(y == 1) / P); fpr = c(0, cumsum(y == -1) / N)
  approx(fpr, tpr, xout = ROC_GRID, ties = max, rule = 2)$y
}

roc_curve_for = function(rds_path) {
  if (!file.exists(rds_path)) return(NULL)
  x = readRDS(rds_path)
  mats = Filter(Negate(is.null), lapply(x$ROC_points, roc_tpr))
  if (length(mats) == 0) return(NULL)
  M = do.call(rbind, mats)
  auc = x$Out_lambda$AUC_result; auc = auc[is.finite(auc)]
  list(mean = colMeans(M), se = apply(M, 2, sd) / sqrt(nrow(M)),
       auc = mean(auc), auc_se = sd(auc) / sqrt(length(auc)))
}

# Inset table + swatch column. `best` is the row index to embolden.
roc_table_grob = function(tab, cols, ltys, best, study) {
  df = data.frame(` ` = rep("", nrow(tab)), vOTU = tab$vOTU, Model = tab$Model,
                  AUC = tab$AUC, check.names = FALSE)
  names(df)[4] = "Mean AUC"
  n = nrow(df); m = ncol(df)

  # gridExtra recycles fg_params column-major, so these vectors are built the same way.
  face = matrix("plain", n, m); face[best, ] = "bold"
  hj = matrix(rep(c(0.5, 0, 0, 1), each = n), n, m)
  xx = matrix(rep(c(0.5, 0.05, 0.05, 0.95), each = n), n, m)

  tg = tableGrob(df, rows = NULL, theme = ttheme_minimal(
    base_size = ROC_TABLE_SIZE,
    core = list(fg_params = list(fontface = as.vector(face), hjust = as.vector(hj),
                                 x = as.vector(xx)),
                bg_params = list(fill = "white", alpha = 0.92, col = NA)),
    colhead = list(fg_params = list(fontface = "bold", hjust = c(0.5, 0, 0, 1),
                                    x = c(0.5, 0.05, 0.05, 0.95)),
                   bg_params = list(fill = "white", alpha = 0.92, col = NA))))

  # Swatch drawn in each curve's own colour and linetype: this is the legend.
  for (i in seq_len(n)) {
    tg = gtable::gtable_add_grob(
      tg, linesGrob(x = unit(c(0.12, 0.88), "npc"), y = unit(c(0.5, 0.5), "npc"),
                    gp = gpar(col = cols[i], lwd = 2.6, lty = ltys[i])),
      t = i + 1, l = 1, name = paste0("swatch", i))
  }
  tg
}

#' Build one averaged-ROC panel for a study.
#' @param study "ibd" or "crc" -- selects data/downstream/<study>/prediction
#' @param repo repo root
#' @param title panel title
#' @param suffix filename stem after the method name, defaulting to `study`. The
#'   subtype comparisons live in the same directory under a longer stem, so
#'   build_roc_panel("ibd", repo, title, "ibd_cd") reads
#'   data/downstream/ibd/prediction/<method>_ibd_cd.rds. Existing callers pass three
#'   arguments and are unaffected.
# `table_y` is the vertical placement of the inset, as (ymin, ymax) in panel
# fraction. It is a parameter rather than a constant because the two-panel S7
# figure needs the table higher than the single-panel Figures 5 and 6 do; the
# default reproduces the original placement, so those call sites are unchanged.
# `base_size`/`title_size`/`axis_title_size`/`axis_text_size` exist so an embedding
# figure can match this panel's typography to the panels beside it. The defaults
# reproduce the standalone figure exactly, so plot_roc_ibd_crc.R and plot_uc_cd_roc.R
# are unchanged. plot_abundance_hierarchy_panel.R passes its heatmap sizes: on that
# 13 in canvas the authored 26/22 printed at 13.2/11.2 pt against the heatmaps'
# 7.6/6.4, and panel (d) read as a different figure. The inset table is NOT driven
# by these -- it sits in the fixed annotation_custom box described above.
# The defaults are the repo's house reference (simulation/plot_length_sweep.R:
# panel titles 15 pt, axis titles 12.5, axis text 11, quoted at the 13 in canvas of
# Figures 5-7) scaled by 15/13 for the 15 in canvas both standalone ROC figures use.
# They were previously 26/22/19, roughly 1.5x the reference, which made those two
# figures print noticeably larger than every other figure in the paper.
.ROC_PAGE_SCALE = 15 / 13
build_roc_panel = function(study, repo, title, suffix = study,
                           table_y = c(-0.02, 0.42),
                           base_size = 11 * .ROC_PAGE_SCALE,
                           title_size = 15 * .ROC_PAGE_SCALE,
                           axis_title_size = 12.5 * .ROC_PAGE_SCALE,
                           axis_text_size = 11 * .ROC_PAGE_SCALE,
                           line_width = 1.05) {
  pred = file.path(repo, sprintf("data/downstream/%s/prediction", study))
  rows = list(); tab = list(); cols = c(); ltys = c(); aucs = c()
  for (m in ROC_MODELS) {
    c1 = roc_curve_for(file.path(pred, sprintf("%s_%s.rds", m$file, suffix)))
    if (is.null(c1)) { message("  ROC: skipped (no file) ", m$file, "_", study); next }
    key = sprintf("%s (%s)", m$lab, m$model)
    # Every ROC curve starts at (0, 0). The grid's first point is FPR = 0 with TPR > 0
    # (positives ranked above every negative), so the origin is added explicitly;
    # otherwise the vertical rise at FPR = 0 is not drawn and curves start mid-axis.
    rows[[key]] = data.frame(fpr = c(0, ROC_GRID), tpr = c(0, c1$mean),
                             lo = c(0, pmax(0, c1$mean - c1$se)), hi = c(0, pmin(1, c1$mean + c1$se)),
                             grp = key)
    cols[key] = m$col; ltys[key] = m$lty; aucs[key] = c1$auc
    tab[[key]] = data.frame(vOTU = m$lab, Model = m$model,
                            AUC = sprintf("%.2f ± %.2f", c1$auc, c1$auc_se))
  }
  df = do.call(rbind, rows); df$grp = factor(df$grp, levels = names(cols))
  tabdf = do.call(rbind, tab); rownames(tabdf) = NULL
  tg = roc_table_grob(tabdf, unname(cols), unname(ltys), which.max(aucs), study)

  ggplot(df, aes(fpr, tpr, colour = grp, fill = grp, linetype = grp)) +
    # Line widths shrink with the canvas too: 0.4 on a 13 in canvas placed at
    # 6.60 in prints at ~0.2 pt, under the ~0.25 pt hairline threshold, so the
    # chance diagonal thinned out in print. It is the reference that makes an ROC
    # panel readable, so it should not be the faintest thing on it.
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                colour = "grey70", linewidth = 0.8) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = RIBBON_ALPHA, colour = NA) +
    geom_line(linewidth = line_width) +
    scale_colour_manual(values = cols) + scale_fill_manual(values = cols) +
    scale_linetype_manual(values = ltys) +
    annotation_custom(tg, xmin = 0.44, xmax = 1.02,
                      ymin = table_y[1], ymax = table_y[2]) +
    labs(title = title, x = "False positive rate", y = "True positive rate") +
    # Short tick labels, and room for them. With expand = FALSE the last tick sits
    # exactly on the panel edge, so its label is centred there and half of it
    # overhangs; at the enlarged axis type "1.00" visibly escaped the box. "1" is
    # roughly a quarter the width, and the margin catches what is left.
    scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1),
                       labels = c("0", "0.25", "0.5", "0.75", "1")) +
    scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1),
                       labels = c("0", "0.25", "0.5", "0.75", "1")) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_minimal(base_size = base_size, base_family = "Helvetica") +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = title_size),
          axis.title = element_text(size = axis_title_size),
          axis.text = element_text(size = axis_text_size),
          plot.margin = margin(t = 10, r = 14, b = 6, l = 6),
          legend.position = "none", panel.grid.minor = element_blank())
}
