# Draws a figure of the manuscript (make paper; docs/PROJECT_MAP.md maps figures to scripts).
# plot_length_sweep.R
#
# Section 3.3 main figure, CAMISIM_600 benchmark. Four panels:
#   (a,b) AMI across V-R levels, genus and family -- the whole profile. The
#         comparators are horizontal lines: vConTACT2 gives one flat partition,
#         and vConTACT3 gives a per-rank prediction (genus_prediction for the
#         genus panel, family_prediction for the family panel) rather than a
#         ladder of levels to walk. Neither is "a single partition at both
#         ranks" -- vConTACT3's taxonomy is itself hierarchical.
#   (c,d) AMI against contig length at the reported levels, genus and family,
#         each with the contig-length density fused on top
#
# THE ORGANISING RULE. Panels c,d use the levels fixed in advance (genus V-R 0,
# family V-R 3), applied identically to every configuration -- every competitive
# number in the section comes from there. Panels a,b show every level, so no
# level is selected there either. A value from a,b must never be placed
# head-to-head with a baseline in the text: the level that best matches a named
# rank can only be found with the answer key, which real data does not have.
#
# AMI is the main-text metric and ARI its supplementary twin. They agree on the
# ordering of length-dependence and disagree on flatness: across 5->25 kb at
# genus VirNest-MG moves -0.01 AMI but +0.18 ARI. ARI is a pair-counting index
# and these methods cut the same contigs into 505-3,290 clusters, so part of its
# slope tracks granularity rather than recovery. The claim that survives both is
# that VirNest-MG is the LEAST length-dependent method, not that it is flat.
#
# Scores come from score_length_sweep.py; this script only draws, so AMI and ARI
# are never implemented twice.
#
# TWO LAYOUT DECISIONS THAT LOOK LIKE NOISE BUT ARE NOT (see stack_column):
#   * the figure is assembled as ONE gtable, not composed with patchwork,
#     because only that makes the four data panels exactly the same size;
#   * the level panels carry an invisible strip, so both rows have identical
#     structure and the shared null heights resolve equally.
#
# The x axis of c,d is LINEAR. It was briefly log10, which gave 5->10 kb three
# times the width of 20->25 kb and made the sparse long-contig end look steadier
# than it is.
suppressMessages({
  library(ggplot2); library(gtable); library(grid)
})

source(file.path(Sys.getenv("VIRNEST_ROOT", unset = getwd()), "config/paths.R"))
source(file.path(SRC, "plot_theme.R"))

IN_DIR  <- file.path(DOWNSTREAM_DIR, "simulation")
OUT_DIR <- file.path(ROOT, "results/figures/paper")   # v3: keep the v2 outputs
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

XLIM   <- c(5000, 25000)
BREAKS <- seq(5000, 25000, 5000)
CUTOFF <- 10000    # vConTACT3's stated minimum length for genus-level assignment
RANKS  <- c("Genus", "Family")
YLIM   <- c(0, 0.9)
RATIO  <- 0.22     # density strip height, as a fraction of the data panel
# curves drawn thicker (was linewidth 0.5, points size 1 / stroke 0.4).
LINE_W    <- 1.0   # method curves
BASE_W    <- 0.9   # comparator baselines in the level panels (was 0.45)
POINT_SZ  <- 1.8   # markers, scaled with the line
POINT_STR <- 0.8   # marker outline (open Jaccard circles)

# Typography matched to Figures 3 and 5-7 ON THE PAGE. This figure is saved at
# 7.09 in and those at 13 in; both are scaled to the same column width, so a
# point size here renders 13/7.09 LARGER than the same number there. Sizes are
# therefore the Figs 5-7 reference multiplied by PAGE_SCALE. (The DA panel needs
# the same correction in the other direction: it is saved at 19 in.)
#   reference: tags 15 pt, panel titles 15, axis titles 12.5, axis text 11,
#              legend titles 12.5, legend text 11.5
PAGE_SCALE <- 7.09 / 13
fs <- function(pt) pt * PAGE_SCALE
# Panel letters sit just left of the plotting area, not at the figure edge. The
# two columns need different offsets because only the left one carries a y-axis
# title, so its panel starts further in (measured: 12.2% vs 8.0% of the column).
TAG_X  <- c(left = 0.085, right = 0.043)

# Method -> colour, matching the prediction figures (src/prediction/utils_roc_panel.R).
# Deliberately NOT plot_theme.R's VIRNEST_METHOD_COL (Okabe-Ito): two palettes
# coexist in this repo and the prediction panels use these hues. Worth unifying.
METHOD_COL <- c("VirNest"     = "#2C5AA0", "VirNest-MG" = "#2E7D32",
                "vConTACT2" = "#D62728", "vConTACT3"  = "#E08214")
# Dashed already means "trac" in the prediction figures, so Jaccard takes dots:
# no line style may mean two different things across the paper.
# Jaccard as line-dot "6313" (dash 6, gap 3, dot 1, gap 3), as Fig. 4, not dotted.
DIST_LTY   <- c("UniFrac" = "solid", "Jaccard" = "6313")
DIST_SHAPE <- c("UniFrac" = 16,      "Jaccard" = 21)

curves    <- read.csv(file.path(IN_DIR, "length_sweep_curves.csv"))
lens      <- read.csv(file.path(IN_DIR, "length_sweep_lengths.csv"))
levels_df <- read.csv(file.path(IN_DIR, "length_sweep_levels.csv"))
base_df   <- read.csv(file.path(IN_DIR, "length_sweep_baselines.csv"))

as_factors <- function(d) {
  d$method <- factor(d$method, levels = names(METHOD_COL))
  d$rank   <- factor(d$rank,   levels = RANKS)
  if ("distance" %in% names(d)) d$distance <- factor(d$distance, levels = names(DIST_LTY))
  d
}
curves <- as_factors(curves); levels_df <- as_factors(levels_df)
base_df <- as_factors(base_df)

# Contig-length distribution, drawn above each panel.
#
# Plotted as mass per LOG length (kernel density times length) rather than mass
# per base pair. The reason: lengths here span 5 to 71 kb, and a per-bp density
# makes the long-contig tail look like nothing even though it is not. The 11.4%
# of contigs beyond 25 kb are spread over a 46 kb span, so their per-bp density
# is ~46x lower than the 5-10 kb peak and sits on the axis floor -- the mass is
# real but invisible. On a per-log-length scale the same curve falls only ~3x
# from 5 to 25 kb instead of ~15x, so the tail stays visible and the area under
# any stretch of the curve is still proportional to the contigs it contains.
# ONE DENSITY PER RANK, over the contigs that rank actually scores. 4758 contigs
# carry a resolved genus but only 2530 a resolved family, so a single pooled
# distribution describes the family panel only approximately. The difference is
# small (medians 9022 vs 8947 bp, KS p = 0.48), but the strip now matches the
# contigs beneath it by construction rather than by coincidence. Falls back to the
# pooled distribution if handed an older lengths file with no `rank` column.
dens <- local({
  per_rank <- function(v, r) {
    d <- density(v, from = XLIM[1], to = XLIM[2], adjust = 0.6)
    data.frame(x = d$x, y = d$y * d$x,   # per-bp -> per-log-length density
               rank = factor(r, levels = RANKS))
  }
  has_rank <- "rank" %in% names(lens)
  do.call(rbind, lapply(RANKS, function(r)
    per_rank(if (has_rank) lens$length[lens$rank == r] else lens$length, r)))
})
theme_base <- theme_virnest(base_size = fs(11), base_family = "Helvetica") +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", colour = "black", size = fs(15)),
        plot.tag = element_text(face = "bold", size = fs(15)),
        # every panel is drawn into the assembled gtable, which has no guide
        # collection: the one legend is extracted separately by legend_grob()
        legend.position = "none",
        plot.margin = margin(2, 5, 2, 2))

scales_common <- list(
  scale_y_continuous(limits = YLIM, breaks = seq(0, 0.8, 0.2),
                     expand = expansion(mult = c(0, 0.02))),
  scale_colour_manual(values = METHOD_COL, name = "Method", drop = FALSE,
    guide = guide_legend(order = 1,
                         override.aes = list(linetype = "solid", shape = 16, size = POINT_SZ))),
  scale_linetype_manual(values = DIST_LTY, name = "Distance",
    guide = guide_legend(order = 2,
                         override.aes = list(colour = "grey30", shape = c(16, 21), linewidth = 0.55))),  # thinner key so a whole dash-dot cycle fits
  scale_shape_manual(values = DIST_SHAPE, name = NULL, guide = "none"))

x_strip <- function() scale_x_continuous(limits = XLIM, breaks = BREAKS, labels = NULL,
                                         expand = expansion(mult = c(0.01, 0.01)))

theme_strip <- function() theme(
  axis.text = element_blank(), axis.ticks = element_blank(),
  # tick length is reserved even when the ticks are blank; zero it or a band of
  # empty space survives between the strip and the panel fused below it
  axis.ticks.length = unit(0, "pt"),
  axis.title.y = element_text(size = fs(11.5), colour = "grey45"),
  panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
  plot.margin = margin(2, 5, -2, 2))

density_strip <- function(rk, ylab) ggplot(dens[dens$rank == rk, ], aes(x, y)) +
  geom_area(fill = "#FADDE4", colour = NA) +
  geom_line(linewidth = 0.4, colour = "grey15") +
  geom_vline(xintercept = CUTOFF, linetype = "22", linewidth = 0.35, colour = "grey15") +
  facet_wrap(~rank) + x_strip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = if (ylab) "Contigs" else NULL) + theme_base + theme_strip() +
  theme(plot.tag.position = c(if (ylab) TAG_X[["left"]] else TAG_X[["right"]], 0.97))

#' An invisible strip with the same geometry as the density strip, so that both
#' figure rows are built from the same number of grobs. Without it the two rows'
#' non-panel overhead differs and the shared null heights resolve unequally.
blank_strip <- function(rk, ylab) ggplot(dens[dens$rank == rk, ], aes(x, y)) +
  geom_blank() + x_strip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = if (ylab) " " else NULL) + theme_base + theme_strip() +
  theme(axis.title.y = element_text(size = fs(11.5), colour = "white"),
        panel.border = element_blank(),
        plot.tag.position = c(if (ylab) TAG_X[["left"]] else TAG_X[["right"]], 0.97))

length_panel <- function(rk, ylab, metric) ggplot(
    curves[curves$metric == metric & curves$rank == rk, ],
    aes(minlen, value, colour = method, linetype = distance, shape = distance,
        group = interaction(method, distance))) +
  facet_wrap(~rank) +   # v3: panel title here, the density strip that carried it is gone
  geom_line(linewidth = LINE_W) + geom_point(size = POINT_SZ, fill = "white", stroke = POINT_STR) +
  scale_x_continuous(limits = XLIM, breaks = BREAKS, labels = BREAKS / 1000,
                     expand = expansion(mult = c(0.01, 0.01))) +
  scales_common + labs(x = "Contig length (kb)", y = if (ylab) metric else NULL) +
  theme_base + theme(plot.margin = margin(-2, 5, 2, 2))

# Baselines are drawn as two-point line series rather than geom_hline: an hline
# produces no legend key, and the assembled gtable has no guide collection.
baseline_span <- function(rk, metric) {
  b <- base_df[base_df$rank == rk, ]
  v <- if (metric == "ARI") b$ari else b$ami
  do.call(rbind, lapply(seq_len(nrow(b)), function(i)
    data.frame(level = range(levels_df$level), value = v[i], method = b$method[i],
               distance = factor("UniFrac", levels = names(DIST_LTY)))))
}

# The level panels must plot the metric the figure is about: `value` is taken
# from the ami or ari column rather than fixed to AMI. Fixing it to AMI made the
# ARI figure's level panels show AMI under an ARI label -- and the two disagree,
# e.g. at family V-R 3 the VirNest-MG configurations are identical under AMI
# (0.811) and 0.116 apart under ARI (0.697 vs 0.581).
level_panel <- function(rk, ylab, metric) ggplot(
    transform(levels_df[levels_df$rank == rk, ],
              value = if (metric == "ARI") ari else ami),
    aes(level, value, colour = method, linetype = distance, shape = distance,
        group = interaction(method, distance))) +
  facet_wrap(~rank) +
  geom_line(data = baseline_span(rk, metric),
            aes(level, value, colour = method, linetype = distance,
                group = interaction(method, distance)),
            linewidth = BASE_W, inherit.aes = FALSE) +
  geom_line(linewidth = LINE_W) + geom_point(size = POINT_SZ, fill = "white", stroke = POINT_STR) +
  scale_x_continuous(breaks = seq(0, 10, 2)) +
  scales_common + labs(x = "V-R level (0 = finest partition)",
                       y = if (ylab) metric else NULL) +
  theme_base + theme(plot.margin = margin(-2, 5, 2, 2),
                     plot.tag.position = c(if (ylab) TAG_X[["left"]] else TAG_X[["right"]],
                                           1.0))

legend_theme <- theme(
  legend.position = "bottom", legend.box = "horizontal", legend.box.just = "center",
  legend.margin = margin(0, 14, 0, 14), legend.box.margin = margin(0, 0, 0, 0),
  legend.key.width = unit(24, "pt"), legend.key.height = unit(9, "pt"),
  legend.title = element_text(size = fs(12.5), face = "bold", hjust = 0.5),
  legend.title.position = "top",
  legend.text = element_text(size = fs(11.5)))

legend_grob <- function(metric) {
  g <- ggplotGrob(level_panel("Genus", TRUE, metric) + legend_theme)
  i <- grep("guide-box", vapply(g$grobs, function(x) x$name, character(1)))
  g$grobs[[i[1]]]
}

#' One strip-plus-panel block as a single gtable, with the strip fused to the
#' panel (no gutter) and the two rows given null heights. Both block kinds have
#' the same structure -- the level block's strip is invisible -- so when the
#' blocks are stacked the data panels resolve to the same size.
stack_pair <- function(rk, ylab, tag, metric, kind) {
  parts <- if (kind == "levels")
    list(blank_strip(rk, ylab), level_panel(rk, ylab, metric) + labs(tag = tag))
  else
    list(blank_strip(rk, ylab), length_panel(rk, ylab, metric) + labs(tag = tag) +   # v3 (PI): no length distribution, no 10 kb line
           theme(plot.tag.position = c(if (ylab) TAG_X[["left"]] else TAG_X[["right"]], 1.0)))
  g <- Reduce(function(a, b) rbind(a, b, size = "max"), lapply(parts, ggplotGrob))
  rows <- sort(unique(g$layout$t[grepl("^panel", g$layout$name)]))
  stopifnot(length(rows) == 2)
  g$heights[rows] <- unit(c(0, 1), "null")   # v3: no strip above any panel
  g
}

#' The legend sits BETWEEN the two block rows rather than under the figure, so
#' the keys are next to both sets of curves instead of below the lower one.
assemble <- function(metric, levels_first = TRUE) {
  kinds <- if (levels_first) c("levels", "length") else c("length", "levels")
  tags  <- list(c("a", "b"), c("c", "d"))
  row_of <- function(i) cbind(
    stack_pair("Genus",  TRUE,  tags[[i]][1], metric, kinds[i]),
    stack_pair("Family", FALSE, tags[[i]][2], metric, kinds[i]), size = "max")
  top <- row_of(1); bot <- row_of(2)
  leg <- legend_grob(metric)
  # rbind needs matching column counts, so the legend row borrows the block's
  # widths and the legend grob spans every column of it.
  mid <- gtable(widths = top$widths, heights = grobHeight(leg))
  mid <- gtable_add_grob(mid, leg, t = 1, l = 1, r = ncol(mid))
  mid <- gtable_add_rows(mid, unit(2.5, "mm"), 0)
  mid <- gtable_add_rows(mid, unit(1.5, "mm"), -1)
  out <- rbind(top, mid, bot, size = "max")
  gtable_add_padding(out, unit(c(2, 2, 2, 2), "mm"))
}

save_grob <- function(g, stem, width = 7.09, height = 6.2) {
  pdf_dev <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf
  pdf_dev(paste0(stem, ".pdf"), width = width, height = height)
  grid.newpage(); grid.draw(g); dev.off()
  png(paste0(stem, ".png"), width = width, height = height, units = "in", res = 400)
  grid.newpage(); grid.draw(g); dev.off()
  invisible(stem)
}

# ---------------------------------------------------------------------------
# Supplementary: how fast each hierarchy merges, per graph threshold. Drawn here
# rather than in plot_simulation_panel.py so that every simulation figure shares
# one theme, one page scale and one palette.
# ---------------------------------------------------------------------------
# Panel letters for a faceted plot. The caption names (a) and (b), so the tags
# have to exist; facet_wrap has no plot.tag of its own, so they are dropped into
# the strip row of each panel column, flush with the left edge of the panel.
add_facet_tags <- function(g, tags = c("a", "b")) {
  strips <- g$layout[grepl("^strip-t", g$layout$name), ]
  strips <- strips[order(strips$l), ]
  for (i in seq_along(tags))
    g <- gtable_add_grob(
      g, textGrob(tags[i], x = unit(0, "npc"), hjust = 0,
                  gp = gpar(fontface = "bold", fontsize = fs(15),
                            fontfamily = "Helvetica")),
      t = strips$t[i], l = strips$l[i], clip = "off",
      name = paste0("tag-", tags[i]))
  g
}

aggregation_figure <- function() {
  agg <- read.csv(file.path(IN_DIR, "length_sweep_aggregation.csv"))
  agg$method <- factor(agg$method, levels = c("VirNest", "VirNest-MG"))
  agg$threshold <- factor(agg$threshold)
  ggplot(agg, aes(level, relative, colour = threshold, group = threshold)) +
    geom_line(linewidth = LINE_W) + geom_point(size = POINT_SZ) +  # thicker, as Fig. 4
    facet_wrap(~method, nrow = 1) +
    scale_colour_grey(start = 0.78, end = 0.05, name = "Threshold") +
    scale_x_continuous(breaks = seq(0, 10, 2)) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1),
                       expand = expansion(mult = c(0.02, 0.03))) +
    labs(x = "V-R level (0 = finest partition)", y = "Relative aggregation") +
    theme_base +
    theme(legend.position = "right",
          legend.title = element_text(size = fs(12.5), face = "bold"),
          legend.text = element_text(size = fs(11.5)),
          legend.key.height = unit(9, "pt"), legend.key.width = unit(20, "pt"))
}

save_grob(gtable_add_padding(add_facet_tags(ggplotGrob(aggregation_figure())),
                             unit(c(2, 2, 2, 2), "mm")),
          file.path(OUT_DIR, "Aggregation_profile"), width = 7.09, height = 2.9)
cat("wrote Aggregation_profile.pdf / .png\n")

for (metric in c("AMI", "ARI")) {
  save_grob(assemble(metric), file.path(OUT_DIR, paste0("Length_sweep_", metric)))
  cat("wrote Length_sweep_", metric, ".pdf / .png\n", sep = "")
}
