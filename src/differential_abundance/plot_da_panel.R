# plot_da_panel.R
#
# The manuscript differential-abundance composite (Figure 7 for IBD, and the
# CRC equivalent) built as ONE vector figure:
#
#   (a-c) LinDA volcano plots, one per vOTU method, on a SHARED y-axis
#   (d-f) log2-abundance heatmaps of the DA vOTUs, with a condition bar and a
#         right-hand block giving, per DA method, the direction of the effect
#         (fill) and its significance level (stars)
#   one shared legend row beneath
#
# Replaces assemble_da_composite.py, which rasterised the component PDFs with
# `sips` and tiled them with matplotlib.imshow. That montage letterboxed every
# component (each PNG kept its own aspect ratio inside its grid cell, hence the
# large empty band and the mismatched heatmap sizes), baked the row labels into
# a downscaled bitmap, carried three copies of both legends, and was never
# wired into the Makefile.
#
# The design deliberately restores the July draft (img/DA_IBD.pdf), which was
# better than what replaced it:
#   * a SEQUENTIAL abundance scale rather than a per-row z-score. Virome
#     matrices are mostly zeros; z-scoring discards absolute abundance and
#     renders them as a wash of pale blue. Black-to-yellow keeps zero black.
#   * a condition bar, so the sample groups are named rather than merely split.
#   * significance STRENGTH (*/**/***) and DIRECTION (fill), not a binary
#     significant/not-significant square.
#   * one shared legend row instead of three copies.
#
# NOTE the DA numbers are the CURRENT ones (5% prevalence filter, DESeq2 with
# poscounts), not the July draft's. Only the design is restored.
#
# Composition follows plot_abundance_hierarchy_panel.R: ComplexHeatmap draws
# through grid, so grid.grabExpr(draw(ht)) -> ggplotify::as.ggplot -> patchwork
# composes the heatmaps natively alongside the ggplot volcanoes, in vector.
#
# @param study "ibd" (default) or "crc"

suppressMessages({
  library(ComplexHeatmap); library(circlize); library(ggplot2)
  library(patchwork); library(ggplotify); library(grid); library(dplyr)
})

.HERE <- dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
# Sourced for its loaders only: plot_da_heatmaps.R guards its own rendering
# behind `if (sys.nframe() == 0)`, so this is side-effect free.
source(file.path(.HERE, "plot_da_heatmaps.R"))

args = commandArgs(trailingOnly = TRUE)
STUDY = if (length(args) >= 1) args[1] else "ibd"
cfg = studies[[STUDY]]

# --- palettes -------------------------------------------------------------
# Magma. Perceptually uniform and, crucially, zero reads as black.
ABUND_STOPS = c("#000004", "#3B0F70", "#8C2981", "#DE4968", "#FE9F6D", "#FCFDBF")
FC_NEG = "#1F7A8C"; FC_POS = "#B2182B"          # teal down / red up, as in July
COND_COLORS = list(
  ibd = c(Healthy = "#2CA25F", Ulcerative_colitis = "#E6550D", `Crohn's_disease` = "#756BB1"),
  crc = c(Healthy = "#2CA25F", Cancer = "#DE2D26")
)[[STUDY]]
COND_LABELS = list(
  ibd = c(Healthy = "Healthy", Ulcerative_colitis = "UC (IBD)", `Crohn's_disease` = "CD (IBD)"),
  crc = c(Healthy = "Healthy", Cancer = "CRC")
)[[STUDY]]

DA_COLS = c("LinDA", "DESeq2", "Wilcoxon-CLR")
ALPHA = 0.05
BASE = 12
# THIS FIGURE IS SAVED WIDER THAN FIGS 5-6 (19 in against 13 in) and both are
# scaled to the same column width in the manuscript, so an identical point size
# renders here at 13/19 of the on-page size. Every font is therefore multiplied
# by PAGE_SCALE; raising the raw sizes without it is why the text kept coming
# out smaller than the other figures.
PAGE_SCALE = 19 / 13
fs = function(pt) pt * PAGE_SCALE
HEATMAP_WIDTH_MM = 34   # abundance heatmap width, identical across the four methods

# Four methods, not the three of plot_da_heatmaps.R: vConTACT3 has the same
# DA result files (deseq2_/linda_/wilcoxon_clr_vcontact3_<study>) written by
# run_vcontact3_da_<study>.R, and it is the live comparator, so it belongs in
# the main DA figure alongside the others.
METHODS = c(virnest = "VirNest", virnestmg = "VirNest-MG",
            vcontact2 = "vConTACT2", vcontact3 = "vConTACT3")

#' load_method_abundance() from plot_da_heatmaps.R knows only the original
#' three methods; vConTACT3's vOTU table lives under data/votus/<study>/
#' vcontact3/ and is read at lev0, exactly as in plot_abundance_hierarchy_panel.R.
load_abundance = function(method_key) {
  if (method_key != "vcontact3") return(load_method_abundance(method_key, STUDY, cfg))
  hp = file.path(PAPER_CODE, sprintf("data/votus/%s/vcontact3/vOTU_DF_vcontact3_%s.csv.gz", STUDY, STUDY))
  d = load_votu_prediction_data(
    votu_hierarchy_path = hp, raw_abundance_path = cfg$raw_abundance,
    clean_metadata = cfg$get_metadata(cfg$metadata_path),
    positive_labels = cfg$positive_labels, negative_labels = cfg$negative_labels,
    min_samples = cfg$min_samples, level = "lev0")
  d$hierarchy_path = hp
  d
}

# vConTACT3 vOTU names run to 50+ characters ("novel_genus_2_of_novel_subfamily_5_
# _of_Microviridae"), and vConTACT2's carry the full contig header. Left unabridged
# they are clipped at the panel edge AND steal width from the heatmap itself, since
# ComplexHeatmap sizes the matrix to whatever the row names leave over. Keep the head
# and the tail, which is where the informative taxon sits.
# vConTACT3 names nest every rank ("novel_genus_0_of_novel_subfamily_3_of_novel_family_4
# _of_Petitvirales"); head-and-tail truncation made several rows identical. They are
# compacted rank by rank instead (g0.sf3.f4.Petitvirales), and vConTACT2 contig headers
# keep run and node ("ERR843926 NODE_9"); anything still long is truncated, and any
# remaining duplicate gets a suffix so every row stays distinguishable.
compact_names = function(x) {
  x = gsub("unplaced_class_within_unplaced_phylum_within_unplaced_kingdom_within_", "", x)
  x = gsub("novel_genus_", "g", x); x = gsub("novel_subfamily_", "sf", x)
  x = gsub("novel_family_", "f", x); x = gsub("novel_order_", "o", x)
  x = gsub("_of_", ".", x)
  sub("^([A-Za-z0-9]+)__(NODE_[0-9]+)_.*$", "\\1 \\2", x)
}
abbrev_rows = function(x, n = 22) {   # close to the original 20, so the heatmaps keep their width
  x = compact_names(x)
  x = ifelse(nchar(x) > n, paste0(substr(x, 1, n - 8), "…", substr(x, nchar(x) - 6, nchar(x))), x)
  make.unique(x, sep = " #")
}

# vConTACT3 rows are labelled with their lowest named taxon, the text after the last
# "_of_" ("novel_genus_0_of_novel_subfamily_8_of_novel_family_3_of_novel_order_4_of_
# Caudoviricetes" -> "Caudoviricetes"); vConTACT3's placeholder realm "default" reads
# "unassigned". Rows may share a label: vConTACT3 places them only to that rank.
vc3_taxon = function(x) {
  x = gsub("unplaced_class_within_unplaced_phylum_within_unplaced_kingdom_within_", "", x)
  x = sub("^.*_of_", "", x)
  ifelse(x == "default", "unassigned", x)
}

# Plain ASCII asterisk. U+2217 ASTERISK OPERATOR is vertically centred by design and
# would be the better glyph, but it has no outline in the PDF device's base font and
# silently falls back to a dot -- the legend rendered as ". q < 0.05". The asterisk
# sits high in its character cell instead, so the cells nudge it down via STAR_VJUST.
STAR = "*"
STAR_VJUST = 0.78
stars_of = function(q) ifelse(is.na(q), "",
                       ifelse(q < 0.001, strrep(STAR, 3), ifelse(q < 0.01, strrep(STAR, 2),
                       ifelse(q < ALPHA, STAR, ""))))

#' Per-method DA statistics for a fixed feature order: signed log2 fold change
#' (NA where not significant, so only real calls take colour) and star labels.
da_stats_for = function(method_key, feats) {
  d = cfg$output_dir
  ds = read.csv(file.path(d, sprintf("deseq2_%s_%s.csv", method_key, STUDY)), row.names = 1)
  li = readRDS(file.path(d, sprintf("linda_%s_%s.rds", method_key, STUDY)))$output$disease1
  wi = read.csv(file.path(d, sprintf("wilcoxon_clr_%s_%s.csv", method_key, STUDY)))
  wi_i = match(feats, wi$feature)

  q = cbind(LinDA = li[feats, "padj"], DESeq2 = ds[feats, "padj"],
            `Wilcoxon-CLR` = wi$adjusted_p_value[wi_i])
  fc = cbind(LinDA = li[feats, "log2FoldChange"], DESeq2 = ds[feats, "log2FoldChange"],
             `Wilcoxon-CLR` = wi$log2_fc[wi_i])
  dimnames(q) = dimnames(fc) = list(feats, DA_COLS)
  fc[is.na(q) | q >= ALPHA] = NA           # grey where the method made no call
  list(fc = fc, stars = matrix(stars_of(q), nrow = length(feats), dimnames = dimnames(q)))
}

#' Abundance heatmap + DA annotation block for one method, as a ggplot.
build_heat = function(method_key, method_label, abund_max, max_rows) {
  sig = load_significant_union(method_key, STUDY, cfg$output_dir)
  if (length(sig$union) == 0) return(NULL)
  d = load_abundance(method_key)

  feats = if (!is.null(d$hierarchy_path)) {
    o = lev0_hierarchy_order(d$hierarchy_path); o[o %in% sig$union]
  } else sig$union
  mat = t(log2(d$X[, feats, drop = FALSE] + 1))          # vOTU x sample
  rownames(mat) = if (method_key == "vcontact3") vc3_taxon(rownames(mat)) else abbrev_rows(rownames(mat))
  cond = factor(d$label, levels = names(COND_COLORS))
  st = da_stats_for(method_key, feats)

  abund_col = colorRamp2(seq(0, abund_max, length.out = length(ABUND_STOPS)), ABUND_STOPS)
  fc_col = colorRamp2(c(-3, 0, 3), c(FC_NEG, "#F7F7F7", FC_POS))

  ha = HeatmapAnnotation(Condition = cond, col = list(Condition = COND_COLORS),
                         show_legend = FALSE, show_annotation_name = FALSE,
                         simple_anno_size = unit(3.5, "mm"))
  ht = Heatmap(mat, col = abund_col, top_annotation = ha,
               cluster_rows = FALSE, cluster_columns = TRUE,
               show_column_dend = FALSE,
               column_split = cond, cluster_column_slices = FALSE,
               show_row_names = TRUE, show_column_names = FALSE,
               row_names_side = "left",   # the right side is taken by the DA block
               row_names_gp = gpar(fontsize = fs(9)), column_title = NULL,
               # Fixed cell height so a row means the same thing in all three
               # panels, whether it has 13 rows or 27.
               height = unit(nrow(mat) * 3.4, "mm"),
               # Fixed width too, so the sample axis has the same length in all four
               # panels instead of taking whatever the row labels leave over.
               width = unit(HEATMAP_WIDTH_MM, "mm"),
               show_heatmap_legend = FALSE)
  htd = Heatmap(st$fc, col = fc_col, na_col = "grey92",
                cluster_rows = FALSE, cluster_columns = FALSE,
                show_row_names = FALSE, column_names_gp = gpar(fontsize = fs(10)),
                column_names_rot = 45, width = unit(length(DA_COLS) * 7, "mm"),
                height = unit(nrow(mat) * 3.4, "mm"), show_heatmap_legend = FALSE,
                cell_fun = function(j, i, x, y, w, h, f)
                  grid.text(st$stars[i, j], x, y, vjust = STAR_VJUST,
                            gp = gpar(fontsize = fs(10))))

  pad_bottom = 2 + (max_rows - nrow(mat)) * 3.4
  g = grid.grabExpr(draw(ht + htd, ht_gap = unit(2, "mm"),
                         padding = unit(c(pad_bottom, 2, 2, 2), "mm")))
  # The count is of vOTUs called at q < 0.05 by LinDA or DESeq2 (the row rule); p is
  # reserved for the number of vOTUs tested, as in the Methods and Figures 5-6.
  # One bold line, as the original "(p = n)" titles; the longer text needs a slightly
  # smaller size to stay within its panel.
  as.ggplot(g) + ggtitle(bquote(bold(.(method_label)) ~ ~ bold("(" * .(as.character(nrow(mat))) * .(if (nrow(mat) == 1) " vOTU, " else " vOTUs, ")) *
                     bolditalic(q) * bold(" < 0.05)"))) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = fs(12.5),
                                    margin = margin(b = fs(5))))
}

#' LinDA volcano for one method, on a caller-supplied shared y-limit.
build_volcano = function(method_key, method_label, ymax) {
  li = readRDS(file.path(cfg$output_dir,
        sprintf("linda_%s_%s.rds", method_key, STUDY)))$output$disease1
  v = data.frame(fc = li$log2FoldChange, p = li$pvalue, q = li$padj)
  v$cls = ifelse(is.na(v$q) | v$q >= ALPHA, "ns", ifelse(v$fc < 0, "neg", "pos"))
  ggplot(v, aes(fc, -log10(p), colour = cls)) +
    geom_hline(yintercept = -log10(ALPHA), linetype = "dashed", colour = "grey55", linewidth = 0.35) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey55", linewidth = 0.35) +
    geom_point(size = 1.5, alpha = 0.85) +
    scale_colour_manual(values = c(ns = "grey72", neg = FC_NEG, pos = FC_POS), guide = "none") +
    coord_cartesian(ylim = c(0, ymax)) +
    labs(title = method_label, x = expression(Log[2]~"fold change"),
         y = expression(-Log[10]~"p-value (LinDA)")) +
    theme_minimal(base_size = fs(BASE + 2), base_family = "Helvetica") +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = fs(15)),
          panel.grid.minor = element_blank(),
          axis.title = element_text(size = fs(12.5)))
}

# --- build ----------------------------------------------------------------
mk = names(METHODS)
# One abundance scale and one y-limit across all three panels, so the methods
# are actually comparable -- the montage had volcano axes of 0-6, 0-6 and 0-3.
abund_max = max(vapply(mk, function(k) {
  sig = load_significant_union(k, STUDY, cfg$output_dir)
  if (!length(sig$union)) return(0)
  d = load_abundance(k)
  max(log2(d$X[, sig$union, drop = FALSE] + 1))
}, numeric(1)))
ymax = max(vapply(mk, function(k) {
  li = readRDS(file.path(cfg$output_dir, sprintf("linda_%s_%s.rds", k, STUDY)))$output$disease1
  max(-log10(li$pvalue[is.finite(li$pvalue) & li$pvalue > 0]))
}, numeric(1)))

max_rows = max(vapply(mk, function(k)
  length(load_significant_union(k, STUDY, cfg$output_dir)$union), numeric(1)))

volcanoes = lapply(seq_along(mk), function(i)
  build_volcano(mk[i], METHODS[[mk[i]]], ymax) + labs(tag = letters[i]))
heats = lapply(seq_along(mk), function(i) {
  h = build_heat(mk[i], METHODS[[mk[i]]], abund_max, max_rows)
  if (is.null(h)) NULL else h + labs(tag = letters[i + length(mk)])
})
heats = Filter(Negate(is.null), heats)

# --- shared legend row ----------------------------------------------------
lgd = packLegend(direction = "horizontal", gap = unit(16, "mm"),
  Legend(col_fun = colorRamp2(seq(0, abund_max, length.out = length(ABUND_STOPS)), ABUND_STOPS),
         title = expression(log[2]~"vOTU abundance"), direction = "horizontal",
         legend_width = unit(38 * PAGE_SCALE, "mm"), title_gp = gpar(fontsize = fs(12.5)),
         labels_gp = gpar(fontsize = fs(11.5)), title_position = "topcenter"),
  Legend(labels = unname(COND_LABELS[names(COND_COLORS)]),
         legend_gp = gpar(fill = unname(COND_COLORS)), title = "Condition",
         grid_width = unit(5, "mm"), grid_height = unit(4.5, "mm"), nrow = 1, title_gp = gpar(fontsize = fs(12.5)),
         labels_gp = gpar(fontsize = fs(11.5)), title_position = "topcenter"),
  Legend(col_fun = colorRamp2(c(-3, 0, 3), c(FC_NEG, "#F7F7F7", FC_POS)),
         title = expression(Log[2]~"fold change"), direction = "horizontal",
         legend_width = unit(38 * PAGE_SCALE, "mm"), title_gp = gpar(fontsize = fs(12.5)),
         labels_gp = gpar(fontsize = fs(11.5)), title_position = "topcenter"),
  Legend(labels = c("  q < 0.05", "  q < 0.01", "  q < 0.001"), title = "Adjusted p-value",
         type = "points", pch = c(STAR, strrep(STAR, 2), strrep(STAR, 3)),
         background = "white", nrow = 1, title_gp = gpar(fontsize = fs(12.5)),
         title_position = "topcenter", labels_gp = gpar(fontsize = fs(11.5)))
)
legend_row = as.ggplot(grid.grabExpr(draw(lgd)))

fig = (wrap_plots(volcanoes, nrow = 1) / legend_row / wrap_plots(heats, nrow = 1)) +
  plot_layout(heights = c(1, 0.46, 1.5)) &
  theme(plot.tag = element_text(face = "bold", size = fs(16), family = "Helvetica"))

out_dir = file.path(ROOT, sprintf("results/figures/%s/downstream_stats/differential_abundance", STUDY))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out = file.path(out_dir, sprintf("DA_panel_%s.pdf", STUDY))
ggsave(out, fig, width = 19, height = 11.6, dpi = 600, limitsize = FALSE)
message("saved -> ", out)
