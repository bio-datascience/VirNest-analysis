# Draws a figure of the manuscript (make paper; docs/PROJECT_MAP.md maps figures to scripts).
# darker red boxes #9E0000, width 1.4
#
# rectangle outlines on the heatmap around the
# vOTUs the models highlight (panel_boxes), the vOTU count on the vOTU axis, and a
# transposed orientation (vOTUs on x, tree on top). Data path unchanged.
#
#
# The per-method hierarchy + SLC strip + abundance heatmap panel of
# plot_abundance_hierarchy_panel.R, as functions that take the cohort as an
# argument instead of reading a global STUDY. Used by
# plot_prediction_ibd_crc_combined.R, which draws both cohorts in one figure.
#
# The data path is the same as in plot_abundance_hierarchy_panel.R: the same
# loaders and 5%-prevalence filter (utils_load_vOTU_data.R), the same hierarchy
# and newick files, the same SLC selection and trac aggregation frequencies read
# from data/downstream/<study>/prediction. Nothing is recomputed. That script is
# left unchanged, so Figures 5 and 6 can still be regenerated as they were.

ABUND_COLORS = c("#000000", "#00441B", "#238B45", "#A1D99B", "#FC9272", "#CB181D")
SLC_LOW = "#F7FBFF"; SLC_HIGH = "#08519C"
TRAC_MIN = 0.25
TRAC_BREAKS = c(0.25, 0.50, 0.75, 1.00)

panel_study_cfg = function(repo) list(
  crc = list(
    metadata_path = file.path(repo, "data/input/crc/metadata.xlsx"),
    get_metadata = get_clean_metadata_crc,
    raw_abundance = file.path(repo, "data/input/crc/abundance_contigs.tsv"),
    positive_labels = "Cancer", negative_labels = "Healthy",
    condition_levels = c("Healthy", "Cancer"),
    condition_labels = c(Healthy = "Healthy", Cancer = "Cancer")),
  ibd = list(
    metadata_path = file.path(repo, "data/input/ibd/metadata.csv"),
    get_metadata = get_clean_metadata_ibd,
    raw_abundance = file.path(repo, "data/input/ibd/abundance_contigs.tsv.gz"),
    positive_labels = c("Crohn's_disease", "Ulcerative_colitis"), negative_labels = "Healthy",
    condition_levels = c("Healthy", "Ulcerative_colitis", "Crohn's_disease"),
    condition_labels = c(Healthy = "Healthy", Ulcerative_colitis = "Ulcerative colitis",
                         `Crohn's_disease` = "Crohn's disease"))
)

PANEL_METHODS = list(
  list(key = "virnest",   label = "VirNest",    dir = "VirNest",   thr = "0.8"),
  list(key = "virnestmg", label = "VirNest-MG", dir = "VirNestMG", thr = "0.1"),
  list(key = "vcontact3", label = "vConTACT3",  dir = "vcontact3", thr = NA)
)

panel_load = function(m, cfg, study, repo) {
  md = cfg$get_metadata(cfg$metadata_path)
  if (m$key == "vcontact3") {
    hp = file.path(repo, sprintf("data/votus/%s/vcontact3/vOTU_DF_vcontact3_%s.csv.gz", study, study))
    np = file.path(repo, sprintf("data/votus/%s/vcontact3/vOTU_Tree_vcontact3_%s.nwk", study, study))
  } else {
    hp = file.path(repo, sprintf("data/votus/%s/vcontact2_pronet_reuse_full/%s/vOTU/hierarchy/vOTU_DF_treshold_%s.csv.gz", study, m$dir, m$thr))
    np = file.path(repo, sprintf("data/votus/%s/vcontact2_pronet_reuse_full/%s/vOTU/virus_tree/vOTU_Tree_treshold_%s.nwk", study, m$dir, m$thr))
  }
  load_votu_prediction_data(hp, cfg$raw_abundance, md, cfg$positive_labels,
                            cfg$negative_labels, level = "lev0", newick_path = np)
}

panel_freqs = function(m, study, repo) {
  slc = readRDS(file.path(repo, sprintf("data/downstream/%s/prediction/log_contrast_%s_%s.rds", study, m$key, study)))
  tr  = readRDS(file.path(repo, sprintf("data/downstream/%s/prediction/trac_%s_%s.rds", study, m$key, study)))
  list(sel = setNames(slc$Selection_frequency$selection_frequency, rownames(slc$Selection_frequency)),
       agg = setNames(tr$Aggregation_frequency$aggregation_frequency, rownames(tr$Aggregation_frequency)))
}

# Everything the panel draws, as plain data: used both to draw it and to check it
# against plot_abundance_hierarchy_panel.R.
panel_data = function(m, cfg, study, repo) {
  d = panel_load(m, cfg, study, repo); fr = panel_freqs(m, study, repo)
  X = d$X
  votu_order = d$tree$tip.label[d$tree$tip.label %in% colnames(X)]
  cond = factor(d$label, levels = cfg$condition_levels)
  samp_order = order(cond)
  mat = log2(t(X[, votu_order, drop = FALSE]) + 1)
  sel = fr$sel[votu_order]; sel[is.na(sel)] = 0
  all_lab = c(d$tree$tip.label, d$tree$node.label)
  node_agg = unname(fr$agg[all_lab]); node_agg[is.na(node_agg)] = 0
  list(X = X, tree = d$tree, votu_order = votu_order, cond = cond, samp_order = samp_order,
       mat = mat, sel = sel, node_agg = node_agg)
}

# ---- v4: manually placed highlight boxes -----------------------------------
# Boxes are placed by eye on the interactive page and read from a CSV with columns
# panel,first,last: `panel` is one of ibd_virnest, ibd_virnestmg, ibd_vcontact3,
# crc_virnest, crc_virnestmg, crc_vcontact3; first/last are 1-based, inclusive
# positions in the DRAWN vOTU order, top -> bottom in the rows layout (the `votus`
# list of the exported JSON, see drawn_votu_order()). No rule, no thresholds.
BOX_COL = c(manual = "#9E0000")
BOX_LWD = c(manual = 1.4)
BOX_PANELS = c("ibd_virnest", "ibd_virnestmg", "ibd_vcontact3",
               "crc_virnest", "crc_virnestmg", "crc_vcontact3")

# Tip order exactly as ggtree draws it (ladderized): position 1 = tip y = 1, i.e.
# the BOTTOM row in the rows layout and the LEFTMOST column in the transposed one.
tree_tip_order = function(tree) {
  d = ggtree(tree, ladderize = TRUE)$data
  d = d[d$isTip, ]; d$label[order(d$y)]
}

# The vOTU order a reader sees in the rows layout, top -> bottom.
drawn_votu_order = function(pd) rev(tree_tip_order(pd$tree))

#' Read and validate the manual box file. Missing or empty file -> no boxes.
read_manual_boxes = function(path) {
  empty = data.frame(panel = character(), first = integer(), last = integer(), colour = character())
  if (is.null(path) || !file.exists(path) || file.size(path) == 0) {
    message("manual boxes: none (no file at ", path, ")"); return(empty)
  }
  b = utils::read.csv(path, stringsAsFactors = FALSE, strip.white = TRUE)
  if (!nrow(b)) { message("manual boxes: file is empty"); return(empty) }
  miss = setdiff(c("panel", "first", "last"), names(b))
  if (length(miss)) stop("manual boxes: missing column(s) ", paste(miss, collapse = ", "), " in ", path)
  bad = setdiff(unique(b$panel), BOX_PANELS)
  if (length(bad)) stop("manual boxes: unknown panel(s) ", paste(bad, collapse = ", "))
  b$first = as.integer(b$first); b$last = as.integer(b$last)
  if (anyNA(b$first) || anyNA(b$last)) stop("manual boxes: first/last must be integers")
  if (any(b$first > b$last)) stop("manual boxes: first > last in row(s) ", paste(which(b$first > b$last), collapse = ", "))
  if (!"colour" %in% names(b)) b$colour = BOX_COL[["manual"]]
  # optional `label`, drawn in bold above the tree with an arrow
  # pointing at the box. Empty or missing means no annotation for that box.
  if (!"label" %in% names(b)) b$label = ""
  b$label[is.na(b$label)] = ""
  b[, c("panel", "first", "last", "colour", "label")]
}

#' Boxes of one panel in tip-order coordinates (position 1 = tip y = 1).
#' Returns data.frame(type, start, end, n, first, last, votu_first, votu_last).
panel_boxes = function(pd, manual, panel_key) {
  b = manual[manual$panel == panel_key, , drop = FALSE]
  drawn = drawn_votu_order(pd); n_tip = length(drawn)
  if (!nrow(b)) return(data.frame(type = character(), start = numeric(), end = numeric(), n = numeric()))
  if (any(b$first < 1 | b$last > n_tip))
    stop(sprintf("manual boxes: %s has %d vOTUs; positions out of range", panel_key, n_tip))
  data.frame(type = "manual", start = n_tip + 1 - b$last, end = n_tip + 1 - b$first,
             n = b$last - b$first + 1, first = b$first, last = b$last,
             votu_first = drawn[b$first], votu_last = drawn[b$last], colour = b$colour,
             label = if ("label" %in% names(b)) b$label else "")
}

box_layer = function(bx, transposed) {
  if (!nrow(bx)) return(NULL)
  bx$lo = bx$start - 0.5; bx$hi = bx$end + 0.5
  m = if (transposed) aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf, colour = colour)
      else aes(ymin = lo, ymax = hi, xmin = -Inf, xmax = Inf, colour = colour)
  list(geom_rect(data = bx, mapping = m, inherit.aes = FALSE, fill = NA,
                 linewidth = BOX_LWD[["manual"]]),
       scale_colour_identity(guide = "none"))
}

#' Draw one hierarchy | SLC | heatmap panel (v2 drawing, unchanged in v4).
#' @param transposed FALSE: vOTUs = rows, tree on the left (original layout).
#'   TRUE: vOTUs = columns, tree on top, samples = rows.
#' the clade's name under the heatmap, as a bold tick label on the
#' vOTU axis at the box's midpoint. Using the axis rather than an annotation
#' keeps the default clipping, so the box rectangles stay inside the panel.
box_label_scale = function(bx, ord) {
  if (is.null(bx) || !nrow(bx) || !("label" %in% names(bx)) || !any(nzchar(bx$label)))
    return(list(scale_x_discrete(expand = c(0, 0))))
  lab = bx[nzchar(bx$label), , drop = FALSE]
  idx = pmin(pmax(round((lab$start + lab$end) / 2), 1), length(ord))
  list(scale_x_discrete(expand = c(0, 0), breaks = ord[idx], labels = lab$label))
}

#' @param boxes output of panel_boxes(), or NULL for none
panel_plot_v2 = function(pd, cfg, limits, sz, strip_labels, boxes = NULL,
                         transposed = FALSE, tree_size = 0.28, show_sample_lab = TRUE) {
  ord = tree_tip_order(pd$tree)
  long = as.data.frame(pd$mat) %>% tibble::rownames_to_column("votu") %>%
    tidyr::pivot_longer(-votu, names_to = "sample", values_to = "abund")
  long$condition = pd$cond[match(long$sample, rownames(pd$X))]
  long$votu = factor(long$votu, levels = ord)
  long$sample = factor(long$sample, levels = rownames(pd$X)[pd$samp_order])
  votu_lab = bquote("vOTU (" * italic(p) * " = " * .(length(ord)) * ")")
  samp_lab = bquote("Sample (" * italic(n) * " = " * .(nrow(pd$X)) * ")")
  base_th = theme_minimal(base_size = sz$base, base_family = "Helvetica") +
    theme(strip.clip = "off", legend.position = "none",
          axis.text = element_blank(), axis.ticks = element_blank(),
          panel.grid = element_blank(), panel.spacing = unit(2, "pt"),
          strip.background = element_rect(fill = "grey85", colour = NA))
  strip_txt = element_text(face = "bold", size = sz$strip,
                           margin = margin(sz$strip_pad, sz$strip_pad, sz$strip_pad, sz$strip_pad))
  slc_df = data.frame(votu = factor(ord, levels = ord), k = "SLC", sel = pd$sel[ord])
  slc_th = theme_minimal(base_size = sz$base, base_family = "Helvetica") +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank(),
          legend.position = "none")

  p = ggtree(pd$tree, size = 0.15, ladderize = TRUE)
  p$data$agg = pd$node_agg[p$data$node]
  p_tree = p + geom_point(data = subset(p$data, !isTip & agg >= TRAC_MIN),
                          aes(x = x, y = y, size = agg), colour = "grey25", alpha = 0.55) +
    scale_size_continuous(range = sz$circle_range, limits = c(TRAC_MIN, 1), breaks = TRAC_BREAKS) +
    theme_tree() + theme(legend.position = "none")

  if (!transposed) {
    p_ab = ggplot(long, aes(sample, votu, fill = abund)) + geom_raster() +
      facet_grid(~condition, scales = "free_x", space = "free_x", labeller = as_labeller(strip_labels)) +
      scale_fill_gradientn(colours = ABUND_COLORS, limits = limits) +
      scale_y_discrete(position = "right") +
      box_layer(boxes, FALSE) + labs(x = samp_lab, y = votu_lab) + base_th +
      theme(axis.title.x = element_text(size = sz$axis_title, margin = margin(t = 3)),
            axis.title.y.right = element_text(size = sz$axis_title, angle = 90, margin = margin(l = 4)),
            strip.text = strip_txt)
    p_slc = ggplot(slc_df, aes(k, votu, fill = sel)) + geom_tile() +
      scale_fill_gradient(low = SLC_LOW, high = SLC_HIGH, limits = c(0, 1)) +
      labs(x = NULL, y = NULL) + slc_th
    return(ggplotify::as.ggplot(p_ab %>% insert_left(p_slc, width = 0.03) %>%
                                  insert_left(p_tree, width = tree_size)))
  }
  # layout_dendrogram() re-maps only ggtree's own geoms: a plain geom_point() on
  # p$data stays un-flipped and lands below the tips, so circles use geom_nodepoint().
  p_tree_t = p + geom_nodepoint(aes(subset = !isTip & agg >= TRAC_MIN, size = agg),
                                colour = "grey25", alpha = 0.55) +
    scale_size_continuous(range = sz$circle_range, limits = c(TRAC_MIN, 1), breaks = TRAC_BREAKS) +
    layout_dendrogram() + theme_tree() + theme(legend.position = "none")
  p_ab = ggplot(long, aes(votu, sample, fill = abund)) + geom_raster() +
    facet_grid(condition ~ ., scales = "free_y", space = "free_y", labeller = as_labeller(strip_labels)) +
    scale_fill_gradientn(colours = ABUND_COLORS, limits = limits) +
    box_layer(boxes, TRUE) + box_label_scale(boxes, ord) +
    labs(x = votu_lab, y = if (show_sample_lab) samp_lab else NULL) + base_th +
    theme(axis.text.x = element_text(face = "bold", size = sz$strip * 0.92, colour = "black",
                                     margin = margin(t = 2)),
          axis.ticks.x = element_line(colour = "black", linewidth = 0.3),
          axis.ticks.length.x = unit(2, "pt"),
          axis.title.x = element_text(size = sz$axis_title, margin = margin(t = 4)),
          axis.title.y = if (show_sample_lab) element_text(size = sz$axis_title, margin = margin(r = 3))
                         else element_blank(),
          strip.text.y = element_text(face = "bold", size = sz$strip, angle = -90,
                                      margin = margin(0, sz$strip_pad, 0, sz$strip_pad)))
  p_slc = ggplot(slc_df, aes(votu, k, fill = sel)) + geom_tile() +
    scale_fill_gradient(low = SLC_LOW, high = SLC_HIGH, limits = c(0, 1)) +
    labs(x = NULL, y = NULL) + slc_th
  ggplotify::as.ggplot(p_ab %>% insert_top(p_slc, height = 0.04) %>%
                         insert_top(p_tree_t, height = tree_size))
}
