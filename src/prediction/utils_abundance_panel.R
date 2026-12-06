# utils_abundance_panel.R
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

#' Draw one hierarchy | SLC | heatmap panel.
#' @param pd output of panel_data()
#' @param limits fill limits of the abundance scale (shared across panels)
#' @param sz list of type sizes: base, title, strip, axis_title, circle_range
#' @param strip_labels condition labels for the facet strips
#' @param tree_width width of the tree relative to the heatmap
panel_plot = function(pd, cfg, limits, sz, strip_labels, title, tree_width = 0.28) {
  long = as.data.frame(pd$mat) %>% tibble::rownames_to_column("votu") %>%
    tidyr::pivot_longer(-votu, names_to = "sample", values_to = "abund")
  long$condition = pd$cond[match(long$sample, rownames(pd$X))]
  long$votu = factor(long$votu, levels = pd$votu_order)
  long$sample = factor(long$sample, levels = rownames(pd$X)[pd$samp_order])

  p_ab = ggplot(long, aes(sample, votu, fill = abund)) +
    geom_raster() +
    facet_grid(~condition, scales = "free_x", space = "free_x",
               labeller = as_labeller(strip_labels)) +
    scale_fill_gradientn(colours = ABUND_COLORS, limits = limits) +
    labs(x = bquote("Sample (" * italic(n) * " = " * .(nrow(pd$X)) * ")"), y = NULL,
         title = title) +
    theme_minimal(base_size = sz$base, base_family = "Helvetica") +
    theme(strip.clip = "off", legend.position = "none",
          axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title.x = element_text(size = sz$axis_title, margin = margin(t = 3)),
          panel.grid = element_blank(), panel.spacing = unit(2, "pt"),
          strip.background = element_rect(fill = "grey85", colour = NA),
          strip.text = element_text(face = "bold", size = sz$strip,
                                    margin = margin(sz$strip_pad, 0, sz$strip_pad, 0)),
          plot.title = element_text(hjust = 0.5, size = sz$title, margin = margin(b = 3)))

  p_slc = ggplot(data.frame(votu = factor(pd$votu_order, levels = pd$votu_order), x = "SLC",
                            sel = pd$sel), aes(x, votu, fill = sel)) +
    geom_tile() +
    scale_fill_gradient(low = SLC_LOW, high = SLC_HIGH, limits = c(0, 1)) +
    labs(x = NULL, y = NULL) + theme_minimal(base_size = sz$base, base_family = "Helvetica") +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank(),
          legend.position = "none")

  p = ggtree(pd$tree, size = 0.15, ladderize = TRUE)
  p$data$agg = pd$node_agg[p$data$node]
  p_tree = p + geom_point(data = subset(p$data, !isTip & agg >= TRAC_MIN),
                          aes(x = x, y = y, size = agg), colour = "grey25", alpha = 0.55) +
    scale_size_continuous(range = sz$circle_range, limits = c(TRAC_MIN, 1), breaks = TRAC_BREAKS) +
    theme_tree() + theme(legend.position = "none")

  ggplotify::as.ggplot(p_ab %>% insert_left(p_slc, width = 0.03) %>%
                         insert_left(p_tree, width = tree_width))
}
