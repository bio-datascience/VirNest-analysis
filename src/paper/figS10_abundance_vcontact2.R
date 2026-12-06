# Draws a figure of the manuscript (make paper; docs/PROJECT_MAP.md maps figures to scripts).
# plot_abundance_hierarchy_panel.R
#
# Reproduces the paper's integrated overview panels (a-c of Panel_IBD_overview /
# ibd_panel_f): per method, the vOTU HIERARCHY TREE (left) with trac
# quasi-rank aggregation probability as circles on internal nodes, an SLC
# (sparse log-contrast) selection-probability strip, and the log-abundance
# heatmap aligned to the tree tips, columns faceted by condition.
#
# Unlike plot_prediction_tree_panel.R (tree only) and plot_prediction_panel.R
# (heatmap only), this FUSES tree + SLC strip + abundance into one aligned
# figure via aplot, matching the published layout.
#
# Paths follow the canonical repo layout (data/input, data/votus, results/*),
# not the legacy paper_code tree. The vOTU filter is the shared 5%-prevalence
# rule from utils_load_vOTU_data.R (min_prevalence default), so this panel uses
# exactly the same feature set as the prediction results it visualizes.
#
# @param study "crc" or "ibd" (command-line arg; defaults to "ibd").

suppressMessages({
  library(ape); library(ggplot2); library(ggtree)
  library(dplyr); library(tibble); library(tidyr)
  library(aplot); library(patchwork); library(ggplotify)
})
# Resolve sourced files relative to THIS script, not the working directory, so the
# script runs from anywhere (make figures invokes it from the repo root).
.HERE <- dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "src/prediction/utils_load_vOTU_data.R"))
source(file.path(.HERE, "utils_roc_panel.R"))

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
REPO = ROOT
args = commandArgs(trailingOnly = TRUE)
STUDY = if (length(args) >= 1) args[1] else "ibd"
# Optional second argument "vcontact2" emits the Additional file 1 panel instead:
# the vConTACT2 abundance heatmap alone, which the main figure captions point to.
# It reuses load_method()/freqs()/build_panel() unchanged, so the supplementary
# panel cannot drift from the main ones -- the alternative, a separate script,
# is what left this figure promised in two captions and never built.
SUPP_VC2 = length(args) >= 2 && identical(args[2], "vcontact2")

ABUND_COLORS = c("#000000", "#00441B", "#238B45", "#A1D99B", "#FC9272", "#CB181D")  # black -> green -> red
# Zero abundance is the modal cell, so the low end must be light: a black floor makes
# every panel print as a dark slab and hides the signal (the bright cells).
SLC_LOW = "#F7FBFF"; SLC_HIGH = "#08519C"

# Width the tree occupies relative to the heatmap. vConTACT2 has no hierarchy, so its
# panel reserves the same width with a blank spacer -- otherwise its heatmap stretches
# into the gap and reads as a wider abundance matrix than the other three.
TREE_WIDTH = 0.28
# Spacer left of the ROC panel. The ROC ends flush with the heatmap above it but
# starts further left, so it is wider than the heatmap and uses the space that
# the tree occupies in the other panels.
ROC_LEFT_PAD = 0.104

# Only draw trac circles at or above this aggregation probability: below it they are
# noise that crowds the internal nodes, and excluding them lets the size scale spend
# its whole range on 25-100%.
TRAC_MIN = 0.25
TRAC_BREAKS = c(0.25, 0.50, 0.75, 1.00)

BASE_SIZE = 12                                     # panel typography
TITLE_SIZE = 15; STRIP_SIZE = 9.5; AXIS_TITLE_SIZE = 12.5
LEG_TITLE_SIZE = 12.5; LEG_TEXT_SIZE = 11.5
# Panel (d) is built by utils_roc_panel.R, whose defaults are authored for the 15 in
# standalone canvas: on this 13 in one its title and axis titles printed at 13.2 and
# 11.2 pt against the heatmaps' 7.6 and 6.4, so (d) read as a different figure. The
# ROC therefore takes the heatmap sizes. Its tick labels have no heatmap counterpart
# (the heatmaps blank their axis text), so they keep the builder's own axis-text to
# axis-title ratio, 19/22, applied to AXIS_TITLE_SIZE.
ROC_AXIS_TEXT_SIZE = round(AXIS_TITLE_SIZE * 19 / 22, 1)   # 10.8

STUDY_CFG_ALL = list(
  crc = list(
    metadata_path = file.path(REPO, "data/input/crc/metadata.xlsx"),
    get_metadata = get_clean_metadata_crc,
    raw_abundance = file.path(REPO, "data/input/crc/abundance_contigs.tsv"),
    positive_labels = "Cancer", negative_labels = "Healthy",
    condition_levels = c("Healthy", "Cancer"),
    condition_labels = c(Healthy = "Healthy", Cancer = "Cancer")),
  ibd = list(
    metadata_path = file.path(REPO, "data/input/ibd/metadata.csv"),
    get_metadata = get_clean_metadata_ibd,
    raw_abundance = file.path(REPO, "data/input/ibd/abundance_contigs.tsv.gz"),
    positive_labels = c("Crohn's_disease", "Ulcerative_colitis"), negative_labels = "Healthy",
    condition_levels = c("Healthy", "Ulcerative_colitis", "Crohn's_disease"),
    condition_labels = c(Healthy = "Healthy", Ulcerative_colitis = "Ulcerative colitis",
                         `Crohn's_disease` = "Crohn's disease"))
)
study_cfg = STUDY_CFG_ALL[[STUDY]]

# Panels (a-c) are the hierarchical methods; (d) is the ROC for this cohort. The
# vConTACT2 heatmap moved to Additional file 1 (plot_abundance_vcontact2_supp.R):
# vConTACT3 is the live comparator, and vConTACT2 remains in the ROC panel, the
# tables and the DA figures, so it is demoted here rather than dropped.
methods = if (SUPP_VC2) list(
  list(key = "vcontact2", label = "vConTACT2 vOTU",  dir = NA,          thr = NA,    tree = FALSE)
) else list(
  list(key = "virnest",   label = "VirNest vOTU",    dir = "VirNest",   thr = "0.8", tree = TRUE),
  list(key = "virnestmg", label = "VirNest-MG vOTU", dir = "VirNestMG", thr = "0.1", tree = TRUE),
  list(key = "vcontact3", label = "vConTACT3 vOTU",  dir = "vcontact3", thr = NA,    tree = TRUE)
)
ROC_TITLE = c(ibd = "Healthy vs IBD", crc = "Healthy vs CRC")[[STUDY]]

load_method = function(m, cfg) {
  md = cfg$get_metadata(cfg$metadata_path)
  if (!m$tree) {
    ov = file.path(REPO, sprintf("data/input/%s/vcontact2_network/genome_by_genome_overview.csv", STUDY))
    d = load_vcontact2_prediction_data(ov, cfg$raw_abundance, md, cfg$positive_labels,
                                        cfg$negative_labels)   # min_prevalence default (5%)
    d$tree = NULL; return(d)
  }
  if (m$key == "vcontact3") {
    hp = file.path(REPO, sprintf("data/votus/%s/vcontact3/vOTU_DF_vcontact3_%s.csv.gz", STUDY, STUDY))
    np = file.path(REPO, sprintf("data/votus/%s/vcontact3/vOTU_Tree_vcontact3_%s.nwk", STUDY, STUDY))
    return(load_votu_prediction_data(hp, cfg$raw_abundance, md, cfg$positive_labels,
                                     cfg$negative_labels, level = "lev0", newick_path = np))
  }
  hp = file.path(REPO, sprintf("data/votus/%s/vcontact2_pronet_reuse_full/%s/vOTU/hierarchy/vOTU_DF_treshold_%s.csv.gz", STUDY, m$dir, m$thr))
  np = file.path(REPO, sprintf("data/votus/%s/vcontact2_pronet_reuse_full/%s/vOTU/virus_tree/vOTU_Tree_treshold_%s.nwk", STUDY, m$dir, m$thr))
  load_votu_prediction_data(hp, cfg$raw_abundance, md, cfg$positive_labels,
                            cfg$negative_labels, level = "lev0", newick_path = np)  # 5% filter
}

freqs = function(m) {
  slc = readRDS(file.path(REPO, sprintf("data/downstream/%s/prediction/log_contrast_%s_%s.rds", STUDY, m$key, STUDY)))
  sel = setNames(slc$Selection_frequency$selection_frequency, rownames(slc$Selection_frequency))
  agg = NULL
  if (m$tree) {
    tr = readRDS(file.path(REPO, sprintf("data/downstream/%s/prediction/trac_%s_%s.rds", STUDY, m$key, STUDY)))
    agg = setNames(tr$Aggregation_frequency$aggregation_frequency, rownames(tr$Aggregation_frequency))
  }
  list(sel = sel, agg = agg)
}

build_panel = function(m, cfg, show_legend = FALSE) {
  d = load_method(m, cfg); fr = freqs(m)
  X = d$X                                   # samples x vOTU
  if (m$tree) {
    tips = d$tree$tip.label[d$tree$tip.label %in% colnames(X)]
    votu_order = tips
  } else {
    hc = hclust(dist(t(log2(X + 1)))); votu_order = colnames(X)[hc$order]
  }
  cond = factor(d$label, levels = cfg$condition_levels)
  samp_order = order(cond)                  # group columns by condition

  mat = log2(t(X[, votu_order, drop = FALSE]) + 1)      # vOTU x sample
  long = as.data.frame(mat) %>% rownames_to_column("votu") %>%
    pivot_longer(-votu, names_to = "sample", values_to = "abund")
  long$condition = cond[match(long$sample, rownames(X))]
  long$votu = factor(long$votu, levels = votu_order)
  long$sample = factor(long$sample, levels = rownames(X)[samp_order])

  SHORT_LABELS = c(Healthy = "Healthy", Ulcerative_colitis = "UC", `Crohn's_disease` = "CD", Cancer = "Cancer")
  # TRANSPOSED as Fig. 5 -- vOTUs are columns (hierarchical-clustering order),
  # samples are rows grouped by condition, SLC strip above the heatmap.
  p_ab = ggplot(long, aes(votu, sample, fill = abund)) +
    geom_raster() +
    facet_grid(condition ~ ., scales = "free_y", space = "free_y",
               labeller = as_labeller(SHORT_LABELS)) +   # UC / CD, as Fig. 5
    scale_fill_gradientn(colours = ABUND_COLORS, name = "log2 vOTU\nabundance") +
    labs(x = bquote("vOTU (" * italic(p) * " = " * .(length(votu_order)) * ")"),
         y = bquote("Sample (" * italic(n) * " = " * .(nrow(X)) * ")")) +
    theme_minimal(base_size = BASE_SIZE, base_family = "Helvetica") +
    theme(strip.clip = "off",
          axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title.x = element_text(size = AXIS_TITLE_SIZE, margin = margin(t = 4)),
          axis.title.y = element_text(size = AXIS_TITLE_SIZE, margin = margin(r = 4)),
          panel.grid = element_blank(), panel.spacing = unit(2, "pt"),
          strip.background = element_rect(fill = "grey85", colour = NA),
          strip.text.y = element_text(face = "bold", size = STRIP_SIZE, angle = -90),
          legend.key.height = unit(0.9, "lines"))

  sel = fr$sel[votu_order]; sel[is.na(sel)] = 0
  p_slc = ggplot(data.frame(votu = factor(votu_order, levels = votu_order), x = "SLC", sel = sel),
                 aes(votu, x, fill = sel)) +
    geom_tile() +
    scale_fill_gradient(low = SLC_LOW, high = SLC_HIGH, limits = c(0, 1),
                        name = "SLC selection\nprobability") +
    labs(x = NULL, y = NULL) + theme_minimal(base_size = BASE_SIZE, base_family = "Helvetica") +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank())

  if (!show_legend) {
    p_ab  = p_ab  + theme(legend.position = "none")
    p_slc = p_slc + theme(legend.position = "none")
  }

  panel_title = c(ibd = "IBD", crc = "CRC")[[STUDY]]   # title added above the SLC strip below
  titled = function(g) ggplotify::as.ggplot(g)

  if (!m$tree) {
    # Blank stand-in for the absent tree, so the heatmap keeps the same width as the
    # hierarchy panels rather than expanding across the whole panel.
    spacer = ggplot() + theme_void()
    return(titled(p_ab %>% insert_top(p_slc, height = 0.04)) + ggtitle(panel_title) +   # transposed, no tree
             theme(plot.title = element_text(face = "bold", hjust = 0.5, size = TITLE_SIZE)))
  }

  tr = d$tree
  all_lab = c(tr$tip.label, tr$node.label)
  node_agg = unname(fr$agg[all_lab]); node_agg[is.na(node_agg)] = 0
  p = ggtree(tr, size = 0.15, ladderize = TRUE)
  p$data$agg = node_agg[p$data$node]
  p_tree = p + geom_point(data = subset(p$data, !isTip & agg >= TRAC_MIN),
                          aes(x = x, y = y, size = agg), colour = "grey25", alpha = 0.55) +
    scale_size_continuous(range = c(0.8, 5), limits = c(TRAC_MIN, 1), breaks = TRAC_BREAKS,
                          name = "trac aggregation\nprobability") +
    theme_tree()
  if (!show_legend) p_tree = p_tree + theme(legend.position = "none")

  titled(p_ab %>% insert_left(p_slc, width = 0.03) %>% insert_left(p_tree, width = TREE_WIDTH))
}

# One legend set, not one per panel: the three guides are identical across methods, and
# patchwork's guides="collect" does not reach guides nested inside each panel's own
# composition, so drop them everywhere but the last panel.
drop_guides = function(p) p & ggplot2::theme(legend.position = "none")
# In supplementary mode the panels are built per cohort in the branch below.
panels = if (SUPP_VC2) list() else lapply(seq_along(methods), function(i) tryCatch(
  build_panel(methods[[i]], study_cfg, show_legend = FALSE) +
    labs(tag = letters[i]),
  error = function(e) { message("panel ", methods[[i]]$key, " failed: ", conditionMessage(e)); NULL }))
panels = Filter(Negate(is.null), panels)

# (d): the averaged ROC for this cohort, from the shared builder so it stays
# identical to the standalone two-cohort figure.
if (!SUPP_VC2)
  panels[[length(panels) + 1]] = ggplotify::as.ggplot(
      build_roc_panel(STUDY, REPO, ROC_TITLE,
                      base_size = BASE_SIZE, title_size = TITLE_SIZE,
                      axis_title_size = AXIS_TITLE_SIZE,
                      axis_text_size = ROC_AXIS_TEXT_SIZE) %>%
        insert_left(ggplot() + theme_void(), width = ROC_LEFT_PAD)) +
    labs(tag = letters[length(panels) + 1])
# Guides are baked into each panel by ggplotify, so patchwork cannot collect them.
# Build them once from minimal stand-in plots and lay them out horizontally below the
# grid -- the arrangement a printed figure wants.
# pad_bottom equalises grob heights across the three guides: the size legend draws a
# row of circles where the colourbars draw a thin bar, so without padding the bars are
# shorter grobs and patchwork centres them, leaving the three titles on different lines.
guide_of = function(pl, pad_bottom = 0) {
  g  = ggplotGrob(pl + theme_void(base_family = "Helvetica") +
                    theme(legend.position = "bottom", legend.direction = "horizontal",
                          legend.title = element_text(size = LEG_TITLE_SIZE, face = "plain",
                                                      hjust = 0.5, margin = margin(b = 3)),
                          legend.text  = element_text(size = LEG_TEXT_SIZE),
                          legend.title.position = "top",
                          legend.margin = margin(0, 12, pad_bottom, 12)))
  ggplotify::as.ggplot(g$grobs[[grep("guide-box", sapply(g$grobs, `[[`, "name"))[1]]])
}
BAR = guide_colourbar(title.position = "top", barwidth = unit(112, "pt"),
                      barheight = unit(10, "pt"))
.d2 = data.frame(x = c(1, 2), y = c(1, 1))
leg_abund = guide_of(ggplot(.d2, aes(x, y, fill = c(0, 16))) + geom_tile() +
  scale_fill_gradientn(colours = ABUND_COLORS, limits = c(0, 16),
                       name = expression(log[2]~"vOTU abundance"), guide = BAR), pad_bottom = 9)
leg_slc = guide_of(ggplot(.d2, aes(x, y, fill = c(0, 1))) + geom_tile() +
  scale_fill_gradient(low = SLC_LOW, high = SLC_HIGH, limits = c(0, 1),
                      name = "SLC selection probability", guide = BAR), pad_bottom = 9)
leg_agg = guide_of(ggplot(.d2, aes(x, y, size = c(TRAC_MIN, 1))) +
  geom_point(colour = "grey25", alpha = 0.55) +
  scale_size_continuous(range = c(0.8, 5), limits = c(TRAC_MIN, 1), breaks = TRAC_BREAKS,
                        name = "trac aggregation probability",
                        guide = guide_legend(title.position = "top", label.position = "bottom",
                                             nrow = 1, keywidth = unit(20, "pt"))))
legend_row = patchwork::wrap_plots(leg_abund, leg_slc, leg_agg, nrow = 1)

# The legend sits BETWEEN the two panel rows rather than under the figure: at this
# size a bottom legend ends up far from the colour it explains, and the row break
# is dead space anyway. Tags are set explicitly per panel above, so inserting a
# row here cannot shift the a-d lettering.
# Supplementary mode is one panel: the 2x2 assembly below has nothing to lay out,
# and the legend belongs under it rather than between rows that do not exist.
if (SUPP_VC2) {
  # One supplementary figure carrying BOTH cohorts, (a) IBD and (b) CRC, since the
  # two main-text captions that point here are Figures 5 (IBD) and 6 (CRC). STUDY is
  # rebound per cohort because load_method()/freqs() resolve their paths through it.
  supp_studies = c("ibd", "crc")
  supp_panels = lapply(seq_along(supp_studies), function(i) {
    STUDY <<- supp_studies[i]
    build_panel(methods[[1]], STUDY_CFG_ALL[[STUDY]], show_legend = FALSE) +
      labs(tag = letters[i])
  })
  # vConTACT2 exports no hierarchy, so no trac circles are drawn here: showing the
  # trac guide would explain a mark that is absent from both panels.
  supp_legend = patchwork::wrap_plots(leg_abund, leg_slc, nrow = 1)
  combined = patchwork::wrap_plots(supp_panels, ncol = 2) / supp_legend +   # one row, IBD | CRC
    patchwork::plot_layout(heights = c(1, 0.14)) &
    theme(plot.tag = element_text(face = "bold", size = 15, family = "Helvetica"))
  out_dir = file.path(REPO, "results/figures/paper")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out = file.path(out_dir, "abundance_vcontact2_supp.pdf")
  ggsave(out, combined, width = 13, height = 6.2, dpi = 600)
  message("saved -> ", out)
  quit(save = "no")
}

row1 = patchwork::wrap_plots(panels[1:2], ncol = 2)
row2 = patchwork::wrap_plots(panels[3:length(panels)], ncol = 2)
# The tag theme is applied with `&` rather than through plot_annotation: with the
# rows nested, an annotation theme does not reach the inner compositions and the
# a-d letters silently lose their weight.
combined = row1 / legend_row / row2 +
  patchwork::plot_layout(heights = c(1, 0.09, 1), guides = "collect") &
  theme(plot.tag = element_text(face = "bold", size = 15, family = "Helvetica"))

out_dir = file.path(REPO, sprintf("results/figures/%s", STUDY))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out = file.path(out_dir, sprintf("abundance_hierarchy_panel_%s.pdf", STUDY))
ggsave(out, combined, width = 13, height = 13.6, dpi = 600)  # geom_raster is
# embedded as a bitmap inside the PDF, so dpi is what controls its sharpness
message("saved -> ", out)
