# plot_prediction_tree_panel.R
#
# Reproduces the tree part of the paper's Figure IBD/CRC_prediction_panel_2
# panels (a-b): the VirNest / VirNest-MG vOTU hierarchy tree with, on each
# internal node, a circle sized by the "trac VirNest-rank aggregation
# probability" (how often trac gave that node a non-zero aggregated
# coefficient across the 50 folds), and tips colored by "SLC selection
# probability" (how often sparse log-contrast selected that vOTU).
#
# @param study "crc" or "ibd" (command-line arg; defaults to "ibd").
#
# Data: trac_{virnest,virnestmg}_<study>.rds$Aggregation_frequency (per tree
# node, rownames = node labels) and
# log_contrast_{virnest,virnestmg}_<study>.rds$Selection_frequency (per vOTU,
# rownames = tip labels) -- both produced by the instrumented CV functions in
# utils_r_trac_log_contrast.R. The tree is the same pruned vOTU tree the trac
# analysis used (loaded via load_votu_prediction_data's newick_path), so the
# node/tip labels join by name. vConTACT2 has no nested tree, so it has no
# panel here (it is SLC-only -- see the abundance-heatmap panel c in
# plot_prediction_panel.R).

suppressMessages({
  library(ape)
  library(ggplot2)
  library(ggtree)
  library(dplyr)
  library(tibble)
  library(patchwork)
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
    metadata_path = file.path(PAPER_CODE, "data/input/crc/metadata.xlsx"),
    get_metadata = get_clean_metadata_crc,
    raw_abundance = file.path(PAPER_CODE, "data/input/crc/abundance_contigs.tsv"),
    positive_labels = "Cancer", negative_labels = "Healthy", min_samples = 4),
  ibd = list(
    metadata_path = file.path(PAPER_CODE, "data/input/ibd/metadata.csv"),
    get_metadata = get_clean_metadata_ibd,
    raw_abundance = file.path(PAPER_CODE, "data/input/ibd/abundance_contigs.tsv.gz"),
    positive_labels = c("Crohn's_disease", "Ulcerative_colitis"), negative_labels = "Healthy", min_samples = 5)
)[[STUDY]]

methods = list(
  list(key = "virnest",   label = "VirNest",    dir = "VirNest",   thr = "0.8"),
  list(key = "virnestmg", label = "VirNest-MG", dir = "VirNestMG", thr = "0.1")
)

build_tree_panel = function(m, cfg) {
  hierarchy_path = file.path(PAPER_CODE, sprintf(
    "data/votus/%s/vcontact2_pronet_reuse_full/%s/vOTU/hierarchy/vOTU_DF_treshold_%s.csv.gz", STUDY, m$dir, m$thr))
  newick_path = file.path(PAPER_CODE, sprintf(
    "data/votus/%s/vcontact2_pronet_reuse_full/%s/vOTU/virus_tree/vOTU_Tree_treshold_%s.nwk", STUDY, m$dir, m$thr))

  clean_metadata = cfg$get_metadata(cfg$metadata_path)
  data = load_votu_prediction_data(
    votu_hierarchy_path = hierarchy_path, raw_abundance_path = cfg$raw_abundance,
    clean_metadata = clean_metadata, positive_labels = cfg$positive_labels,
    negative_labels = cfg$negative_labels, min_samples = cfg$min_samples,
    level = "lev0", newick_path = newick_path)
  tree = data$tree

  trac_res = readRDS(file.path(PAPER_CODE, sprintf(
    "data/downstream/%s/prediction/trac_%s_%s.rds", STUDY, m$key, STUDY)))
  agg = setNames(trac_res$Aggregation_frequency$aggregation_frequency,
                 rownames(trac_res$Aggregation_frequency))

  slc_res = readRDS(file.path(PAPER_CODE, sprintf(
    "data/downstream/%s/prediction/log_contrast_%s_%s.rds", STUDY, m$key, STUDY)))
  sel = setNames(slc_res$Selection_frequency$selection_frequency,
                 rownames(slc_res$Selection_frequency))

  # Map aggregation frequency onto every node (tips + internal) by label;
  # ggtree's node ids are 1..Ntip (tips, in tree$tip.label order) then
  # Ntip+1..Ntip+Nnode (internal, in tree$node.label order).
  all_labels = c(tree$tip.label, tree$node.label)
  node_agg = unname(agg[all_labels]); node_agg[is.na(node_agg)] = 0
  tip_sel = unname(sel[tree$tip.label]); tip_sel[is.na(tip_sel)] = 0

  p = ggtree(tree, size = 0.15, ladderize = TRUE) +
    theme_tree()
  p$data$agg_freq = node_agg[p$data$node]
  p$data$sel_freq = c(tip_sel, rep(NA, tree$Nnode))[p$data$node]

  p +
    # internal-node circles sized by trac aggregation probability
    geom_point(data = subset(p$data, !isTip & agg_freq > 0),
               aes(x = x, y = y, size = agg_freq), color = "grey25", alpha = 0.6) +
    # tip points colored by SLC selection probability
    geom_point(data = subset(p$data, isTip),
               aes(x = x, y = y, color = sel_freq), size = 0.9) +
    scale_size_continuous(range = c(0.5, 6), limits = c(0, 1), name = "trac aggregation\nprobability") +
    scale_color_gradient(low = "#F7FBFF", high = "#08306B", limits = c(0, 1), name = "SLC selection\nprobability") +
    ggtitle(sprintf("%s  (%d vOTUs)", m$label, Ntip(tree))) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          legend.position = "right")
}

panels = lapply(methods, function(m) build_tree_panel(m, study_cfg))
combined = panels[[1]] + panels[[2]] +
  plot_layout(guides = "collect") +
  plot_annotation(title = sprintf("%s -- vOTU hierarchy: trac aggregation (circles) + SLC selection (tip color)",
                                  toupper(STUDY)),
                  theme = theme(plot.title = element_text(face = "bold", size = 13)))

out_path = file.path(PAPER_CODE, sprintf(
  "data/downstream/%s/prediction/prediction_tree_panel_%s.pdf", STUDY, STUDY))
ggsave(out_path, combined, width = 13, height = 9)
message(sprintf("saved -> %s", out_path))
