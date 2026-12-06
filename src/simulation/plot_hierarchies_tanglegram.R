# plot_hierarchies_tanglegram.R
#
# Reproduces templateArxiv.tex Figure fig:full_genomes2 (img/hierarchies_comparison.pdf):
# "VirNest and VirNest-MG mHierarchy on 39 known viral families out of 894
# viral genomes. VirNest has a comb-like tree structure, while VirNest-MG
# estimated more hierarchical relationships, the color are the 39 viral
# families. We displayed high concordance with the underlying viral
# taxonomy, and a high consensus in the hierarchy estimated by the two
# VirNest pipelines."
#
# A tanglegram (phytools::cophylo): VirNest's mHierarchy tree on the left,
# VirNest-MG's on the right, matching genomes connected by curved links
# colored by true viral family.
#
# Genome/family filter ("39 known viral families out of 894 genomes"):
# taxa_lineage.tsv filtered to genomes with a known (non
# "unclassified"/"unassigned") family -- confirmed EXACT match to the
# paper's 894. Families with <3 genomes are then excluded (paper: "6
# viral families... excluded", giving 39) -- our data gives 44 total
# known families, 31 with >=3 genomes (875 genomes), not 44-6=38≈39;
# same kind of numeric drift already established this session (see
# virnest-reproduction-philosophy memory). Using our own filter
# (>=3 genomes/family) rather than chasing the exact paper counts.
#
# Hierarchy trees are built with ape::as.phylo() on the full nested
# lev_root/levN/.../lev0/genome formula (NOT just a single flat
# clustering level) -- this is what makes VirNest's "comb-like" (fewer
# real levels: lev0-lev6) vs VirNest-MG's "tree-like" (more levels:
# lev0-lev9) structural difference visible in the plot.

library(readr)
library(dplyr)
library(tibble)
library(ape)
library(phytools)
library(RColorBrewer)

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PAPER_CODE = ROOT

taxa = read_tsv(file.path(PAPER_CODE, "data/input/simulation/fullgenome/taxa_lineage.tsv"),
                 show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])

is_unknown_taxon = function(v) is.na(v) | grepl("unclassified|unassigned", v, ignore.case = TRUE)

known_family = taxa[!is_unknown_taxon(taxa$family), , drop = FALSE]
family_counts = table(known_family$family)
keep_families = names(family_counts[family_counts >= 3])
known_family = known_family[known_family$family %in% keep_families, , drop = FALSE]
message(sprintf("genomes with known family: %d | families (>=3 genomes each): %d",
                 nrow(known_family), length(keep_families)))

load_hierarchy = function(path) {
  read_csv(path, show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])
}

virnest_df = load_hierarchy(file.path(PAPER_CODE,
  "data/votus/simulation/fullgenome/virnest_unifrac/hierarchy/vOTU_DF_treshold_0.8.csv.gz"))
virnestmg_df = load_hierarchy(file.path(PAPER_CODE,
  "data/votus/simulation/fullgenome/virnestmg_unifrac/hierarchy/vOTU_DF_treshold_0.1.csv.gz"))

common_genomes = Reduce(intersect, list(rownames(known_family), rownames(virnest_df), rownames(virnestmg_df)))
message(sprintf("genomes common to family filter + both hierarchies: %d", length(common_genomes)))

virnest_df = virnest_df[common_genomes, , drop = FALSE]
virnestmg_df = virnestmg_df[common_genomes, , drop = FALSE]
family_of = known_family[common_genomes, "family"]
names(family_of) = common_genomes

#' Build an ape phylo tree from a nested hierarchy data.frame (columns
#' coarsest -> finest, rownames = tip IDs), via ape::as.phylo.formula on
#' the full lev_root/levN/.../lev0/genome nesting.
build_hierarchy_tree = function(hierarchy_df) {
  level_cols = grep("^lev[0-9]+$", colnames(hierarchy_df), value = TRUE)
  level_cols = level_cols[order(as.integer(sub("^lev", "", level_cols)), decreasing = TRUE)]  # coarsest first
  df = hierarchy_df[, c("lev_root", level_cols), drop = FALSE]
  df$genome = rownames(hierarchy_df)
  df = data.frame(lapply(df, factor))
  rownames(df) = rownames(hierarchy_df)
  formula_str = paste0("~", paste(c("lev_root", level_cols, "genome"), collapse = "/"))
  as.phylo(as.formula(formula_str), data = df)
}

message("building VirNest tree...")
tree_virnest = build_hierarchy_tree(virnest_df)
message("building VirNest-MG tree...")
tree_virnestmg = build_hierarchy_tree(virnestmg_df)
message(sprintf("VirNest: %d tips | VirNest-MG: %d tips", length(tree_virnest$tip.label), length(tree_virnestmg$tip.label)))

association = cbind(tree_virnestmg$tip.label, tree_virnest$tip.label)

message("aligning trees (cophylo, tip.rotate=TRUE) -- this can take a while for ~900 tips...")
cophylo_obj = cophylo(tree_virnestmg, tree_virnest, assoc = association, tip.rotate = TRUE)

families = sort(unique(family_of))
palette_src = c(brewer.pal(8, "Set1"), brewer.pal(8, "Set2"), brewer.pal(8, "Set3"),
                 brewer.pal(8, "Dark2"), brewer.pal(8, "Accent"), brewer.pal(8, "Pastel1"))
family_colors = setNames(colorRampPalette(palette_src)(length(families)), families)

link_col = family_colors[family_of[cophylo_obj$trees[[1]]$tip.label]]

out_path = file.path(PAPER_CODE, "results/figures/simulation/hierarchies_comparison_tanglegram.pdf")
pdf(out_path, width = 14, height = 20)
plot(cophylo_obj, link.type = "curved", link.lty = "solid", link.col = link_col,
     fsize = 0.01, node.type = "n")
title(main = "VirNest-MG (left) vs VirNest (right) mHierarchy -- colored by true viral family",
      line = -1)
legend("bottomleft", legend = families, fill = family_colors, cex = 0.35, ncol = 3, bty = "n")
dev.off()
message(sprintf("saved -> %s", out_path))
