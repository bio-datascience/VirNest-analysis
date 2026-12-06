# Draws a figure of the manuscript (make paper; docs/PROJECT_MAP.md maps figures to scripts).
# plot_hierarchies_sankey.R
#
# Reproduces the ACTUAL published figure fig:full_genomes2
# (img/hierarchies_comparison.pdf, "Comparison of viral hierarchical
# structures"): a horizontal VirNest dendrogram on top, a thin true-family
# color strip, a dense ribbon-flow of one curve per genome connecting its
# position in VirNest's leaf order to its position in VirNest-MG's leaf
# order (colored by true family, thin + semi-transparent so same-family
# genomes landing near each other visually merge into solid bands), a
# second family color strip, a mirrored horizontal VirNest-MG dendrogram
# on the bottom, and a two-column family-name legend on the right.
#
# NOT a phytools::cophylo tanglegram (tried first, wrong layout entirely --
# cophylo draws left-right trees with straight tip-to-tip connectors, not
# top-bottom trees with a flowing ribbon band). Built here from base R
# graphics: ape::plot.phylo(direction="downwards"/"upwards") for the two
# dendrograms, tip pixel positions read back via ape's internal
# .PlotPhyloEnv (the standard technique for tanglegram-style figures in
# base R), and hand-drawn smoothstep ("S-curve") ribbon paths between them.
#
# @param genome_filter "small" (Autographiviridae+Chaseviridae, ~218
#   genomes -- fast, for verifying the layout) or "full" (the published
#   figure, and the default: the VirClust genomes as the paper defines them --
#   viral entries with a known genus, 1948 -- restricted to those with a known
#   family in a family with >=3 such genomes and present in both hierarchies:
#   860 genomes). Set via command-line arg or by editing GENOME_FILTER below.

library(readr)
library(dplyr)
library(tibble)
library(ape)
library(phytools)
library(RColorBrewer)

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PAPER_CODE = ROOT

args = commandArgs(trailingOnly = TRUE)
GENOME_FILTER = if (length(args) >= 1) args[1] else "full"

taxa = read_tsv(file.path(PAPER_CODE, "data/input/simulation/fullgenome/taxa_lineage.tsv"),
                 show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])
is_unknown_taxon = function(v) is.na(v) | grepl("unclassified|unassigned", v, ignore.case = TRUE)

if (GENOME_FILTER == "small") {
  target = taxa[taxa$family %in% c("Autographiviridae", "Chaseviridae"), , drop = FALSE]
} else {
  # VirClust genomes as the paper defines them: viral entries with a known genus (1948).
  # Without this, a phage with a family but no genus (KF005317.1) entered the figure.
  virclust = taxa[taxa$superkingdom == "Viruses" & !is_unknown_taxon(taxa$genus), , drop = FALSE]
  known_family = virclust[!is_unknown_taxon(virclust$family), , drop = FALSE]
  family_counts = table(known_family$family)
  keep_families = names(family_counts[family_counts >= 3])
  target = known_family[known_family$family %in% keep_families, , drop = FALSE]
}
message(sprintf("[%s] target genomes: %d", GENOME_FILTER, nrow(target)))

load_hierarchy = function(path) {
  read_csv(path, show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])
}
# Canonical staged layout (organize_data.py): simulation/<dataset>/<method>_<metric>/
# hierarchy/. The pre-reorg path was fullgenome_vcontact2_pronet_reuse_full/VirNest/
# vOTU/hierarchy/, which no longer exists -- "_full" was the UniFrac arm.
virnest_df = load_hierarchy(file.path(PAPER_CODE,
  "data/votus/simulation/fullgenome/virnest_unifrac/hierarchy/vOTU_DF_treshold_0.8.csv.gz"))
virnestmg_df = load_hierarchy(file.path(PAPER_CODE,
  "data/votus/simulation/fullgenome/virnestmg_unifrac/hierarchy/vOTU_DF_treshold_0.1.csv.gz"))

common_genomes = Reduce(intersect, list(rownames(target), rownames(virnest_df), rownames(virnestmg_df)))
message(sprintf("genomes common to family filter + both hierarchies: %d", length(common_genomes)))

virnest_df = virnest_df[common_genomes, , drop = FALSE]
virnestmg_df = virnestmg_df[common_genomes, , drop = FALSE]
family_of = target[common_genomes, "family"]
names(family_of) = common_genomes

build_hierarchy_tree = function(hierarchy_df) {
  level_cols = grep("^lev[0-9]+$", colnames(hierarchy_df), value = TRUE)
  level_cols = level_cols[order(as.integer(sub("^lev", "", level_cols)), decreasing = TRUE)]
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
message(sprintf("VirNest: %d tips | VirNest-MG: %d tips", Ntip(tree_virnest), Ntip(tree_virnestmg)))

# Each tree's own default plot.phylo() leaf order has no reason to align
# with the other tree's -- comparing two genuinely concordant trees with
# unaligned tip orders still looks like a tangled mess. First tried
# phytools::cophylo(tip.rotate=TRUE) for this -- confirmed by direct test
# (identical $edge/$tip.label before and after) that its rotation is used
# internally by plot.cophylo() only and isn't exposed on the returned tree
# objects, so reusing it here was a silent no-op. ape::rotateConstr(phy,
# constraint) is the right tool: it reorders $edge (not tip.label) to match
# a target tip order as closely as the tree's own topology allows --
# confirmed by direct test this actually changes plotted tip positions and
# improves rank correlation with the target order. Alternate a few rounds
# (each tree's newly-rotated order becomes the next target for the other)
# since a single one-directional pass only partially aligns them.
message("optimizing tip order (rotateConstr, alternating) to minimize ribbon crossings...")
# tree$tip.label is a fixed name<->index map, unaffected by rotation (only
# $edge changes) -- the actual left-to-right DISPLAY order after rotation
# has to be read off $edge directly, not from tip.label.
tip_display_order = function(tree) {
  tip_edges = tree$edge[tree$edge[, 2] <= Ntip(tree), 2]
  tree$tip.label[tip_edges]
}
for (iter in 1:4) {
  tree_virnestmg = rotateConstr(tree_virnestmg, constraint = tip_display_order(tree_virnest))
  tree_virnest = rotateConstr(tree_virnest, constraint = tip_display_order(tree_virnestmg))
}

# --- heights = VirNest rank levels (V-R) -------------
# The published version placed each node at its rank-rescaled TOPOLOGICAL height
# (edges to the farthest tip). as.phylo.formula collapses single-child nodes, so a
# group that persists unchanged over several levels becomes one node, and the
# topological height of a V-R k group then ranges from 1 to k+1 (verified: of the 62
# VirNest V-R 4 groups, 36 sat at height 1, 20 at 2, 5 at 3, 1 at 5). Levels were
# therefore NOT at fixed heights and could not be labelled.
#
# Here every internal node is placed at the level where its group is FORMED: the
# finest level k at which all its genomes share one group -> height k + 1 (genomes at
# 0, V-R 0 groups at 1, ..., root at n_levels + 1). Topology, tip order and nesting are
# unchanged; one level = one unit of height, so the axis stays ordinal (equal spacing
# per level) exactly as before, but now each horizontal line is a V-R level.
hierarchy_level_cols = function(hierarchy_df) {
  cols = grep("^lev[0-9]+$", colnames(hierarchy_df), value = TRUE)
  c(cols[order(as.integer(sub("^lev", "", cols)))], "lev_root")
}
level_heights = function(tree, hierarchy_df) {
  cols = hierarchy_level_cols(hierarchy_df)
  labs = as.matrix(hierarchy_df[tree$tip.label, cols, drop = FALSE])
  parts = prop.part(tree)                    # tip indices below each internal node
  node_h = vapply(parts, function(tips) {
    k = which(apply(labs[tips, , drop = FALSE], 2, function(v) length(unique(v)) == 1))[1]
    as.numeric(k)                            # k-th column = lev(k-1) -> height k
  }, numeric(1))
  h = c(numeric(Ntip(tree)), node_h)
  tree$edge.length = h[tree$edge[, 1]] - h[tree$edge[, 2]]
  stopifnot(all(tree$edge.length > 0))
  tree
}
message("placing nodes at their V-R level heights...")
tree_virnest = level_heights(tree_virnest, virnest_df)
tree_virnestmg = level_heights(tree_virnestmg, virnestmg_df)
N_LEV_VIRNEST = length(hierarchy_level_cols(virnest_df)) - 1     # numeric levels, root excluded
N_LEV_VIRNESTMG = length(hierarchy_level_cols(virnestmg_df)) - 1
message(sprintf("V-R levels: VirNest %d (V-R 0..%d) | VirNest-MG %d (V-R 0..%d)",
                N_LEV_VIRNEST, N_LEV_VIRNEST - 1, N_LEV_VIRNESTMG, N_LEV_VIRNESTMG - 1))

families = sort(unique(family_of))
palette_src = c(brewer.pal(8, "Set1"), brewer.pal(8, "Set2"), brewer.pal(8, "Dark2"), brewer.pal(8, "Accent"))
family_colors = if (length(families) <= 2) {
  c("Autographiviridae" = "#0072B2", "Chaseviridae" = "#D55E00")
} else {
  setNames(colorRampPalette(palette_src)(length(families)), families)
}
# Keep these two families consistent with the ProC figure (Fig 2), which shows
# only Autographiviridae and Chaseviridae. The ramp gave them green #51A84F and
# yellow #F0E231; yellow on white is too weak to carry a family, so both figures
# use the Okabe-Ito blue/vermillion pair instead.
for (f in c("Autographiviridae", "Zobellviridae"))
  if (f %in% names(family_colors))
    # Matched to Figure 2, which now shows Autographiviridae with Zobellviridae:
    # the two hierarchies interleave those families, so the pair highlighted here
    # is the pair that figure examines. Chaseviridae reverts to the ramp colour.
    family_colors[[f]] = c(Autographiviridae = "#0072B2", Zobellviridae = "#D55E00")[[f]]

# Herelleviridae sky blue, matching Figure 2 (ramp gave yellow #EFD835)
if ("Herelleviridae" %in% names(family_colors)) family_colors[["Herelleviridae"]] = "#56B4E9"
# Assiduviridae burgundy; the ramp blue #3881B0 sat within dE 11-12 of Vilmaviridae and Autographiviridae
if ("Assiduviridae" %in% names(family_colors)) family_colors[["Assiduviridae"]] = "#7B1E3A"

n = length(common_genomes)
out_path = file.path(file.path(ROOT, "results/figures/paper"), if (GENOME_FILTER == "full") "hierarchies_comparison.pdf" else sprintf("hierarchies_comparison_%s.pdf", GENOME_FILTER))
dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)

# Height was 12in against a 20in width, which left the ribbon band mostly empty and,
# once scaled to \textwidth in the paper, shrank every label by a factor of three. A
# shorter page spends the same width on less dead space, so the figure reads larger.
FIG_W = if (GENOME_FILTER == "small") 10 else 20
FIG_H = if (GENOME_FILTER == "small") 9 else 10.5

# Vertical budget. Both dendrograms are deep with few nodes near the root and dense
# structure near the tips, so at the old 28% per tree the informative lower levels were
# crushed into a thin band above the colour strip while long root edges took the rest.
# Trees now get 34% each, paid for out of the ribbon band, which was largely empty.
# Combined with the taller page this is ~42% more absolute height per tree than before.
TOP_TREE   = c(0.660, 1.000)
TOP_STRIP  = c(0.630, 0.657)
RIBBON     = c(0.370, 0.630)
BOT_STRIP  = c(0.343, 0.370)
BOT_TREE   = c(0.000, 0.340)
pdf(out_path, width = FIG_W, height = FIG_H, bg = "white", pointsize = 12 * 1.2)  # text ~6 pt at 6.7 in

# CRITICAL: plot.phylo() does not set xaxs, so R pads its x-range by 4% on each side,
# while the colour strips and the ribbon panel below use xaxs="i" and get no padding.
# Same xlim, different padding -- so every dendrogram leaf sat inset from its own
# genome cell. The tree looked unaligned to the strip because it was. Setting xaxs="i"
# globally puts all four panels on one user-to-device mapping.
par(xaxs = "i", yaxs = "i")
# No figure title inside the image: BMC asks for figure titles in the manuscript, not in
# the graphic file. The top outer margin only has to clear the bold "VirNest" label.
par(oma = c(3, 0, 2.5, 0))
# 39 family names at legible size need a wider column than 0.20, or the right-hand
# ones (Mesyanzhinovviridae, Orlajensenviridae, ...) are clipped at the page edge.
layout_widths = c(0.68, 0.32)
layout(matrix(c(1, 2), nrow = 1), widths = layout_widths)

# --- left: trees + ribbon ---
LEFT_MAR = 5.5   # lines; room for the bold V-R labels (all left panels share it)
par(mar = c(0, LEFT_MAR, 1, 1))

# Draws the dendrogram with a faint guide line and a bold "V-R k" label at each level
# height. Guides are drawn first and the tree re-plotted on top, so horizontal branches
# lying on a guide stay black. The y position of height h is interpolated from ape's
# own tip/root coordinates, so it is correct for either direction.
LEVEL_LABEL_CEX = 1.25
BOLD_FAMILIES = c("Suoliviridae", "Herelleviridae")   # the two families of Figure 2
plot_tree_with_levels = function(tree, direction, n_levels) {
  fig_now = par("fig")
  plot(tree, direction = direction, show.tip.label = FALSE, edge.width = 0.3,
       x.lim = c(0.5, n + 0.5), edge.color = "transparent")
  pp = get("last_plot.phylo", envir = ape:::.PlotPhyloEnv)
  y_tip = pp$yy[1]; y_root = pp$yy[Ntip(tree) + 1]
  h_root = max(node.depth.edgelength(tree))   # root height (= n_levels + 1 here)
  y_of = function(h) y_tip + (y_root - y_tip) * h / h_root
  ys = y_of(seq_len(n_levels))               # V-R k at height k + 1
  par(fig = fig_now, new = TRUE)
  plot(tree, direction = direction, show.tip.label = FALSE, edge.width = 0.3,
       x.lim = c(0.5, n + 0.5))
  par(xpd = NA)
  # no guide lines across the tree; short ticks at the left edge only
  segments(0.5 - 0.006 * n, ys, 0.5, ys, col = "black", lwd = 0.8)
  text(0.5 - 0.009 * n, ys, sprintf("V-R %d", seq_len(n_levels) - 1), adj = c(1, 0.5),
       font = 2, cex = LEVEL_LABEL_CEX)
}

# top dendrogram (VirNest)
par(fig = c(0, layout_widths[1], TOP_TREE[1], TOP_TREE[2]), new = FALSE)
plot_tree_with_levels(tree_virnest, "downwards", N_LEV_VIRNEST)
par(srt = 0, xpd = NA)
mtext("VirNest", side = 3, line = 0.4, cex = 1.9, font = 2)
pp1 = get("last_plot.phylo", envir = ape:::.PlotPhyloEnv)
xx_virnest = setNames(pp1$xx[1:Ntip(tree_virnest)], tree_virnest$tip.label)

# bottom dendrogram (VirNest-MG)
par(fig = c(0, layout_widths[1], BOT_TREE[1], BOT_TREE[2]), new = TRUE)
plot_tree_with_levels(tree_virnestmg, "upwards", N_LEV_VIRNESTMG)
par(srt = 0, xpd = NA)
mtext("VirNest-MG", side = 1, line = 1, cex = 1.9, font = 2)
pp2 = get("last_plot.phylo", envir = ape:::.PlotPhyloEnv)
xx_virnestmg = setNames(pp2$xx[1:Ntip(tree_virnestmg)], tree_virnestmg$tip.label)

# outline the two Figure 2 families in both strips, to point the reader to them.
# One box per contiguous run of a family in the strip order; runs shorter than MIN_RUN genomes
# (isolated slivers) are not boxed. Each run is logged so nothing is hidden silently.
MIN_RUN = 3
box_family_runs = function(xx, strip_name) {
  for (f in BOLD_FAMILIES) {
    pos = sort(xx[family_of[names(xx)] == f])
    if (!length(pos)) next
    brk = c(0, which(diff(pos) > 1), length(pos))
    for (j in seq_len(length(brk) - 1)) {
      run = pos[(brk[j] + 1):brk[j + 1]]
      boxed = length(run) >= MIN_RUN
      message(sprintf("  %s %-15s run %d-%d (%d genomes)%s", strip_name, f, min(run), max(run),
                      length(run), if (boxed) " boxed" else " not boxed"))
      if (boxed) rect(min(run) - 0.5, -0.14, max(run) + 0.5, 1.14, border = "black", lwd = 2.4, col = NA, xpd = NA)
    }
  }
}

# color strips
par(fig = c(0, layout_widths[1], TOP_STRIP[1], TOP_STRIP[2]), new = TRUE, mar = c(0, LEFT_MAR, 0, 1))
plot(NA, xlim = c(0.5, n + 0.5), ylim = c(0, 1), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
rect(xx_virnest - 0.5, 0, xx_virnest + 0.5, 1, col = family_colors[family_of[names(xx_virnest)]], border = NA)
box_family_runs(xx_virnest, "top")

par(fig = c(0, layout_widths[1], BOT_STRIP[1], BOT_STRIP[2]), new = TRUE, mar = c(0, LEFT_MAR, 0, 1))
plot(NA, xlim = c(0.5, n + 0.5), ylim = c(0, 1), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
rect(xx_virnestmg - 0.5, 0, xx_virnestmg + 0.5, 1, col = family_colors[family_of[names(xx_virnestmg)]], border = NA)
box_family_runs(xx_virnestmg, "bottom")

# ribbon flow
par(fig = c(0, layout_widths[1], RIBBON[1], RIBBON[2]), new = TRUE, mar = c(0, LEFT_MAR, 0, 1))
plot(NA, xlim = c(0.5, n + 0.5), ylim = c(0, 1), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")

sankey_curve_x = function(x0, x1, n_pts = 40) {
  t = seq(0, 1, length.out = n_pts)
  ease = 3 * t^2 - 2 * t^3
  x0 + (x1 - x0) * ease
}
t_seq = seq(0, 1, length.out = 40)
# 0.2 washed the band out to near-white at this genome count; at 0.32 the family bands
# were still faint against white. Ribbons are what a reader traces to judge concordance,
# so they need to carry colour -- lwd goes up with alpha for the same reason.
alpha = if (n > 400) 0.5 else 0.6
RIBBON_LWD = if (n > 400) 0.55 else 0.8
for (g in common_genomes) {
  x_top = xx_virnest[g]; x_bot = xx_virnestmg[g]
  xs = sankey_curve_x(x_top, x_bot)
  ys = 1 - t_seq
  col = family_colors[family_of[g]]
  col_alpha = adjustcolor(col, alpha.f = alpha)
  lines(xs, ys, col = col_alpha, lwd = RIBBON_LWD)
}

# --- right: legend ---
par(fig = c(layout_widths[1], 1, 0, 1), new = TRUE, mar = c(1, 0, 1, 0))
plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
# Family names are the only text a reader must actually read here, and at cex 0.6
# on a 20in page scaled to \textwidth they were illegible.
legend("center", legend = families, fill = family_colors, cex = 1.3,
       ncol = if (length(families) > 15) 2 else 1, bty = "n", title = "Viral family",
       title.cex = 1.6, title.font = 2, y.intersp = 1.15, x.intersp = 0.9,
       text.font = ifelse(families %in% BOLD_FAMILIES, 2, 1))


dev.off()
message(sprintf("saved -> %s", out_path))
