# Draws a figure of the manuscript (make paper; docs/PROJECT_MAP.md maps figures to scripts).
#' Draw the legend as separate themed blocks beneath the panels.
#'
#' It previously sat in a column at the right edge, centred vertically over the
#' whole figure -- so it lined up with panel (b) alone, left the bands beside (a)
#' and (c) empty, and cost about 15% of the figure width the matrices could use.
#' Two flat rows below were better but still ran three unrelated encodings into
#' one list: the family strip, the matrix, and the function strip mean different
#' things and are read at different moments. Each now gets a headed block.
#'
#' Each block is `list(title, x, colw, ncol, items)`; items are `list(lab, col)`.
draw_legend_blocks = function(blocks) {
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")

  # Geometry first, drawing second: each block is measured from its own content
  # so the row can be centred as a whole. The x given in the block list is
  # ignored -- fixed origins left the legend hanging to the left of the figure.
  GAP = 0.09
  geom = lapply(blocks, function(b) {
    item_w = max(vapply(b$items, function(it)
                   0.017 + strwidth(it$lab, cex = LEGEND_CEX), numeric(1)))
    # Column pitch follows the widest label plus a small gutter, rather than a
    # hard-coded width: at 0.25 the two columns of the function block sat far
    # enough apart to read as two separate legends instead of one.
    colw  = if (b$ncol > 1) item_w + 0.025 else 0
    body  = item_w + (b$ncol - 1) * colw
    list(item_w = item_w, colw = colw,
         w = max(body, strwidth(b$title, cex = LEGEND_HEAD_CEX)), body = body)
  })
  total = sum(vapply(geom, `[[`, numeric(1), "w")) + GAP * (length(blocks) - 1)
  x0    = max(0, (1 - total) / 2)

  for (k in seq_along(blocks)) {
    b = blocks[[k]]; g = geom[[k]]
    # Centre the heading over its own block, and the block body under it.
    text(x0 + g$w / 2, 1.02, b$title, adj = c(0.5, 1), cex = LEGEND_HEAD_CEX,
         font = 2, col = "black", xpd = NA)
    bx = x0 + (g$w - g$body) / 2
    per_col = ceiling(length(b$items) / b$ncol)
    # Rows are laid out from a fixed top with a fixed pitch, sized so the
    # deepest block (four rows) still lands inside the region.
    for (i in seq_along(b$items)) {
      cc = (i - 1) %/% per_col
      rr = (i - 1) %% per_col
      x = bx + cc * g$colw
      y = 0.68 - rr * 0.25
      rect(x, y - 0.085, x + 0.011, y + 0.085,
           col = b$items[[i]]$col, border = NA, xpd = NA)
      text(x + 0.017, y, b$items[[i]]$lab, adj = c(0, 0.5), cex = LEGEND_CEX, xpd = NA)
    }
    x0 = x0 + g$w + GAP
  }
  invisible(NULL)
}


# plot_procs_heatmap_with_hierarchy.R
#
# Manuscript Figure 2 (fig:full_genomes1): the ProC presence-absence matrix for
# Autographiviridae + Chaseviridae, drawn under the real protein hierarchy T_p,
# at three levels of aggregation.
#
# REBUILT 2026-09-08 against the July draft (img/ProCo_full_overlap.pdf), which
# was better than the version that replaced it. Three things were restored:
#
#  1. PROTEIN-FUNCTION ANNOTATION. The previous header of this script asserted
#     "no protein-function annotation data available in this pipeline's output".
#     That was wrong: protein_mapping.csv carries a `keywords` column with real
#     annotations for 437k proteins, from which a consensus function per ProC is
#     derivable (~17k ProCs get one). The July figure labelled these by hard-coded
#     ProC id (lev110totlen1D21 -> DNA Ligase); those ids are keyed to the old
#     hierarchy and no longer resolve, so labels are derived from the member
#     proteins instead, which survives hierarchy revisions.
#  2. REAL AGGREGATION. The panels were lev0 / lev8 / lev6 -- 943 / 429 / 567
#     ProCs, i.e. barely aggregated AND ordered coarse-before-fine. They are now
#     lev0 / lev2 / lev4 -- 384 / 125 / 40 columns -- over the LARGEST PROTEIN
#     COMPONENT only, so the tree is one nested hierarchy and the co-occurrence
#     blocks actually appear.
#  4. FOUR-COLOUR FUNCTION STRIP instead of arrows. The arrow version marked
#     three hand-picked ProC pairs and its labels collided; the strip classes
#     EVERY column (three commonest functions, red for no annotation, neutral
#     otherwise). NOTE the strip is ILLUSTRATION, NOT EVIDENCE: 21 of 384
#     columns are unannotated at lev0, 3 of 125 at lev2 and 1 of 40 at lev4,
#     but a size-matched null that shuffles WHICH ProCs are unannotated over the
#     same partition reproduces those counts exactly (p = 0.63 and 0.93; see
#     validate_annotation_transfer.R). The descent is background coarsening.
#     The defensible claim is the held-out one from the same script: leave-one-out
#     transfer over lev2 groups recovers a ProC's function for 41.4% of 309
#     predictable ProCs against a 6.6% base rate, a 6.3x lift.
#  3. BOTH AXES LABELLED, as n_vg / p_r, and no in-figure title (the caption
#     carries it).
#
# Paths also corrected: inputs were read from data/votus/simulation/
# fullgenome_vcontact2_pronet_reuse_full/VirNest/..., a pre-reorg location that
# no longer exists, so this script could not run at all.

suppressMessages({ library(readr); library(dplyr); library(tibble); library(ape) })
Sys.setenv("VROOM_CONNECTION_SIZE" = "5000000")  # the PA matrix is 6365 columns wide

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
REPO = ROOT
BASE = file.path(REPO, "data/votus/simulation/fullgenome/virnest_unifrac/intermediate")
PROTEIN_MAPPING = file.path(INPUT_DIR, "simulation/fullgenome/vcontact2_network/protein_mapping.csv.gz")

# --- palette --------------------------------------------------------------
# Replaces the pale-blue/crimson pair. Presence is one saturated ink on a near
# neutral ground, so the matrix reads as marks on paper rather than two
# competing colours, leaving the family strip free to carry its own hues.
COL_ABSENT  = "#141414"      # near-black ground
COL_PRESENT = "#FDE725"      # viridis yellow: maximum contrast on black
# The two example ProCs traced through the panels (see EXAMPLES below).
COL_EXAMPLE = c(known = "#4FC3F7", unknown = "#FF7043")
# Taken from the full-genome hierarchy figure (plot_hierarchies_sankey.R) so the
# same family is the same colour in both figures: that script builds
# colorRampPalette(Set1|Set2|Dark2|Accent)(31) over the alphabetically sorted
# families with >=3 genomes, which puts Autographiviridae at #51A84F and
# Chaseviridae at #F0E231. Hard-coded rather than recomputed, since this figure
# uses two of those 31 and should not depend on the other 29.
# Okabe-Ito blue / vermillion: colour-blind safe, high contrast against each
# other and against the near-black matrix, and they print. The previous pair was
# taken from the sankey ramp (green #51A84F / yellow #F0E231); yellow on white is
# weak, so BOTH figures now override those two families with these values --
# see the matching block in plot_hierarchies_sankey.R.
# Autographiviridae and Zobellviridae, not Chaseviridae. Both hierarchies place
# Zobellviridae INSIDE the Autographiviridae block of the full-genome comparison
# (VirNest merges them at level 4, VirNest-MG at level 2), whereas Chaseviridae
# only sits next to that block in the leaf order and shares no group with it
# below the root. The pair shown here is therefore the one the method actually
# groups, and the one whose shared protein content is worth looking at.
# Suoliviridae (crAss-like, Crassvirales) and
# Herelleviridae replace Autographiviridae / Zobellviridae. The Okabe-Ito pair is
# kept; NOTE it no longer matches plot_hierarchies_sankey.R, whose override block
# names the old two families only.
# Figure 3 colours (colorRampPalette over its 30 sorted families).
FAMILY_COLORS = c(Suoliviridae = "#E7B9A0", Herelleviridae = "#56B4E9")   # sky blue, no clash with the yellow "present" cells
# 19 Nov (PI): no protein-function strip above the matrices
SHOW_FUNC_STRIP = FALSE
# Width of the family colour strip, now on the LEFT of the matrix, as a fraction
# of the figure width; the family names are written beside it, per block.
FAMILY_STRIP_W = 0.014
# Vertical room above the root, in tree-height units. The stacked function
# labels that used to live here are gone -- they were a SECOND annotation system
# competing with the colour strip on the same axis, and because they were chosen
# by prevalence while the strip is coloured by function frequency, every labelled
# column in the finest panel was a neutral "other function" one and no coloured
# column was ever named. A reader could only conclude the labels named the
# colours. The strip is now the only annotation, so this is just clearance for
# the root edge.
LABEL_BAND = 0.4
# Drop ProCs carried by fewer than this many genomes. The July draft used 5,
# which was needed when the panel drew ProCs from all 1496 components. Keeping
# only the largest component already removes the confetti -- it leaves 5708
# ProCs, of which just 384 occur in any of these 218 genomes -- so the cut is
# now 1: every ProC the clade actually carries is shown, singletons included.
# That matters for this figure specifically, because the unannotated ProCs are
# concentrated in the low-prevalence tail that a cutoff of 5 removed.
MIN_GENOMES = 1
# Protein components. lev11 is the component level: its smallest group holds
# exactly 60 proteins, matching the pipeline's --min-component-size 60, which
# confirms it rather than assuming it. The figure keeps ONLY THE LARGEST
# component, so the tree above the matrix is one genuinely nested hierarchy
# rather than a union of components hanging off a shared root -- that union is
# what made the earlier dendrogram read as a comb, since each component
# terminated at its own depth.
LARGEST_COMPONENT_ONLY = TRUE
# A colour strip between each dendrogram and its matrix replaces the paired
# arrows of the previous version, which collided with the function labels and
# marked only three hand-picked ProCs. Every plotted column falls in one of four
# classes: the three most frequent consensus functions in the finest panel take
# a colour each, and any ProC with NO consensus function at all is red. Anything
# else stays neutral. Reading the strip down the three panels is the argument:
# red columns in (a) sit beside coloured ones, and by (b)/(c) they have been
# absorbed into a coloured group -- an unannotated ProC acquiring a candidate
# function purely by hierarchical proximity.
#
# The three functions are chosen from the data rather than hard-coded, so they
# survive a change of filter or level; hard-coded ProC ids did not, and silently
# vanished from the figure when the hierarchy was recomputed.
# Typography, matched to Figures 5-7. In base graphics cex multiplies the device
# pointsize (12 here), so cex = pt/12. This canvas is 13 in wide, the same as the
# abundance panels, so no page-scale correction is needed -- unlike the DA panel,
# which is saved at 19 in and therefore scales its fonts by 19/13.
#   tags 15 pt, panel titles 15, axis titles 12.5, legend titles 12.5, text 11.5
AXIS_CEX   = 12.5 / 12
PANEL_CEX  = 15.0 / 12
SUB_CEX    = 15.0 / 12   # panel title: the hierarchy and its rank, nothing else
LEGEND_CEX = 11.5 / 12
LEGEND_HEAD_CEX = 12.5 / 12
INSET_TEXT_CEX  = 11.5 / 12
INSET_LABEL_CEX = 12.5 / 12
# Five coloured functions rather than three. With three, a group holding two
# different functions that were both outside the top three collapsed into a
# single neutral block, so the stacking the strip exists to show could not
# appear. Five hues that stay separable from each other, from the red "no
# annotation" class, and from the two family colours on the other strip.
N_FOCUS     = 5
COL_FOCUS   = c("#1B7F79",   # teal
                "#6A4C93",   # purple
                "#E09F3E",   # amber
                "#4F7942",   # forest
                "#8C5A3C")   # sienna
COL_UNKNOWN = "#E4002B"    # no member protein carries an informative annotation
COL_OTHER   = "#D9D5CC"    # annotated, but not one of the focus functions
COL_TRACK_BG = "#F2F0EA"   # ground of the unannotated-share track
# Stacking order, bottom to top: unannotated sits against the matrix where it is
# easiest to spot, the focus functions above it, neutral on top. Fixed for every
# panel so a column's profile can be compared with its neighbour's by eye.

#' Collapse near-synonymous free-text keywords onto one label.
#'
#' The annotations are uncontrolled free text: 714 distinct labels over the 4177
#' annotated proteins in these ProCs, so the five commonest covered only 22% of
#' them and everything else fell into the neutral class -- a group holding two
#' different functions showed as one grey block, and the strip could not display
#' the mixture it exists to display. The fragmentation is mostly clerical:
#' "HNH endonuclease", "putative HNH endonuclease" and "HNH homing endonuclease"
#' are one thing written three ways, as are "tail fiber protein" and "putative
#' tail fiber protein" -- which the legend was showing side by side as two
#' separate colours.
#'
#' Stripping hedges and merging obvious synonyms takes 714 labels to 454 and
#' lifts top-5 coverage from 22% to 48% of annotated proteins. It is a lexical
#' normalisation, not a functional ontology: it never merges two labels that name
#' different proteins, so no biological claim rides on it.
normalise_keyword = function(x) {
  x = tolower(trimws(x))
  x = gsub("^(putative|probable|predicted|possible) +", "", x)
  x = gsub(" +(domain-containing protein)$", "", x)
  x = gsub("^.*hnh.*endonuclease.*$",        "HNH endonuclease", x)
  x = gsub("^.*tail fiber.*$",               "tail fiber protein", x)
  x = gsub("^.*dna polymerase.*$",           "DNA polymerase", x)
  x = gsub("^.*rna polymerase.*$",           "RNA polymerase", x)
  x = gsub("^.*terminase.*large.*$",         "terminase large subunit", x)
  x = gsub("^.*(lysozyme|amidase|endolysin).*$", "lysin / lysozyme", x)
  x = gsub("^.*(major capsid|head protein).*$",  "capsid / head", x)
  x = gsub("^.*tail (tubular|tape|sheath|assembly|completion).*$", "tail structural", x)
  trimws(x)
}

taxa = read_tsv(file.path(REPO, "data/input/simulation/fullgenome/taxa_lineage.tsv"),
                show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])
target = taxa[taxa$family %in% names(FAMILY_COLORS), , drop = FALSE]

pa = read_csv(file.path(BASE, "presence_absence/DF_Presence_absence_treshold_2.csv.gz"),
              show_col_types = FALSE) %>% column_to_rownames(var = colnames(.)[1])
genomes = intersect(rownames(target), colnames(pa))
sub0 = t(pa[, genomes]); sub0 = (sub0 > 0) * 1
n_before = ncol(sub0)

family_of = target[genomes, "family"]
# within Herelleviridae, the five Spounavirinae genomes (Siminovitchvirus x3,
# Okubovirus x2) come last: both genome hierarchies separate them from the other 59 (Fig. 3;
# VirNest-MG joins them only at V-R 7). A thin white line marks the boundary.
SUBGROUP = c("FJ230960.1", "KC595512.2", "KC595513.2", "KF554508.2", "KF669649.1")
row_order = order(factor(family_of, levels = names(FAMILY_COLORS)), genomes %in% SUBGROUP)
genomes_ordered = genomes[row_order]; family_ordered = family_of[row_order]
N_SUB = sum(genomes_ordered %in% SUBGROUP)
stopifnot(N_SUB == 5, all(tail(genomes_ordered, N_SUB) %in% SUBGROUP))
sub0 = sub0[genomes_ordered, ]
message(sprintf("genomes: %d | finest ProCs: %d", length(genomes), ncol(sub0)))

# DF_result_PCs is a PROTEIN-level table: first column is a protein accession,
# lev0 is the ProC it belongs to. Keep the full membership for the function join
# below, then collapse to one row per ProC for the tree/aggregation work.
proc_members = read_csv(file.path(BASE, "procs/DF_result_PCs.csv.gz"), show_col_types = FALSE)
names(proc_members)[1] = "protein_id"

# --- filter the PROTEIN COMPONENTS (not the ProCs) -------------------------
comp_size = proc_members %>% count(lev11, name = "n_proteins")
keep_components = if (LARGEST_COMPONENT_ONLY)
  comp_size$lev11[which.max(comp_size$n_proteins)] else comp_size$lev11
keep_procs = proc_members$lev0[proc_members$lev11 %in% keep_components]
sub0 = sub0[, colnames(sub0) %in% keep_procs, drop = FALSE]
message(sprintf("components: kept %d of %d (largest holds %d proteins), %d -> %d ProCs",
                length(keep_components), nrow(comp_size),
                max(comp_size$n_proteins), n_before, ncol(sub0)))
sub0 = sub0[, colSums(sub0) >= MIN_GENOMES, drop = FALSE]
message(sprintf("  then prevalence (>= %d genomes): %d ProCs", MIN_GENOMES, ncol(sub0)))

lineage = proc_members %>% column_to_rownames(var = "protein_id")
lineage = lineage %>% distinct(across(everything())) %>% distinct(lev0, .keep_all = TRUE)
rownames(lineage) = lineage$lev0
lineage = lineage[colnames(sub0), ]

# --- consensus protein function per ProC ----------------------------------
# One label per ProC: the most frequent non-hypothetical keyword among its member
# proteins. Accession-like strings and "hypothetical protein" are dropped, since
# neither tells a reader anything.
message("deriving consensus protein function per ProC...")
# Join on protein_id -- NOT on protein_mapping$cluster, which holds vConTACT2 PC
# ids (PC_006182) while VirNest ProCs are ProC_lev0_N. Joining on cluster returned
# NA for every label, which is why the annotations silently failed to appear.
# All 329,246 proteins in DF_result_PCs match protein_mapping$protein_id.
pm = read_csv(PROTEIN_MAPPING, show_col_types = FALSE, col_types = cols(.default = col_character()))
pm$keywords = normalise_keyword(gsub("\\s+", " ", pm$keywords))
informative = !is.na(pm$keywords) & grepl("[a-z]{3,}", pm$keywords) &
  !grepl("^hypothetical", pm$keywords) & !grepl("^putative$", pm$keywords) &
  !grepl("_gp[0-9]+", pm$keywords) &          # phage gene names, not functions
  !grepl("^[a-z]{2}[0-9]+(\\.[0-9]+)?(_[0-9]+)?$", pm$keywords)
fun_of = proc_members %>%
  select(protein_id, lev0) %>%
  inner_join(pm[informative, c("protein_id", "keywords")], by = "protein_id") %>%
  count(lev0, keywords, sort = TRUE) %>%
  group_by(lev0) %>% slice_head(n = 1) %>% ungroup()
fun_of = setNames(fun_of$keywords, fun_of$lev0)

# Presentation casing: the source keywords are lower-cased for matching, but a
# figure should read "DNA ligase", not "dna ligase".
tidy_label = function(x) {
  x = gsub("\\b(dna|rna|atp|gtp|nad|hnh|duf[0-9]+|vii|iii|ii)\\b", "\\U\\1", x, perl = TRUE)
  paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
}
fun_of = setNames(tidy_label(unname(fun_of)), names(fun_of))
proc_size = setNames(proc_members %>% count(lev0) %>% pull(n),
                     proc_members %>% count(lev0) %>% pull(lev0))
n_unknown = sum(!colnames(sub0) %in% names(fun_of))
message(sprintf("  ProCs with a consensus function: %d (of %d in this subset)",
                ncol(sub0) - n_unknown, ncol(sub0)))
message(sprintf("  ProCs with NO consensus function (red in the strip): %d", n_unknown))

# The three colours of the strip: the most frequent consensus functions among
# the plotted ProCs, so the strip marks recurring modules that are actually
# present rather than functions chosen before the filters were known.
# Three named functions carry colour; everything else annotated is neutral.
#
# They were picked automatically before -- the five commonest consensus functions
# in the finest panel -- which put five hues plus a neutral plus a red on the same
# tree and left it hard to read. Three is what a reader can hold at once, and
# these three are the interpretable cases: a replication enzyme, a lysis enzyme
# and a nuclease domain, one tight in the hierarchy and two dispersed, which is
# the contrast the panel exists to show.
#
# Named explicitly rather than derived, so the figure cannot silently change its
# colours when the data or the filters change; the check below fails loudly if a
# name stops matching what the keyword normalisation produces.
FOCUS = c("DNA polymerase", "Lysin / lysozyme", "HNH endonuclease")
COL_FOCUS_NAMED = c("DNA polymerase"    = "#4F7942",   # forest
                    "Lysin / lysozyme"  = "#6A4C93",   # purple
                    "HNH endonuclease"  = "#E09F3E")   # amber
present = FOCUS %in% unname(fun_of)
if (!all(present))
  stop("focus function(s) absent from the annotations: ",
       paste(FOCUS[!present], collapse = ", "))
STRIP_COLORS = COL_FOCUS_NAMED[FOCUS]
focus_n = vapply(FOCUS, function(f)
  sum(fun_of[intersect(colnames(sub0), names(fun_of))] == f), numeric(1))
message(sprintf("  coloured functions: %s",
                paste(sprintf("%s (%d ProCs)", FOCUS, focus_n), collapse = ", ")))

# Branches take the ANNOTATED composition of their subtree. The unannotated share
# is a property of the annotations, not of the hierarchy, so it belongs in the
# caption rather than as a colour that would dominate every branch.
# Strip and branches share one class set, so a bar and the branch above it can
# never tell different stories. Both are normalised over the column's ANNOTATED
# proteins; the unannotated share is a property of the annotations rather than of
# the hierarchy and is reported in the caption instead of drawn.
STRIP_LEVELS  = c(FOCUS, "other")
STRIP_PALETTE = c(unname(STRIP_COLORS[FOCUS]), COL_OTHER)
EDGE_LEVELS   = STRIP_LEVELS
EDGE_PALETTE  = STRIP_PALETTE

# --- protein-level composition per ProC -----------------------------------
# The strip is the composition of a column over the PROTEINS inside it, at every
# level. Counting leaf ProCs instead made panel (a) degenerate -- one column is
# one ProC there, so every bar was solid and the finest panel carried no
# composition information at all -- and it weighted a 60-protein ProC exactly
# like a 4000-protein one at the coarse levels. Counting proteins gives one
# definition that applies unchanged to all three panels, and makes the height of
# the red band read directly as the unannotated fraction of that protein group.
#
# A protein counts as unannotated when its keyword fails the same informativeness
# test used for the ProC consensus, so "hypothetical protein" and gene-name
# strings land in the red band rather than being silently dropped.
informative_kw = setNames(tidy_label(pm$keywords[informative]), pm$protein_id[informative])
prot_class = proc_members %>% select(protein_id, lev0) %>% filter(lev0 %in% colnames(sub0))
prot_class$fn = unname(informative_kw[prot_class$protein_id])
# Unannotated proteins are folded into "other". They were a class of their own
# through several versions and every arrangement of it was a compromise: drawn
# proportionally it swamped the bars, since a median 55% of these proteins carry
# no informative keyword; drawn only when a column was ENTIRELY unannotated it
# was the one class not proportional, so it vanished between panels instead of
# shrinking; given its own track it was consistent but reduced to a sliver. Put
# with "other" it needs none of that -- the bar means "share of this group's
# proteins that are X", every class obeys the same rule, and no column can come
# out empty. The unannotated fraction itself is a property of the annotations
# rather than of the hierarchy, so it belongs in the caption.
prot_class$cls = ifelse(!is.na(prot_class$fn) & prot_class$fn %in% FOCUS,
                        prot_class$fn, "other")
CLASS_COUNTS = unclass(table(factor(prot_class$lev0, levels = colnames(sub0)),
                             factor(prot_class$cls, levels = STRIP_LEVELS)))
# Kept separately, only so the share can still be reported.
UNANN_COUNTS = as.integer(table(factor(prot_class$lev0[is.na(prot_class$fn)],
                                       levels = colnames(sub0))))
names(UNANN_COUNTS) = colnames(sub0)
TOTAL_COUNTS = rowSums(CLASS_COUNTS)
# The BARS are shares of all proteins, so "other" carries the unannotated ones.
# The BRANCHES are shaded by purity, and purity computed the same way would be
# capped by that 55%: no subtree could reach saturation and every branch faded to
# grey. Edges therefore use the annotated proteins only -- the bar answers "how
# much of this group is X", the branch answers "of what is known here, how
# consistently is it X".
EDGE_COUNTS = CLASS_COUNTS
EDGE_COUNTS[, "other"] = pmax(0, EDGE_COUNTS[, "other"] - UNANN_COUNTS)
# cls no longer carries a "no annotation" level (it was folded into "other"),
# so the share has to come from fn, which is NA exactly when unannotated.
message(sprintf("  strip is protein-weighted: %d proteins in the plotted ProCs, %.0f%% unannotated",
                nrow(prot_class), 100 * mean(is.na(prot_class$fn))))


# The pruned tree reads as a comb not because the hierarchy is flat but because
# its tips STOP AT DIFFERENT DEPTHS: of the 214 plotted ProCs, 4 sit one edge
# below the root and 46 sit seven edges below, so short stubs terminate at every
# level and the bottom of the panel fills with ragged strokes.
#
# An earlier version rescaled by height-above-leaves, which equalised the spacing
# between levels but left the tips ragged, so the comb survived. Spacing by DEPTH
# FROM THE ROOT instead, and stretching each terminal edge until every tip lands
# on one baseline, puts each protein component all the way down against its
# heatmap column: the terminal edge becomes the leader line joining a ProC to its
# own column. Topology and tip order are untouched -- only edge lengths change,
# which makes the vertical axis ordinal (levels from the root) rather than
# proportional to merge distance.
#' Tip order as ape will actually lay it out, without drawing anything.
#' plot.phylo() walks the tree cladewise, so the tips in cladewise edge order
#' are the tips left-to-right.
plotted_tip_order = function(tree) {
  tr = reorder(tree, "cladewise")
  tips = tr$edge[, 2][tr$edge[, 2] <= Ntip(tr)]
  tr$tip.label[tips]
}

#' Rotate a coarse tree so its groups run in the same left-to-right order as
#' their member ProCs do in the finest panel.
#'
#' Without this the figure is unreadable in the one direction it is built to be
#' read. tree_a comes from keep.tip() and inherits the Newick tip order, while
#' the coarse trees are built by as.phylo() on factor levels and come out in
#' ALPHABETICAL group-id order -- so (a) and (b) were not merely unaligned but
#' anti-correlated (Spearman rho = -0.50 between (a)'s implied lev2 ordering and
#' (b)'s plotted one). "Tail tubular protein b" sat at the right edge of (a) and
#' the left edge of (b) and (c).
#'
#' Each group is placed at the mean position of its members in the reference
#' order and rotateConstr() then rotates internal nodes towards that sequence.
#' Only node rotations are applied -- topology and edge lengths are untouched,
#' so nothing about the hierarchy is misrepresented to make the panels line up.
constrain_to_reference = function(tree, level_col, ref_order) {
  ref_pos = setNames(seq_along(ref_order), ref_order)
  members = rownames(lineage)
  want = tapply(ref_pos[members], lineage[[level_col]], mean, na.rm = TRUE)
  want = names(sort(want))
  rotateConstr(tree, want[want %in% tree$tip.label])
}

align_tips_to_depth = function(tree) {
  n_tip = Ntip(tree)
  depth = node.depth.edgelength(compute.brlen(tree, 1))   # edges from the root
  floor_depth = max(depth[-(1:n_tip)]) + 1                # one level below the
                                                          # deepest internal node
  is_tip_edge = tree$edge[, 2] <= n_tip
  parent_depth = depth[tree$edge[, 1]]
  tree$edge.length = ifelse(is_tip_edge, floor_depth - parent_depth, 1)
  tree
}

aggregate_to_level = function(mat0, lineage, level_col) {
  agg = t(rowsum(t(mat0), group = lineage[colnames(mat0), level_col]))
  (agg > 0) * 1
}
build_coarse_tree = function(lineage, tip_level) {
  level_cols = grep("^lev[0-9]+$", colnames(lineage), value = TRUE)
  use = level_cols[as.integer(sub("^lev", "", level_cols)) >= as.integer(sub("^lev", "", tip_level))]
  use = use[order(as.integer(sub("^lev", "", use)), decreasing = TRUE)]
  df = lineage %>% distinct(across(all_of(c("lev_root", use))))
  as.phylo(as.formula(paste0("~", paste(c("lev_root", use), collapse = "/"))),
           data = data.frame(lapply(df, factor)))
}

#' Composition of a plotted column over the strip classes, as proportions of its
#' member PROTEINS.
#'
#' This replaces the majority vote the earlier version used, and the replacement
#' matters. A coarse column covers many leaf ProCs and a single colour had to
#' pick one function to stand for all of them -- so a group of ten ProCs in which
#' three shared a function and the other seven each carried a different one was
#' painted for those three, a 30% plurality drawn as if it described the group.
#' Guarding that with a 50% threshold only traded one distortion for another: it
#' silenced every genuinely mixed group and made heterogeneity invisible rather
#' than misleading. Showing the proportions removes the choice altogether -- there
#' is no threshold to justify and mixed groups look mixed.
#' The bar is normalised over the column's ANNOTATED proteins, not all of them.
#'
#' Including the unannotated ones swamped it: a median 54% of proteins in these
#' ProCs carry no informative keyword, so every column grew a red base half the
#' strip high and the functional composition was squeezed into slivers at the top
#' -- an honest number that made a bad strip, because it is nearly constant
#' across columns and so discriminates nothing. That share is reported in each
#' panel subtitle instead, where it reads as one number rather than as noise.
#'
#' Red therefore now means something sharper than "has unannotated proteins": the
#' column has NO annotated protein at all.
strip_profile = function(col_name, level_col) {
  members = if (level_col == "lev0") col_name else
    rownames(lineage)[lineage[[level_col]] == col_name]
  cnt = colSums(CLASS_COUNTS[members, , drop = FALSE])
  if (!sum(cnt)) return(setNames(numeric(length(STRIP_LEVELS)), STRIP_LEVELS))
  cnt / sum(cnt)
}

#' Share of a column's proteins carrying no informative annotation. Kept separate
#' from strip_profile() so the strip and the subtitle cannot drift apart.
unannotated_share = function(col_name, level_col) {
  members = if (level_col == "lev0") col_name else
    rownames(lineage)[lineage[[level_col]] == col_name]
  tot = sum(TOTAL_COUNTS[members])
  if (!tot) return(NA_real_)
  sum(UNANN_COUNTS[members]) / tot
}

#' Open a panel region whose user coordinates are cell-centred.
#'
#' Every region -- dendrogram, function strip, matrix, family strip -- uses the
#' SAME xlim of c(0.5, n_x + 0.5), which removes the half-cell offset image()
#' used to introduce by defaulting to xlim = range(1:n_x).
open_cell_region = function(n_x, n_y) {
  plot(NA, xlim = c(0.5, n_x + 0.5), ylim = c(0.5, n_y + 0.5),
       axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
}

#' Draw the presence/absence matrix as a filled ground plus one rect per PRESENT
#' cell only.
#'
#' Two earlier attempts failed in opposite directions. image(useRaster = FALSE)
#' emitted all 83,712 cells as separate polygons, and their anti-aliased edges
#' turned panel (a) into a grey mesh in which the seams carried as much visual
#' weight as the single-genome cells they were meant to separate.
#' rasterImage(interpolate = FALSE) removed the seams but the flag is only a
#' request: renderers that ignore it smooth the image, and the blur is worst
#' exactly where the raster is smallest -- panel (c) is 40 columns stretched
#' across ten inches.
#'
#' Only 2.4% of cells are present, so painting the ground once and drawing just
#' the presences is cheaper than either (about 2000 rects in panel (a)) and stays
#' fully vector: sharp at any zoom, no resolution to choose, and no reliance on
#' viewer behaviour. Neighbouring present cells share an edge, but they are the
#' same colour, so nothing shows there; the only anti-aliased boundaries left are
#' the real present/absent ones, which is correct rendering rather than a mesh.
draw_presence = function(mat, n_x, n_y) {
  open_cell_region(n_x, n_y)
  rect(0.5, 0.5, n_x + 0.5, n_y + 0.5, col = COL_ABSENT, border = NA)
  idx = which(mat == 1)
  if (!length(idx)) return(invisible(NULL))
  row = ((idx - 1) %% n_y) + 1          # mat row 1 is the TOP genome
  col = ((idx - 1) %/% n_y) + 1
  ybot = n_y - row + 0.5
  rect(col - 0.5, ybot, col + 0.5, ybot + 1, col = COL_PRESENT, border = NA)
  invisible(NULL)
}

#' Draw the function strip as one stacked bar per column, heights proportional
#' to how many of the column's leaf ProCs fall in each class. Runs are drawn per
#' column rather than merged, since neighbouring columns rarely share a profile.
draw_strip_stacked = function(profiles, cols) {
  n = ncol(profiles)
  open_cell_region(n, 1)
  for (j in seq_len(n)) {
    p = profiles[, j]
    k = which(p > 0)
    if (!length(k)) next
    top = cumsum(p[k]); bottom = c(0, head(top, -1))
    rect(j - 0.5, 0.5 + bottom, j + 0.5, 0.5 + top, col = cols[k], border = NA)
  }
  invisible(NULL)
}

#' Draw the legend as grouped rows beneath the panels.
#'
#' It previously sat in a column at the right edge, centred vertically over the
#' whole figure -- so it lined up with panel (b) alone, left the bands beside (a)
#' and (c) empty, and cost about 15% of the figure width that the matrices could
#' use. Below the panels it costs height only, and the rows can group the three
#' unrelated things the figure encodes instead of running them into one list.
draw_legend = function(rows, cex = LEGEND_CEX) {
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
  n_row = length(rows)
  sw = 0.013                                  # swatch width, npc
  for (r in seq_len(n_row)) {
    items = rows[[r]]
    y = 1 - (r - 0.5) / n_row
    step = 1 / length(items)
    for (i in seq_along(items)) {
      x = (i - 1) * step
      rect(x, y - 0.13, x + sw, y + 0.13,
           col = items[[i]]$col, border = NA, xpd = NA)
      text(x + sw + 0.007, y, items[[i]]$lab, adj = c(0, 0.5), cex = cex, xpd = NA)
    }
  }
  invisible(NULL)
}

#' Draw a one-cell-thick strip of arbitrary colours, horizontal or vertical.'
#' Runs of one colour are merged into a single rect so no seam can appear inside
#' a run -- with 205 consecutive Autographiviridae rows the family strip would
#' otherwise be 205 abutting rects of identical colour.
draw_strip = function(cols, horizontal = TRUE) {
  n = length(cols)
  if (horizontal) open_cell_region(n, 1) else open_cell_region(1, n)
  r = rle(cols)
  ends = cumsum(r$lengths); starts = ends - r$lengths + 1
  if (horizontal) {
    rect(starts - 0.5, 0.5, ends + 0.5, 1.5, col = r$values, border = NA)
  } else {
    rect(0.5, n - ends + 0.5, 1.5, n - starts + 1.5, col = r$values, border = NA)
  }
  invisible(NULL)
}

#' Draw a rectangular dendrogram with tip positions supplied by the caller.
#'
#' ape::plot.phylo() spaces tips evenly, which is exactly what breaks the
#' comparison between panels: a coarse group holding ten ProCs occupied ten of
#' 384 slots in (a) but one of 125 in (b), so the same block of colour landed at
#' a different place on the page in each panel. The panels were correctly ORDERED
#' -- every lev2 group forms one unbroken run in (a), 0 of 125 broken -- but not
#' correctly POSITIONED, and only position is visible.
#'
#' Supplying tip x directly puts every panel on the finest panel's ProC axis, so
#' a group spans exactly the columns it contains and the three strips line up.
#' Internal nodes take the mean x of their children and a y set by depth from the
#' root, so the drawing needs no traversal order and cannot be knocked out of
#' alignment by a rotation.
#' Dominant function and purity of every node's subtree.
#'
#' Accumulating the protein counts up the tree, rather than annotating the
#' columns beneath it, is what lets the function live IN the hierarchy instead of
#' in a separate strip: an edge is coloured by whatever its subtree mostly
#' encodes, and faded in proportion to how mixed that subtree is. A coherent
#' clade therefore reads as one saturated arm of the tree, and a function that is
#' scattered across the hierarchy reads as several -- both halves of the story in
#' the same element, with no threshold to choose.
subtree_function = function(tree, level_col) {
  n = Ntip(tree)
  leaves_of = function(col_name) if (level_col == "lev0") col_name else
    rownames(lineage)[lineage[[level_col]] == col_name]
  K = length(EDGE_LEVELS)
  cnt = matrix(0, n + tree$Nnode, K, dimnames = list(NULL, EDGE_LEVELS))
  for (i in seq_len(n))
    cnt[i, ] = colSums(EDGE_COUNTS[leaves_of(tree$tip.label[i]), EDGE_LEVELS,
                                   drop = FALSE])
  po = reorder(tree, "postorder")
  for (i in seq_len(nrow(po$edge)))
    cnt[po$edge[i, 1], ] = cnt[po$edge[i, 1], ] + cnt[po$edge[i, 2], ]
  tot = rowSums(cnt)
  dom = max.col(cnt, ties.method = "first")
  purity = ifelse(tot > 0, cnt[cbind(seq_len(nrow(cnt)), dom)] / tot, 0)
  list(dom = dom, purity = purity, total = tot)
}

draw_dendro = function(tree, tip_x, lwd = 0.3, col = "grey55", fn = NULL) {
  n = Ntip(tree); po = reorder(tree, "postorder")
  dep = node.depth.edgelength(compute.brlen(tree, 1))
  inner = (n + 1):(n + tree$Nnode)
  height = max(dep[inner]) + 1
  y = numeric(n + tree$Nnode)
  y[inner] = height - dep[inner]          # tips at 0, root at `height`
  x = numeric(n + tree$Nnode)
  x[1:n] = tip_x[tree$tip.label]
  for (pa in unique(po$edge[, 1]))        # postorder: children are done first
    x[pa] = mean(x[po$edge[po$edge[, 1] == pa, 2]])
  for (i in seq_len(nrow(tree$edge))) {
    pa = tree$edge[i, 1]; ch = tree$edge[i, 2]
    ec = col; ew = lwd
    if (!is.null(fn) && fn$total[ch] > 0) {
      # Purity runs from 1/K (evenly mixed) to 1 (pure); rescaled to alpha so an
      # evenly mixed subtree is nearly invisible rather than merely pale.
      a = (fn$purity[ch] - 1 / length(EDGE_LEVELS)) / (1 - 1 / length(EDGE_LEVELS))
      a = max(0, min(1, a))
      ec = adjustcolor(EDGE_PALETTE[fn$dom[ch]], alpha.f = 0.12 + 0.88 * a)
      ew = lwd * (1 + 1.6 * a)
    }
    segments(x[ch], y[ch], x[ch], y[pa], lwd = ew, col = ec)
    segments(x[ch], y[pa], x[pa], y[pa], lwd = ew, col = ec)
  }
  height
}

#' Left/right edge of every plotted column, on a shared axis running the full
#' width of every panel.
#'
#' Columns are EQUAL WIDTH within a panel. Making a coarse column as wide as the
#' number of ProCs it merged was tried and rejected: it aligned the panels
#' perfectly -- a block of colour sat at the same x in all three -- but it left
#' the coarse panels reading as a few wide slabs and a crowd of hairlines, and a
#' column's width then encoded group size, which is not what the panel is about.
#'
#' The consequence to keep in mind is that the panels are consistently ORDERED
#' but not positionally aligned: every group forms one unbroken run in the finest
#' panel (0 of 125 and 0 of 40 broken, rank correlation 1.000), so the left-to-
#' right sequence is the same everywhere, but a group holding ten ProCs occupies
#' ten of 384 slots in (a) and one of 125 in (b), so the same block lands at a
#' different place on the page.
column_spans = function(ordered_cols, level_col) {
  n = length(ordered_cols)
  w = N_PROC / n
  cbind(left = (seq_len(n) - 1) * w + 0.5, right = seq_len(n) * w + 0.5)
}

draw_panel = function(mat, tree, panel_label, level_col, fig_y, subtitle = NULL,
                      fig_x = c(0.155, 0.985)) {
  n_g = nrow(mat); n_p = ncol(mat)
  hm_top    = fig_y[1] + 0.150
  strip_top = hm_top + (if (SHOW_FUNC_STRIP) 0.022 else 0)

  # Column order comes from the tree's own tip order; positions come from the
  # finest panel, so all three panels share one x axis running 0.5 to P + 0.5.
  ordered_cols = plotted_tip_order(tree)
  mat_ord = mat[, ordered_cols, drop = FALSE]
  span = column_spans(ordered_cols, level_col)
  XLIM = c(0.5, N_PROC + 0.5)

  # Top margin widened to two lines so the panel letter and subtitle sit OUTSIDE
  # the plotting region -- drawn inside it, the subtitle crossed the dendrogram.
  par(fig = c(fig_x[1], fig_x[2], strip_top + 0.004, fig_y[2]), new = TRUE,
      mar = c(0, 0, 2.1, 0), xaxs = "i", yaxs = "i")
  plot(NA, xlim = XLIM, ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
  height = max(node.depth.edgelength(compute.brlen(tree, 1))
                 [-(1:Ntip(tree))]) + 1
  par(new = TRUE)
  plot(NA, xlim = XLIM, ylim = c(0, height), axes = FALSE, xlab = "", ylab = "")
  # The tree is drawn plain. Colouring the branches by their subtree's function
  # worked, but it encoded the same thing as the bars directly beneath them, and
  # two renderings of one variable is one more than the reader needs. fn is still
  # computed, for the coherence figure reported below.
  fn = subtree_function(tree, level_col)
  draw_dendro(tree, setNames(rowMeans(span), ordered_cols),
              lwd = max(0.5, 50 / n_p), col = "black")

  mtext(panel_label, side = 3, adj = 0, line = 0.35, font = 2, cex = PANEL_CEX)
  if (!is.null(subtitle))
    mtext(subtitle, side = 3, at = mean(XLIM), adj = 0.5, line = 0.55,
          cex = SUB_CEX, col = "black", font = 2)

  if (SHOW_FUNC_STRIP) {
  # --- function strip -----------------------------------------------------
  prof = vapply(ordered_cols, strip_profile, numeric(length(STRIP_LEVELS)),
                level_col = level_col)
  rownames(prof) = STRIP_LEVELS
  un = vapply(ordered_cols, unannotated_share, numeric(1), level_col = level_col)
  message(sprintf("  %s: %d columns | unannotated protein share median %.0f%% | %d coherent branches (purity > 0.8)",
                  level_col, n_p, 100 * median(un, na.rm = TRUE),
                  sum(fn$purity > 0.8 & fn$total > 0)))
  par(fig = c(fig_x[1], fig_x[2], hm_top, strip_top), new = TRUE, mar = c(0, 0, 0, 0))
  plot(NA, xlim = XLIM, ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
  for (j in seq_len(n_p)) {
    k = which(prof[, j] > 0)
    if (!length(k)) next
    top = cumsum(prof[k, j]); bottom = c(0, head(top, -1))
    rect(span[j, 1], bottom, span[j, 2], top, col = STRIP_PALETTE[k], border = NA)
  }

  }

  # --- presence/absence matrix -------------------------------------------
  par(fig = c(fig_x[1], fig_x[2], fig_y[1], hm_top), new = TRUE, mar = c(2.2, 0, 0, 0))
  plot(NA, xlim = XLIM, ylim = c(0.5, n_g + 0.5), axes = FALSE, xlab = "", ylab = "")
  rect(XLIM[1], 0.5, XLIM[2], n_g + 0.5, col = COL_ABSENT, border = NA)
  idx = which(mat_ord == 1)
  if (length(idx)) {
    row = ((idx - 1) %% n_g) + 1          # row 1 is the TOP genome
    col = ((idx - 1) %/% n_g) + 1
    rect(span[col, 1], n_g - row + 0.5, span[col, 2], n_g - row + 1.5,
         col = COL_PRESENT, border = NA)
  }
  segments(XLIM[1], N_SUB + 0.5, XLIM[2], N_SUB + 0.5, col = "white", lwd = 1.6)   # v7: Spounavirinae below
  mtext(bquote("ProCs (" * italic(F) * " = " * .(n_p) * ")"),
        side = 1, line = 1.3, cex = AXIS_CEX)
  # the family strip sits on the LEFT, flush against the matrix, with each
  # family's name written beside its block, so the strip reads without the legend.
  par(fig = c(fig_x[1] - FAMILY_STRIP_W, fig_x[1], fig_y[1], hm_top), new = TRUE,
      mar = c(2.2, 0, 0, 0))
  draw_strip(unname(FAMILY_COLORS[family_ordered]), horizontal = FALSE)
  draw_family_labels(family_ordered, n_g)
  segments(0.5, N_SUB + 0.5, 1.5, N_SUB + 0.5, col = "white", lwd = 1.6)
}

#' Write each family's name (and genome count) to the left of its block in the
#' vertical family strip, then the genome-axis title further left. Drawn in the
#' strip's own coordinates (x 0.5..1.5, y 0.5..n+0.5, row 1 at the top).
draw_family_labels = function(family_ordered, n_g) {
  r = rle(family_ordered)
  ends = cumsum(r$lengths); starts = ends - r$lengths + 1
  gap = 0.4                                     # strip widths between strip and text
  x_txt = 0.5 - gap
  labs = lapply(seq_along(r$values), function(i)
    bquote(atop(italic(.(r$values[i])), "(" * .(as.character(r$lengths[i])) * ")")))
  for (i in seq_along(labs)) {
    y_mid = n_g - (starts[i] + ends[i]) / 2 + 1
    text(x_txt, y_mid, labs[[i]], adj = c(1, 0.5), cex = LEGEND_CEX,
         col = "black", xpd = NA)
  }
  lab_w = max(vapply(labs, function(l) strwidth(l, cex = LEGEND_CEX), numeric(1)))
  text(x_txt - lab_w - 0.9, (n_g + 1) / 2,
       bquote("Viral genomes (" * italic(M) * " = " * .(n_g) * ")"),
       srt = 90, adj = c(0.5, 0.5), cex = AXIS_CEX, xpd = NA)
}


# --- panel (d): functional coherence against a size-matched null ----------
# Raw purity FALLS as groups merge (0.69 -> 0.34), which looks like the hierarchy
# losing coherence. It is not: bigger groups have lower purity by chance. The
# null permutes the function labels over the SAME partition, so group sizes are
# controlled exactly. Against it the lift RISES, 6.3x at lev0 to 8.9x at lev10 --
# groups stay functionally coherent far above chance, and increasingly so as they
# merge. An earlier version of this panel plotted raw group counts per function,
# which turned out to track the background coarsening of the hierarchy and was
# withdrawn.
draw_purity = function(fig_x, fig_y, n_perm = 1) {
  levs = c(paste0("lev", 0:11))
  j = proc_members %>% inner_join(pm[informative, c("protein_id", "keywords")], by = "protein_id")
  jn = j; set.seed(42); jn$keywords = sample(jn$keywords)
  pur = function(d, L) {
    x = d %>% group_by(g = .data[[L]]) %>% filter(n() >= 2) %>%
      summarise(p = max(table(keywords)) / n(), n = n(), .groups = "drop")
    sum(x$p * x$n) / sum(x$n)
  }
  real = vapply(levs, function(L) pur(j, L), numeric(1))
  null = vapply(levs, function(L) pur(jn, L), numeric(1))

  par(fig = c(fig_x[1], fig_x[2], fig_y[1], fig_y[2]), new = TRUE, mar = c(4.2, 4.4, 2.2, 4.4))
  x = seq_along(levs) - 1
  plot(NA, xlim = range(x), ylim = c(0, 0.75), xlab = "", ylab = "", axes = FALSE)
  polygon(c(x, rev(x)), c(real, rev(null)), col = "#FDE72522", border = NA)
  lines(x, real, col = "#1B7F79", lwd = 2.2); points(x, real, col = "#1B7F79", pch = 19, cex = 0.6)
  lines(x, null, col = "grey55", lwd = 1.8, lty = 2); points(x, null, col = "grey55", pch = 19, cex = 0.5)
  axis(1, at = x, labels = levs, cex.axis = INSET_TEXT_CEX, las = 2, tck = -0.02)
  axis(2, las = 1, cex.axis = INSET_TEXT_CEX, tck = -0.02)
  mtext("protein hierarchy level (finest to root)", side = 1, line = 2.9, cex = INSET_LABEL_CEX)
  mtext("functional purity of groups", side = 2, line = 3.0, cex = INSET_LABEL_CEX)
  # lift on a second axis
  lift = real / null
  par(new = TRUE)
  plot(x, lift, type = "l", col = "#B23A48", lwd = 1.6, lty = 3,
       xlim = range(x), ylim = c(0, 10), axes = FALSE, xlab = "", ylab = "")
  axis(4, las = 1, cex.axis = 0.72, tck = -0.02, col.axis = "#B23A48", col = "#B23A48")
  mtext("lift over null (x)", side = 4, line = 2.6, cex = 0.8, col = "#B23A48")
  legend("topright", bty = "n", cex = 0.62, seg.len = 1.5,
         legend = c("observed", "label-shuffled null", "lift (right axis)"),
         col = c("#1B7F79", "grey55", "#B23A48"), lwd = c(2.2, 1.8, 1.6), lty = c(1, 2, 3))
  mtext("d", side = 3, adj = 0, line = 0.4, font = 2, cex = 1.3)
}

out_path = file.path(file.path(ROOT, "results/figures/paper"), "Protein_contigs_overview.pdf")
dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
pdf(out_path, width = 13, height = 14, bg = "white")  # printed 6.7 in wide: text ~6 pt
plot.new()

message("pruning the real ProC tree to the finest panel...")
full_tree = read.tree(file.path(BASE, "procs/Tree_result_PCs.nwk"))
tree_a = align_tips_to_depth(keep.tip(full_tree, colnames(sub0)))
message("building coarse trees...")
REF_ORDER = plotted_tip_order(tree_a)
# The finest panel's ProC ordering is the x axis for ALL three panels.
PROC_POS = setNames(seq_along(REF_ORDER), REF_ORDER)
N_PROC   = length(REF_ORDER)
tree_b = align_tips_to_depth(constrain_to_reference(build_coarse_tree(lineage, "lev2"), "lev2", REF_ORDER))
tree_c = align_tips_to_depth(constrain_to_reference(build_coarse_tree(lineage, "lev4"), "lev4", REF_ORDER))
sub_b = aggregate_to_level(sub0, lineage, "lev2")
sub_c = aggregate_to_level(sub0, lineage, "lev4")

# Report the alignment achieved, so a silent regression cannot slip back in.
for (L in c("lev2", "lev4")) {
  tr = if (L == "lev2") tree_b else tree_c
  implied = unique(lineage[REF_ORDER, L])
  plotted = plotted_tip_order(tr)
  both = intersect(implied, plotted)
  message(sprintf("  %s panel order vs finest panel: Spearman %.3f (1.0 = nested)",
                  L, suppressWarnings(cor(match(both, implied), match(both, plotted),
                                          method = "spearman"))))
}
message(sprintf("panels: finest %d | lev2 %d | lev4 %d", ncol(sub0), ncol(sub_b), ncol(sub_c)))

#' Panel title: the hierarchy and its rank, and nothing else.
#'
#' Per-column proportion numbers were the obvious way to label the strip and they
#' do not fit: panel (a) is 384 columns and (b) is 125, so a column is a couple of
#' points wide, and a stacked bar would need up to five numbers inside a strip
#' 0.4 inches tall. Labelling only panel (c), the one with room, would leave the
#' three panels annotated inconsistently. The MEAN number of functions per group
#' carries the same information for the panel as a whole and stays readable at any
#' size -- 1.0, 1.2, 1.4 across the three levels, which is the trend the stacked
#' bars show.
#'
#' Returns an expression rather than a string so the number sets cleanly, and is
#' drawn in the panel's top MARGIN so it cannot cross the dendrogram.
panel_subtitle = function(level_col, n_p) {
  cols = if (level_col == "lev0") rownames(lineage) else unique(lineage[[level_col]])
  prof = vapply(cols, strip_profile, numeric(length(STRIP_LEVELS)), level_col = level_col)
  rownames(prof) = STRIP_LEVELS
  lev = sub("^lev", "", level_col)
  unann = 100 * median(vapply(cols, unannotated_share, numeric(1),
                              level_col = level_col), na.rm = TRUE)
  # Notation follows the manuscript. The protein hierarchy there is
  # \Tau_p = \bigcup_k \tau_p^{(k)} -- and \Tau is \newcommand'd to
  # \mathcal{T}, so it is a calligraphic T, not a Greek capital. Since this
  # figure draws a SINGLE component, \tau_p is the right symbol; \Tau_p would
  # name the union over all 1496 of them.
  #
  # The level goes in parentheses rather than into a sub- or superscript: the
  # subscript is already p vs v (protein vs viral) and the superscript is the
  # component index (k), so tau_0 would collide with both and the paper defines
  # no index for the level at all. The caption defines the shorthand.
  #
  # "Level", not "rank": the manuscript needs "rank" for ICTV taxonomy -- the
  # simulation is scored on recovering taxonomic ranks -- and already calls
  # hierarchy positions levels everywhere except one sentence that uses both.
  bquote(bold("Protein hierarchy ") * bolditalic(tau)[p] *
         bold(" (level ") * bold(.(as.character(lev))) * bold(")"))
}

draw_panel(sub0,  tree_a, "a", "lev0", c(0.715, 0.988), panel_subtitle("lev0", ncol(sub0)))
draw_panel(sub_b, tree_b, "b", "lev2", c(0.415, 0.688), panel_subtitle("lev2", ncol(sub_b)))
draw_panel(sub_c, tree_c, "c", "lev4", c(0.118, 0.391), panel_subtitle("lev4", ncol(sub_c)))

par(fig = c(0.155, 0.985, 0.0, 0.105), new = TRUE, mar = c(0, 0, 0, 0))
fam = names(FAMILY_COLORS)
draw_legend_blocks(list(
  list(title = "Viral family", x = 0.06, colw = 0.00, ncol = 1,
       items = lapply(seq_along(fam), function(i)
         list(lab = bquote(italic(.(fam[i])) ~ "(" *
                             .(as.character(sum(family_ordered == fam[i]))) * ")"),
              col = unname(FAMILY_COLORS)[i]))),
  list(title = "Presence", x = 0.31, colw = 0.00, ncol = 1,
       items = list(list(lab = "present", col = COL_PRESENT),
                    list(lab = "absent",  col = COL_ABSENT)))))

dev.off()
message(sprintf("saved -> %s", out_path))
