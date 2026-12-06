# trac_clade_balance.R
#
# Per-sample clade CLR for the clades boxed in Fig. 5, one panel per
# box, each drawn in its box colour so the reader can match heatmap and boxplot.
#
# Two design choices:
#  * The boxes come from the Fig. 5 box file (panel,first,last[,colour]), not from
#    a selection rule, so the plot shows exactly the clades the figure highlights.
#    Each hand-placed span is snapped to the tree node whose vOTUs match it best
#    (Jaccard on drawn positions); the snapped node is reported.
#  * The quantity is trac's representation, not a sum. trac models log(x + 1) of
#    the vOTU abundances (log_pseudo() in utils_r_trac_log_contrast.R) and a node
#    enters as the mean of those logs over its vOTUs, i.e. the log geometric mean
#    (Bien et al. 2021, Sci Rep 11:14505). Here, per sample:
#        clade CLR = mean log2(x + 1) over the clade - mean log2(x + 1) over all
#    vOTUs of the panel, i.e. the centred log-ratio (Gloor et al. 2017) of the
#    clade's geometric mean, with the pseudocount of 1 that trac uses.
#
# DESCRIPTIVE ONLY: trac selected these clades on these samples, so no p-values
# are drawn. Each panel reports Cliff's delta for orientation.
#
# Usage: Rscript src/prediction/trac_clade_balance.R <boxes_csv> --out-dir=DIR
# Writes to DIR: trac_clade_balance.{pdf,png}, trac_clade_balance_values.tsv,
#   trac_clade_balance_boxes.tsv

suppressMessages({
  library(ape); library(ggplot2); library(ggtree); library(dplyr); library(tibble)
  library(patchwork); library(ggtext)
})

.HERE <- dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(.HERE, "utils_load_vOTU_data.R"))
source(file.path(.HERE, "utils_abundance_panel.R"))
source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
REPO <- ROOT

PSEUDOCOUNT <- 1                      # trac's log_pseudo() default
DEFAULT_COLOURS <- c("#56B4E9", "#F0E442", "#E69F00", "#FF4FD8", "#B8A6FF")
STUDY_LABEL <- c(ibd = "IBD", crc = "CRC")
STRIP_LABELS <- list(ibd = c(Healthy = "Healthy", Ulcerative_colitis = "UC", `Crohn's_disease` = "CD"),
                     crc = c(Healthy = "Healthy", Cancer = "Cancer"))
# 2 rows x 3 columns, matching the heatmap grid of Fig. 5: IBD on top, CRC below,
# methods in the column order of the figure. The box file must list the boxes in
# that order, since facet_wrap fills by row.
FIG_W <- 10.5; FIG_H <- 7.4; FIG_DPI <- 300

# ---- arguments -------------------------------------------------------------

parse_args <- function(argv) {
  out_flag <- grep("^--out-dir=", argv, value = TRUE)
  rest <- setdiff(argv, out_flag)
  if (length(rest) != 1 || length(out_flag) != 1)
    stop("usage: trac_clade_balance.R <boxes_csv> --out-dir=DIR")
  if (!file.exists(rest)) stop("box file not found: ", rest)
  list(boxes = rest, out_dir = sub("^--out-dir=", "", out_flag))
}

read_boxes <- function(path) {
  b <- read.csv(path, stringsAsFactors = FALSE, strip.white = TRUE)
  miss <- setdiff(c("panel", "first", "last"), names(b))
  if (length(miss)) stop("box file lacks column(s): ", paste(miss, collapse = ", "))
  if (!"colour" %in% names(b)) {
    if (nrow(b) > length(DEFAULT_COLOURS)) stop("more boxes than default colours; add a colour column")
    b$colour <- DEFAULT_COLOURS[seq_len(nrow(b))]
  }
  b$study <- sub("_.*$", "", b$panel)
  b$method <- sub("^[^_]+_", "", b$panel)
  unknown <- setdiff(b$study, names(STUDY_LABEL))
  if (length(unknown)) stop("unknown study in box panel: ", paste(unknown, collapse = ", "))
  b
}

# ---- tree helpers ----------------------------------------------------------

#' vOTU order as Fig. 5 draws it: ladderized tips, column 1 = last tip by y.
drawn_order <- function(pd) {
  td <- ggtree(pd$tree, ladderize = TRUE)$data
  tips <- td[td$isTip, ]
  intersect(tips$label[order(tips$y, decreasing = TRUE)], pd$votu_order)
}

#' The internal node whose vOTUs best match a drawn span (Jaccard).
snap_to_node <- function(pd, first, last) {
  drawn <- drawn_order(pd)
  if (first < 1 || last > length(drawn)) stop("box span out of range")
  target <- drawn[first:last]
  n_tip <- Ntip(pd$tree)
  best <- list(jaccard = -1)
  for (k in seq_len(pd$tree$Nnode)) {
    votus <- intersect(extract.clade(pd$tree, n_tip + k)$tip.label, drawn)
    if (!length(votus)) next
    j <- length(intersect(votus, target)) / length(union(votus, target))
    if (j > best$jaccard) {
      pos <- match(votus, drawn)
      best <- list(jaccard = j, node = pd$tree$node.label[k], votus = votus,
                   first = min(pos), last = max(pos))
    }
  }
  best
}

# ---- quantities ------------------------------------------------------------

#' Clade CLR per sample: mean log2(x + c) over the clade minus mean log2(x + c)
#' over ALL vOTUs of the panel (clade included), i.e. the log2 ratio of the
#' clade's geometric mean to the sample's geometric mean, the centred log-ratio
#' reference (Gloor et al. 2017; the transform LinDA uses). Until 23 Nov the
#' reference was the other vOTUs only (PhyloFactor-style); the two differ by a
#' factor that depends on clade size and tell the same story.
clade_balance <- function(X, votus, pseudocount) {
  L <- log2(X + pseudocount)
  rowMeans(L[, votus, drop = FALSE]) - rowMeans(L)
}

#' P(disease sample above healthy sample), ties as half.
rank_auc <- function(values, is_disease) {
  d <- values[is_disease]; h <- values[!is_disease]
  mean(outer(d, h, ">") + 0.5 * outer(d, h, "=="))
}

#' vConTACT3 placeholder names are too long for a facet strip.
short_node <- function(label, max_chars = 24) {
  label <- sub("^unplaced_class_within_unplaced_phylum_within_unplaced_kingdom_within_(.*)$",
               "unplaced class (\\1)", label)
  if (nchar(label) <= max_chars) return(label)
  half <- (max_chars - 1) %/% 2
  paste0(substr(label, 1, half), "…", substring(label, nchar(label) - half + 1))
}

#' Facet titles carry a line break; TSV cells must not.
flat <- function(df) { df$box <- gsub("\n", " | ", df$box, fixed = TRUE); df }

method_label <- function(key) {
  hit <- Filter(function(m) identical(m$key, key), PANEL_METHODS)
  if (!length(hit)) stop("unknown method key: ", key)
  hit[[1]]$label
}

# ---- one box ---------------------------------------------------------------

box_result <- function(b, pd, cfg) {
  snap <- snap_to_node(pd, b$first, b$last)
  is_disease <- as.character(pd$cond) %in% cfg$positive_labels
  # Optional `name` column of the box file: a taxonomic label for the clade
  # (e.g. from fig5_box_taxonomy_v4.R); the node id then goes in brackets.
  has_name <- "name" %in% names(b) && !is.na(b$name) && nzchar(b$name)
  title <- if (has_name)
    sprintf("%s · %s\n%s\n%s, %d vOTUs", STUDY_LABEL[[b$study]], method_label(b$method),
            b$name, short_node(snap$node), length(snap$votus))
  else sprintf("%s · %s\n%s\n%d vOTUs", STUDY_LABEL[[b$study]],
               method_label(b$method), short_node(snap$node), length(snap$votus))
  values <- tibble(box = title, colour = b$colour, study = b$study,
                   study_lab = STUDY_LABEL[[b$study]], method_lab = method_label(b$method),
                   clade = {
                     nd <- short_node(snap$node)
                     # The vConTACT3 nodes are taxa, so the box letter and the node
                     # name coincide there; print it once in that case.
                     if ("label" %in% names(b) && nzchar(b$label)) b$label else nd
                   },
                   sample = rownames(pd$X),
                   condition = unname(STRIP_LABELS[[b$study]][as.character(pd$cond)]),
                   is_disease = is_disease,
                   balance = clade_balance(pd$X, snap$votus, PSEUDOCOUNT))
  agg <- setNames(pd$node_agg, c(pd$tree$tip.label, pd$tree$node.label))
  info <- tibble(panel = b$panel, colour = b$colour, box_first = b$first, box_last = b$last,
                 node = snap$node, node_first = snap$first, node_last = snap$last,
                 n_votus = length(snap$votus), jaccard = round(snap$jaccard, 3),
                 trac_agg = unname(agg[snap$node]),
                 share_samples_clade_empty = round(mean(rowSums(pd$X[, snap$votus, drop = FALSE]) == 0), 3))
  list(values = values, info = info)
}

# ---- plot ------------------------------------------------------------------

#' One label per panel: Cliff's delta, the rank-based effect size, computed as
#' 2 * rank_auc - 1 so that the sign gives the direction (negative: the clade is
#' less abundant in disease) and 0 means no difference. Descriptive and
#' in-sample, since the clades were chosen on these samples; no test.
#' The label is plotmath, parsed by geom_text(parse = TRUE), to avoid a unicode
#' delta, which the PDF device cannot encode.
auc_labels <- function(values) {
  boxes <- levels(values$box)
  deltas <- vapply(boxes, function(b) {
    v <- values[values$box == b, ]
    2 * rank_auc(v$balance, v$is_disease) - 1
  }, numeric(1))
  data.frame(box = factor(boxes, levels = boxes),
             label = sprintf("delta == %.2f", deltas))
}

plot_balance <- function(values) {
  key <- unique(values[, c("box", "colour")])
  values$box <- factor(values$box, levels = key$box)
  values$condition <- factor(values$condition, levels = unique(unlist(STRIP_LABELS)))
  values$method_lab <- factor(values$method_lab, levels = vapply(PANEL_METHODS, `[[`, "", "label"))
  fills <- setNames(key$colour, key$box)
  # The label data must carry the facet variable, or every panel draws them all.
  aucs <- merge(auc_labels(values),
                unique(values[, c("box", "method_lab", "study_lab", "clade")]), by = "box")
  aucs$method_lab <- factor(aucs$method_lab, levels = levels(values$method_lab))

  # One row per cohort, one column per method, as in Fig. 5: the strip carries the
  # method in bold, and the cohort labels the row. Rows are separate plots because
  # the cohorts have different conditions, which a shared facet column cannot hold.
  row_plot <- function(st_lab, with_strip) {
    d <- values[values$study_lab == st_lab, , drop = FALSE]
    d$condition <- droplevels(d$condition)
    # Strip text: the clade over every panel, with the method name above it on
    # the first row only, so the methods read as column titles as in Fig. 5.
    d$strip <- if (with_strip) sprintf("**%s**<br>%s", d$method_lab, d$clade) else d$clade
    lv <- unique(d[order(d$method_lab), c("method_lab", "strip")])$strip
    d$strip <- factor(d$strip, levels = lv)
    ggplot(d, aes(condition, balance)) +
      geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
      geom_boxplot(aes(fill = box), outlier.shape = NA, width = 0.62,
                   colour = "grey20", linewidth = 0.45, alpha = 0.85) +
      geom_point(position = position_jitter(width = 0.16, height = 0, seed = 1), size = 0.8, alpha = 0.65, colour = "grey15") +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) +
      facet_wrap(~ strip, nrow = 1, scales = "free", drop = TRUE) +
      scale_fill_manual(values = fills, guide = "none") +
      labs(x = NULL, y = NULL, tag = st_lab) +
      theme_bw(base_size = 11) +
      theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
            plot.tag = element_text(face = "bold", size = 13, angle = 90),
            plot.tag.position = "left",
            # Column titles in the style of Fig. 5: plain bold text above the
            # column, no strip box, so the two figures read the same way.
            strip.background = element_blank(),
            strip.placement = "outside",
            strip.text = ggtext::element_markdown(size = 10.5, lineheight = 1.3,
                                                  margin = margin(b = 5)))
  }
  rows <- lapply(seq_along(STUDY_LABEL), function(i)
    row_plot(unname(STUDY_LABEL)[i], with_strip = i == 1))
  patchwork::wrap_plots(rows, ncol = 1) +
    patchwork::plot_annotation(theme = theme(plot.margin = margin(4, 4, 4, 4))) &
    theme(axis.title.y = element_blank())
}

#' The shared y-axis title, added once around the assembled rows.
Y_LAB <- "Mean CLR of the clade's vOTUs"

# ---- main ------------------------------------------------------------------

main <- function() {
  args <- parse_args(commandArgs(trailingOnly = TRUE))
  boxes <- read_boxes(args$boxes)
  cfgs <- panel_study_cfg(REPO)
  cache <- list()
  results <- lapply(seq_len(nrow(boxes)), function(i) {
    b <- boxes[i, ]
    key <- paste(b$study, b$method)
    if (is.null(cache[[key]])) {
      m <- Filter(function(m) identical(m$key, b$method), PANEL_METHODS)[[1]]
      cache[[key]] <<- panel_data(m, cfgs[[b$study]], b$study, REPO)
    }
    box_result(b, cache[[key]], cfgs[[b$study]])
  })
  values <- bind_rows(lapply(results, `[[`, "values"))
  info <- bind_rows(lapply(results, `[[`, "info"))
  dir.create(args$out_dir, recursive = TRUE, showWarnings = FALSE)
  out <- function(name) file.path(args$out_dir, name)
  write.table(flat(values), out("trac_clade_balance_values.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(info, out("trac_clade_balance_boxes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  fig <- patchwork::wrap_elements(grid::textGrob(Y_LAB, rot = 90, gp = grid::gpar(fontsize = 11))) +
    plot_balance(values) + patchwork::plot_layout(widths = c(0.035, 1))
  ggsave(out("trac_clade_balance.pdf"), fig, width = FIG_W, height = FIG_H)
  ggsave(out("trac_clade_balance.png"), fig, width = FIG_W, height = FIG_H, dpi = FIG_DPI)
  print(as.data.frame(info))
}

if (sys.nframe() == 0) main()
