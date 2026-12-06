# plot_length_sweep_split.R
#
# The Section 3.3 benchmark figure split in two, for a layout with the length
# sweep in the main text and the rank-level profile in the supplement:
#
#   Length_sweep_lengths_<METRIC>  panels (a,b) = panels (c,d) of the full figure:
#                                  agreement against contig length, genus and family
#   Length_sweep_levels_<METRIC>   panels (a,b) = panels (a,b) of the full figure:
#                                  agreement across the V-R levels, genus and family,
#                                  with the levels reported in Table 2 marked by a cross
#   Length_sweep_levels_AMI_ARI    the level panels under AMI (a,b) and ARI (c,d), one figure
#
# The full four-panel figure (plot_length_sweep.R -> Length_sweep_<METRIC>) is NOT
# changed and is not regenerated here. To guarantee that the halves are drawn by
# exactly the same code from exactly the same scores, this script evaluates every
# top-level DEFINITION of plot_length_sweep.R (libraries, paths, constants, data,
# helper functions) and skips only its top-level side effects (the save_grob(),
# cat() and for() calls that write the full figure and the aggregation profile).
#
# Run from the repo root:  Rscript src/simulation/plot_length_sweep_split.R
suppressMessages({
  library(ggplot2); library(gtable); library(grid)
})

root <- Sys.getenv("VIRNEST_ROOT", unset = getwd())
full_script <- file.path(root, "src", "simulation", "plot_length_sweep.R")
if (!file.exists(full_script)) stop("not found: ", full_script, " (run from the repo root)")

is_side_effect <- function(e) {
  is.call(e) && as.character(e[[1]])[1] %in% c("save_grob", "cat", "for")
}
exprs <- parse(full_script, keep.source = FALSE)
skipped <- 0L
for (e in exprs) {
  if (is_side_effect(e)) { skipped <- skipped + 1L; next }
  eval(e, envir = globalenv())
}
# plot_length_sweep.R has exactly three top-level side effects; if that changes,
# stop rather than silently write or skip something else.
stopifnot(skipped == 3L)

# The levels reported in Table 2, fixed in advance for every configuration: genus at
# V-R 0, family at V-R 3. In the split, the level panels mark them with a cross over
# each configuration's point, so the supplementary profile shows where the main-text
# numbers sit on it. Only the split is marked; the full figure is drawn unchanged.
REPORTED_LEVEL <- c(Genus = 0, Family = 3)
unmarked_level_panel <- level_panel
level_panel <- function(rk, ylab, metric) {
  d <- levels_df[levels_df$rank == rk & levels_df$level == REPORTED_LEVEL[[rk]], ]
  stopifnot(nrow(d) > 0)
  d$value <- if (metric == "ARI") d$ari else d$ami
  unmarked_level_panel(rk, ylab, metric) +
    geom_point(data = d, aes(level, value, colour = method), shape = 4, size = 2.6,
               stroke = 0.75, inherit.aes = FALSE, show.legend = FALSE)
}

#' The legend of the full figure plus one key for the crosses, side by side. The
#' extra key is drawn from its own small plot so the full figure's scales, and with
#' them its legend, stay exactly as they are.
legend_with_cross <- function(metric) {
  key <- ggplot(data.frame(x = 0, y = 0, k = "V-R 0 genus, V-R 3 family"),
                aes(x, y, shape = k)) +
    geom_point(size = 2.6, stroke = 0.75, colour = "grey30") +
    scale_shape_manual(values = 4, name = "Reported level") +
    theme_base + legend_theme + theme(legend.position = "bottom")
  g <- ggplotGrob(key)
  cross <- g$grobs[[grep("guide-box", vapply(g$grobs, function(x) x$name, character(1)))[1]]]
  main <- legend_grob(metric)
  # A guide box pads itself with null units; only its fixed rows and columns give
  # its size, and a grobHeight() of it inside another gtable resolves to zero.
  fixed <- function(u) sum(u[unitType(u) != "null"])
  out <- gtable(widths = unit.c(fixed(main$widths), unit(4, "mm"), fixed(cross$widths)),
                heights = max(fixed(main$heights), fixed(cross$heights)))
  out <- gtable_add_grob(out, main, t = 1, l = 1)
  gtable_add_grob(out, cross, t = 1, l = 3)
}

#' One row of the full figure (both ranks of one panel kind) with the legend
#' underneath, tagged a and b.
assemble_half <- function(metric, kind) {
  pair <- function(rk, ylab, tag) {
    g <- stack_pair(rk, ylab, tag, metric, kind)
    # In the full figure the level panels carry an invisible strip so that both
    # rows line up; standing alone, that strip is only empty space, so collapse it.
    if (kind == "levels") {
      rows <- sort(unique(g$layout$t[grepl("^panel", g$layout$name)]))
      g$heights[rows[1]] <- unit(0, "null")
    }
    g
  }
  row <- cbind(pair("Genus", TRUE, "a"), pair("Family", FALSE, "b"), size = "max")
  leg <- if (kind == "levels") legend_with_cross(metric) else legend_grob(metric)
  bottom <- gtable(widths = row$widths, heights = grobHeight(leg))
  bottom <- gtable_add_grob(bottom, leg, t = 1, l = 1, r = ncol(bottom))
  bottom <- gtable_add_rows(bottom, unit(2.5, "mm"), 0)
  gtable_add_padding(rbind(row, bottom, size = "max"), unit(c(2, 2, 2, 2), "mm"))
}

#' The rank-level profile under both indices in one supplementary figure: AMI in
#' (a,b), ARI in (c,d), each row with the crosses, and one legend underneath.
assemble_levels_both <- function() {
  level_row <- function(metric, tags) {
    pair <- function(rk, ylab, tag) {
      g <- stack_pair(rk, ylab, tag, metric, "levels")
      rows <- sort(unique(g$layout$t[grepl("^panel", g$layout$name)]))
      g$heights[rows[1]] <- unit(0, "null")
      g
    }
    cbind(pair("Genus", TRUE, tags[1]), pair("Family", FALSE, tags[2]), size = "max")
  }
  top <- level_row("AMI", c("a", "b"))
  gap <- gtable(widths = top$widths, heights = unit(3, "mm"))
  bot <- level_row("ARI", c("c", "d"))
  leg <- legend_with_cross("AMI")
  legend_row <- gtable(widths = top$widths, heights = grobHeight(leg))
  legend_row <- gtable_add_grob(legend_row, leg, t = 1, l = 1, r = ncol(legend_row))
  legend_row <- gtable_add_rows(legend_row, unit(2.5, "mm"), 0)
  gtable_add_padding(rbind(top, gap, bot, legend_row, size = "max"),
                     unit(c(2, 2, 2, 2), "mm"))
}

# Same width as the full figure (7.09 in), so fonts render at the same size on the
# page; the height is one row plus the legend.
for (metric in c("AMI", "ARI")) {
  for (kind in c("length", "levels")) {
    stem <- file.path(OUT_DIR, sprintf("Length_sweep_%s_%s",
                                       if (kind == "length") "lengths" else "levels", metric))
    save_grob(assemble_half(metric, kind), stem, width = 7.09,
              height = if (kind == "levels") 3.0 else 3.45)
    cat("wrote", basename(stem), ".pdf / .png\n")
  }
}

save_grob(assemble_levels_both(), file.path(OUT_DIR, "Length_sweep_levels_AMI_ARI"),
          width = 7.09, height = 5.6)
cat("wrote Length_sweep_levels_AMI_ARI .pdf / .png\n")
