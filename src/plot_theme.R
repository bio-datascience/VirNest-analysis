# plot_theme.R -- shared journal-spec ggplot2 theme, palette, and save helper.
#
# Source from any ggplot plotter (source("../plot_theme.R")) then use
# theme_virnest() and save_fig(). Centralizes fonts / sizes / palette / DPI so
# every main figure shares ONE consistent, colourblind-safe, publication look
# instead of each plotter hand-rolling theme_minimal() with its own base_size.
suppressMessages(library(ggplot2))

# Okabe-Ito colourblind-safe qualitative palette.
VIRNEST_PAL <- c("#0072B2", "#009E73", "#D55E00", "#CC79A7", "#E69F00", "#56B4E9", "#000000")

# Stable method -> colour map, reused across figures so a method is always the
# same colour (accepts the several spellings used in different scripts).
VIRNEST_METHOD_COL <- c(
  "VirNest" = "#0072B2", "VirNest-MG" = "#009E73", "VirNestMG" = "#009E73",
  "vConTACT2" = "#D55E00", "vConTACTv2" = "#D55E00", "vConTACT3" = "#CC79A7"
)

#' Journal-spec theme: clean bordered panels, muted grid, bold strips/titles,
#' panel tags ready for patchwork plot_annotation(tag_levels = "a").
theme_virnest <- function(base_size = 9, base_family = "") {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      panel.grid.minor  = element_blank(),
      panel.grid.major  = element_line(linewidth = 0.25, colour = "grey90"),
      panel.border      = element_rect(linewidth = 0.4, colour = "grey40", fill = NA),
      axis.ticks        = element_line(linewidth = 0.3, colour = "grey40"),
      strip.background  = element_rect(fill = "grey92", colour = NA),
      strip.text        = element_text(face = "bold", size = rel(0.9)),
      plot.title        = element_text(face = "bold", size = rel(1.05), hjust = 0),
      plot.tag          = element_text(face = "bold", size = rel(1.25)),
      legend.key.size   = unit(0.9, "lines"),
      legend.background = element_blank()
    )
}

#' Save at journal resolution: vector PDF (cairo, editable text) + a 300-dpi PNG
#' twin for quick viewing / composites. Creates the output dir if needed.
save_fig <- function(plot, path, width = 7, height = 5, dpi = 300, png = TRUE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  dev <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else NULL
  ggsave(path, plot, width = width, height = height, device = dev)
  if (png) ggsave(sub("\\.pdf$", ".png", path), plot, width = width, height = height, dpi = dpi)
  invisible(path)
}
