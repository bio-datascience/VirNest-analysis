# plot_roc_ibd_crc.R
#
# Averaged ROC curves for the two main classifications -- (a) healthy vs IBD and
# (b) healthy vs CRC -- with mean +/- SE bands over the 50 repetitions and an
# inset table of mean AUC +/- SE that doubles as the legend.
#
# The panel itself is built by utils_roc_panel.R, shared with
# plot_abundance_hierarchy_panel.R, where the same panel becomes (d) of each
# cohort figure. Seven curves per panel: VirNest / VirNest-MG / vConTACT3 x
# {SLC, trac} plus vConTACT2 (SLC only -- it exports no nested tree, so trac
# does not apply).

suppressMessages({ library(ggplot2); library(patchwork) })

.HERE <- dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(.HERE, "utils_roc_panel.R"))
source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
REPO = ROOT
OUT  = file.path(REPO, "results/figures/ROC_ibd_crc.pdf")

build_panel = function(study, title) build_roc_panel(study, REPO, title)

pA = build_panel("ibd", "Healthy vs IBD")
pB = build_panel("crc", "Healthy vs CRC")
fig = (pA + pB) + plot_annotation(
  tag_levels = "a",
  theme = theme(plot.tag = element_text(face = "bold", size = 13, family = "Helvetica")))

dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
ggsave(OUT, fig, width = 15, height = 6.2, dpi = 600)
cat("saved ->", OUT, "\n")
