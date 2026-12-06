# plot_da_volcano.R
#
# LinDA volcano panels (a,b,c) of the manuscript DA composite figures
# (IBD_DA_panel / CRC_panel_DA): -log10 LinDA p-value vs log2 fold change, one
# panel per vOTU method (VirNest, VirNest-MG, vConTACT2). Significant vOTUs
# (LinDA reject / padj<0.05) are colored by the sign+magnitude of their log2
# fold change (teal = enriched in control, red = enriched in disease); the rest
# are grey. Dashed guides at |log2FC| = 1 and p = 0.05.
#
# Data: linda_<method>_<study>.rds (output$disease1: log2FoldChange, pvalue,
# padj, reject) -- already computed, no re-run.

suppressMessages({ library(ggplot2); library(patchwork) })
# Resolve sourced files relative to THIS script, not the working directory, so the
# script runs from anywhere (make figures invokes it from the repo root).
.HERE <- dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(.HERE, "..", "plot_theme.R"))   # theme_virnest(), save_fig()

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PAPER_CODE = ROOT
methods = list(virnest = "VirNest", virnestmg = "VirNest-MG", vcontact2 = "vConTACT v2")

neg_col = colorRampPalette(c("#c7eae5", "#01665e"))(3)   # -1,-2,-3
pos_col = colorRampPalette(c("#f4a582", "#67001f"))(3)   #  1, 2, 3

fc_color = function(lfc, sig) {
  out = rep("grey70", length(lfc))
  b = pmin(3, pmax(1, ceiling(abs(lfc))))
  neg = sig & lfc < 0; pos = sig & lfc >= 0
  out[neg] = neg_col[b[neg]]; out[pos] = pos_col[b[pos]]
  out
}

volcano_panel = function(study, method_key, title) {
  p = file.path(PAPER_CODE, sprintf("data/downstream/%s/differential_abundance/linda_%s_%s.rds",
                                    study, method_key, study))
  d = readRDS(p)$output$disease1
  d = d[is.finite(d$log2FoldChange) & is.finite(d$pvalue), ]
  # color points above the p<0.05 threshold line (raw p, matching the original
  # figure's density), by sign+magnitude of log2 fold change; grey below.
  d$sig = d$pvalue < 0.05
  d$col = fc_color(d$log2FoldChange, d$sig)
  ggplot(d, aes(log2FoldChange, -log10(pvalue))) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey60", linewidth = 0.3) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey60", linewidth = 0.3) +
    geom_point(aes(color = I(col)), size = 2.1, alpha = 0.85) +
    labs(title = title, x = expression(Log[2] * " fold change"),
         y = expression(-Log[10] * " p-value (LinDA)")) +
    scale_x_continuous(limits = c(-3.5, 2.5)) +
    theme_virnest(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5), legend.position = "none")
}

for (study in c("ibd", "crc")) {
  panels = lapply(names(methods), function(mk) volcano_panel(study, mk, methods[[mk]]))
  fig = wrap_plots(panels, nrow = 1) + plot_annotation(tag_levels = "a")
  out = file.path(PAPER_CODE, sprintf("data/downstream/%s/differential_abundance/volcano_da_%s.pdf", study, study))
  save_fig(fig, out, width = 13, height = 4.2)
  cat("saved ->", out, "\n")
}
