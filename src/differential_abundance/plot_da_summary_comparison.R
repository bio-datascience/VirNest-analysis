# plot_da_summary_comparison.R
#
# Summary bar chart: significant vOTU count per (study x vOTU-estimation
# method x DA method), across all 6 already-computed DA result sets. Built
# specifically to make the Wilcoxon-CLR/vConTACT2 CLR-closure artifact
# visually self-evident (96 of vConTACT2/IBD's 105-vOTU union come from
# Wilcoxon-CLR alone) instead of something that has to be explained in
# prose every time the raw totals come up -- see plot_da_heatmaps.R for
# the per-vOTU heatmaps this complements.
#
# Uses the already-computed deseq2_*.csv / linda_*.rds / wilcoxon_clr_*.csv
# result files -- does not re-run any statistics.

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PAPER_CODE = ROOT

studies = c(crc = "CRC", ibd = "IBD")
methods = c(virnest = "VirNest", virnestmg = "VirNestMG", vcontact2 = "vConTACT2")
out_dirs = c(crc = file.path(PAPER_CODE, "data/downstream/crc/differential_abundance"),
             ibd = file.path(PAPER_CODE, "data/downstream/ibd/differential_abundance"))

count_significant = function(method_key, study_key, out_dir) {
  deseq2 = read.csv(file.path(out_dir, sprintf("deseq2_%s_%s.csv", method_key, study_key)), row.names = 1)
  linda  = readRDS(file.path(out_dir, sprintf("linda_%s_%s.rds", method_key, study_key)))
  wilcox = read.csv(file.path(out_dir, sprintf("wilcoxon_clr_%s_%s.csv", method_key, study_key)))

  n_deseq2 = sum(!is.na(deseq2$padj) & deseq2$padj < 0.05)
  n_linda  = sum(linda$output$disease1$reject, na.rm = TRUE)
  n_wilcox = sum(!is.na(wilcox$adjusted_p_value) & wilcox$adjusted_p_value < 0.05)

  data.frame(
    study = studies[study_key], method = methods[method_key],
    da_test = c("DESeq2", "LinDA", "Wilcoxon-CLR"),
    n_significant = c(n_deseq2, n_linda, n_wilcox)
  )
}

rows = list()
for (study_key in names(studies)) {
  for (method_key in names(methods)) {
    rows[[paste(study_key, method_key)]] = count_significant(method_key, study_key, out_dirs[study_key])
  }
}
df = bind_rows(rows)
df$method = factor(df$method, levels = methods)
df$da_test = factor(df$da_test, levels = c("DESeq2", "LinDA", "Wilcoxon-CLR"))

p = ggplot(df, aes(x = method, y = n_significant, fill = da_test)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65) +
  geom_text(aes(label = n_significant), position = position_dodge(width = 0.75),
            vjust = -0.4, size = 3.2) +
  facet_wrap(~study, scales = "free_y") +
  scale_fill_manual(values = c("DESeq2" = "#4C72B0", "LinDA" = "#55A868", "Wilcoxon-CLR" = "#C44E52")) +
  labs(x = NULL, y = "significant vOTUs (padj/adj.p < 0.05)", fill = "DA test",
       title = "Differential abundance: significant vOTU counts by method",
       subtitle = paste(strwrap(
         "vConTACT2's IBD total is dominated by Wilcoxon-CLR alone -- a documented CLR-closure artifact (91/96 hits share the same fold-change sign), not stronger real signal",
         width = 95), collapse = "\n")) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 9.5, color = "grey35", margin = margin(b = 12)),
    panel.grid.major.x = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "top"
  )

out_path = file.path(PAPER_CODE, "results/figures/da_summary_comparison.pdf")
ggsave(out_path, p, width = 9.5, height = 6)
message(sprintf("saved -> %s", out_path))
print(df)
