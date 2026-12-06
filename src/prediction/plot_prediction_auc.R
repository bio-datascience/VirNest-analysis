# plot_prediction_auc.R
#
# AUC comparison chart across all prediction models -- reproduces the
# content of the ROC-curve inset table in the paper's Figure
# IBD/CRC_prediction_panel_2(d): mean +- SD out-of-sample AUC over the 50
# repeated 2/3-train/1/3-test splits, for each (vOTU method x model)
# combination, both studies.
#
# Uses the already-computed prediction result files (log_contrast_*.rds /
# trac_*.rds), each a list whose $Out_lambda$AUC_result holds the 50
# per-fold test AUCs. Does NOT re-run any prediction.
#
# NOTE: these AUCs come from the CORRECTED pipeline this session --
# nested-CV lambda selection (not post-hoc lambda cherry-picking) and the
# fixed trac Z/A column alignment -- so they are expected to differ from
# the paper's published inset numbers (in particular trac/VirNest, which
# collapsed toward chance after the Z/A fix). Plotting the real ROC curves
# (not just the AUC summary) would need per-fold predicted probabilities,
# which the current .rds don't store -- see the *_cv_roc_curves variants /
# the newly-added Selection_frequency instrumentation for a future re-run.

library(ggplot2)
library(dplyr)

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PAPER_CODE = ROOT

# (vOTU method, model) -> result-file stem. vConTACT2 has no nested tree,
# so it's SLC (log-contrast) only -- no trac_vcontact2 (see trac_virnest.R).
combos = list(
  list(method = "VirNest",   model = "SLC",  stem = "log_contrast_virnest"),
  list(method = "VirNest",   model = "trac", stem = "trac_virnest"),
  list(method = "VirNest-MG", model = "SLC",  stem = "log_contrast_virnestmg"),
  list(method = "VirNest-MG", model = "trac", stem = "trac_virnestmg"),
  list(method = "vConTACT2", model = "SLC",  stem = "log_contrast_vcontact2"),
  list(method = "vConTACT3", model = "SLC",  stem = "log_contrast_vcontact3"),
  list(method = "vConTACT3", model = "trac", stem = "trac_vcontact3")
)

load_auc = function(study, stem) {
  path = file.path(PAPER_CODE, sprintf("data/downstream/%s/prediction/%s_%s.rds", study, stem, study))
  if (!file.exists(path)) return(NULL)
  readRDS(path)$Out_lambda$AUC_result
}

rows = list()
for (study in c("crc", "ibd")) {
  for (cb in combos) {
    aucs = load_auc(study, cb$stem)
    if (is.null(aucs)) next
    rows[[paste(study, cb$stem)]] = data.frame(
      study = toupper(study),
      method = cb$method, model = cb$model,
      label = sprintf("%s (%s)", cb$method, cb$model),
      mean_auc = mean(aucs), sd_auc = sd(aucs)
    )
  }
}
df = bind_rows(rows)
df$label = factor(df$label, levels = rev(c(
  "VirNest (SLC)", "VirNest (trac)", "VirNest-MG (SLC)", "VirNest-MG (trac)",
  "vConTACT2 (SLC)", "vConTACT3 (SLC)", "vConTACT3 (trac)")))
df$method = factor(df$method, levels = c("VirNest", "VirNest-MG", "vConTACT2", "vConTACT3"))
df$model  = factor(df$model,  levels = c("SLC", "trac"))

# Colour = vOTU method, opacity = model. Reading two variables off one bar beats
# parsing seven composite labels.
method_colors = c("VirNest" = "#1F5FA9", "VirNest-MG" = "#1B7837",
                  "vConTACT2" = "#B2182B", "vConTACT3" = "#762A83")

p = ggplot(df, aes(x = label, y = mean_auc, fill = method, alpha = model)) +
  geom_col(width = 0.68) +
  scale_alpha_manual(values = c(SLC = 0.55, trac = 1), name = "model") +
  geom_errorbar(aes(ymin = mean_auc - sd_auc, ymax = mean_auc + sd_auc), width = 0.25,
                color = "grey30", alpha = 1, show.legend = FALSE) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey55") +
  geom_text(aes(y = mean_auc + sd_auc, label = sprintf("%.2f", mean_auc)), hjust = -0.3,
            size = 3.4, alpha = 1, colour = "grey15", show.legend = FALSE) +
  coord_flip(ylim = c(0, 1.05)) +
  facet_wrap(~study) +
  scale_fill_manual(values = method_colors) +
  guides(fill = guide_legend(order = 1, override.aes = list(alpha = 1)),
         alpha = guide_legend(order = 2)) +
  labs(x = NULL, y = "mean out-of-sample AUC (50 repeats)  ± SD", fill = "vOTU method",
       title = "Disease prediction: out-of-sample AUC by vOTU method and model",
       subtitle = "Dashed line = chance (0.5). Corrected pipeline (nested-CV lambda + fixed trac Z/A alignment) -- differs from the paper's published inset") +
  theme_minimal(base_size = 12, base_family = "Helvetica") +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 9.5, color = "grey35", margin = margin(b = 12)),
    panel.grid.major.y = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "top"
  )

out_path = file.path(PAPER_CODE, "results/figures/prediction_auc_comparison.pdf")
ggsave(out_path, p, width = 10, height = 5)
message(sprintf("saved -> %s", out_path))
print(df[, c("study", "label", "mean_auc", "sd_auc")], row.names = FALSE)
