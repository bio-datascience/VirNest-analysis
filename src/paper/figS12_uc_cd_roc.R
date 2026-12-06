# Draws a figure of the manuscript (make paper; docs/PROJECT_MAP.md maps figures to scripts).
# plot_uc_cd_roc.R
#
# Additional file 1 figure: averaged ROC curves for (a) Crohn's disease vs healthy
# and (b) ulcerative colitis vs healthy, each over the 50 repetitions, with an inset
# table of mean AUC +/- SE.
#
# The panel is built by utils_roc_panel.R, the same code that draws Figures 5 and 6,
# so this figure inherits their conventions rather than restating them: one colour
# per vOTU method, linetype for the model (solid sparse log-contrast, dashed trac),
# a colour-and-linetype swatch in each table row acting as the legend, and the best
# AUC in bold. It previously kept its own MODELS list with light/dark colour pairs,
# which meant a method could be drawn in one colour here and another in the main
# figures, and vConTACT3 was missing from it entirely.
#
# Data: {log_contrast,trac}_<method>_ibd_{cd,uc}.rds from prediction_by_disease.R,
# each carrying ROC_points (50 folds of y in {-1,1}, yhat) and Out_lambda$AUC_result.

suppressMessages({ library(ggplot2); library(patchwork) })

# Resolve sourced files relative to THIS script, exactly as the sibling plotters do.
# This used to read `sys.frame(1)$ofile`, which is only set when a file is source()d
# from another R session: under Rscript there is no frame 1, so it fell through to
# getwd() and looked for utils_roc_panel.R in whatever directory the caller happened
# to be in. Running the script from src/prediction hid the bug; `make figures` runs
# from the repo root, where it failed outright.
.HERE <- dirname(normalizePath(sub("^--file=", "",
          grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
source(file.path(.HERE, "utils_roc_panel.R"))  # line_width argument

REPO = ROOT
OUT = file.path(file.path(ROOT, "results/figures/paper"), "UC_CD_ROC.pdf")
ROC_LWD = 2.1   # as Fig. 5 (was 1.05)

# Same directory as the combined comparison; the subtype is in the filename stem.
# Inset lifted off the axis here: these two panels are shorter than the
# single-panel figures, so the table crowded the x-axis labels at the default
# placement. Figures 5 and 6 keep the default.
TABLE_Y = c(0.04, 0.48)

pA = build_roc_panel("ibd", REPO, "Crohn's disease vs healthy", suffix = "ibd_cd", line_width = ROC_LWD,
                    table_y = TABLE_Y)
pB = build_roc_panel("ibd", REPO, "Ulcerative colitis vs healthy", suffix = "ibd_uc", line_width = ROC_LWD,
                    table_y = TABLE_Y)

fig = (pA + pB) + plot_annotation(tag_levels = "a")
ggsave(OUT, fig, width = 15, height = 6.2)
cat("saved ->", OUT, "\n")
