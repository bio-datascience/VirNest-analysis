# verify_prediction_reproducibility.R
#
# Re-fits every prediction model from the input abundance tables and checks the
# result against the .rds saved on disk, repetition by repetition.
#
# Run (takes ~20-40 min; deliberately NOT part of `make prediction` for that
# reason):
#   VIRNEST_ROOT=$(pwd) Rscript src/prediction/verify_prediction_reproducibility.R
#
# WHAT THIS PROVES, AND WHAT IT DOES NOT. It closes the chain
#   abundance table -> 5% prevalence filter -> 50-split CV -> AUC -> results table
# and nothing above it. Assembly, Prodigal, MMseqs2, the nSBM fits and the
# vConTACT runs all happen upstream of the abundance table and are not covered.
#
# The cross-validation seeds per repetition (set.seed(j), j = 1..50), so a
# correct re-fit must be bit-identical, not merely close. Anything else means an
# input changed under the saved model.
#
# NOTHING IS OVERWRITTEN: models are re-fitted in memory and compared. The only
# file written is the report.

suppressMessages({
  source(file.path(Sys.getenv("VIRNEST_ROOT", unset = getwd()), "config/paths.R"))
  owd <- setwd(file.path(ROOT, "src/prediction"))
  source("utils_load_vOTU_data.R")
  source("study_method_config.R")
  source("utils_r_trac_log_contrast.R")
  setwd(owd)
})

GRID <- expand.grid(
  study  = c("ibd", "crc"),
  method = c("virnest", "virnestmg", "vcontact2", "vcontact3"),
  model  = c("LC", "trac"),
  stringsAsFactors = FALSE)
# vConTACT2 exports no hierarchy, so it has no trac model to reproduce.
GRID <- GRID[!(GRID$method == "vcontact2" & GRID$model == "trac"), ]
GRID <- GRID[order(GRID$study, GRID$method, GRID$model), ]

stored_path <- function(study, method, model)
  file.path(ROOT, "data/downstream", study, "prediction",
            sprintf("%s_%s_%s.rds", if (model == "trac") "trac" else "log_contrast", method, study))

rows <- list()
for (i in seq_len(nrow(GRID))) {
  g <- GRID[i, ]
  tag <- sprintf("%s / %s / %s", g$study, g$method, g$model)
  path <- stored_path(g$study, g$method, g$model)
  if (!file.exists(path)) {
    message(sprintf("[%2d/%d] %-34s SKIP (no stored model)", i, nrow(GRID), tag))
    next
  }
  message(sprintf("[%2d/%d] %-34s re-fitting ...", i, nrow(GRID), tag))
  t0 <- Sys.time()
  ok <- TRUE
  res <- tryCatch({
    d  <- load_method_data(g$study, g$method, level = "lev0", need_tree = (g$model == "trac"))
    df <- as.data.frame(d$X); df$disease <- d$label
    if (g$model == "trac") Trac_analysis_1_cv(df, d$tree) else log_contrast_analysis_1_cv(df)
  }, error = function(e) { ok <<- FALSE; message("        ERROR: ", conditionMessage(e)); NULL })
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (!ok || is.null(res)) next

  a_new <- res$Out_lambda$AUC_result
  a_old <- readRDS(path)$Out_lambda$AUC_result
  same  <- length(a_new) == length(a_old) && isTRUE(all.equal(a_old, a_new))
  diff  <- if (length(a_new) == length(a_old)) max(abs(a_old - a_new)) else NA_real_

  message(sprintf("        stored %.6f  refit %.6f  %s  (%.0fs)",
                  mean(a_old), mean(a_new),
                  if (same) "IDENTICAL" else sprintf("DIFFERS by %.3g", diff), secs))

  rows[[length(rows) + 1]] <- data.frame(
    study = g$study, method = g$method, model = g$model,
    stored_mean = round(mean(a_old), 6), refit_mean = round(mean(a_new), 6),
    max_abs_diff = diff, identical = same, seconds = round(secs))
}

out <- do.call(rbind, rows)
dir.create(file.path(ROOT, "results/tables"), recursive = TRUE, showWarnings = FALSE)
dest <- file.path(ROOT, "results/tables/reproducibility_check.csv")
write.csv(out, dest, row.names = FALSE)

message("\n================ SUMMARY ================")
print(out[, c("study", "method", "model", "stored_mean", "refit_mean", "identical")], row.names = FALSE)
message(sprintf("\n%d of %d models reproduce bit-identically.", sum(out$identical), nrow(out)))
if (!all(out$identical)) {
  message("NOT REPRODUCIBLE:")
  print(out[!out$identical, ], row.names = FALSE)
}
message("wrote ", dest)
