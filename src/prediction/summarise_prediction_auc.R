# summarise_prediction_auc.R
#
# The out-of-sample AUC table for one cohort, read back from the saved model
# objects rather than recomputed. Every prediction run writes an .rds holding
# all 50 cross-validation repetitions in Out_lambda$AUC_result; this reads them
# and reports mean, standard error and the replicate count.
#
# Run:
#   VIRNEST_ROOT=$(pwd) Rscript src/prediction/summarise_prediction_auc.R        # both cohorts
#   VIRNEST_ROOT=$(pwd) Rscript src/prediction/summarise_prediction_auc.R ibd
#
# WHY THIS EXISTS. The table used to be built inline, twice, as a side effect of
# run_vcontact3_prediction_{ibd,crc}.R -- each from its own hardcoded list of
# method names. The two lists disagreed: the CRC one had seven entries, the IBD
# one six, so VirNestMG / LC was absent from every IBD table even though
# log_contrast_virnestmg_ibd.rds had been on disk the whole time. A missing row
# is indistinguishable from a method that was never run, which is exactly the
# failure a hardcoded list invites. Here the grid is enumerated from METHODS
# below, and a model file that cannot be found is reported as a warning and
# written as NA -- never silently dropped.
#
# The standard error is over the 50 repetitions, sd / sqrt(n). It describes the
# spread of the cross-validation, not a confidence interval on a population.

suppressMessages(library(readr))

source(file.path(Sys.getenv("VIRNEST_ROOT", unset = getwd()), "config/paths.R"))

# method key -> display label, and whether it exports a hierarchy for trac to
# aggregate along. vConTACT2 returns one flat partition and has no nested tree,
# so no trac model exists for it; that is a property of the method, not a gap.
METHODS <- list(
  list(key = "virnest",   label = "VirNest",    trac = TRUE),
  list(key = "virnestmg", label = "VirNest-MG", trac = TRUE),
  list(key = "vcontact2", label = "vConTACT2",  trac = FALSE),
  list(key = "vcontact3", label = "vConTACT3",  trac = TRUE)
)

STUDIES <- c("ibd", "crc")

model_path <- function(study, model, key)
  file.path(ROOT, "data/downstream", study, "prediction",
            sprintf("%s_%s_%s.rds", if (model == "trac") "trac" else "log_contrast", key, study))

read_aucs <- function(path) {
  if (!file.exists(path)) return(NULL)
  a <- readRDS(path)$Out_lambda$AUC_result
  a[!is.na(a)]
}

summarise_study <- function(study) {
  rows <- list()
  for (m in METHODS) {
    for (model in c("LC", "trac")) {
      if (model == "trac" && !m$trac) next
      path <- model_path(study, model, m$key)
      a <- read_aucs(path)
      if (is.null(a)) {
        warning(sprintf("[%s] missing model file, written as NA: %s", study, basename(path)),
                call. = FALSE, immediate. = TRUE)
        rows[[length(rows) + 1]] <- data.frame(
          method = m$label, model = model,
          mean_auc = NA_real_, se_auc = NA_real_, n_reps = 0L)
        next
      }
      rows[[length(rows) + 1]] <- data.frame(
        method = m$label, model = model,
        mean_auc = round(mean(a), 3),
        se_auc   = round(sd(a) / sqrt(length(a)), 3),
        n_reps   = length(a))
    }
  }
  out <- do.call(rbind, rows)
  out <- out[order(-out$mean_auc, na.last = TRUE), ]
  rownames(out) <- NULL

  # Every model is fitted on the same samples and the same 50 splits, so an
  # unequal replicate count means the runs are not comparable.
  n <- unique(out$n_reps[out$n_reps > 0])
  if (length(n) > 1)
    warning(sprintf("[%s] replicate counts differ across models (%s): the AUCs are not comparable",
                    study, paste(sort(n), collapse = ", ")), call. = FALSE, immediate. = TRUE)

  dest <- file.path(ROOT, "data/downstream", study, "prediction",
                    sprintf("auc_comparison_%s.csv", study))
  write_csv(out, dest)
  cat(sprintf("\n[%s] %d models, %d repetitions each\n", toupper(study), nrow(out),
              if (length(n) == 1) n else NA_integer_))
  print(out, row.names = FALSE)
  cat("wrote ", dest, "\n", sep = "")
  invisible(out)
}

# ---------------------------------------------------------------------------
# The manuscript table, emitted from the same numbers.
#
# The paper used to quote these AUCs by hand, which is how it came to print a
# standard error its own figure contradicted. Generating the table means the
# prose and the models cannot drift apart without the table changing too.
# ---------------------------------------------------------------------------
write_latex_table <- function(res) {
  fmt <- function(d, i) if (!nrow(d) || is.na(d$mean_auc[i])) "--" else
    sprintf("%.3f $\\pm$ %.3f", d$mean_auc[i], d$se_auc[i])

  grid <- unique(do.call(rbind, lapply(res, function(d) d[, c("method", "model")])))
  grid <- grid[order(match(grid$method, sapply(METHODS, `[[`, "label")),
                     grid$model != "LC"), ]

  best <- lapply(res, function(d) d$mean_auc[which.max(d$mean_auc)])

  lines <- c(
    "\\begin{table}[!ht]", "  \\centering\\small",
    paste0("  \\caption{Out-of-sample classification performance. Mean area under the ROC ",
           "curve over 50 random two-thirds/one-third splits, $\\pm$ one standard error over ",
           "those 50 repetitions. SLC is the sparse log-contrast model over the inferred vOTUs; ",
           "trac aggregates the same vOTUs along the estimated hierarchy. vConTACT2 returns a ",
           "single flat partition and exports no hierarchy, so no trac model is defined for it. ",
           "vOTUs were filtered to those present in at least 5\\% of samples in each cohort. ",
           "Bold marks the best value in each cohort.}"),
    "  \\label{tab:prediction_auc}",
    "  \\begin{tabular}{llrr}", "    \\toprule",
    "    Method & Model & IBD & CRC \\\\", "    \\midrule")

  prev <- ""
  for (i in seq_len(nrow(grid))) {
    meth <- grid$method[i]; mod <- grid$model[i]
    cells <- vapply(names(res), function(s) {
      d <- res[[s]]; k <- which(d$method == meth & d$model == mod)
      if (!length(k)) return("--")
      txt <- fmt(d, k)
      if (!is.na(d$mean_auc[k]) && d$mean_auc[k] == best[[s]]) paste0("\\textbf{", txt, "}") else txt
    }, character(1))
    lines <- c(lines, sprintf("    %s & %s & %s & %s \\\\",
                              if (meth == prev) "" else meth,
                              if (mod == "LC") "SLC" else "trac",
                              cells[["ibd"]], cells[["crc"]]))
    prev <- meth
  }

  lines <- c(lines, "    \\bottomrule", "  \\end{tabular}", "\\end{table}")
  dir.create(file.path(ROOT, "results/tables"), recursive = TRUE, showWarnings = FALSE)
  dest <- file.path(ROOT, "results/tables/prediction_auc.tex")
  writeLines(lines, dest)
  cat("\nwrote ", dest, "\n", sep = "")
}

args <- commandArgs(trailingOnly = TRUE)
todo <- if (length(args)) args else STUDIES
unknown <- setdiff(todo, STUDIES)
if (length(unknown)) stop("unknown study: ", paste(unknown, collapse = ", "))
res <- setNames(lapply(todo, summarise_study), todo)
if (all(STUDIES %in% todo)) write_latex_table(res)
