# verify_da_reproducibility.R
#
# Recomputes every differential-abundance result from the input abundance
# tables and checks it against the file saved on disk -- not just the count,
# but the identity of the called vOTUs.
#
# Run (not part of `make da`; it re-runs all 24 tests):
#   VIRNEST_ROOT=$(pwd) Rscript src/differential_abundance/verify_da_reproducibility.R
#
# WHY THE SET AND NOT THE COUNT. Two runs can call the same NUMBER of vOTUs and
# a different set of them; a count check would pass while the figure's rows
# changed underneath. The comparison here is on the feature identifiers.
#
# DESeq2, LinDA and Wilcoxon-CLR are all deterministic given their input, so a
# correct recompute must match exactly. Anything else means an input moved.
#
# NOTHING IS OVERWRITTEN: results are recomputed in memory. The only file
# written is the report.

suppressMessages({
  source(file.path(Sys.getenv("VIRNEST_ROOT", unset = getwd()), "config/paths.R"))
  owd <- setwd(file.path(ROOT, "src/prediction"))
  source("utils_load_vOTU_data.R"); source("study_method_config.R")
  setwd(file.path(ROOT, "src/differential_abundance"))
  source("utils_differential_abundance.R")
  setwd(owd)
})

METHODS <- c(VirNest = "virnest", `VirNest-MG` = "virnestmg",
             vConTACT2 = "vcontact2", vConTACT3 = "vcontact3")
STUDIES <- c("ibd", "crc")
TESTS   <- c("LinDA", "DESeq2", "Wilcoxon-CLR")
ALPHA   <- 0.05

da_dir <- function(study) file.path(ROOT, "data/downstream", study, "differential_abundance")

stored_set <- function(study, m, test) {
  d <- da_dir(study)
  if (test == "LinDA") {
    f <- file.path(d, sprintf("linda_%s_%s.rds", m, study))
    if (!file.exists(f)) return(NULL)
    tab <- readRDS(f)$output[[1]]
    return(sort(rownames(tab)[which(tab$padj < ALPHA)]))
  }
  if (test == "DESeq2") {
    f <- file.path(d, sprintf("deseq2_%s_%s.csv", m, study))
    if (!file.exists(f)) return(NULL)
    tab <- read.csv(f); return(sort(as.character(tab[[1]][which(tab$padj < ALPHA)])))
  }
  f <- file.path(d, sprintf("wilcoxon_clr_%s_%s.csv", m, study))
  if (!file.exists(f)) return(NULL)
  tab <- read.csv(f)
  col <- grep("adjusted_p_value|padj|qval", names(tab), value = TRUE)[1]
  sort(as.character(tab[[1]][which(tab[[col]] < ALPHA)]))
}

refit_set <- function(X, y, test) {
  if (test == "LinDA") {
    r <- run_linda(X, y, pseudocount = 0.25, alpha = ALPHA)$output[[1]]
    return(sort(rownames(r)[which(r$padj < ALPHA)]))
  }
  if (test == "DESeq2") {
    r <- run_deseq2(X, y, sfType = "poscounts")
    return(sort(rownames(r)[which(r$padj < ALPHA)]))
  }
  r <- run_wilcoxon_clr(X, y)
  sort(as.character(r$feature[which(r$adjusted_p_value < ALPHA)]))
}

rows <- list()
for (study in STUDIES) for (label in names(METHODS)) {
  m <- METHODS[[label]]
  d <- tryCatch(load_method_data(study, m), error = function(e) NULL)
  if (is.null(d)) { message(sprintf("[%s/%s] SKIP: cannot load", study, label)); next }
  X <- d$X
  y <- ifelse(d$label == "Healthy", 0, 1)
  for (test in TESTS) {
    old <- stored_set(study, m, test)
    if (is.null(old)) {
      message(sprintf("[%s/%s/%s] SKIP: no stored result", study, label, test)); next
    }
    t0 <- Sys.time()
    new <- tryCatch(refit_set(X, y, test),
                    error = function(e) { message("   ERROR: ", conditionMessage(e)); NULL })
    secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    if (is.null(new)) next
    same <- identical(old, new)
    message(sprintf("[%-3s %-11s %-13s] stored %3d  refit %3d  %s  (%.0fs)",
                    study, label, test, length(old), length(new),
                    if (same) "IDENTICAL SET" else "*** DIFFERS ***", secs))
    rows[[length(rows) + 1]] <- data.frame(
      study = study, method = label, test = test,
      stored_n = length(old), refit_n = length(new),
      identical_set = same, seconds = round(secs))
  }
}

out <- do.call(rbind, rows)
dir.create(file.path(ROOT, "results/tables"), recursive = TRUE, showWarnings = FALSE)
dest <- file.path(ROOT, "results/tables/da_reproducibility_check.csv")
write.csv(out, dest, row.names = FALSE)
message(sprintf("\n%d of %d DA results reproduce with an identical called set.",
                sum(out$identical_set), nrow(out)))
if (!all(out$identical_set)) print(out[!out$identical_set, ], row.names = FALSE)
message("wrote ", dest)
