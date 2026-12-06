# summarise_differential_abundance.R
#
# The differential-abundance count table for both cohorts, read back from the
# saved per-test results rather than recounted by hand.
#
# Run:
#   VIRNEST_ROOT=$(pwd) Rscript src/differential_abundance/summarise_differential_abundance.R
#
# WHY THIS EXISTS. Every DA count quoted in the manuscript -- how many vOTUs each
# test calls, and the union of LinDA and DESeq2 that defines the heatmap rows --
# was previously obtained by opening the result files by hand. The prediction
# side had the same gap, and it let a wrong standard error and a missing table
# row survive review. A count that is retyped is a count that can drift.
#
# The union column is the rule the figure actually uses: rows of the DA heatmaps
# are the vOTUs called by DESeq2 OR LinDA. Wilcoxon-CLR is reported but excluded
# from that union -- see the note in utils_differential_abundance.R.
#
# A method whose result file is missing is reported as NA with a warning, never
# dropped, so an un-run method cannot masquerade as one that found nothing.

suppressMessages(library(readr))

source(file.path(Sys.getenv("VIRNEST_ROOT", unset = getwd()), "config/paths.R"))

METHODS <- c(VirNest = "virnest", `VirNest-MG` = "virnestmg",
             vConTACT2 = "vcontact2", vConTACT3 = "vcontact3")
STUDIES <- c("ibd", "crc")
ALPHA   <- 0.05

da_dir <- function(study) file.path(ROOT, "data/downstream", study, "differential_abundance")

# Fallback for methods that write ONE table covering all three tests instead of a
# file per test. run_vcontact3_da_{ibd,crc}.R does exactly that: it emits
# da_all_methods_vcontact3_<study>.csv with a padj_* column per test and no
# per-test files, so every per-test path below is absent for vConTACT3 and the
# summary degraded to NA behind a warning. Written generically rather than as a
# vConTACT3 special case, so any method adopting that layout is picked up.
from_combined <- function(d, study, method, test) {
  f <- file.path(d, sprintf("da_all_methods_%s_%s.csv", method, study))
  if (!file.exists(f)) return(NULL)
  col <- c("LinDA" = "padj_linda", "DESeq2" = "padj_deseq2",
           "Wilcoxon-CLR" = "padj_wilcoxon_clr")[[test]]
  tab <- read.csv(f)
  if (!col %in% names(tab)) return(NULL)
  # which() drops NA, so a feature the test could not evaluate is excluded rather
  # than counted -- the same behaviour as the per-test readers below.
  as.character(tab[[1]][which(tab[[col]] < ALPHA)])
}

# Each test stores its adjusted p-values differently; keep that knowledge here
# rather than spread across the callers.
sig_features <- function(study, method, test) {
  d <- da_dir(study)
  if (test == "LinDA") {
    f <- file.path(d, sprintf("linda_%s_%s.rds", method, study))
    if (!file.exists(f)) return(from_combined(d, study, method, test))
    tab <- readRDS(f)$output[[1]]
    return(rownames(tab)[which(tab$padj < ALPHA)])
  }
  if (test == "DESeq2") {
    f <- file.path(d, sprintf("deseq2_%s_%s.csv", method, study))
    if (!file.exists(f)) return(from_combined(d, study, method, test))
    tab <- read.csv(f)
    return(as.character(tab[[1]][which(tab$padj < ALPHA)]))
  }
  f <- file.path(d, sprintf("wilcoxon_clr_%s_%s.csv", method, study))
  if (!file.exists(f)) return(from_combined(d, study, method, test))
  tab <- read.csv(f)
  col <- grep("adjusted_p_value|padj|qval", names(tab), value = TRUE)[1]
  as.character(tab[[1]][which(tab[[col]] < ALPHA)])
}

summarise_study <- function(study) {
  rows <- list()
  for (label in names(METHODS)) {
    m <- METHODS[[label]]
    tests <- c("LinDA", "DESeq2", "Wilcoxon-CLR")
    hits <- setNames(lapply(tests, function(tst) sig_features(study, m, tst)), tests)
    for (tst in tests) {
      if (is.null(hits[[tst]]))
        warning(sprintf("[%s] %s / %s: result file missing, written as NA", study, label, tst),
                call. = FALSE, immediate. = TRUE)
      rows[[length(rows) + 1]] <- data.frame(
        study = study, method = label, test = tst,
        n_significant = if (is.null(hits[[tst]])) NA_integer_ else length(hits[[tst]]))
    }
    # the figure's row-selection rule, made explicit
    u <- if (is.null(hits$LinDA) || is.null(hits$DESeq2)) NA_integer_
         else length(union(hits$LinDA, hits$DESeq2))
    rows[[length(rows) + 1]] <- data.frame(
      study = study, method = label, test = "LinDA or DESeq2 (heatmap rows)",
      n_significant = u)
  }
  out <- do.call(rbind, rows); rownames(out) <- NULL
  dest <- file.path(da_dir(study), sprintf("da_counts_%s.csv", study))
  write_csv(out, dest)

  wide <- reshape(out, idvar = "method", timevar = "test", direction = "wide", drop = "study")
  names(wide) <- sub("^n_significant\\.", "", names(wide))
  cat(sprintf("\n[%s]  significant vOTUs at BH q < %.2f\n", toupper(study), ALPHA))
  print(wide, row.names = FALSE)
  cat("wrote ", dest, "\n", sep = "")
  invisible(out)
}

invisible(lapply(STUDIES, summarise_study))
