#!/usr/bin/env Rscript
# Regression test for the DA + prediction harness refactor.
#
# Builds a tiny SYNTHETIC fixture (no real data) and asserts the refactored
# harness reproduces a direct call to the same statistic function.
#
#   GATING (exit 1 on failure):
#     - both loader branches (hierarchy / overview) return samples x features
#     - trac loader returns a phylo tree; refuses overview methods
#     - DA harness writes the expected file
#     - harness output == direct run_wilcoxon_clr() call   (deterministic)
#   INFORMATIONAL (reported, non-gating -- may vary on toy data / be slow):
#     - DESeq2 / LinDA execute and write
#     - SLC / trac execute            (only when RUN_PRED=1; slow 50-rep CV)

suppressMessages({ library(readr); library(ape) })
set.seed(1)

REPO <- Sys.getenv("VIRNEST_ROOT", unset = NA)
if (is.na(REPO)) {
  a <- grep("--file=", commandArgs(FALSE), value = TRUE)
  REPO <- if (length(a)) normalizePath(file.path(dirname(sub("--file=", "", a[1])), "..")) else normalizePath(getwd())
}
sp <- function(p) suppressMessages(source(file.path(REPO, p)))

FIX <- file.path(tempdir(), "vnfix")
hdir <- file.path(FIX, "data/votus/test/vcontact2_pronet_reuse_full/M/vOTU/hierarchy")
tdir <- file.path(FIX, "data/votus/test/vcontact2_pronet_reuse_full/M/vOTU/virus_tree")
odir <- file.path(FIX, "data/input/test/vcontact2_network")
for (d in c(hdir, tdir, odir, file.path(FIX, "data/input/test"))) dir.create(d, recursive = TRUE, showWarnings = FALSE)

Nc <- 40; Ns <- 24
contigs <- paste0("c", 1:Nc); samples <- paste0("s", 1:Ns)
lev0 <- paste0("v", ((0:(Nc-1)) %% 16) + 1)
lev1 <- paste0("f", (as.integer(sub("v","",lev0)) - 1) %/% 2 + 1)
lev2 <- paste0("o", (as.integer(sub("f","",lev1)) - 1) %/% 2 + 1)
write_csv(data.frame(contig_id = contigs, lev0 = lev0, lev1 = lev1, lev2 = lev2),
          file.path(hdir, "vOTU_DF_treshold_0.8.csv.gz"))
grp <- rep(c(0, 1), each = Ns/2)
ab  <- matrix(rpois(Nc*Ns, 5), nrow = Nc, dimnames = list(contigs, samples))
ab[1:6, grp == 1] <- ab[1:6, grp == 1] + rpois(6*sum(grp == 1), 10)
write_tsv(data.frame(contig_id = contigs, as.data.frame(ab), check.names = FALSE),
          file.path(FIX, "data/input/test/abundance_contigs.tsv"))
write_csv(data.frame(Genome = contigs, VC = lev0), file.path(odir, "genome_by_genome_overview.csv"))
write.tree(rtree(length(unique(lev0)), tip.label = unique(lev0)),
           file.path(tdir, "vOTU_Tree_treshold_0.8.nwk"))

sp("src/prediction/utils_load_vOTU_data.R"); sp("src/prediction/study_method_config.R")
sp("src/differential_abundance/utils_differential_abundance.R"); sp("src/differential_abundance/da_harness.R")
sp("src/prediction/utils_r_trac_log_contrast.R"); sp("src/prediction/pred_harness.R")

.ROOT <<- FIX
STUDY_BASE <<- list(test = list(
  raw_abundance   = file.path(FIX, "data/input/test/abundance_contigs.tsv"), metadata_path = NA,
  get_metadata    = function(p) data.frame(sample_id = samples, label = ifelse(grp == 1, "Cancer", "Healthy"), stringsAsFactors = FALSE),
  positive_labels = "Cancer", negative_labels = "Healthy", min_samples = 1))
METHOD_REG <<- list(hm = list(source = "hierarchy", dir = "M", thr = "0.8"), om = list(source = "overview"))

crit_ok <- TRUE; info_ok <- TRUE
crit <- function(name, ok) { cat(sprintf("  [%s] %s\n", if (ok) "PASS" else "FAIL", name)); crit_ok <<- crit_ok && ok }
info <- function(name, ok) { cat(sprintf("  [%s] %s (informational)\n", if (ok) "ok" else "skip", name)); info_ok <<- info_ok && ok }

d_h <- load_method_data("test", "hm"); d_o <- load_method_data("test", "om"); d_t <- load_method_data("test", "hm", need_tree = TRUE)
crit("loader hierarchy -> samples x features", nrow(d_h$X) == Ns && ncol(d_h$X) >= 1 && all(d_h$y %in% c(0,1)))
crit("loader overview   -> samples x VC-groups", nrow(d_o$X) == Ns && all(d_o$y %in% c(0,1)))
crit("loader need_tree returns phylo",           inherits(d_t$tree, "phylo"))
crit("trac refuses overview (no tree)",          tryCatch({ load_method_data("test","om",need_tree=TRUE); FALSE }, error = function(e) grepl("no nested tree", conditionMessage(e))))

run_da_for_method("hm", "wilcoxon_clr")
np <- file.path(FIX, "data/downstream/test/differential_abundance/wilcoxon_clr_hm_test.csv")
crit("harness wrote wilcoxon_clr_hm_test.csv", file.exists(np))
tmp <- tempfile(fileext = ".csv"); write.csv(run_wilcoxon_clr(d_h$X, d_h$y), tmp, row.names = FALSE)
crit("harness output == direct call", file.exists(np) && isTRUE(all.equal(read.csv(np), read.csv(tmp))))

info("deseq2 executes + writes", tryCatch({ run_da_for_method("hm","deseq2"); file.exists(file.path(FIX,"data/downstream/test/differential_abundance/deseq2_hm_test.csv")) }, error=function(e){cat("      (",conditionMessage(e),")\n");FALSE}))
info("linda executes + writes",  tryCatch({ run_da_for_method("hm","linda");  file.exists(file.path(FIX,"data/downstream/test/differential_abundance/linda_hm_test.rds")) }, error=function(e){cat("      (",conditionMessage(e),")\n");FALSE}))
if (Sys.getenv("RUN_PRED") == "1") {
  info("SLC executes + writes",  tryCatch({ run_slc_for_method("hm");  file.exists(file.path(FIX,"data/downstream/test/prediction/log_contrast_hm_test.rds")) }, error=function(e){cat("      (",conditionMessage(e),")\n");FALSE}))
  info("trac executes + writes", tryCatch({ run_trac_for_method("hm"); file.exists(file.path(FIX,"data/downstream/test/prediction/trac_hm_test.rds")) }, error=function(e){cat("      (",conditionMessage(e),")\n");FALSE}))
}

cat(if (crit_ok) "\nGATING CHECKS PASSED\n" else "\nGATING CHECKS FAILED\n")
quit(status = if (crit_ok) 0 else 1)
