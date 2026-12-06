# compute_dataset_summary.R
#
# Single source of truth for the manuscript's dataset numbers (Table 2 /
# tab:datasets and the in-text counts). Computes every count directly from the
# raw data + current results so the table is reproducible and internally
# consistent -- no hand-entered numbers.
#
# Definitions (locked here):
#  - "Viral contigs" (Table 2) = dereplicated contigs, the records of the cohort FASTA
#    (data deposit). The abundance-table row count is printed beside it.
#  - vOTUs pre-filter  = distinct lev0 vOTUs with any abundance in-cohort.
#  - vOTUs post-filter = present (non-zero) in >= round(0.05 * n_samples)
#    (the single 5% prevalence rule; loader default min_prevalence): IBD 6, CRC 3.
#  - CAMISIM genomes/genera = distinct source accessions / genera behind the
#    simulated fragments (ground truth), contigs = simulated input FASTA.

suppressMessages({ library(dplyr); library(readr); library(tibble) })
source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PC <- ROOT
setwd(file.path(PC, "src/prediction"))
source("utils_load_vOTU_data.R")

PREVALENCE <- 0.05   # single prevalence rule -- same as the loader's default min_prevalence

count_fasta <- function(p) if (file.exists(p)) sum(grepl("^>", readLines(p, warn = FALSE))) else NA
# Table 2 reports the dereplicated contigs, i.e. the records of the cohort FASTA. The FASTAs are
# in the data deposit (data/README.md), not in git, so without them only the abundance-table
# rows (which include contigs filtered out before vOTU inference) can be printed.
report_contigs <- function(fasta, raw) {
  n <- count_fasta(fasta)
  cat("  contigs: dereplicated (Table 2) =",
      if (is.na(n)) "n/a -- needs the cohort FASTA from the data deposit" else n, "\n")
  cat("  contigs: abundance-table rows   =", abund_contigs(raw), "\n")
}
abund_contigs <- function(p) {
  d <- if (grepl("\\.tsv", p)) read_tsv(p, show_col_types = FALSE) else read_csv(p, show_col_types = FALSE)
  nrow(d)
}
# min_prevalence = NULL + min_samples = 1 -> UNFILTERED load, so `pre` is the true
# pre-filter count; `post` then applies the 5% rule derived from this cohort's n.
votu <- function(hier, raw, cm, pos, neg) {
  d <- load_votu_prediction_data(hier, raw, cm, pos, neg,
                                 min_samples = 1, min_prevalence = NULL,
                                 level = "lev0", newick_path = NULL)
  mins <- round(PREVALENCE * nrow(d$X))
  c(pre = ncol(d$X), post = sum(colSums(d$X > 0) >= mins), mins = mins)
}
votu_vc2 <- function(ov, raw, cm, pos, neg) {
  d <- load_vcontact2_prediction_data(ov, raw, cm, pos, neg,
                                      min_samples = 1, min_prevalence = NULL)
  mins <- round(PREVALENCE * nrow(d$X))
  c(pre = ncol(d$X), post = sum(colSums(d$X > 0) >= mins), mins = mins)
}
hier <- function(study, method, thr)
  file.path(PC, sprintf("data/votus/%s/vcontact2_pronet_reuse_full/%s/vOTU/hierarchy/vOTU_DF_treshold_%s.csv.gz", study, method, thr))
ov <- function(study) file.path(PC, sprintf("data/input/%s/vcontact2_network/genome_by_genome_overview.csv", study))

## ---- vConTACT3: genus_prediction as vOTU (lev0), same 5% rule via votu() ----
RANKS3 <- c("realm","kingdom","phylum","class","order","family","subfamily","genus")
build_vc3_votu_df <- function(fa_path) {
  fa <- read_csv(fa_path, show_col_types = FALSE); fa <- fa %>% filter(Reference == FALSE, !is.na(Genome))
  tax <- fa[, c("Genome", paste0(RANKS3, "_prediction"))]; colnames(tax) <- c("Genome", RANKS3)
  for (r in RANKS3) tax[[r]] <- vapply(strsplit(as.character(tax[[r]]), "\\|"), `[`, character(1), 1)
  for (i in seq_along(RANKS3)) {
    r <- RANKS3[i]; na <- is.na(tax[[r]]) | tax[[r]] %in% c("", "nan", "NA")
    if (any(na)) tax[[r]][na] <- paste0("unassigned_", r, "_of_", if (i > 1) tax[[RANKS3[i-1]]][na] else "root")
    tax[[r]] <- gsub("[^A-Za-z0-9_]", "_", tax[[r]])
  }
  ftc <- rev(RANKS3); df <- data.frame(row.names = tax$Genome, check.names = FALSE)
  for (i in seq_along(ftc)) df[[paste0("lev", i - 1)]] <- tax[[ ftc[i] ]]
  p <- tempfile(fileext = ".csv.gz"); df %>% rownames_to_column("contig") %>% write_csv(gzfile(p)); p
}
votu_vc3 <- function(fa_path, raw, cm, pos, neg) votu(build_vc3_votu_df(fa_path), raw, cm, pos, neg)
fa3 <- function(study) file.path(PC, sprintf("data/votus/%s/vcontact3/final_assignments.csv", study))

## ---------- IBD ----------
raw_ibd <- file.path(PC, "data/input/ibd/abundance_contigs.tsv.gz")
cm_ibd  <- get_clean_metadata_ibd(file.path(PC, "data/input/ibd/metadata.csv"))
IPOS <- c("Crohn's_disease", "Ulcerative_colitis"); NEG <- "Healthy"
cat("==== IBD ====\n")
report_contigs(file.path(PC, "data/input/ibd/IBD_virus.fasta"), raw_ibd)
cat("  samples =", sum(cm_ibd$label %in% c(IPOS, NEG)), "| conditions:\n"); print(table(cm_ibd$label))
ivn  <- votu(hier("ibd","VirNest","0.8"),  raw_ibd, cm_ibd, IPOS, NEG)
ivmg <- votu(hier("ibd","VirNestMG","0.1"),raw_ibd, cm_ibd, IPOS, NEG)
ivc2 <- votu_vc2(ov("ibd"),                raw_ibd, cm_ibd, IPOS, NEG)
ivc3 <- votu_vc3(fa3("ibd"),               raw_ibd, cm_ibd, IPOS, NEG)
cat(sprintf("  vOTUs pre/post (>=%d, 5%%): VirNest %d/%d  VirNest-MG %d/%d  vConTACT2 %d/%d  vConTACT3 %d/%d\n",
            ivn["mins"], ivn["pre"],ivn["post"], ivmg["pre"],ivmg["post"], ivc2["pre"],ivc2["post"], ivc3["pre"],ivc3["post"]))

## ---------- CRC ----------
raw_crc <- file.path(PC, "data/input/crc/abundance_contigs.tsv")
cm_crc  <- get_clean_metadata_crc(file.path(PC, "data/input/crc/metadata.xlsx"))
CPOS <- "Cancer"
cat("\n==== CRC ====\n")
report_contigs(file.path(PC, "data/input/crc/CRC_virus.fasta"), raw_crc)
cat("  samples (Cancer/Healthy) =", sum(cm_crc$label %in% c(CPOS, NEG)), "| conditions:\n"); print(table(cm_crc$label))
cvn  <- votu(hier("crc","VirNest","0.8"),  raw_crc, cm_crc, CPOS, NEG)
cvmg <- votu(hier("crc","VirNestMG","0.1"),raw_crc, cm_crc, CPOS, NEG)
cvc2 <- votu_vc2(ov("crc"),                raw_crc, cm_crc, CPOS, NEG)
cvc3 <- votu_vc3(fa3("crc"),               raw_crc, cm_crc, CPOS, NEG)
cat(sprintf("  vOTUs pre/post (>=%d, 5%%): VirNest %d/%d  VirNest-MG %d/%d  vConTACT2 %d/%d  vConTACT3 %d/%d\n",
            cvn["mins"], cvn["pre"],cvn["post"], cvmg["pre"],cvmg["post"], cvc2["pre"],cvc2["post"], cvc3["pre"],cvc3["post"]))

## ---------- CAMISIM ----------
cat("\n==== CAMISIM ====\n")
sim_fa <- file.path(PC, "data/input/simulation/camisim600/contigs.fasta.gz")
cat("  simulated contigs (input FASTA) =", tryCatch(count_fasta(sim_fa), error=function(e) NA), "\n")
taxa <- read_tsv(file.path(PC, "data/input/simulation/fullgenome/taxa_lineage.tsv"), show_col_types = FALSE)
ovc <- read_csv(file.path(PC, "data/input/simulation/camisim600/vcontact2_network/genome_by_genome_overview.csv"), show_col_types = FALSE)
frags <- ovc[[1]][grepl("_from_\\d+_to_\\d+_total_\\d+$", ovc[[1]])]
acc <- unique(sub("_from_.*$", "", frags))
gt <- taxa[taxa[[1]] %in% acc, ]
cat("  source genomes (distinct accessions behind fragments) =", length(acc), "\n")
cat("  genera (distinct, ground truth)  =", length(unique(gt$genus[!is.na(gt$genus)])), "\n")
