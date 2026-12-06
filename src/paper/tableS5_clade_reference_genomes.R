# Table S5, "Reference genomes" column: the NCBI viral RefSeq genomes inside each VirNest and
# VirNest-MG clade boxed in Fig. 5, counted by ICTV family.
#
# A clade is the hierarchy node that trac_clade_balance.R matched to the box (column `node` of
# trac_clade_balance_boxes.tsv). Its members are all sequences of the hierarchy file under that
# node: study contigs and the reference genomes that were clustered with them. Reference
# genomes are the members listed in the vConTACT2 genome_by_genome_overview.csv of the study
# that are not study contigs (cohort contigs carry "_NODE_"); names there use "~" for spaces,
# and their family is the overview's Family column.
#
# Usage (repo root):
#   Rscript src/paper/tableS5_clade_reference_genomes.R <trac_clade_balance_boxes.tsv> <out_dir>
# Writes clade_reference_genomes.tsv (one row per clade and family) and prints a summary.
suppressMessages(library(dplyr))
source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: tableS5_clade_reference_genomes.R <boxes_tsv> <out_dir>")
boxes <- read.delim(args[1], stringsAsFactors = FALSE)
out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

HIERARCHY <- list(virnest = c(dir = "VirNest", thr = "0.8"), virnestmg = c(dir = "VirNestMG", thr = "0.1"))
TAILED <- c("Myoviridae", "Podoviridae", "Siphoviridae")  # former families of tailed phages

norm_name <- function(x) gsub("~", " ", x, fixed = TRUE)

rows <- list()
for (i in seq_len(nrow(boxes))) {
  b <- boxes[i, ]
  study <- sub("_.*$", "", b$panel)
  method <- sub("^[^_]+_", "", b$panel)
  if (!method %in% names(HIERARCHY)) next   # vConTACT3 clades are its own taxa, not hierarchy nodes
  h <- HIERARCHY[[method]]
  hier <- read.csv(file.path(ROOT, sprintf("data/votus/%s/vcontact2_pronet_reuse_full/%s/vOTU/hierarchy/vOTU_DF_treshold_%s.csv.gz",
                                           study, h[["dir"]], h[["thr"]])), row.names = 1, check.names = FALSE)
  level <- sub("^vOTU_(lev[0-9]+|lev_root)_.*$", "\\1", b$node)
  if (!level %in% names(hier)) stop("node ", b$node, ": level ", level, " not in the hierarchy file")
  members <- rownames(hier)[hier[[level]] == b$node]
  ov <- read.csv(file.path(ROOT, sprintf("data/input/%s/vcontact2_network/genome_by_genome_overview.csv", study)),
                 stringsAsFactors = FALSE, check.names = FALSE)
  ov <- ov[!duplicated(ov$Genome), ]
  ov <- ov[!grepl("_NODE_", ov$Genome, fixed = TRUE), ]   # study contigs are in the overview too
  ref <- ov[norm_name(ov$Genome) %in% norm_name(members), ]
  fam <- ifelse(is.na(ref$Family) | ref$Family %in% c("", "Unassigned", "unassigned"), "unassigned", ref$Family)
  tab <- if (length(fam)) as.data.frame(table(family = fam), stringsAsFactors = FALSE) else
    data.frame(family = "none", Freq = 0L)
  rows[[length(rows) + 1]] <- data.frame(panel = b$panel, node = b$node, members = length(members),
                                         reference_genomes = nrow(ref), family = tab$family, n = tab$Freq)
  grp <- ifelse(fam %in% TAILED, "tailed phages", ifelse(fam == "unassigned", "unassigned", fam))
  cat(sprintf("%-14s %-13s members %4d  reference genomes %3d  %s\n", b$panel, b$node, length(members), nrow(ref),
              if (length(grp)) paste(sprintf("%s %d", names(table(grp)), as.integer(table(grp))), collapse = ", ") else "none"))
}
out <- bind_rows(rows)
write.table(out, file.path(out_dir, "clade_reference_genomes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", file.path(out_dir, "clade_reference_genomes.tsv"), "\n")

# "nested in M1" (Table S5, Discussion): share of the study contigs of each VirNest clade that lie
# in the VirNest-MG clade of the same cohort.
contigs_of <- function(panel) {
  b <- boxes[boxes$panel == panel, ]
  if (!nrow(b)) return(NULL)
  study <- sub("_.*$", "", panel); h <- HIERARCHY[[sub("^[^_]+_", "", panel)]]
  hier <- read.csv(file.path(ROOT, sprintf("data/votus/%s/vcontact2_pronet_reuse_full/%s/vOTU/hierarchy/vOTU_DF_treshold_%s.csv.gz",
                                           study, h[["dir"]], h[["thr"]])), row.names = 1, check.names = FALSE)
  level <- sub("^vOTU_(lev[0-9]+|lev_root)_.*$", "\\1", b$node)
  grep("_NODE_", rownames(hier)[hier[[level]] == b$node], value = TRUE, fixed = TRUE)
}
for (study in c("ibd", "crc")) {
  v <- contigs_of(paste0(study, "_virnest")); m <- contigs_of(paste0(study, "_virnestmg"))
  if (length(v) && length(m))
    cat(sprintf("%s: %d of %d contigs of the VirNest clade lie in the VirNest-MG clade\n", study, sum(v %in% m), length(v)))
}
