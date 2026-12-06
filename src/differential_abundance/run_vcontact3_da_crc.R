# run_vcontact3_da_crc.R  (EXPLORATORY)
#
# CRC counterpart of run_vcontact3_da_ibd.R: common 3-method differential
# abundance (DESeq2 poscounts, LinDA 0.25/alpha=0.05, Wilcoxon-CLR) on
# vConTACT3's CRC genus-vOTUs, plus vConTACT2/VirNest/VirNest-MG through the
# identical pipeline. Significant = padj < 0.05; min_padj = per-vOTU minimum
# across the three methods. NB: Wilcoxon-CLR / min_padj union is a CLR-closure
# artifact -- read DESeq2 and LinDA as the robust comparison.
#
# Exploratory: writes only into this folder.

suppressMessages({ library(dplyr); library(readr); library(tibble) })

source(file.path(Sys.getenv("VIRNEST_ROOT", getwd()), "config/paths.R"))
PAPER_CODE = ROOT
SHARED     = file.path(PAPER_CODE, "src")
VC3_DIR    = file.path(VOTUS_DIR, "crc/vcontact3")
OUT        = file.path(DOWNSTREAM_DIR, "crc/differential_abundance")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

source(file.path(SHARED, "prediction/utils_load_vOTU_data.R"))
source(file.path(SHARED, "differential_abundance/utils_differential_abundance.R"))

RAW_ABUNDANCE = file.path(PAPER_CODE, "data/input/crc/abundance_contigs.tsv")
METADATA      = file.path(PAPER_CODE, "data/input/crc/metadata.xlsx")
POS = "Cancer"; NEG = "Healthy"; MIN_SAMPLES = 4; ALPHA = 0.05

clean_metadata = get_clean_metadata_crc(METADATA)

load_votu = function(hierarchy_path) {
  d = load_votu_prediction_data(hierarchy_path, RAW_ABUNDANCE, clean_metadata,
                                POS, NEG, min_samples = MIN_SAMPLES, level = "lev0",
                                newick_path = NULL)
  list(X = d$X, y = d$y)
}
loaders = list(
  "vConTACT3" = function() load_votu(file.path(VC3_DIR, "vOTU_DF_vcontact3_crc.csv.gz")),
  "vConTACT2" = function() {
    d = load_vcontact2_prediction_data(
      file.path(PAPER_CODE, "data/input/crc/vcontact2_network/genome_by_genome_overview.csv"),
      RAW_ABUNDANCE, clean_metadata, POS, NEG, min_samples = MIN_SAMPLES)
    list(X = d$X, y = d$y)
  },
  "VirNest"   = function() load_votu(file.path(PAPER_CODE, "data/votus/crc/vcontact2_pronet_reuse_full/VirNest/vOTU/hierarchy/vOTU_DF_treshold_0.8.csv.gz")),
  "VirNestMG" = function() load_votu(file.path(PAPER_CODE, "data/votus/crc/vcontact2_pronet_reuse_full/VirNestMG/vOTU/hierarchy/vOTU_DF_treshold_0.1.csv.gz"))
)

rows = list()
for (m in names(loaders)) {
  message(sprintf("[DA-%s] loading + running 3-method DA ...", m))
  d = loaders[[m]]()
  # Drop all-zero samples: DESeq2 poscounts gives an NA size factor for a
  # sample with zero counts across all vOTUs (crashes). Such a sample carries
  # no DA information anyway. Per-method (a zero sample here may be non-zero
  # under another method's vOTUs).
  nz = rowSums(d$X) > 0
  if (any(!nz)) message(sprintf("  dropping %d all-zero sample(s)", sum(!nz)))
  d$X = d$X[nz, , drop = FALSE]; d$y = d$y[nz]
  da = run_da_all_methods_min_padj(d$X, d$y, sfType = "poscounts", pseudocount = 0.25, alpha = ALPHA)
  if (m == "vConTACT3") write_csv(da, file.path(OUT, "da_all_methods_vcontact3_crc.csv"))
  sig = function(col) sum(da[[col]] < ALPHA, na.rm = TRUE)
  rows[[m]] = data.frame(method = m, n_votus = ncol(d$X),
    sig_deseq2 = sig("padj_deseq2"), sig_linda = sig("padj_linda"),
    sig_wilcoxon_clr = sig("padj_wilcoxon_clr"), sig_union_min_padj = sig("min_padj"))
  message(sprintf("  %s: %d vOTUs | DESeq2=%d LinDA=%d WilcoxCLR=%d | union(min_padj<%.2f)=%d",
                  m, ncol(d$X), rows[[m]]$sig_deseq2, rows[[m]]$sig_linda,
                  rows[[m]]$sig_wilcoxon_clr, ALPHA, rows[[m]]$sig_union_min_padj))
}

summ = do.call(rbind, rows)
write_csv(summ, file.path(OUT, "da_comparison_crc.csv"))
message("\n[DA/crc] significant vOTUs at padj<0.05 (same CRC samples, common 3-method DA):")
print(summ, row.names = FALSE)
message("\nDone. Outputs in ", OUT)
