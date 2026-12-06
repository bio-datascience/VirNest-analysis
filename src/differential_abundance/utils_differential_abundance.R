# utils_differential_abundance.R
#
# Shared differential-abundance (DA) statistics for CRC and IBD. Every
# {deseq2,linda,wilcoxon_clr}_*.R script sources this module and the
# prediction pipeline's own utils_load_vOTU_data.R for preprocessing
# (load_votu_prediction_data / load_vcontact2_prediction_data,
# get_clean_metadata_crc / get_clean_metadata_ibd) -- confirmed 2026-08-02
# that these already do exactly what the legacy aggregate_df/prepare_data2
# helpers (Plot_virnest_paper_functions.R) did for CRC, so no need to port
# those. No per-study, per-method copy-pasted preprocessing.
#
# DESeq2 and LinDA statistics are inspired by the legacy
# analyses/{crc,ibd}/statistics/code/{CRC_DA_Deseq2_LinDA,DA_abundance_Deseqs_linda}.Rmd,
# but the legacy CRC and IBD notebooks used different settings per study
# (CRC: sfType="poscounts", +0.25 pseudocount, alpha=0.1; IBD: package
# defaults) -- confirmed 2026-08-03 this was the actual legacy behavior, not
# a draft artifact, but decided NOT to carry that per-study inconsistency
# into this pipeline: a fresh, well-organized runner shouldn't apply
# different statistical settings to CRC vs. IBD just because two old
# notebooks happened to diverge. run_deseq2()/run_linda() below take
# NULL-able overrides for flexibility, but every *_virnest.R / *_virnestmg.R
# / *_vcontact2.R script now passes the SAME settings for both studies
# (sfType="poscounts", pseudocount=0.25, alpha=0.05 -- "poscounts" is the
# standard recommendation for sparse/zero-inflated count data generally,
# not a CRC-specific fix; alpha=0.05 is the conventional significance
# threshold). This means DA numbers will differ from the original paper's
# published counts -- expected, since the goal is one consistent,
# defensible methodology across studies, not a byte-for-byte reproduction
# of legacy per-study quirks.
#
# Wilcoxon-CLR has NO surviving source anywhere in this repo or the
# original (now-moved) Dropbox folders the legacy Rmd pointed at -- only
# pre-computed, CRC-only output CSVs survive, with no IBD equivalent and no
# generating script. run_wilcoxon_clr() below is a fresh, standard
# implementation (CLR transform, per-feature Wilcoxon rank-sum, BH/FDR
# correction), not a port -- confirmed with the user 2026-08-02.

library(DESeq2)
library(MicrobiomeStat)


#' DESeq2 differential abundance between two disease groups.
#'
#' @param X samples x vOTU/VC abundance matrix (raw, non-negative; from
#'   load_votu_prediction_data()$X or load_vcontact2_prediction_data()$X)
#' @param y numeric 0/1 group vector, same sample order as rownames(X)
#'   (0 = negative_labels group, 1 = positive_labels group)
#' @param sfType size-factor estimator passed to DESeq(); NULL uses
#'   DESeq2's own default ("ratio"), matching the legacy IBD notebook.
#'   "poscounts" matches the legacy CRC notebook.
#' @return a DESeqResults data.frame (baseMean, log2FoldChange, pvalue,
#'   padj, ...), contrast = 1 (disease) vs 0 (control)
run_deseq2 = function(X, y, sfType = "poscounts") {
  counts = as.data.frame(t(X))
  # A raw abundance value strictly between 0 and 1 is real (non-zero)
  # detection, but would round down to a false zero -- bump it up to 1
  # before rounding to integer counts, matching the legacy notebook.
  counts[counts > 0 & counts < 1] = 1
  counts = round(counts)

  # Drop samples with zero total count: DESeq2's poscounts size factor is NA
  # for an all-zero sample, which sparse methods (e.g. vConTACT3) can produce
  # (a sample with no detected vOTUs). No effect on dense methods.
  keep_samp = colSums(counts) > 0
  if (!all(keep_samp)) { counts = counts[, keep_samp, drop = FALSE]; y = y[keep_samp] }

  col_data = data.frame(disease = factor(y, levels = c(0, 1)), row.names = colnames(counts))

  dds = DESeqDataSetFromMatrix(countData = as.matrix(counts), colData = col_data, design = ~ disease)
  if (is.null(sfType)) {
    dds = suppressWarnings(DESeq(dds, quiet = TRUE))
  } else {
    dds = suppressWarnings(DESeq(dds, sfType = sfType, quiet = TRUE))
  }
  as.data.frame(results(dds, contrast = c("disease", "1", "0")))
}


#' LinDA (linear model for differential abundance, MicrobiomeStat package)
#' between two disease groups.
#'
#' @param X,y see run_deseq2()
#' @param pseudocount added to counts before linda(); NULL skips it
#'   (linda() falls back to its own imputation approach), matching the
#'   legacy IBD notebook. 0.25 matches the legacy CRC notebook.
#' @param alpha significance threshold passed to linda(); NULL uses
#'   linda()'s own default (0.05), matching the legacy IBD notebook. 0.1
#'   matched the legacy CRC notebook and WAS this default, which contradicted
#'   the 0.05 pinned in the header above and passed by every caller
#'   (da_harness.R, run_vcontact3_da_*.R, run_da_all_methods_min_padj). No
#'   published number was affected, because no caller relied on the default --
#'   but a caller that omitted `alpha` silently got the CRC notebook's 0.1,
#'   which is how the two legacy notebooks diverged in the first place. Now
#'   0.05, so the default agrees with the documented pin.
#' @return the linda() result object (access significance via
#'   $output$disease1$padj / $reject)
run_linda = function(X, y, pseudocount = 0.25, alpha = 0.05) {
  counts = as.data.frame(t(X))
  # Same sparse-sample guard as run_deseq2: an all-zero sample makes LinDA's
  # CLR / linear model NA/Inf; drop it. No effect on dense methods.
  keep_samp = colSums(counts) > 0
  if (!all(keep_samp)) { counts = counts[, keep_samp, drop = FALSE]; y = y[keep_samp] }
  if (!is.null(pseudocount)) counts = counts + pseudocount
  col_data = data.frame(disease = factor(y, levels = c(0, 1)), row.names = colnames(counts))
  if (is.null(alpha)) {
    linda(counts, col_data, formula = "~ disease")
  } else {
    linda(counts, col_data, formula = "~ disease", alpha = alpha)
  }
}


#' Wilcoxon rank-sum test on CLR-transformed abundance -- fresh design (no
#' surviving legacy source, see file header). CLR is computed per SAMPLE
#' (row): log2(x + pseudocount), centered by that sample's own mean across
#' features -- the standard compositional-data transform. log2_fc is the
#' difference of per-group mean CLR values (interpretable as a compositional
#' log2 fold-change); p-values are BH/FDR-adjusted across features.
#'
#' @param X,y see run_deseq2()
#' @param pseudocount added before the log2 transform (default 0.5, a
#'   common choice for compositional count data smaller than DESeq2/LinDA's
#'   own pseudocount conventions since CLR is more sensitive to the exact
#'   value at very low counts)
#' @return data.frame(feature, p_value, log2_fc, adjusted_p_value), one row
#'   per column of X
run_wilcoxon_clr = function(X, y, pseudocount = 0.5) {
  log_X = log2(X + pseudocount)
  clr_X = sweep(log_X, 1, rowMeans(log_X), "-")

  features = colnames(clr_X)
  p_value = numeric(length(features))
  log2_fc = numeric(length(features))

  for (j in seq_along(features)) {
    x1 = clr_X[y == 1, j]
    x0 = clr_X[y == 0, j]
    p_value[j] = suppressWarnings(wilcox.test(x1, x0)$p.value)
    log2_fc[j] = mean(x1) - mean(x0)
  }

  data.frame(feature = features, p_value = p_value, log2_fc = log2_fc,
             adjusted_p_value = p.adjust(p_value, method = "BH"))
}


#' Run all three DA methods (DESeq2, LinDA, Wilcoxon-CLR) on the same
#' (X, y) and combine their adjusted p-values, one row per feature. Used by
#' the multiscale_da_*.R scripts to compute, per vOTU, the minimum adjusted
#' p-value across methods -- reproduces the paper's Figure CRC_DA panel (d)
#' ("the minimum adjusted p-value obtained across the three differential
#' abundance methods at each rank for each vOTU estimation method").
#'
#' @param X,y see run_deseq2()
#' @param sfType,pseudocount,alpha see run_deseq2()/run_linda()
#' @return data.frame(feature, padj_deseq2, padj_linda, padj_wilcoxon_clr, min_padj)
run_da_all_methods_min_padj = function(X, y, sfType = "poscounts", pseudocount = 0.25, alpha = 0.05) {
  deseq2_res = run_deseq2(X, y, sfType = sfType)
  linda_res  = run_linda(X, y, pseudocount = pseudocount, alpha = alpha)
  wilcox_res = run_wilcoxon_clr(X, y)

  features = colnames(X)
  padj_deseq2 = deseq2_res[features, "padj"]
  padj_linda  = linda_res$output$disease1[features, "padj"]
  padj_wilcox = wilcox_res$adjusted_p_value[match(features, wilcox_res$feature)]

  min_padj = pmin(padj_deseq2, padj_linda, padj_wilcox, na.rm = TRUE)

  data.frame(feature = features, padj_deseq2 = padj_deseq2, padj_linda = padj_linda,
             padj_wilcoxon_clr = padj_wilcox, min_padj = min_padj)
}
