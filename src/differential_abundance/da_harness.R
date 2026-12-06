# da_harness.R
#
# Generic differential-abundance runner. Replaces the load -> run -> save body
# that was copy-pasted across the 9 generators
# ({deseq2,linda,wilcoxon_clr}_{virnest,virnestmg,vcontact2}.R) -- each is now a
# ~6-line entry point calling run_da_for_method(<method>, <test>).
#
# Source AFTER study_method_config.R and utils_differential_abundance.R.
# Output file names/formats are byte-identical to the previous per-method
# scripts, so plot_da_volcano.R / plot_da_heatmaps.R / plot_da_summary_comparison.R
# are unaffected.

# Per-test spec: the statistic (with its locked common settings), the output
# extension + writer, and the significance count. LinDA pseudocount 0.25 /
# alpha 0.05; DESeq2 poscounts; Wilcoxon on CLR.
DA_TESTS = list(
  deseq2 = list(
    run   = function(X, y) run_deseq2(X, y, sfType = "poscounts"),
    ext   = "csv",
    write = function(res, path) write.csv(res, path),                    # row.names = TRUE (feature IDs)
    nsig  = function(res) sum(res$padj < 0.05, na.rm = TRUE)
  ),
  linda = list(
    run   = function(X, y) run_linda(X, y, pseudocount = 0.25, alpha = 0.05),
    ext   = "rds",
    write = function(res, path) saveRDS(res, path),
    nsig  = function(res) sum(res$output$disease1$reject, na.rm = TRUE)
  ),
  wilcoxon_clr = list(
    run   = function(X, y) run_wilcoxon_clr(X, y),
    ext   = "csv",
    write = function(res, path) write.csv(res, path, row.names = FALSE),
    nsig  = function(res) sum(res$adjusted_p_value < 0.05, na.rm = TRUE)
  )
)

# Run one DA test for one vOTU-estimation method, both studies (crc + ibd).
run_da_for_method = function(method_key, test_name) {
  test = DA_TESTS[[test_name]]
  if (is.null(test)) stop("unknown DA test: ", test_name)
  invisible(lapply(names(STUDY_BASE), function(study) {
    message(sprintf("[%s-%s] %s: loading data...", test_name, method_key, study))
    d = load_method_data(study, method_key, level = "lev0")
    message(sprintf("[%s-%s] %s: %d samples, %d features", test_name, method_key, study, d$n_samples, d$n_votus))
    res = test$run(d$X, d$y)
    out_dir = study_output_dir(study, "differential_abundance")
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    path = file.path(out_dir, sprintf("%s_%s_%s.%s", test_name, method_key, study, test$ext))
    test$write(res, path)
    message(sprintf("[%s-%s] %s: saved -> %s  (%d significant)", test_name, method_key, study, path, test$nsig(res)))
    res
  }))
}
