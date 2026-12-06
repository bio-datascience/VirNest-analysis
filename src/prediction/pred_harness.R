# pred_harness.R
#
# Generic prediction runner (SLC / trac). Replaces the load -> build df -> CV ->
# save body that was copy-pasted across log_contrast_{virnest,virnestmg,vcontact2}.R
# and trac_{virnest,virnestmg}.R -- each is now a ~6-line entry point calling
# run_slc_for_method(<method>) or run_trac_for_method(<method>).
#
# Source AFTER study_method_config.R and utils_r_trac_log_contrast.R. Output
# names/formats are identical to the previous per-method scripts, so the
# prediction plotters (plot_prediction_*, plot_uc_cd_roc, plot_multi_scale) and
# plot_abundance_hierarchy_panel are unaffected.

# Sparse log-contrast (SLC) for one method, both studies (crc + ibd).
run_slc_for_method = function(method_key) {
  invisible(lapply(names(STUDY_BASE), function(study) {
    message(sprintf("[slc-%s] %s: loading data...", method_key, study))
    d = load_method_data(study, method_key, level = "lev0")
    message(sprintf("[slc-%s] %s: %d samples, %d features", method_key, study, d$n_samples, d$n_votus))
    df = as.data.frame(d$X); df$disease = d$label   # CV fn needs the raw string label
    res = log_contrast_analysis_1_cv(df)
    out_dir = study_output_dir(study, "prediction")
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    path = file.path(out_dir, sprintf("log_contrast_%s_%s.rds", method_key, study))
    saveRDS(res, path)
    message(sprintf("[slc-%s] %s: saved -> %s", method_key, study, path))
    res
  }))
}

# trac (tree-guided aggregation) for one method, both studies. Hierarchy methods
# only -- vConTACT2 has no nested tree (load_method_data errors if asked).
run_trac_for_method = function(method_key) {
  invisible(lapply(names(STUDY_BASE), function(study) {
    message(sprintf("[trac-%s] %s: loading data...", method_key, study))
    d = load_method_data(study, method_key, level = "lev0", need_tree = TRUE)
    message(sprintf("[trac-%s] %s: %d samples, %d features, tree %d tips",
                    method_key, study, d$n_samples, d$n_votus, length(d$tree$tip.label)))
    df = as.data.frame(d$X); df$disease = d$label
    res = Trac_analysis_1_cv(df, d$tree)
    out_dir = study_output_dir(study, "prediction")
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    path = file.path(out_dir, sprintf("trac_%s_%s.rds", method_key, study))
    saveRDS(res, path)
    message(sprintf("[trac-%s] %s: saved -> %s", method_key, study, path))
    res
  }))
}
