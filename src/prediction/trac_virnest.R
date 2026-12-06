# trac_virnest.R
#
# trac (tree-guided aggregation) prediction -- VirNest, CRC + IBD.
# Thin entry point: per-study inputs + method vOTU paths (+ pruned tree) from
# study_method_config.R; the load -> CV -> save loop from pred_harness.R.
# Identical output to the previous standalone version.
# Siblings: trac_virnestmg.R, log_contrast_virnest.R.
source("utils_load_vOTU_data.R")
source("study_method_config.R")
source("utils_r_trac_log_contrast.R")
source("pred_harness.R")

if (sys.nframe() == 0) run_trac_for_method("virnest")
