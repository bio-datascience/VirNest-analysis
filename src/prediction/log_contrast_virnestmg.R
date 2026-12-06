# log_contrast_virnestmg.R
#
# Sparse log-contrast (SLC) prediction -- VirNest-MG, CRC + IBD.
# Thin entry point: per-study inputs + method vOTU paths from
# study_method_config.R; the load -> CV -> save loop from pred_harness.R.
# Identical output to the previous standalone version.
# Siblings: log_contrast_{virnest,vcontact2}.R, trac_virnestmg.R.
source("utils_load_vOTU_data.R")
source("study_method_config.R")
source("utils_r_trac_log_contrast.R")
source("pred_harness.R")

if (sys.nframe() == 0) run_slc_for_method("virnestmg")
