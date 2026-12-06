# log_contrast_vcontact2.R
#
# Sparse log-contrast (SLC) prediction -- vConTACT2 VC assignment, CRC + IBD.
# Thin entry point: per-study inputs + method vOTU source from
# study_method_config.R; the load -> CV -> save loop from pred_harness.R.
# Identical output to the previous standalone version. No trac counterpart:
# vConTACT2 exports no nested tree (SLC only).
source("utils_load_vOTU_data.R")
source("study_method_config.R")
source("utils_r_trac_log_contrast.R")
source("pred_harness.R")

if (sys.nframe() == 0) run_slc_for_method("vcontact2")
