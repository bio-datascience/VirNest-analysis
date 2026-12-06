# deseq2_virnest.R
#
# DESeq2 (poscounts) differential abundance -- VirNest, CRC + IBD.
# Thin entry point: per-study inputs + method vOTU paths come from
# ../prediction/study_method_config.R; the load -> run -> save loop from
# da_harness.R. Byte-identical output to the previous standalone version.
# Siblings: deseq2_{virnestmg,vcontact2}.R, {linda,wilcoxon_clr}_virnest.R.
source("../prediction/utils_load_vOTU_data.R")
source("../prediction/study_method_config.R")
source("utils_differential_abundance.R")
source("da_harness.R")

if (sys.nframe() == 0) run_da_for_method("virnest", "deseq2")
