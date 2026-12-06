# wilcoxon_clr_virnestmg.R
#
# Wilcoxon rank-sum on CLR-transformed abundance -- VirNest-MG, CRC + IBD.
# Thin entry point: per-study inputs + method vOTU paths come from
# ../prediction/study_method_config.R; the load -> run -> save loop from
# da_harness.R. Byte-identical output to the previous standalone version.
# Siblings: wilcoxon_clr_{virnest,vcontact2}.R, {deseq2,linda}_virnestmg.R.
source("../prediction/utils_load_vOTU_data.R")
source("../prediction/study_method_config.R")
source("utils_differential_abundance.R")
source("da_harness.R")

if (sys.nframe() == 0) run_da_for_method("virnestmg", "wilcoxon_clr")
