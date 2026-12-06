# prediction

Cross-validated disease prediction (deterministic: `set.seed(j)`, 50 reps,
2/3 train split) from vOTU abundances, for VirNest, VirNest-MG, and vConTACT2.

**Loaders / shared utils**
- `utils_load_vOTU_data.R` — load vOTU abundance + hierarchy per method.
- `utils_r_trac_log_contrast.R` — shared SLC/trac CV machinery.

**Sparse log-contrast (SLC)**
- `log_contrast_virnest.R`, `log_contrast_virnestmg.R`, `log_contrast_vcontact2.R`
- `log_contrast_virnest_by_level.R`, `log_contrast_virnestmg_by_level.R` — per VN-Rank.

**trac** (tree-aggregated)
- `trac_virnest.R`, `trac_virnestmg.R`, `trac_by_level.R`

**Task variants**
- `prediction_by_disease.R` — one condition vs healthy.
- `prediction_uc_vs_cd.R` — UC-vs-Healthy / CD-vs-Healthy (IBD).

**Plots**
- `plot_prediction_auc.R`, `plot_prediction_panel.R`, `plot_prediction_tree_panel.R`
- `plot_multi_scale.R` — trac-by-level multi-scale panel.
- `plot_uc_cd_roc.R` — per-fold ROC curves.
