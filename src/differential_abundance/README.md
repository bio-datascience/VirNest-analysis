# differential_abundance

Differential-abundance (DA) analysis of vOTUs between disease and healthy,
run identically for VirNest, VirNest-MG, and vConTACT2.

**Methods** (one script per method)
- `deseq2_*.R` — DESeq2 (poscounts).
- `linda_*.R` — LinDA (α = 0.05, prevalence 0.25).
- `wilcoxon_clr_*.R` — Wilcoxon test on CLR-transformed abundances.

**Multi-scale**
- `multiscale_da_virnest.R`, `multiscale_da_virnestmg.R` — DA swept across VN-Ranks.

**Shared / plots**
- `utils_differential_abundance.R` — shared loading/testing helpers.
- `plot_da_heatmaps.R` — significant-vOTU heatmaps (row union of DESeq2 ∪ LinDA).
- `plot_da_volcano.R`, `plot_da_summary_comparison.R`
- `assemble_da_composite.py` — assembles the multi-panel DA composite figure.
