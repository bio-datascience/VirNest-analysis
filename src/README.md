# src

Dataset-agnostic pipeline used identically across IBD, CRC, and the simulations.
Every study calls the same code here, so scoring/loading logic can never drift
between datasets.

| Subfolder | Purpose |
|-----------|---------|
| `prediction/` | Sparse log-contrast (SLC) + trac cross-validated disease prediction |
| `differential_abundance/` | DESeq2 / LinDA / Wilcoxon-CLR differential abundance + plots |
| `simulation/` | ARI/AMI clustering-accuracy evaluation vs known taxonomy + plots |

Top-level helpers:

- `compute_dataset_summary.R` — single source of truth for the manuscript's
  dataset counts (Table 1 / in-text numbers); computed directly from raw data.
- `utils/` — one-off data-prep and inspection helpers, kept for provenance:
  `results_overview_all_studies.ipynb`, `inspect_results.ipynb`,
  `fixup_abundance_and_annotation.ipynb`, `migrate_abundance_to_abundance_dir.py`.

Paths resolve via `VIRNEST_ROOT` (see `../config/paths.py` / `paths.R`).
