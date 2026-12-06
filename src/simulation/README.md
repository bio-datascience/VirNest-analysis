# simulation

Clustering-accuracy benchmark: ARI/AMI of inferred vOTUs vs known genus/family
taxonomy, on FullGenome (complete genomes) and CAMISIM (fragmented contigs).

**Core evaluator**
- `utils_ari_ami_evaluation.py` — shared scoring. All methods are scored on the
  **same genome set** (vConTACT2-processed genomes ∩ ground-truth-with-known-rank);
  unclustered genomes are penalized as singletons ("substitute unclassified").

**Evaluate** (one per method × distance)
- `evaluate_virnest.py`, `evaluate_virnestmg.py`
- `evaluate_virnest_jaccard.py`, `evaluate_virnestmg_jaccard.py`

**Robustness**
- `threshold_robustness.py` — AMI agreement between graph thresholds.
- `plot_threshold_robustness.py`, `plot_simulation_panel.py`

**Hierarchy / protein figures**
- `plot_hierarchies_sankey.R`, `plot_hierarchies_tanglegram*.R`
- `plot_procs_heatmap_with_hierarchy.R`
