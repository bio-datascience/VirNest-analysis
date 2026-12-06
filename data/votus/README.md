# data/votus

**Stage 2 of 3** (pipeline flow: input -> **votus** -> downstream).

Per-method **vOTU** assignments and their nested hierarchies / trees, produced by
the four methods from the `data/input` contigs + network:

- **VirNest** and **VirNest-MG** -- nested-SBM `vOTU_DF_treshold_*.csv.gz`
  hierarchies + `vOTU_Tree_treshold_*.nwk` trees under
  `<study>/vcontact2_pronet_reuse_full/<Method>/vOTU/...`,
- **vConTACT2** -- its `genome_by_genome_overview.csv` clustering (lives in
  `data/input`, consumed as a vOTU source here),
- **vConTACT3** -- `<study>/vcontact3/final_assignments.csv` (+ derived vOTU_DF /
  tree).

**Committed** for both cohorts and the simulation benchmark -- produced by `pipeline/` + `notebooks/` (or shipped
pre-computed in the deposit). Resolved in code as `VOTUS_DIR` (`config/paths.*`).
