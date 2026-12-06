# VirNest vOTU runs of the manuscript

`make votus` runs the VirNest / VirNest-MG vOTU runs of the manuscript as scripts:

```bash
make votus                                         # list runs, and whether their inputs are present
make votus RUNS="ibd_virnest ibd_virnestmg" DRY=1  # print the commands
make votus RUNS="ibd_virnest" VIRNEST_PY=/path/to/virnest-0.1.0/bin/python
```

- `votus_runs.tsv`: one row per run (study, method, distance, thresholds, input network and mapping,
  archived output). These are the runs behind `data/votus/`.
- `run_from_vcontact2_network.py`: the manuscript's driver (the four pipeline steps of VirNest on
  vConTACT2's protein network; reference annotation off by default).
- `run_virnest_votus.py`: runs selected rows; output in `data/votus_rerun/<run_id>/` (never over the
  archived `data/votus/`), with `run.log` and `run_record.json` (command, PYTHONHASHSEED, versions,
  run time).

Environment: `env/virnest_0.1.0.yml` (VirNest 0.1.0, graph-tool 2.67, the manuscript versions).
Run on Linux to reproduce the manuscript's partitions (macOS gives different ones), on a workstation or
HPC node: hours per run and up to ~12 GB of memory for a cohort. VirNest 0.1.0's partitions depend on
PYTHONHASHSEED, which the original runs did not record; the archived IBD VirNest vOTUs were
reproduced exactly by replaying the original vertex order (`tools/level3_replay/`,
`SCIENTIFIC_PROVENANCE.md`). The inputs of the simulation runs are in the data deposit.

The Colab notebooks of the original runs are in `notebooks/` and `camisim/notebooks/`.

## Upstream: contigs and vConTACT2 (ViroProfiler)

The cohort contigs and vConTACT2's clusters and protein network come from
[ViroProfiler](https://github.com/deng-lab/viroprofiler) (Methods), an external Nextflow pipeline.
The parameters used for both cohorts are in `config/viroprofiler/` (`params-IBD2015.yml`,
`params-CRCmbio.yml`; server database paths replaced by placeholders). The vConTACT2 settings
are `contig_minlen_vcontact2`, `pc_inflation`, `vc_inflation` and `taxa_db_source`.

- `vcontact2_comparison/`: the notebooks that parsed vConTACT2's output for the comparison.
- `vcontact3/`: the vConTACT3 runs.
