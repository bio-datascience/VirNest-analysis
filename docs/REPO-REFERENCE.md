# Repository reference

> Detailed technical reference: full directory layout, every target, and the
> provenance of each input. For an overview of what the project does and how to
> run it, start at the README of the repository.

Reproducible analysis code for the VirNest paper (hierarchical viral OTU / vOTU
estimation via nested-SBM on a protein-content gene-sharing network, compared to
vConTACT2). The VirNest **package** lives in its own repository.

## What VirNest does

VirNest estimates viral operational taxonomic units (vOTUs) and their **multi-scale
nested hierarchy** directly from the data: it builds a gene-sharing network from the
protein-cluster content of viral contigs and clusters it with a **nested stochastic
block-model (nSBM)**, so a single model yields vOTUs at every level of a taxonomy-like
hierarchy. **VirNest-MG** is a multigraph variant built on the vConTACT2 network. The
recovered hierarchy is then used for **multi-scale differential abundance** and
**tree-guided disease prediction** on real IBD and CRC viromes, and benchmarked against
vConTACT2 and vConTACT3 on simulated data.

![VirNest and VirNest-MG pipeline](img/pipeline.png)

## Structure

```
config/        paths.py · paths.R · params.yaml   (single source of paths + parameters)
env/           R-requirements.txt (readable list; renv.lock is authoritative) · colab_environment_specification/
src/           CODE — reusable analysis modules; VirNest, VirNest-MG, vConTACT2 and
               vConTACT3 live side by side in each
  prediction/            SLC + trac cross-validated disease prediction
  differential_abundance/ DESeq2 / LinDA / Wilcoxon-CLR + plots
  simulation/            ARI/AMI clustering-accuracy evaluation + plots
pipeline/      numbered run stages: protein network -> nSBM vOTU estimation
  vcontact2_comparison/  VirNest-MG on the vConTACT2 network
  vcontact3/             vConTACT3 run driver
notebooks/     Colab run notebooks (per study)
data/          input/ + votus/ committed; downstream/ regenerated (see data/README.md)
               pipeline flow: input -> votus -> downstream
  input/         immutable inputs: contigs + contig-abundance + metadata +
                 vConTACT2 overviews + ground-truth taxa_lineage
  votus/         per-method vOTU assignments / hierarchies / trees
                 (VirNest, VirNest-MG, vConTACT2, vConTACT3)
  downstream/    generated analysis tables (prediction SLC/trac, DA, ARI/AMI)
results/
  figures/       publication figures (committed)
tests/         smoke test
tools/         data manifest, Zenodo deposit builder (build_deposit.py), staging, level-3 replay
Makefile       reproducibility driver
```

The three axes: **code** = `src/` + `pipeline/`; **data** (committed) =
`data/{input,votus,downstream}/`; **committed figures** = `results/figures/`. All
paths resolve via `VIRNEST_ROOT` (defaults to the repo root).

## Reproduce

```bash
export VIRNEST_ROOT=$(pwd)
make setup           # R packages (incl. the trac fork), a Python venv, and the Python used for the prediction

# input and vOTU data are committed (see data/README.md); then:
make datasets        # Table 2
make simulation      # Table 1; Additional file 1: Tables S2-S4
make hierarchy       # hierarchy comparison tables
make prediction      # classification results behind Figure 5 and Figs. S10-S13
make da              # differential-abundance results behind Figure 6 and Fig. S14
make figures-sim     # Figs. S1, S2, S5
make paper           # every manuscript figure (results/figures/paper/) and the Table S5 data
make test            # smoke test                            (data-less)
make all             # datasets + simulation + hierarchy + prediction + da + figures
```

`make` targets that need inputs run a `check-data` guard first and fail with a
clear message if `data/` has not been populated. Every target maps to a paper
figure/table — see [`docs/PROJECT_MAP.md`](PROJECT_MAP.md).

## Documentation

- [`docs/REPRODUCE.md`](REPRODUCE.md) — step-by-step runbook: environment,
  data staging, and the `make` sequence to regenerate every table/figure.
- [`docs/PROJECT_MAP.md`](PROJECT_MAP.md) — master map: each paper figure/table
  ↔ the script that builds it ↔ its inputs ↔ the relevant math section.
- [`docs/methods-math.md`](methods-math.md) — every method's equations paired
  with the implementing code path and its parameters (thresholds, pseudocounts,
  the 5 % prevalence filter, DESeq2 `poscounts`, nSBM seed, CV scheme).

## Data availability & provenance

Inputs are committed (see `data/README.md`); the originals are archived on
Zenodo and staged into `data/` via `tools/stage_data.py`. Original sources:

- **IBD** virome cohort — Norman et al. 2015 (publicly available).
- **CRC** virome cohort — Hannigan et al. 2018 (publicly available).
- **Simulation** — a CAMISIM-simulated metagenome (602 genomes / 200 genera) plus
  a complete-genome benchmark; ground-truth taxonomy ships with the deposit.

Locked analysis parameters (5 % prevalence filter, DESeq2 `poscounts`, graph
thresholds VirNest 0.8 / VirNest-MG 0.1, nSBM seed 42, 50×2/3 CV) live in
`config/params.yaml` and are documented in `docs/methods-math.md`.

## Scope

This repository contains the paper's methods and comparisons: **VirNest**,
**VirNest-MG**, and the **vConTACT2** and **vConTACT3** baselines. vConTACT3 was
promoted from an exploratory comparison to a **first-class comparator** in the
manuscript — evaluated on the same simulated and real contigs and scored with the
same ARI/AMI, prediction (SLC/trac) and differential-abundance pipelines as the
other methods — its code sits beside the VirNest and vConTACT2 code in `src/` and
`pipeline/vcontact3/`, the same structure as VirNest. An independent-seed
CAMISIM re-run is included as a reproducibility check on the simulation benchmark.
