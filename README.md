# VirNest-analysis

Code and data behind the manuscript *Learning nested protein and virus representations from viral
metagenomic data with VirNest* (BMC Bioinformatics, submitted). It rebuilds every table and figure
of the manuscript and its Additional file 1.

**VirNest** and **VirNest-MG** infer viral operational taxonomic units (vOTUs) and the nested
hierarchy above them from protein content. Here they are compared with vConTACT2 and vConTACT3 on a
simulated benchmark with known taxonomy (CAMISIM) and on two human gut virome cohorts (IBD and
colorectal cancer).

<img src="docs/img/pipeline.png" alt="VirNest pipeline: contigs to proteins to protein clusters to a gene-sharing network to a nested hierarchy of vOTUs" width="100%">

| | |
|---|---|
| **VirNest package** | https://github.com/bio-datascience/VirNest |
| **Package documentation** | https://bio-datascience.github.io/VirNest |
| **Data deposit** (files too large for git) | Zenodo, DOI [10.5281/zenodo.24896557](https://doi.org/10.5281/zenodo.24896557) |
| **This repository, archived** | Zenodo, DOI [10.5281/zenodo.24925559](https://doi.org/10.5281/zenodo.24925559) (v1.0.0) |

The manuscript's results were produced with VirNest 0.1.0
([doi:10.5281/zenodo.20717679](https://doi.org/10.5281/zenodo.20717679)), included here as a wheel
(`camisim/package/virnest-0.1.0-py3-none-any.whl`); see [`SCIENTIFIC_PROVENANCE.md`](SCIENTIFIC_PROVENANCE.md).
To run VirNest on your own contigs, install the current release and follow its documentation.

## Results

### Recovering known taxonomy

<img src="docs/img/fig4_camisim_benchmark.png" alt="AMI against the known genus and family labels across contig-length cutoffs (Figure 4)" width="100%">

CAMISIM benchmark, 4,769 simulated contigs with known labels. VirNest-MG leads vConTACT3 by **0.246 AMI** at genus and **0.173** at family.

VirNest-MG also loses the least when short contigs are included: its genus AMI goes from 0.774 (contigs of at least 25 kb) to 0.695 (all contigs), against 0.786 to 0.449 for vConTACT3.

```bash
make simulation && make paper   # Table 1, Figure 4
```

### Predicting disease status

<img src="docs/img/fig5_ibd_prediction.png" alt="IBD row of Figure 5: vOTU abundance heatmaps ordered by the inferred hierarchy, with selection frequencies, aggregated clades and averaged ROC curves for healthy versus IBD" width="100%">

Healthy vs IBD, 113 samples, 50 random two-thirds/one-third splits. VirNest-MG reaches **0.755 AUC** with trac, against 0.649 for vConTACT2 and 0.656 for vConTACT3.

The hierarchy pays off most on the harder cohort: on CRC, aggregating the *same* vOTUs with `trac` lifts 0.567 to **0.683** AUC, changing only the model.

```bash
make prediction && make paper   # Figure 5
```

### Differential abundance

<img src="docs/img/fig6_ibd_differential_abundance.png" alt="Differential abundance for IBD across DESeq2, LinDA and Wilcoxon-CLR" width="100%">

LinDA, DESeq2 and Wilcoxon on CLR-transformed abundances, BH-corrected. In IBD, LinDA finds 18 vOTUs under VirNest-MG, and LinDA and DESeq2 agree on 10 of them, against at most two for the other vOTU definitions.

```bash
make da && make paper   # Figure 6
```

## Reproducing the paper

Everything the tables and figures are computed from is in this repository, so every number and
plot can be rebuilt from a clone:

```bash
git clone https://github.com/bio-datascience/VirNest-analysis.git
cd VirNest-analysis
make setup      # R packages, a Python venv, and the Python used for the prediction
make all        # every table and figure, under the names the manuscript uses
```

`make setup` is not optional. The R stack, including the `trac` fork that provides the classification solver, is pinned in `renv.lock`; `requirements.txt` pins the Python of the simulation scripts. The prediction is a Python job as much as an R one: `trac` and sparse log-contrast solve through `c-lasso`, reached via reticulate, in a separate environment that `make setup` builds in `.conda-prediction/` (conda-forge Python 3.12.16 plus the pip layer in `env/prediction_requirements.txt`: numpy 2.4.2, scipy 1.17.1, c-lasso at commit 6a72dfb). It needs R 4.4.2, Python 3.10 for the venv (if `python3.10` is not on your PATH, run `make setup PYTHON_VENV=/path/to/python3.10`) and conda or mamba. Rebuilt from this repository on a Mac with Apple Silicon, every prediction result file is identical to the one behind the paper.

| target | builds |
|---|---|
| `make datasets` | Table 2 (cohort sample counts) |
| `make simulation` | Table 1; Additional file 1: Tables S2–S4 |
| `make prediction` | the classification results behind Figure 5 and Figs. S10–S13 |
| `make da` | the differential-abundance results behind Figure 6 and Fig. S14 |
| `make figures-sim` | Figs. S1, S2 and S5 (Fig. S4: `make figure-distances`) |
| `make paper` | Figures 2–6; Figs. S3 and S6–S15; the data behind Table S5 |

Figure 1 is a drawn schematic. Fig. S2 is redrawn from its committed table. Recomputing that
table (`make figure-threshold`) and drawing Fig. S4 (`make figure-distances`) need the UniFrac
matrices of the paper's VirNest runs, which are too large for git and are in the data deposit,
as are the contig FASTAs and vConTACT2 protein networks needed to re-run the pipeline itself
(see [`data/README.md`](data/README.md)).
Download the deposit with `make fetch-data` (see [`docs/REPRODUCE.md`](docs/REPRODUCE.md)).

## Layout

```
src/        analysis: prediction/ differential_abundance/ simulation/; paper/ draws the manuscript figures
data/       input/ and votus/ (committed), downstream/ (regenerated); MANIFEST.tsv lists every file
pipeline/   the manuscript's VirNest runs (make votus) and the Colab pipeline notebooks
notebooks/  Colab notebooks of the VirNest / VirNest-MG runs on IBD, CRC and the benchmark
camisim/    benchmark simulation + the VirNest 0.1.0 wheel
runtime/    runtime and memory benchmark (Fig. S15)
figures/    Figure 1 (BioRender schematic)
results/    publication figures and tables
config/ env/ tools/ tests/   parameters, pinned environments, data tools, tests
```

[`docs/REPRODUCE.md`](docs/REPRODUCE.md) step-by-step runbook · [`docs/PROJECT_MAP.md`](docs/PROJECT_MAP.md) every figure and table, the script that builds it and its inputs · [`docs/methods-math.md`](docs/methods-math.md) the equations · [`data/README.md`](data/README.md) the data.

## Citing

If you use this code or data, please cite the manuscript (under review; reference to follow) and
the Zenodo records above.

## License

MIT (see [`LICENSE`](LICENSE)). Third-party data keep their own licences (`data/MANIFEST.tsv`).
