# Reproduce the VirNest analysis

Step-by-step runbook to regenerate the paper's tables and figures. For *what* each target
produces, see [`PROJECT_MAP.md`](PROJECT_MAP.md); for the *math* behind each method, see
[`methods-math.md`](methods-math.md).

## Scope of this runbook

This reproduces the **downstream analyses** (Tables 1-2, Figures 2-6 and Additional file 1)
from the committed vOTU hierarchies, abundance tables and benchmark taxonomy. Figure 1 is a
drawn schematic (`figures/fig1/`). The **upstream VirNest runs** (protein network -> nested SBM ->
vOTU hierarchies) take hours per run; their results are committed under `data/votus/`, and
`make votus` re-runs them from the protein networks in the data deposit.

## Prerequisites

- **R** 4.4.2 and **Python** 3.10, plus `conda` or `mamba`.
- ~3 GB free disk (another ~2 GB with the data deposit).
- No GPU.

## 1. Get the code

```bash
git clone https://github.com/bio-datascience/VirNest-analysis.git
cd VirNest-analysis
```

## 2. Environments

```bash
make setup    # R packages (R 4.4.2, Bioconductor 3.20), a Python venv, and the Python used for the prediction
```

`renv.lock` pins every R package, including trac from the GitHub fork
`viettr/trac@190d6c3123281634d87692e988db5d42ab94ea90`. The published `jacobbien/trac` does not work here: the analysis calls
`trac(method = "classif")`, which exists only in the fork. trac solves the constrained lasso
through the Python package c-lasso. `make setup` builds that Python separately, in `.conda-prediction/`:
conda-forge Python 3.12.16 (`env/prediction_python_osx-arm64.txt`, an exact export, on Apple Silicon;
`env/prediction_python.yml` elsewhere) plus the pip layer in `env/prediction_requirements.txt`
(numpy 2.4.2, scipy 1.17.1, c-lasso at commit 6a72dfb), and the Makefile points reticulate at it.
Rebuilt this way on a Mac with Apple Silicon, every prediction result file is identical to the one behind
the paper's AUCs. `make prediction` checks the environment and stops if another Python is used.
Both models use a lambda path of 50 values down to 5e-3 x lambda_max (`min_frac = 5e-3`,
Additional file 1: Table S1).

Re-running VirNest itself (`make votus`) needs the VirNest 0.1.0 environment
(`env/virnest_0.1.0.yml`, graph-tool, unifrac, MMseqs2, Prodigal) and the 0.1.0 wheel in
`camisim/package/`. The current VirNest release is https://github.com/bio-datascience/VirNest.

## 3. Data

Everything `make all` reads is committed (see [`data/README.md`](../data/README.md)). The files
too large for git (cohort contig FASTAs, vConTACT2 protein networks, UniFrac matrices; 1.4 GB) are
in the Zenodo data deposit, DOI [10.5281/zenodo.24896557](https://doi.org/10.5281/zenodo.24896557). They are needed only for `make votus`,
`make figure-threshold`, `make figure-distances` and the runtime inputs:

```bash
make fetch-data   # downloads the deposit, unpacks it into data/ and checks every file
```

`fetch-data` also downloads Virus-Host DB (Fig. S4) from GenomeNet: its licence (CC BY-NC-SA 4.0)
does not allow it in the deposit. `python3 tools/make_data_manifest.py --check` verifies all data
files against `data/MANIFEST.tsv` (path, size, SHA-256, source, licence, which analysis reads it).

The deposit is built from the author's copy with `python3 tools/build_deposit.py <out_dir>`.

## 4. Verify the setup

```bash
make test        # data-less smoke test (imports, small unit checks)
```

## 5. Reproduce

```bash
make all         # datasets + simulation + hierarchy + prediction + da + figures + paper
```

or a single stage (each maps to a paper element — see `PROJECT_MAP.md`):

```bash
make datasets    # Table 2 cohort sample counts (prints to stdout)
make simulation  # Table 1; Tables S2-S4 (purity, levels, unclustered) + threshold robustness
make hierarchy   # hierarchy comparison tables and the repo's own versions of Figs. 2-3
make prediction  # SLC + trac result files (.rds) behind Figure 5, Figs. S10-S13
make da          # differential-abundance result files behind Figure 6, Fig. S14
make figures-sim # Figs. S1, S2, S5 (Fig. S4: make figure-distances)
make paper       # every manuscript figure under its manuscript name (results/figures/paper/)
                 # and the data behind Table S5 (results/tables/paper/)
```

### Paper element -> output

| Paper | Built by | Output |
|---|---|---|
| Table 1 | `make simulation` | `data/downstream/simulation/table2_fixed_levels.csv` |
| Table 2 | `make datasets` | printed |
| Table S2 | `make simulation` | `data/downstream/simulation/purity_table.csv` |
| Table S3 | `make simulation` | `data/downstream/simulation/table_s2_levels.csv` |
| Table S4 | `make simulation` | `data/downstream/simulation/unclustered_scoring.csv` |
| Table S5 | `make paper` | `results/tables/paper/trac_clade_balance_boxes.tsv` (vOTUs, aggregation frequency, prevalence = 1 - share_samples_clade_empty), `clade_reference_genomes.tsv` |
| Figs. 2-6, S3, S6-S15 | `make paper` | `results/figures/paper/<manuscript file name>` |
| Figs. S1, S2, S5 | `make figures-sim` | see `src/export_paper_figures.py` |

The clades boxed in Fig. 5 and analyzed in Fig. S11 and Table S5 are fixed in `config/fig5_boxes.csv`
(positions in the drawn vOTU order of each heatmap).

Targets that need inputs run a `check-data` guard and fail with a clear message
if `data/` is empty. `make prediction`/`make da` must run **before**
`make figures` and `make paper` (the plotters read their `.rds`/`.csv` outputs).

## 6. Where the outputs land

```
data/downstream/<study>/prediction/*.rds          # SLC/trac CV results
data/downstream/<study>/differential_abundance/*  # DESeq2/LinDA/Wilcoxon results
data/downstream/simulation/*.csv                  # ARI/AMI, robustness
results/figures/                                  # committed publication PDFs/PNGs
```

## Determinism

- Prediction CV is seeded **per repetition** (`set.seed(j)` for rep `j`; 50 ×
  2/3-train splits), so AUCs reproduce exactly on the same inputs.
- The nested-SBM fit uses **seed 42** (upstream pipeline).
- Locked parameters (5 % prevalence → IBD 6 / CRC 3; DESeq2 `poscounts`; graph
  thresholds VirNest 0.8 / VirNest-MG 0.1) are in `config/params.yaml` and
  documented in `methods-math.md`.

## Optional

- `src/differential_abundance/assemble_da_composite.py <study> <png_dir> <out_pdf>`
  tiles the DA volcano + heatmap panels into one composite (needs macOS `sips`
  to rasterize the component PDFs first) — cosmetic, not part of `make`.
- vConTACT3 is a **first-class comparator** (same ARI/AMI, prediction and DA
  pipelines): `make simulation` runs its evaluators
  (`src/simulation/evaluate_vcontact3_*.py`), and the prediction/DA runners are
  `src/prediction/run_vcontact3_prediction_*.R` and
  `src/differential_abundance/run_vcontact3_da_*.R`. Only the CAMISIM
  independent-seed sanity-check replicate is kept outside this repo.
