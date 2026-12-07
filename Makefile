# virnest-analysis reproducibility driver.
# Root resolves via VIRNEST_ROOT (defaults to this directory).
# Figure <-> script <-> paper mapping: see docs/PROJECT_MAP.md.
export VIRNEST_ROOT := $(CURDIR)
RS := Rscript

# THE PREDICTION RUNS PYTHON, WHICH IS NOT OBVIOUS. trac imports reticulate and
# solves the constrained lasso with the Python package c-lasso, so `make
# prediction` needs an interpreter that has classo -- not just an R stack. Left
# alone, reticulate binds whatever interpreter it finds first, which is pinned by
# nothing. RETICULATE_PYTHON therefore points at the prediction environment that
# `make setup` builds in .conda-prediction/: an exact export of the Python 3.8.19
# environment (numpy 1.24.4 on conda-forge OpenBLAS 0.3.25, c-lasso 1.0.11) that
# produced the published AUCs.
#
VENV := $(CURDIR)/.venv
# The venv is built with Python 3.10, the version requirements.txt was verified with;
# newer interpreters (e.g. 3.14) cannot install its pins. Override if needed.
PYTHON_VENV ?= $(shell command -v python3.10 2>/dev/null || echo python3)
PY := $(shell [ -x "$(CURDIR)/.venv/bin/python" ] && echo "$(CURDIR)/.venv/bin/python" || echo python3)
CONDA := $(shell command -v mamba 2>/dev/null || command -v conda 2>/dev/null)
PRED_ENV := $(CURDIR)/.conda-prediction
export RETICULATE_PYTHON := $(shell [ -x "$(PRED_ENV)/bin/python" ] && echo "$(PRED_ENV)/bin/python" || echo "$(PY)")
# Without .conda-prediction/ this falls back to the venv, but `make prediction` refuses
# to run in that case (check-prediction-python, below).
export VIRNEST_ALLOW_OTHER_PYTHON

.PHONY: help setup all datasets simulation hierarchy prediction check-prediction-python da \
        figures figures-sim figures-cohort figure-threshold figure-distances figure-runtime \
        votus paper readme-figures test docs clean fetch-data \
        check-data check-data-sim check-data-cohort

help:
	@echo "targets (paper element they (re)generate):"
	@echo "  setup          R packages (renv), the Python venv and the prediction Python (c-lasso)"
	@echo "  datasets       Table 2 dataset counts                     (cohort data)"
	@echo "  simulation     Table 1, Tables S2-S4                      (simulation data)"
	@echo "  hierarchy      exploratory hierarchy plots of the benchmark (simulation data)"
	@echo "  prediction     SLC + trac results behind Fig 5, Figs S10-S13 (cohort data)"
	@echo "  da             DA results behind Fig 6, Fig S14            (cohort data)"
	@echo "  figures-sim    Figs S1, S2, S5 from the committed tables   (simulation data)"
	@echo "  figures-cohort per-method prediction and DA plots         (cohort data + results)"
	@echo "  figures        both of the above"
	@echo "  paper          Figs 2-6, S3, S6-S15 and the data behind Table S5, manuscript file names"
	@echo "  readme-figures the README images (docs/img) from the paper figures; after make paper"
	@echo "  figure-threshold / figure-distances  recompute Fig S2's table / draw Fig S4 (data deposit)"
	@echo "  fetch-data     download the data deposit (Zenodo) and Virus-Host DB"
	@echo "  votus          re-run VirNest from the protein networks (hours per run; data deposit)"
	@echo "  test           data gates and smoke test"
	@echo "  all            datasets simulation hierarchy prediction da figures paper"
	@echo ""
	@echo "Run 'make setup' once before 'prediction'. Every input of the targets above, except"
	@echo "figure-threshold, figure-distances and votus, is committed: they run from a bare"
	@echo "clone with no download (see data/README.md)."

# THE GATES ARE SPLIT BY STAGE, ON PURPOSE. A single check-data meant a clone
# without the simulation deposit could not run the COHORT analyses either, even
# though data/input/{ibd,crc} and data/votus/{ibd,crc} ship in this repository
# and are all that prediction and da consume. Each target now asserts only the
# inputs it actually opens, so a partial deposit reproduces whatever it is
# sufficient for instead of aborting at the first assertion.
check-data-sim:
	@test -d data/input/simulation || { \
	  echo "ERROR: data/input/simulation missing. It IS committed -- an incomplete"; \
	  echo "       checkout or a filtered clone is the usual cause (see data/README.md)."; \
	  exit 1; }
	@test -f data/votus/simulation/camisim600/virnest_unifrac/hierarchy/vOTU_DF_treshold_0.8.csv.gz || { \
	  echo "ERROR: data/votus (simulation vOTU stage) missing. It IS committed; regenerate"; \
	  echo "       from contigs via pipeline/ only if you mean to (see docs/REPRODUCE.md)."; \
	  exit 1; }

check-data-cohort:
	@test -f data/votus/ibd/vcontact2_pronet_reuse_full/VirNest/vOTU/hierarchy/vOTU_DF_treshold_0.8.csv.gz || { \
	  echo "ERROR: data/votus (cohort vOTU stage) missing. It IS committed; regenerate"; \
	  echo "       from contigs via pipeline/ only if you mean to (see docs/REPRODUCE.md)."; \
	  exit 1; }

# Retained so `make check-data` still means "everything the paper needs".
check-data: check-data-sim check-data-cohort

# Recreates both halves of the environment from lockfiles.
#
# R and Python are pinned SEPARATELY and on purpose. The R stack is CRAN and
# Bioconductor (R 4.4.2, Bioconductor 3.20), including trac, which is not on
# CRAN at all but a GitHub fork -- renv records it with its commit SHA, so the
# classification entry points trac(method = "classif") exist. The Python side is
# five packages and needs no conda: nothing downstream imports graph-tool.
#
# A single conda environment cannot express this. r-matrix 1.7.1 is a CRAN
# version conda never packaged, and the matplotlib/python pair that pip installs
# happily has no co-installable conda builds on osx-arm64. Both facts were found
# by trying it.
setup:
	$(RS) -e 'if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv", repos = "https://cloud.r-project.org"); renv::restore(lockfile = "renv.lock", prompt = FALSE)'
	@$(PYTHON_VENV) -c 'import sys; v = sys.version_info[:2]; print("  venv interpreter: Python %d.%d (%s)" % (v + (sys.executable,))); sys.exit(0 if v == (3, 10) else "  requirements.txt is pinned and verified for Python 3.10; run: make setup PYTHON_VENV=/path/to/python3.10")'
	$(PYTHON_VENV) -m venv $(VENV)
	$(VENV)/bin/pip install --quiet --upgrade pip
	$(VENV)/bin/pip install --quiet -r requirements.txt
	@test -n "$(CONDA)" || { echo "ERROR: conda or mamba is needed to build the prediction environment"; exit 1; }
	if [ "$$(uname -s)-$$(uname -m)" = "Darwin-arm64" ]; then \
	  $(CONDA) create -y -p $(PRED_ENV) --file env/prediction_python_osx-arm64.txt && \
	  $(PRED_ENV)/bin/python -m pip install --no-deps -r env/prediction_requirements.txt; \
	else \
	  $(CONDA) env create -p $(PRED_ENV) -f env/prediction_python.yml; \
	fi
	@$(PRED_ENV)/bin/python -c "import classo, sys; print('  prediction environment OK -- reticulate will use', sys.executable)"

# Both gates: Table 2 mixes cohort counts with the simulation contig/taxa files
# (compute_dataset_summary.R reads data/input/simulation/{camisim600,fullgenome}).
datasets: check-data
	$(RS) src/compute_dataset_summary.R

# Produces every simulation number the paper prints: Table 1 and Table S3 come
# from score_length_sweep.py's loaders, Figure 4 and the aggregation profile from
# its curves, and the robustness figure from threshold_robustness.py.
#
# The older evaluate_*.py chain and its plotter were retired (not part of this
# release) -- they computed ari_ami_*.csv on the PRE-run-A
# benchmark, so their numbers contradict Table 1, and they could not run on this one
# anyway (vConTACT2's result survives only as a two-column contig,cluster table,
# with no Genus column). utils_ari_ami_evaluation.py stays here because
# threshold_robustness.py, which IS live, imports it.
simulation: check-data-sim
	$(PY) src/simulation/score_length_sweep.py
	$(PY) src/simulation/purity_table.py
	$(PY) src/simulation/cluster_tables.py
	$(PY) src/simulation/threshold_robustness.py

hierarchy: check-data-sim
	$(RS) src/simulation/plot_hierarchies_sankey.R
	$(RS) src/simulation/plot_hierarchies_tanglegram.R
	$(RS) src/simulation/plot_procs_heatmap_with_hierarchy.R

# Recipes cd into the script's directory: these scripts source() their helpers
# by bare relative path (source("utils_load_vOTU_data.R")), so they only resolve
# when R's working directory IS that directory. Invoked from the repo root they
# die on the first source(). VIRNEST_ROOT is exported above, so the scripts still
# locate the repo root for data paths. Found by running make on a clean clone.
check-prediction-python:
	@if [ ! -x "$(PRED_ENV)/bin/python" ] && [ "$(VIRNEST_ALLOW_OTHER_PYTHON)" != "1" ]; then \
	  echo "ERROR: $(PRED_ENV) not found. Run 'make setup' first: the prediction step needs the"; \
	  echo "  Python environment it builds there to reproduce the published AUCs."; \
	  echo "  To run with another Python anyway: make prediction VIRNEST_ALLOW_OTHER_PYTHON=1"; \
	  exit 1; \
	fi

prediction: check-data-cohort check-prediction-python
	cd src/prediction && $(RS) log_contrast_virnest.R
	cd src/prediction && $(RS) log_contrast_virnestmg.R
	cd src/prediction && $(RS) log_contrast_vcontact2.R
	cd src/prediction && $(RS) run_vcontact3_prediction_ibd.R
	cd src/prediction && $(RS) run_vcontact3_prediction_crc.R
	cd src/prediction && $(RS) trac_virnest.R
	cd src/prediction && $(RS) trac_virnestmg.R
	cd src/prediction && $(RS) log_contrast_virnest_by_level.R
	cd src/prediction && $(RS) log_contrast_virnestmg_by_level.R
	cd src/prediction && $(RS) log_contrast_vcontact3_by_level.R
	cd src/prediction && $(RS) trac_by_level.R
	cd src/prediction && $(RS) prediction_by_disease.R
	cd src/prediction && $(RS) prediction_uc_vs_cd.R
	cd src/prediction && $(RS) summarise_prediction_auc.R

da: check-data-cohort
	cd src/differential_abundance && $(RS) deseq2_virnest.R
	cd src/differential_abundance && $(RS) deseq2_virnestmg.R
	cd src/differential_abundance && $(RS) deseq2_vcontact2.R
	cd src/differential_abundance && $(RS) linda_virnest.R
	cd src/differential_abundance && $(RS) linda_virnestmg.R
	cd src/differential_abundance && $(RS) linda_vcontact2.R
	cd src/differential_abundance && $(RS) wilcoxon_clr_virnest.R
	cd src/differential_abundance && $(RS) wilcoxon_clr_virnestmg.R
	cd src/differential_abundance && $(RS) wilcoxon_clr_vcontact2.R
	cd src/differential_abundance && $(RS) run_vcontact3_da_ibd.R
	cd src/differential_abundance && $(RS) run_vcontact3_da_crc.R
	cd src/differential_abundance && $(RS) multiscale_da_virnest.R
	cd src/differential_abundance && $(RS) multiscale_da_virnestmg.R
	cd src/differential_abundance && $(RS) summarise_differential_abundance.R

# All plots from the result files produced above. Study-arg plotters are run
# once per cohort (ibd, crc); the rest iterate both studies internally.
# Split along the same seam as the data gates, so a clone holding only the
# cohort inputs can still draw every cohort figure.
figures: figures-sim figures-cohort

figures-sim: check-data-sim
	$(PY) src/simulation/plot_threshold_robustness.py
	$(RS) src/simulation/plot_length_sweep.R
	$(RS) src/simulation/plot_length_sweep_split.R
	$(PY) src/simulation/plot_contig_length_distribution.py
	$(PY) src/simulation/graph_vs_threshold.py --plot-only
	$(MAKE) figure-runtime

# Need files from the data deposit (data/README.md), not from git: the UniFrac
# matrices of the paper's VirNest runs. figures-sim redraws the same figures from
# the committed tables, so these targets only matter for recomputing them.
figure-threshold:
	$(PY) src/simulation/graph_vs_threshold.py

figure-distances:
	$(RS) src/simulation/plot_unifrac_marine.R

# Fig. S15 from the committed runtime results (runtime/README.md explains the runs).
figure-runtime:
	cd runtime && $(PY) src/summarise_results.py
	mkdir -p results/figures/runtime
	cp runtime/results/runtime_noref_scatter.pdf runtime/results/runtime_noref_scatter.png results/figures/runtime/

figures-cohort: check-data-cohort
	cd src/prediction && $(RS) plot_prediction_panel.R ibd
	cd src/prediction && $(RS) plot_prediction_panel.R crc
	cd src/prediction && $(RS) plot_prediction_tree_panel.R ibd
	cd src/prediction && $(RS) plot_prediction_tree_panel.R crc
	cd src/prediction && $(RS) plot_abundance_hierarchy_panel.R ibd
	cd src/prediction && $(RS) plot_abundance_hierarchy_panel.R crc
	cd src/prediction && $(RS) plot_prediction_auc.R
	cd src/prediction && $(RS) plot_uc_cd_roc.R
	cd src/prediction && $(RS) plot_multi_scale.R
	cd src/differential_abundance && $(RS) plot_da_volcano.R
	cd src/differential_abundance && $(RS) plot_da_heatmaps.R
	cd src/differential_abundance && $(RS) plot_da_summary_comparison.R
	cd src/differential_abundance && $(RS) plot_da_panel.R ibd
	cd src/differential_abundance && $(RS) plot_da_panel.R crc

# The manuscript's VirNest / VirNest-MG vOTU runs (pipeline/votus_runs.tsv), as scripts. Hours per
# run: use a Linux workstation or HPC node with the VirNest 0.1.0 environment (env/virnest_0.1.0.yml).
# Output: data/votus_rerun/<run_id>/ (the archived data/votus/ is never overwritten).
#   make votus                     list the runs and whether their inputs are present
#   make votus RUNS="ibd_virnest"  run one or more runs;  DRY=1 prints the commands only
VIRNEST_PY ?= python3
votus:
	$(VIRNEST_PY) pipeline/run_virnest_votus.py --python $(VIRNEST_PY) $(if $(RUNS),--runs $(RUNS),--list) $(if $(DRY),--dry-run)

# Every figure of the manuscript and Additional file 1, and the data behind Table S5, under the
# file names the manuscript uses (results/figures/paper/, results/tables/paper/). Needs the
# outputs of `make simulation hierarchy prediction da` (or the data deposit). Compare with a
# manuscript checkout:  python3 src/export_paper_figures.py --check --to <paper_dir>
PAPER_FIG := results/figures/paper
PAPER_TAB := results/tables/paper
paper: check-data
	mkdir -p $(PAPER_FIG) $(PAPER_TAB) data/downstream/simulation/family_scale
	$(RS) src/paper/fig2_procs_heatmap.R
	$(RS) src/paper/figS3_procs_heatmap_supp.R
	$(RS) src/paper/fig3_hierarchies.R
	$(RS) src/paper/length_sweep.R
	$(RS) src/paper/fig4_length_sweep.R
	$(RS) src/paper/figS8_length_sweep_levels.R
	$(PY) src/paper/figS6_family_scale_size.py
	$(PY) src/paper/figS6_family_scale.py
	$(PY) src/paper/figS15_runtime.py
	$(RS) src/paper/fig5_prediction.R $(PAPER_FIG) transposed config/fig5_boxes.csv
	$(RS) src/prediction/trac_clade_balance.R config/fig5_boxes.csv --out-dir=$(PAPER_TAB)
	cp $(PAPER_TAB)/trac_clade_balance.pdf $(PAPER_FIG)/clade_clr_boxplots.pdf
	$(RS) src/paper/tableS5_clade_reference_genomes.R $(PAPER_TAB)/trac_clade_balance_boxes.tsv $(PAPER_TAB)
	$(RS) src/paper/figS10_abundance_vcontact2.R ibd vcontact2
	$(RS) src/paper/figS12_uc_cd_roc.R
	$(RS) src/paper/figS13_multi_scale.R
	$(RS) src/paper/fig6_da_panel.R ibd
	$(RS) src/paper/fig6_da_panel.R crc   # Fig. S14: same layout as Fig. 6

# README images: PNGs of the paper figures; Fig. 5 is drawn with its IBD row only.
readme-figures:
	$(RS) src/paper/fig5_prediction.R results/figures/readme transposed config/fig5_boxes.csv fig5_ibd_prediction ibd
	$(PY) tools/readme_figures.py

# The smoke test redraws Fig. S1 from the threshold-robustness tables, which are
# generated (data/downstream), not committed: build them first on a fresh clone.
ROBUSTNESS_TABLE := data/downstream/simulation/ami_threshold_robustness_virnest_camisim600.csv
$(ROBUSTNESS_TABLE): | check-data-sim
	$(PY) src/simulation/threshold_robustness.py

test: $(ROBUSTNESS_TABLE)
	$(RS) tests/test_refactor_equivalence.R
	$(PY) tests/smoke_test.py

# Files too large for git, from the Zenodo data deposit (data/README.md), plus the third-party
# Virus-Host DB, which its licence (CC BY-NC-SA 4.0) keeps out of the deposit. Needed only for
# figure-threshold, figure-distances, votus and the runtime inputs; the rest runs without them.
# Zenodo data deposit, DOI 10.5281/zenodo.24896557
ZENODO_DATA_RECORD ?= 24896557
ZENODO_ARCHIVE := VirNest-analysis-data.tar.gz
fetch-data:
	curl -fL -o $(ZENODO_ARCHIVE) "https://zenodo.org/records/$(ZENODO_DATA_RECORD)/files/$(ZENODO_ARCHIVE)?download=1"
	tar -xzf $(ZENODO_ARCHIVE) && rm $(ZENODO_ARCHIVE)
	mkdir -p data/reference
	@test -f data/reference/virushostdb.tsv.gz || { curl -fL -o data/reference/virushostdb.tsv "https://www.genome.jp/ftp/db/virushostdb/virushostdb.tsv" && gzip -n data/reference/virushostdb.tsv; }
	$(PY) tools/make_data_manifest.py --check || echo "NOTE: Virus-Host DB is updated by its provider; a newer download differs from the paper's copy (Fig. S4 only)."

# Build the analysis narrative site (needs: pip install -r docs/requirements.txt).
docs:
	sphinx-build -b html docs docs/_build/html
	@echo "built -> docs/_build/html/index.html"

all: datasets simulation hierarchy prediction da figures paper

clean:
	find data/downstream -name '*.pdf' -delete 2>/dev/null || true
	find data/downstream -name '*.png' -delete 2>/dev/null || true
