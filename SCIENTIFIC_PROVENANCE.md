# Scientific provenance of the VirNest results in the manuscript

Status: 1 December 2026.

## 1. Which implementation produced the manuscript's vOTUs

The vOTU hierarchies in `data/votus/` (all VirNest and VirNest-MG results of the paper) were
produced by the Colab notebooks
`notebooks/{ibd,crc,simulation}/colab_*_vcontact2reuse*.ipynb`, which run
`run_from_vcontact2_network.py` (the four pipeline steps `compute_protein_clusters`,
`compute_presence_absence`, `compute_distance`, `compute_votu`) on vConTACT2's protein network.

They installed VirNest 0.1.0 from a zip of the package (`Virnest_package.zip`, directory
`Virnest_package_analysis-main`) kept in the authors' working copy.

| Artifact | SHA-256 | Version |
|---|---|---|
| `Virnest_package.zip` (used by the Colab runs; not in this repository) | `3cd6d13f468a048b8f4243c3f9635df194bd1858247d8b2f6ccc6a3431083a54` | 0.1.0 |
| `runtime/package/virnest-0.1.0-py3-none-any.whl` (runtime benchmark, Fig. S15) | `e45476f37641bce7bdff161a4e0fe2de2298199b98cfdfa7751054d8fe1d5ed4` | 0.1.0 |
| `camisim/package/virnest-0.1.0-py3-none-any.whl` (identical file) | `e45476f3…` | 0.1.0 |
| commit `d09df08af9ae601b1cdd7b5d1df2527f02e01561` (7 Sep 2026) of the private development repository of the package | — | 0.1.0 |

Per-file comparison (first 12 hex digits of SHA-256):

| File | d09df08 | 0.1.0 wheel | Colab zip | current main |
|---|---|---|---|---|
| `VirNest.py` (algorithms) | a2046149bca5 | a2046149bca5 | a2046149bca5 | 707d473fd35e |
| `run_virnest.py` | ebb1114a5b29 | ebb1114a5b29 | 39ced4adc316 | 43a07219205a |
| `cli.py` | d2e5b010d77a | d2e5b010d77a | d2e5b010d77a | d537ad8dc709 |
| `annotation.py` | ae23533d9812 | ae23533d9812 | 2cf8eccec3a8 | 315906cc9637 |
| `utils/config.py` | a81836fed63b | a81836fed63b | 028a98c2b2a6 | 612dcf13c3a1 |
| `utils/virnest_shared_utils.py` | 6d4a0f320924 | 6d4a0f320924 | 6d4a0f320924 | be22d99c625e |
| `preprocessing/*` (3 files) | identical | identical | identical | identical |

The Colab zip differs from the 0.1.0 wheel only in where annotation and abundance files are
written (`run_virnest.py`, `annotation.py`, `utils/config.py`: an `abundance/` output folder,
no majority-vote taxonomy file). The algorithm code (`VirNest.py`, the four pipeline steps,
distances, vOTU construction) is byte-identical.

**Conclusion: the manuscript results were produced by the VirNest 0.1.0 algorithm
(commit `d09df08`, tag `v0.1.0`).**

## 2. Original computational environment

Recorded on Colab (`env/colab_environment_specification/`, 17 Oct 2026; the run notebooks printed
`graph_tool 2.67 (commit 8ebe3bae)`):

| Package | Version |
|---|---|
| Python | 3.10.22 |
| graph-tool | 2.67 (conda-forge) |
| unifrac | 1.3.0 (bioconda; unifrac-binaries 1.7) |
| numpy | 1.26.4 |
| scipy | 1.13.1 |
| scikit-bio | 0.7.3 |
| biom-format | 2.1.17 |
| platform | linux-64 (Google Colab) |

Full list: `env/colab_environment_specification/conda_list_2026-10-17.txt`.

Rebuilt locally (1 Dec 2026) with the same versions on osx-64 (Rosetta on Apple Silicon):
`conda-forge` + `bioconda` only, `python=3.10 graph-tool=2.67 numpy=1.26.4 scipy=1.13.1 unifrac=1.3
scikit-bio=0.7.3 biom-format=2.1.17 libcxx=17.0.6 setuptools<82` (exact list:
`env/virnest_paper_osx-64.explicit.txt`). Notes:
- `unifrac=1.3` has no osx-arm64 build; on Apple Silicon use `CONDA_SUBDIR=osx-64`.
- `libcxx` must stay at 17.0.6: unifrac 1.3's `libssu` needs a symbol that libcxx 23 removed.
- `setuptools<82`: unifrac imports `pkg_resources`.

## 3. Differences between the manuscript code (0.1.0) and current main (0.1.2)

From the package audit (24 Oct 2026):
1. Protein hits are sorted before the protein network is built (`VirNest.py:215`). When A→B and
   B→A carry different bit scores, the kept edge weight can differ, so the nSBM edge covariates can
   differ.
2. Nodes are inserted in sorted order (`VirNest.py:139, 517, 542, 559`), so vertex numbering, and
   with the same seed the inferred partitions, can differ.
3. The random seed is propagated explicitly (no effect at the default 42).
4. VirNest-MG default threshold through the CLI/API became 0.1 (the paper runs passed 0.1
   explicitly, so no effect on the paper).
5. Majority-vote taxonomy rewritten (affects annotation files only, not vOTUs).

Determinism (synthetic network, lev0 ARI between two Python processes with different
`PYTHONHASHSEED`): 0.1.0: 0.81 (VirNest-MG), 0.95 (VirNest); main: 1.00 and 1.00.
So 0.1.0 is not reproducible bit for bit across processes; the original runs did not fix
`PYTHONHASHSEED`, so the archived partitions cannot be expected to reappear exactly.

## 4. Level-3 reproduction: regenerating the archived vOTUs

### 4.1 Sources of run-to-run variation in 0.1.0
1. **Python hash seed.** Nodes enter the gene-sharing graph from `set(...)`, and networkx 3.4
   iterates a subgraph view of a small component in the order of the component set; both orders
   depend on `PYTHONHASHSEED`, which the original runs did not fix. The nSBM result depends on the
   vertex order. On a 405-contig IBD subset, two hash seeds gave lev0 ARI 0.55 (VirNest-MG) and
   0.64 (VirNest).
2. **Platform.** For the same code, versions, seed and vertex order, graph-tool's nSBM gives
   different partitions on Linux and macOS (each deterministic). Same subset, same
   `PYTHONHASHSEED=1`: Colab run 1 = Colab run 2 (identical), Mac run 1 = Mac run 2 (identical),
   Mac vs Colab lev0 ARI 0.49 (VirNest-MG) and 0.53 (VirNest).
3. **File order (VirNest-MG).** 0.1.0 combines the per-component distance files in `os.listdir`
   order, which depends on the file system.

### 4.2 Replay of the archived IBD VirNest vOTUs (1 Dec 2026)
The saved vOTU table lists the contigs of each gene-sharing component in the original vertex order.
`step4_replay2.py` rebuilds each component's graph in that order (edges in networkx's edge-view
order) and runs the 0.1.0 vOTU step on the archived UniFrac matrix
(`data/votus/ibd/vcontact2_pronet_reuse_full/VirNest/vOTU/intermediate/unifrac/`).

| Where | Result vs archived hierarchy (8,985 sequences) |
|---|---|
| macOS (osx-64, graph-tool 2.67), 3 runs, 1 or 10 threads | deterministic, but different: lev0 454 vs 708 groups, ARI 0.77 |
| **Google Colab (linux-64, graph-tool 2.67 commit 8ebe3bae, same versions as the original runs)** | **identical partitions at every level (lev0–lev7, lev_root): ARI 1.0000, 708 = 708, 249 = 249, …** |

**The archived IBD VirNest vOTUs are exactly reproducible on the platform that produced them**
(the tables differ only in group labels and row order). The Mac difference is a platform effect.
Test material: `virnest_colab_test/` (notebook, scripts, inputs; results in `results/comparisons.txt`).

### 4.3 Not yet replayed
- CRC VirNest (same procedure; the archived CRC UniFrac matrix exists).
- VirNest-MG (IBD, CRC): requires reconstructing the original distance-file order from the saved
  row order in addition to the vertex order (shown on the subset with one component; the
  per-component reconstruction for the full data is not finished).
- Simulation benchmark (CAMISIM, complete genomes).
Downstream results (prediction, differential abundance, tables, figures) reproduce exactly from
the archived vOTUs (see README).

## 4b. Correction: VirNest + Jaccard on the CAMISIM benchmark (2 Dec 2026)

In VirNest (single graph) + Jaccard mode, VirNest 0.1.0 concatenated the per-component
protein-cluster tables without separating their labels, so protein clusters of different
components were merged. On the CAMISIM network 13,681 true protein clusters became 5,460
(`data/votus/simulation/camisim600/virnest_jaccard/provenance/report.json`). VirNest + UniFrac and
VirNest-MG (both distances) do not use this code path; the IBD/CRC analyses use UniFrac.

Corrected run: VirNest 0.1.0 with only the label fix (`tools/level3_replay/jaccard_fix_run.py`),
Google Colab, linux-64, graph-tool 2.67 (same versions as the original runs), PYTHONHASHSEED=0;
one protein-cluster fit, from which the buggy and fixed downstream steps were both run. The
corrected vOTUs replace the archived ones; the superseded files are kept by the authors and are
not part of this release.

Effect on the manuscript (all other rows and figures unchanged):

| VirNest + Jaccard | before | corrected |
|---|---|---|
| Genus (V-R 0): vOTUs (clustered), ARI, AMI | 389 (95%), 0.316, 0.612 | 519 (94%), 0.368, 0.686 |
| Family (V-R 3): groups (clustered), ARI, AMI | 46 (97%), 0.087, 0.293 | 164 (95%), 0.241, 0.596 |

Updated: Table 1, Tables S2–S4, Figs. 4, S7, S8, one Discussion sentence and three sentences of
Additional file 1. The conclusions are unchanged: VirNest-MG + UniFrac is the highest-scoring
configuration at both ranks, and UniFrac improves VirNest's family-level agreement.

## 5. Software release

The released package (later than 0.1.2) is deterministic for a given seed and platform,
independent of `PYTHONHASHSEED` and of file-system order, and passes regression tests against
frozen outputs. It does not reproduce the 0.1.0 partitions (different vertex order); the manuscript
results remain those of 0.1.0, archived in `data/votus/`. Which version number the release gets,
and whether the manuscript cites both versions, is an author decision.

The public package is https://github.com/bio-datascience/VirNest (documentation:
https://bio-datascience.github.io/VirNest). The exact 0.1.0 code that produced the manuscript's
vOTUs is the wheel committed here, `camisim/package/virnest-0.1.0-py3-none-any.whl` (SHA-256 above).

## 6. Prediction backend (SLC and trac)

All SLC and trac results (Fig. 5, Figs. S10-S13) were computed with:

| Component | Version |
|---|---|
| R | 4.4.2, packages pinned in `renv.lock` |
| trac | 0.0.2, GitHub fork `viettr/trac` commit `190d6c3123281634d87692e988db5d42ab94ea90` (provides `method = "classif"`) |
| c-lasso | 1.0.11+65.g6a72dfb, `Leo-Simpson/c-lasso` commit `6a72dfb` |
| Python (via reticulate) | 3.12.16, numpy 2.4.2, scipy 1.17.1 (`env/prediction_*`) |

Model: squared-hinge classification with an intercept (c-lasso `intercept` option), lambda path of
50 values down to `min_frac = 5e-3` times lambda_max, 50 random two-thirds/one-third splits
(Additional file 1: Table S1). Rebuilt with `make setup` and rerun with `make prediction`, all 45
prediction result files are identical to those behind the manuscript (verified 1 Dec 2026).
