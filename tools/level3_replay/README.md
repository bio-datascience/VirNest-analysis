# VirNest 0.1.0 reproducibility test on Colab

Self-contained: everything needed is in this folder (352 MB).

## Question

The IBD VirNest vOTUs of the manuscript (`vOTU_DF_treshold_0.8.csv.gz`, 708 vOTUs at lev0) were
made on Colab (Linux) with VirNest 0.1.0 and graph-tool 2.67. On a Mac, with the same code, the
same versions and the original node order rebuilt from the archived table, the vOTU step gives a
different partition (454 vOTUs; ARI 0.77 at lev0), although on the Mac it is fully deterministic.
Is that a platform effect, i.e. does the same replay on Linux reproduce the archived vOTUs?

## How to run

1. Upload this folder to Google Drive as `MyDrive/virnest_colab_test/`.
2. Open `virnest_colab_test.ipynb` in Colab.
3. Run Cell 0 (the kernel restarts), then Cells 1 to 5. Cell 1 builds the environment (~15–20 min).
4. Results are saved to `MyDrive/virnest_colab_test/results/` (`comparisons.txt`, `versions.txt`,
   logs and output tables).

Cell 6 (Test C, a full re-run of VirNest on IBD from the vConTACT2 protein network) is off by
default (`RUN_C = False`); it takes hours.

## Tests

| Test | Input | Compared with | Time |
|---|---|---|---|
| A | archived IBD VirNest UniFrac matrix + archived vOTU table (node order) | archived vOTU table | ~2 min |
| B | small IBD subset (405 contigs, 10,087 proteins), full pipeline twice, `PYTHONHASHSEED=1` | Colab run 1 vs run 2; Mac vs Colab | ~1 min |
| C (optional) | IBD vConTACT2 protein network, full pipeline, `PYTHONHASHSEED=1`, t = 0.8 | archived vOTU table | hours |

## Reading the results

- **A: identical table** → the archived vOTUs are reproducible on Linux; the Mac mismatch is a
  platform effect. **A: not identical** → something other than node order and platform differs.
- **B: run 1 = run 2, but Mac ≠ Colab** → same code, same seed, different platform gives
  different vOTUs (direct evidence of the platform effect).
- **C** shows how far a fresh re-run (unknown original hash seed) is from the archived vOTUs.

## Contents

```
virnest_colab_test.ipynb                 the notebook
package/Virnest_package.zip              VirNest 0.1.0 as installed by the manuscript's Colab runs
                                         (sha256 3cd6d13f…; algorithm identical to commit d09df08)
scripts/run_from_vcontact2_network.py    the manuscript's driver (the four pipeline steps)
scripts/step4_replay2.py                 vOTU step of 0.1.0 with the original node order replayed
scripts/compare_hierarchies.py           identical? groups and ARI per level
data/A_ibd_virnest_archived/             archived UniFrac matrix and vOTU table (IBD, VirNest, t = 0.8)
data/B_small_test/                       subset network and mapping; mac_results/ = the Mac runs
data/C_ibd_vcontact2_network/            IBD vConTACT2 protein network and protein mapping
data/reference_viral_genome/             NCBI viral RefSeq v211 files read by VirNest 0.1.0
```

## Environment (Cell 1)

`python=3.10 graph-tool=2.67 numpy=1.26.4 scipy=1.13.1 unifrac=1.3 scikit-bio=0.7.3
biom-format=2.1.17 networkx=3.4.2 setuptools<82` from conda-forge and bioconda, as recorded on
Colab on 17 Oct 2026 (`virnest-analysis/env/colab_environment_specification/`).
