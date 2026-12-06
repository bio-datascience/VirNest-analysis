# camisim — the CAMISIM benchmark behind Table 2

Run A: the calibrated CAMISIM viral-contig simulation whose contigs the four clustering methods
(VirNest, VirNest-MG, vConTACT2, vConTACT3) are scored on in Table 2 of the manuscript.

This directory is code only. Its outputs are already staged under `data/` — that is what
`make simulation` scores — so nothing here needs to run to reproduce the published tables. Run
it to regenerate the benchmark from scratch, or to vary the simulation parameters.

## Design

From `config/run_params.json`, applied by `notebooks/01_camisim.ipynb` at run time:

| Parameter | Value |
|---|---|
| Reference genomes | 602, the top-200 most-populated genera with a known genus |
| Samples | 10 |
| Depth | 0.5 Gbp per sample |
| Abundance | `mode = differential`, `log_sigma = 1` |
| Gold standard | `gsa = True`, `pooled_gsa = False` — one per sample, not pooled |
| CAMISIM seed | 632741178 |
| Contig filter | >= 5 kb, whole and uncut |
| Query set | length-matched to the IBD cohort, then redrawn at that cohort's N = 4769 |

`config/Virnest_contig.ini` still carries CAMISIM's template values (`pooled_gsa = True`,
`size = 0.1`, `log_sigma = 2`). The notebook overwrites every one of them before CAMISIM starts
and then asserts that per-sample gold standards were actually produced. **Read the notebook's
parameter cell, not the `.ini`.**

`pooled_gsa = False` is the parameter that matters. The published contigs satisfy
`(to - from + 1) == total`, meaning they are raw CAMISIM gold-standard contigs that were never
windowed, which only per-sample gold standards produce. There is no windowing and no
dereplication anywhere in the filter chain.

The sample size is set, not emergent, and the distinction matters when reading the counts.
`filter_and_sample.py` alone returns the largest sample the pool sustains at the cohort's
shape, which differs per run. `subsample_to_cohort.py` instead draws a fixed **N = 4769**: the
number of contigs >= 5 kb in `config/ibd_lengths.txt`, i.e. the IBD cohort's own count, so the
benchmark matches that cohort in size as well as in shape and runs stay comparable to one
another (AMI and ARI both depend on how many contigs a partition covers). This is not the
superseded pipeline's arbitrary `--target`, which was a number remembered from an earlier run.

## Pipeline

```
config/genome_to_id_600.tsv  (the 602 genomes, fixed)  +  taxa_lineage_update0925.tsv
   v
CAMISIM  (10 samples, 0.5 Gbp each, differential log_sigma=1, per-sample gsa)
   |  filter_and_sample.py   >= 5 kb, whole  -> contigs_all_5kb.fasta
   |                          length-match to IBD -> contigs_matched.fasta
   |  subsample_to_cohort.py  redraw at N=4769   -> contigs_cohort.fasta
   v
contigs_cohort.fasta  ->  vConTACT2, vConTACT3, VirNest, VirNest-MG (UniFrac + Jaccard)
   v
evaluate_ari_ami.py  ->  ARI / AMI against the true genus and family
```

Both contig sets are kept on purpose. The models run on the matched one; the pre-subsample one
records how the simulation itself behaved, which length-matching deliberately erases. That is
what makes the parameter-variation runs interpretable.

## Run order

```
01_camisim.ipynb        CAMISIM 1.31-final on Python 3.9; hours on a High-RAM runtime
   |                    inspect outputs/length_distribution.pdf and run_stats.tsv FIRST
   v
02_vcontact2.ipynb      FASTA -> VC clusters; also exports the protein network
   |
   +-> 04_virnest.ipynb           04b_virnest_jaccard.ipynb
   +-> 04_virnest_mg.ipynb        04b_virnest_mg_jaccard.ipynb
03_vcontact3.ipynb      independent, from FASTA; run any time in parallel
   v
05_evaluate.ipynb       ARI/AMI for all six configurations
```

VirNest and VirNest-MG run on the **same** vConTACT2 protein network, via
`src/run_from_vcontact2_network.py`, so `02_vcontact2.ipynb` must finish first. That is what
makes the comparison fair. vConTACT3 predicts its own genes against its own database; its
network cannot be injected, so it runs independently.

## Ground truth

`config/taxa_lineage_update0925.tsv` (accession -> genus, family) is the single source of
truth, used both to select the 602 genomes and to score every method. The scorer strips each
contig's `_from_.._to_.._total_..` suffix **and its GenBank version** to recover the source
accession, then looks up that genome's real genus and family.

Version stripping is not cosmetic: one source genome appears as `KX664695.2` in the contig
names and `KX664695.3` in the lineage table. Without it, 11 contigs score as unclassified and
the genus-level n drops from 4769 to 4758.

## Not shipped

Data stays out of the repo. Supply these on Drive under `MyDrive/virnest_run_A/`:

| | why |
|---|---|
| `genomes/` (46 MB) | the ~1950 VirClust `GCA_*.fna` reference pool |
| `reference_viral_genome/` (90 MB) | vConTACT reference set |
| `outputs/` (69 MB) | produced by the run |
| `package/Virnest_package.zip` (8 MB) | full VirNest source; the notebooks install the wheel in `package/` instead |

`config/ibd_lengths.txt` (4769 contig lengths) is the cohort record used for length matching.
The cohort FASTA itself is not here: the copy that circulated with the old kit was a truncated
1000-contig subset, and `data/input/ibd/IBD_virus.fasta` in this repo is the correct
4769-contig file.

## Environment

CAMISIM is a 2017 tool and needs its verified Colab fixes, all encoded in `01_camisim.ipynb`:
1.31-final, Python 3.9 via deadsnakes, `biopython<1.78`, an extracted taxdump directory, and
art/samtools from bioconda.

## Integrity

    shasum -c MANIFEST.sha256

The manifest covers the files in this directory. It is not the manifest that ships with the
full `run_A_reference` bundle, which also hashes the data directories excluded above.

## Parameter-variation runs

Two further runs vary sample count and sequencing depth against run A: `run_B_samples20`
(20 samples) and `run_C_depth_half` / `run_C_depth2x`. Their `src/` is byte-identical to this
one; the notebooks differ only in their Drive root and in `01_camisim.ipynb`'s parameter cell.
They are sanity checks on how the benchmark responds to the simulation parameters, and none of
their numbers appear in the manuscript. They are not carried in this repo.
