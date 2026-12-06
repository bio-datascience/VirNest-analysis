# camisim/outputs — the run A audit trail

The three small reports written by `src/filter_and_sample.py` and
`src/subsample_to_cohort.py` on the published run. They are here so every contig
count in the manuscript can be checked against the run that produced it, without
downloading the sequence files.

## The counts, and where each one appears

`run_stats.tsv` holds the whole filter chain:

| stage | contigs | genomes | genera | what it is |
|---|---|---|---|---|
| `gsa_all` | 168250 | 607 | 200 | every CAMISIM per-sample gold-standard contig |
| `ge_5kb` | **11500** | 602 | 200 | after the >= 5 kb filter, whole and uncut |
| `matched` | 6850 | 602 | 200 | largest sample sustaining the IBD length shape |

and `contigs_cohort.fasta` holds **4769**, the redraw at the IBD cohort's own
count of contigs >= 5 kb (see the size discussion in `../README.md`).

Two of these are quoted in the manuscript: **11500** as the >= 5 kb filter result,
and **4769** as the benchmark. The intermediate 6850 is not, because the paper
describes the benchmark rather than the capacity of the pool; it is kept here
because it is what separates "the pool can sustain this much" from "we drew this
much on purpose".

`length_match_report.tsv` gives, per length bin, the IBD share, how many contigs
the pool held and how many were drawn — so the match can be checked bin by bin
rather than taken on trust. `tail_curve.tsv` gives N against each candidate upper
boundary, which is how `discover_tail()` chose the matched range; the cliff in
that curve is visible in the table.

## The sequence files are not in this repository

They are too large for git:

| file | records | size | sha256 |
|---|---|---|---|
| `contigs_all_5kb.fasta` | 11500 seqs | 285 MB | `f2097f6b240c6f18bdfaff5b00f8c456b8a79de0a25cfe7cd2020f3f6802a137` |
| `contigs_matched.fasta` | 6850 seqs | 106 MB | `530878cd471e99ce205ffc62ac3d2b4278d0422f7002ce145d8a2d7e259102af` |
| `contigs_cohort.fasta` | 4769 seqs | 69 MB | `63a8878a5aea21984696232a6e519650605de09b8e42d1f8407280df49f1a11e` |
| `out_vc2/protein_network.tab` | 10726431 rows | 815 MB | `11d4fc1957068a00e91d68a47222e33c1a098f4efd31e6b266b18df24db93f92` |
| `out_vc2/protein_mapping.csv` | 580497 rows | 47 MB | `3cbb1048416ce169cc691781f035b579ed5a43b521d2fe1cb30253ff16cac241` |

`contigs_cohort.fasta` is the query set the four clustering methods were scored
on. The checksums are full SHA-256 of the published files, so a copy obtained
from anywhere can be verified as the same bytes:

```
shasum -a 256 contigs_cohort.fasta
```

`protein_network.tab` is pinned for a reason beyond bookkeeping. It is the
protein-protein similarity network vConTACT2 computes with DIAMOND, and
`04_virnest.ipynb` / `04_virnest_mg.ipynb` consume that same file through
`../src/run_from_vcontact2_network.py` rather than building a network of their
own. It is therefore the single shared input that makes the four-method
comparison controlled instead of confounded, which is the claim the manuscript
makes in Methods ("VirNest and VirNest-MG were fitted to the protein-protein
similarity network that vConTACT2 computes with DIAMOND"). The checksum turns
that claim from a statement into something a reader can check.

## Provenance chain

```
contigs_cohort.fasta  (4769, sha 63a8878a...)
   |
   +-> 02_vcontact2.ipynb -> out_vc2/protein_network.tab  (shared, sha 11d4fc19...)
   |                      -> genome_by_genome_overview.csv   [staged in data/]
   |
   +-> 03_vcontact3.ipynb -> final_assignments.csv           [staged in data/]
   |
   +-> 04_virnest.ipynb, 04_virnest_mg.ipynb, and the two _jaccard variants
           read out_vc2/protein_network.tab
                          -> vOTU_DF_treshold_*.csv.gz + trees  [staged in data/]
```

Every method's OUTPUT is in this repository under `data/votus/simulation/`; the
two large shared INPUTS are not. That is the boundary: the scoring is
reproducible offline, the clustering is verifiable by checksum.

## What can and cannot be re-run from a fresh clone

Reproducible with no simulator and no Colab: everything downstream of the vOTU
assignments, which ARE staged under `data/votus/simulation/camisim600/`. That is
`make simulation` -> Table 2, Tables S1-S3, Figure 4. Contig lengths are parsed
from the contig names (`..._from_X_to_Y_total_Z`), so the FASTA is not needed for
scoring.

Not reproducible from this repository: CAMISIM itself (run in Colab, see
`../notebooks/01_camisim.ipynb`) and the four clustering runs, which need the
sequence files above. Given `contigs_all_5kb.fasta`, everything after it is
deterministic and re-runnable offline -- `subsample_to_cohort.py` with the same
pool and the same seed (632741178) returns the same 4769 contigs byte for byte.
