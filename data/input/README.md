# data/input

**Stage 1 of 3** (pipeline flow: **input -> votus -> downstream**).

Immutable original inputs -- the entry point of the pipeline:

- **contigs** (viral contig FASTA) and **contig-abundance** tables,
- sample **metadata**,
- **vConTACT2** `genome_by_genome_overview.csv` network overviews,
- simulation **ground-truth** taxonomy (`taxa_lineage.tsv`).

Cohorts: IBD (Norman 2015), CRC (Hannigan 2018), and the CAMISIM / full-genome
simulations. **Committed** (except the 45 MB complete-genome FASTA) -- originally staged via
`tools/stage_data.py`. Resolved in code as `INPUT_DIR` (`config/paths.*`). See the
top-level `data/README.md` for the exact layout and provenance.

## IBD metadata (`ibd/metadata.csv`)

The full run metadata of the Norman et al. (2015) virome study as downloaded (338 runs, from
`metadata-IBD_2015.xlsx`), not a filtered copy. All 171 runs of the abundance table are in it:
155 carry a participant ID (`SubjectNo`, 113 participants, 1 to 11 runs each) and 16 have neither
a participant ID nor a diagnosis. `get_clean_metadata_ibd()` in `src/prediction/utils_load_vOTU_data.R`
keeps the run with the most reads of each participant and counts household controls as healthy,
which gives the 113 samples of the paper (50 healthy, 36 ulcerative colitis, 27 Crohn's disease).
