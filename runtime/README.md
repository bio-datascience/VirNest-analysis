# runtime_noref

Wall-clock time, peak memory and protein counts of **vConTACT2, VirNest and VirNest-MG
without reference genomes, and vConTACT3 as it is (with its own database)**, at five contig counts, all in **one Colab
session** (one machine), in the spirit of vConTACT2's Supplementary Fig. 7.

| contigs | set |
|---:|---|
| 2,500 | nested random subsets (seed 42) of the pooled CAMISIM benchmark, IBD and CRC contigs |
| 5,000 | |
| 7,500 | |
| 10,000 | |
| 12,429 | all of them: 4,769 (CAMISIM) + 4,769 (IBD) + 2,891 (CRC) |
| 1,000 | smoke test only (a prefix of the same order), run first to check every tool; 200 was too few for VirNest's 60-protein component minimum |

Every smaller set is contained in every larger one, so the curve reflects size only.

## What is timed

| tool | steps (each timed; peak RSS of the process tree) |
|---|---|
| vConTACT2 0.11.3 | `prodigal -p meta`, `vcontact2_gene2genome`, `vcontact2 --db None` (Diamond, MCL, ClusterONE) |
| vConTACT3 | `vcontact3 run --nucleotide`, with its database v230 (`VC3_ARGS`); references are kept unless it has an option to leave them out (Cell 5); the result records which (`"references"`) |
| VirNest / VirNest-MG | prodigal, mmseqs2 (study proteins only), protein_mapping, protein_nsbm_fit, then per method protein_trees, presence_absence, distance, votu |

- **The intermediate steps inside vConTACT2 and vConTACT3** are in their logs, with the
  elapsed seconds in front of every line (`results/<n>_contigs/<tool>_<step>.log`).
- **VirNest and VirNest-MG share one protein nSBM fit.** In the package (0.1.0) both
  methods fit the same nSBM (same filtered network, same seed) and differ only in the
  trees built from it. `src/time_virnest.py` fits it once and builds both methods' trees
  from it (the package's `compute_protein_clusters` split at the fit, its code unchanged).
  Each method's reported time includes the shared steps once (`"shared": true` in the
  JSON); the session does them once. The fitted tables are hashed before and after each
  method's trees, and the run stops if they change.
- **Counts:** study proteins per size from VirNest's Prodigal step (vConTACT2 records its own Prodigal count; vConTACT3 lists every `.faa` it writes, some merged with its database), raw MMseqs2 hits and hits passing the network filter
  (VirNest), which explain the protein nSBM time.

## Run it

1. Upload this whole folder to Google Drive as `MyDrive/virnest_runtime_noref/`.
2. Open `notebooks/runtime_noref.ipynb` in Colab, Runtime > Change runtime type > **High-RAM**.
3. Run Cell 0 (the kernel restarts), then Cells 1-5. **Cell 2 records the machine and saves
   it to Drive before anything else runs.**
4. Cell 5 prints `vcontact3 run --help`. If it shows an option to leave the references out,
   set `VC3_ARGS` to it and `VC3_REFERENCES = 'none'` in Cell 1 and re-run Cell 1; otherwise
   leave it: vConTACT3 runs with its database (downloaded once in Cell 3, not timed).
5. Cell 6: smoke test, every tool on 1,000 contigs. Fix anything that fails here.
6. Cell 7: the full run, smallest size first. Cell 8: tables and figure.

If the session ends (Colab's 24-hour limit), re-run Cells 0-5 and Cell 7: it skips every
tool and size already on Drive. A new session can land on a different CPU; every result
carries the `cpu_model` and session it ran in, and Cell 8 prints the machines it found.

## Outputs (on Drive, `results/`)

    machine_<utc>.json                  the machine, recorded at the start of each session (+ tool versions)
    provenance_<utc>.json               SHA-256 of every input used in that session
    <n>_contigs/<tool>_progress.jsonl   every step, appended the moment it finishes
    <n>_contigs/<tool>.json             per tool: steps (seconds, peak GB), protein counts, machine
    <n>_contigs/<tool>_<step>.log       vConTACT logs, elapsed seconds on every line
    <n>_contigs/outputs/<tool>/         each run's own outputs (cluster / vOTU tables, trees);
                                        intermediates and files over 200 MB are not copied
    smoke/                              the 1,000-contig smoke test, same layout
    steps.tsv, tools.tsv                every step; total, peak and slowest step per tool and size
    runtime_noref.pdf / .png            time against contigs, one line per tool

## Reproducibility

- **Inputs:** built once, locally, by
  `python src/make_inputs.py <camisim> <ibd> <crc>` from
  `camisim_analysis/runs/run_A_reference/outputs/contigs_cohort.fasta`,
  `~/virnest-analysis/data/input/ibd/IBD_virus.fasta` and
  `~/virnest-analysis/data/input/crc/CRC_virus.fasta`; fixed and checksummed in
  `MANIFEST.sha256`, verified by the notebook before anything runs.
- **Versions:** graph-tool 2.67 and unifrac 1.3 are pinned (the run stops otherwise),
  Prodigal 2.6.3 for VirNest, vConTACT2 0.11.3; vConTACT3, MMseqs2 and DIAMOND are recorded
  in `machine_<utc>.json`. VirNest is the 0.1.0 wheel in `package/`.
- **Seed:** 42 for the subsets and for VirNest.
- **Notebook:** written by `python src/build_notebook.py`.
- Verify the folder with `shasum -a 256 -c MANIFEST.sha256`.

## Results (run 22–23 Oct 2026)

All 20 runs (4 tools x 5 sizes) come from **one Colab session on one machine**: AMD EPYC 7B12,
8 logical cores, 54.8 GB (`results/machine_20261022T150914+0000.json`, session started
2026-10-22 15:09 UTC). The session's `provenance_20261022T150914+0000.json` records the SHA-256
of every input and script it used; they match the files in this folder. The two earlier
machine records (Intel, 14:09 and 14:10) are aborted starts; `results/smoke/` mixes the 200-contig
smoke test of those starts and is not used.

Copied here from the Colab results (`results/`, checksums in `results/RESULTS.sha256`): every
`<tool>.json`, `<tool>_progress.jsonl`, the vConTACT logs, the machine and provenance records.
The per-run outputs (cluster and vOTU tables, trees; about 7 GB) are not kept in this folder.

Rebuild the tables and figures, locally, with

    python src/summarise_results.py

which writes `results/tools.tsv` (per size and tool: minutes, peak GB, slowest step, study
proteins, filtered MMseqs2 pairs, references), `results/steps.tsv` (every step),
`results/runtime_noref.pdf` (time, memory, VirNest's protein nSBM fit against the rest) and
`results/runtime_noref_scatter.pdf` (time in seconds against number of sequences, with a
linear fit and R^2 per tool). It stops if the results come from more than one machine.

| contigs | proteins | vConTACT2 | vConTACT3 | VirNest | VirNest-MG |
|---:|---:|---:|---:|---:|---:|
| 2,500 | 53,669 | 4.5 min | 12.4 | 6.8 | 6.3 |
| 5,000 | 109,980 | 11.4 | 15.5 | 23.6 | 21.2 |
| 7,500 | 166,599 | 17.2 | 16.9 | 39.3 | 40.3 |
| 10,000 | 220,444 | 24.1 | 19.2 | 69.6 | 75.1 |
| 12,429 | 274,104 | 30.4 | 21.6 | 134.8 | 146.7 |

vConTACT3 (version 3.1.6) ran with its reference database (v230, prokaryotes), the other tools
without reference genomes. The vConTACT3 version is read from its log header ("This is vConTACT3
3.1.6"); the machine record has none, because `vcontact3 --version` is not a valid option.
VirNest's time is dominated by the protein nSBM fit (87.7 min at 12,429 contigs), which follows
the protein similarity network (0.38 to 9.3 million filtered pairs). Peak memory: VirNest
at most 11.4 GB, vConTACT2 3.8 GB, vConTACT3 39.7-53.3 GB.

## Scope

vConTACT2, VirNest and VirNest-MG use no reference genomes here; vConTACT3 uses its own
database unless it can run without it, and its time then includes searching against it.
Each result's `"references"` field says which. It is not the setup of the paper's benchmark, where VirNest ran on
vConTACT2's protein network with RefSeq references.
