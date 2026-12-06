#!/usr/bin/env python3
"""organize_data.py -- consolidate the scattered Colab outputs into the clean
`data/` tree:

    input/<study>/                       contig sequences + abundance
    votus/<study>/<method>/
        hierarchy/  abundance/  abundance_5pct/     (staged / generated elsewhere)
        intermediate/    presence-absence, UniFrac, ProCs, gene predictions
        network/         (vConTACT3 HMM-profile network: main parts)
        exports/         (vConTACT3 final_assignments, performance_metrics)
    downstream/<study>/   prediction + differential_abundance + plots

Copies the MAIN intermediates (networks, presence-absence, gene predictions),
inputs, and downstream results/plots. Skips redundant mmseq DB internals / temp.
Idempotent (skips files already present at the same size). Logs a coverage report.

Run:  python3 src/organize_data.py
"""
import os, shutil, glob, gzip, zipfile
from pathlib import Path

# Author-side staging: the sources are the original Colab output folders, which are
# not public. Readers get the staged result from the Zenodo deposit instead
# (see docs/REPRODUCE.md). Set the three source roots to rerun the staging.
def _source_root(var: str) -> Path:
    value = os.environ.get(var)
    if not value:
        raise SystemExit(f"set {var}: organize_data.py stages the author's original "
                         "output folders; readers use the Zenodo deposit instead")
    return Path(value)

DBP = _source_root("VIRNEST_PAPER_CODE_DIR")   # paper_code tree of Colab outputs
DL  = _source_root("VIRNEST_DOWNLOADS_DIR")    # downloaded run outputs
PHD = _source_root("VIRNEST_PROJECTS_DIR")     # original per-cohort project trees
DST = Path(__file__).resolve().parents[1] / "data"

# The vConTACT2 protein-protein network and the protein->contig mapping: the two
# inputs run_from_vcontact2_network.py needs to regenerate the VirNest/VirNest-MG
# hierarchies. These were NOT in this manifest until 2026-09-08, so the staged tree
# reported full coverage while the real-data arm was in fact unreproducible -- only
# genome_by_genome_overview.csv was staged, which is enough to read vConTACT2's own
# clusters but not to rebuild anything on top of the network.
#
# Source filenames differ per cohort (IBD_protein_protein_similarity_network.tab.gz
# vs merged.self-diamond_crc.tab), so they are normalised on staging to
# protein_network.* / protein_mapping.*. ~815 MB total.
PROTEIN_INPUTS = {
    "ibd": {
        "protein_network.tab.gz": PHD / "VirNest_IBD_CAMISIM/IBD_analysis/data/Protein_data_input/IBD_protein_protein_similarity_network.tab.gz",
        "protein_mapping.tab.gz": PHD / "VirNest_IBD_CAMISIM/IBD_analysis/data/Vcontactv2_results/vConTACT_proteins_IBD_res.tab.gz",
    },
    "crc": {
        "protein_network.tab": PHD / "CRC_analysis/data/votu_estimation/vcontactv2_output/protein_data/merged.self-diamond_crc.tab",
        "protein_mapping.csv":  PHD / "CRC_analysis/data/votu_estimation/vcontactv2_output/protein_data/vConTACT_proteins.csv",
    },
}

SKIP = ("_clu_tmp", ".mmseq", "mmseq_h", os.sep + "temp" + os.sep,
        ".dbtype", ".index", ".lookup", ".source")

n_ok = n_miss = n_skip = 0

def _skip(p): return any(s in str(p) for s in SKIP)

def cp_file(src, dst):
    global n_ok, n_miss, n_skip
    src, dst = Path(src), Path(dst)
    if not src.exists():
        print(f"  MISS  {src}"); n_miss += 1; return
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() and dst.stat().st_size == src.stat().st_size:
        n_skip += 1; return
    shutil.copy2(src, dst); print(f"  ok    {dst.relative_to(DST)}"); n_ok += 1

# Expected contig counts for the cohort FASTAs -- the numbers Table 1 reports.
# This guard exists because paper_code's Contigs/Sequence/ copies are TRUNCATED
# 1000-contig subsets: they stage without error and look correct on inspection,
# so a 1000-contig file silently stood in for a 4769-contig one. Anything that
# is not the full set is now refused rather than copied.
CONTIG_COUNTS = {"ibd": 4769, "crc": 2891}

def count_fasta(p):
    with open(p) as fh:
        return sum(1 for line in fh if line.startswith(">"))

def cp_expect(src, dst, n_expected):
    """Copy a FASTA only if it holds exactly the expected number of contigs."""
    global n_miss
    src, dst = Path(src), Path(dst)
    if not src.exists():
        print(f"  MISS  {src}"); n_miss += 1; return
    n = count_fasta(src)
    if n != n_expected:
        print(f"  REFUSED  {src.name}: {n} contigs, expected {n_expected} "
              f"-- not staging a truncated set"); n_miss += 1; return
    cp_file(src, dst)
    print(f"        verified {n} contigs")

def cp_glob(pattern, dstdir):
    hits = [f for f in glob.glob(pattern) if not _skip(f)]
    if not hits:
        print(f"  MISS  glob {pattern}")
        return
    for f in hits:
        cp_file(f, Path(dstdir) / os.path.basename(f))

def cp_tree(srcdir, dstdir):
    global n_miss
    srcdir = Path(srcdir)
    if not srcdir.exists():
        # Counting this was missing until 2026-09-08: cp_tree printed MISS and
        # returned without touching n_miss, so the coverage line reported
        # "missing 0" no matter how many source directories were absent.
        print(f"  MISS  dir {srcdir}"); n_miss += 1; return
    for root, _, files in os.walk(srcdir):
        for fn in files:
            s = os.path.join(root, fn)
            if _skip(s):
                continue
            cp_file(s, Path(dstdir) / os.path.relpath(s, srcdir))

# The 24 Jul 2026 VirNest/VirNest-MG run archives (downloaded 27 Jul). These hold the
# full intermediate chain -- ProCs, presence/absence matrices, UniFrac distances --
# which is what makes the nested-SBM step re-runnable without recomputing the protein
# clustering from the network.
RUN_ARCHIVE = {
    "ibd": DL / "ibd-20260727T111731Z-1-001.zip",
    "crc": DL / "crc-20260727T111732Z-1-001.zip",
}


def unzip_tree(archive, prefix, dstdir):
    """Extract every member under `prefix` from `archive` into `dstdir`."""
    global n_ok, n_miss, n_skip
    archive, dstdir = Path(archive), Path(dstdir)
    if not archive.exists():
        print(f"  MISS  archive {archive}"); n_miss += 1; return
    with zipfile.ZipFile(archive) as zf:
        members = [n for n in zf.namelist()
                   if n.startswith(prefix + "/") and not n.endswith("/") and not _skip(n)]
        if not members:
            print(f"  MISS  {prefix} in {archive.name}"); n_miss += 1; return
        n_new = 0
        for m in members:
            dst = dstdir / os.path.relpath(m, prefix)
            if dst.exists() and dst.stat().st_size == zf.getinfo(m).file_size:
                n_skip += 1; continue
            dst.parent.mkdir(parents=True, exist_ok=True)
            with zf.open(m) as fi, open(dst, "wb") as fo:
                shutil.copyfileobj(fi, fo)
            n_ok += 1; n_new += 1
        print(f"  ok    {dstdir.relative_to(DST)}  ({n_new} new / {len(members)} in {archive.name})")


for study in ("ibd", "crc"):
    print(f"\n===== {study} =====")
    # --- inputs: contig sequences + the vConTACT2 protein network ---
    print("[input]")
    # Staged from DL, NOT from paper_code's Contigs/Sequence/ -- those are the
    # truncated 1000-contig copies. cp_expect() verifies the count before it
    # writes, so this cannot silently regress again.
    cp_expect(DL / f"{study.upper()}_virus.fasta",
              DST / "input" / study / f"{study.upper()}_virus.fasta",
              CONTIG_COUNTS[study])
    cp_file(DL / study / f"{study}_contigs.nucl.parquet",
            DST / "input" / study / f"{study}_contigs.nucl.parquet")
    for name, src in PROTEIN_INPUTS[study].items():
        cp_file(src, DST / "input" / study / "vcontact2_network" / name)

    # --- VirNest / VirNest-MG: intermediates + tree ---
    # Sourced from the run archives, not from paper_code/results/<study>/
    # zenodo1_output/, which no longer exists -- those four cp_tree calls had been
    # silently failing (see the cp_tree n_miss note above). The archives are the
    # 24 Jul 2026 run, downloaded 27 Jul; their vOTU hierarchies are byte-identical
    # to the staged ones (verified by md5 and contig-level vOTU comparison).
    for M in ("VirNest", "VirNestMG"):
        print(f"[votus/{M}]")
        dstb  = DST / "votus" / study / "vcontact2_pronet_reuse_full" / M / "vOTU"
        for member, sub in (("presence_absence_matrices", "presence_absence"),
                            ("unifrac_unweighted_results", "unifrac"),
                            ("procs_results", "procs")):
            unzip_tree(RUN_ARCHIVE[study], f"{study}/vcontact2_pronet_reuse_full/{M}/{member}",
                       dstb / "intermediate" / sub)
        cp_tree(DBP / f"results/{study}/vcontact2_pronet_reuse_full/{M}/vOTU/virus_tree",
                dstb / "virus_tree")

    # --- vConTACT3: main network parts + exports ---
    print("[votus/vConTACT3]")
    v3 = DST / "votus" / study / "vcontact3"
    cp_glob(str(DL / study / "HMMprofile*.merged.faa"),                 v3 / "network")
    cp_glob(str(DL / study / "HMMprofile*_dist_and_shared_genes.h5"),   v3 / "network")
    cp_glob(str(DL / study / "HMMprofile_*.h5"),                        v3 / "network")
    cp_glob(str(DL / study / "exports/*.csv"),                          v3 / "exports")
    cp_file(DL / study / f"{study}_contigs.g2g.parquet",
            v3 / "intermediate" / f"{study}_contigs.g2g.parquet")

    # --- downstream: results + plots ---
    print("[downstream]")
    cp_tree(DBP / f"results/{study}/downstream_stats/prediction",
            DST / "downstream" / study / "prediction")
    cp_tree(DBP / f"results/{study}/downstream_stats/differential_abundance",
            DST / "downstream" / study / "differential_abundance")
    cp_tree(DBP / f"results/{study}/plots", DST / "downstream" / study / "plots")

# ---------------------------------------------------------------------------
# Simulation studies (camisim600, fullgenome) -- staged like ibd/crc so the whole
# chain lives in one tree: input -> votus -> downstream.
#
# Sources differ from ibd/crc: the canonical contig FASTAs live in
# paper_code_vcontactv3/input, taxonomy/metadata in the camisim_analysis kit's
# config/, and the original vConTACT2 overview in simulation_data_backup.
# ---------------------------------------------------------------------------
ECC   = DBP.parent                              # .../virnest_analysis
PCV3  = ECC / "paper_code_vcontactv3"           # canonical input contigs
KIT   = ECC / "camisim_analysis"                # taxonomy + metadata
SIMBK = ECC / "simulation_data_backup"          # original vConTACT2 outputs


def cp_gzip(src, dst):
    """Stage a plain FASTA as .gz -- compute_dataset_summary.R reads contigs.fasta.gz."""
    global n_ok, n_miss, n_skip
    src, dst = Path(src), Path(dst)
    if not src.exists():
        print(f"  MISS  {src}"); n_miss += 1; return
    if dst.exists():
        n_skip += 1; return
    dst.parent.mkdir(parents=True, exist_ok=True)
    with open(src, "rb") as fi, gzip.open(dst, "wb") as fo:
        shutil.copyfileobj(fi, fo)
    print(f"  ok    {dst.relative_to(DST)}  (gzipped)"); n_ok += 1


SIM_VC2_OVERVIEW = {
    "camisim600": SIMBK / "Simulation/CAMISIM_600_genomes/vcontactv2_output/genome_by_genome_overview.csv",
    "fullgenome": DBP / "data/simulation/fullgenome_vcontact2_network/genome_by_genome_overview.csv",
}

for sim in ("camisim600", "fullgenome"):
    print(f"\n===== simulation/{sim} =====")
    inp = DST / "input" / "simulation" / sim

    print("[input]")
    cp_gzip(PCV3 / "input" / f"{sim}_contigs.fasta", inp / "contigs.fasta.gz")
    cp_file(KIT / "config/taxa_lineage_update0925.tsv", inp / "taxa_lineage.tsv")
    cp_file(KIT / "config/metadata_virnest.tsv",        inp / "metadata_virnest.tsv")
    cp_file(SIM_VC2_OVERVIEW[sim], inp / "vcontact2_network" / "genome_by_genome_overview.csv")

    # --- VirNest / VirNest-MG hierarchies, both graph constructions ---
    for variant, dist in (("full", "unifrac"), ("jaccard", "jaccard")):
        for M in ("VirNest", "VirNestMG"):
            print(f"[votus/{M}-{dist}]")
            cp_tree(DBP / f"results/simulation/{sim}_vcontact2_pronet_reuse_{variant}/{M}/vOTU/hierarchy",
                    DST / "votus" / "simulation" / sim / f"{M.lower()}_{dist}" / "hierarchy")

    # --- vConTACT3 exports (Colab run, same layout as ibd/crc) ---
    print("[votus/vConTACT3]")
    cp_glob(str(DL / sim / "exports/*.csv"),
            DST / "votus" / "simulation" / sim / "vcontact3" / "exports")

    # --- downstream ARI/AMI tables, kept per-simulation ---
    print("[downstream]")
    cp_glob(str(DBP / f"results/simulation/downstream_stats/*{sim}*.csv"),
            DST / "downstream" / "simulation" / sim)

print(f"\n=== coverage: copied {n_ok}, already-present {n_skip}, missing {n_miss} ===")
print("Done.")
