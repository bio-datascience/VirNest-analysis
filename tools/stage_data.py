#!/usr/bin/env python3
"""Stage the paper-used data into a clean, well-named bundle for the Zenodo deposit.

Reads the original (messy) source data tree and writes ONLY the paper-used files
under the clean canonical layout the repo expects (data/input/...). Never modifies
the source. Dry-run by default; pass --go to actually copy.

    python tools/stage_data.py                 # show the plan (no copy)
    python tools/stage_data.py --go            # copy into ./data_staging
    python tools/stage_data.py --go --dest X   # copy into X

The result mirrors the repo's data/ layout: unpack it into data/ (so files land
at data/input/...) or upload it to Zenodo. All paper-used inputs resolve from the
source tree (~3 GB); some may be online-only placeholders that download on access.
"""
import argparse
import os
import shutil
from pathlib import Path

# Source tree the deposit is built from. NOT hardcoded: set VIRNEST_STAGE_SRC
# (or pass --src).
DEFAULT_SRC = os.environ.get("VIRNEST_STAGE_SRC", "")

# whole directories copied verbatim (src_rel, dest_rel under staging root).
# taxa_lineage is excluded here because it moves up one level (see FILES).
DIRS = [
    ("ibd/vcontact2_network",                    "input/ibd/vcontact2_network"),
    ("crc/vcontact2_network",                    "input/crc/vcontact2_network"),
    ("simulation/fullgenome_vcontact2_network",  "input/simulation/fullgenome/vcontact2_network"),
    ("simulation/camisim600_vcontact2_network",  "input/simulation/camisim600/vcontact2_network"),
]
DIR_IGNORE = shutil.ignore_patterns("taxa_lineage*", ".DS_Store", "__pycache__")

# single files renamed/relocated (src_rel, dest_rel under staging root)
FILES = [
    ("ibd/zenodo1_raw/Contigs/Abundance/abundance_contigs_final_IBD.tsv.gz",
     "input/ibd/abundance_contigs.tsv.gz"),
    ("ibd/zenodo1_raw/Metadata/For_prediction_metadata_IBD_2015.csv",
     "input/ibd/metadata.csv"),
    ("crc/zenodo1_raw/Contigs/Abundance/abundance_contigs_final.tsv",
     "input/crc/abundance_contigs.tsv"),
    ("crc/zenodo1_raw/Metadata/metadata-CRCmbio.xlsx",
     "input/crc/metadata.xlsx"),
    ("simulation/fullgenome_vcontact2_network/taxa_lineage_update0925.tsv",
     "input/simulation/fullgenome/taxa_lineage.tsv"),
    ("simulation/camisim_600_genomes_PRIMARY/"
     "clean_contigs_combined_sequence_filtered_similar_IBD.fasta.gz",
     "input/simulation/camisim600/contigs.fasta.gz"),
]


def dir_size(p: Path) -> int:
    return sum(f.stat().st_size for f in p.rglob("*") if f.is_file())


def human(n: float) -> str:
    for unit in ("B", "KB", "MB", "GB"):
        if n < 1024:
            return f"{n:.0f}{unit}"
        n /= 1024
    return f"{n:.1f}TB"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--go", action="store_true", help="actually copy (default: dry-run)")
    ap.add_argument("--dest", default="data_staging", help="staging output dir")
    ap.add_argument("--src", default=DEFAULT_SRC,
                    help="source data tree (default: $VIRNEST_STAGE_SRC)")
    args = ap.parse_args()
    if not args.src:
        ap.error("no source tree: set $VIRNEST_STAGE_SRC or pass --src /path/to/paper_code/data")
    SRC = Path(args.src)
    dest_root = Path(args.dest).resolve()

    print(f"SRC  : {SRC}")
    print(f"DEST : {dest_root}   ({'COPY' if args.go else 'DRY-RUN'})\n")
    missing, total = [], 0

    for s, d in DIRS:
        src, dst = SRC / s, dest_root / d
        if not src.exists():
            missing.append(s); print(f"  MISS dir   {s}"); continue
        sz = dir_size(src); total += sz
        print(f"  dir  {human(sz):>7}  {s}  ->  {d}")
        if args.go:
            shutil.copytree(src, dst, ignore=DIR_IGNORE, dirs_exist_ok=True)

    for s, d in FILES:
        src, dst = SRC / s, dest_root / d
        if not src.exists():
            missing.append(s); print(f"  MISS file  {s}"); continue
        sz = src.stat().st_size; total += sz
        print(f"  file {human(sz):>7}  {s}  ->  {d}")
        if args.go:
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)

    print(f"\ntotal present: {human(total)}")
    if missing:
        print(f"MISSING ({len(missing)}) -- add before Zenodo upload:")
        for m in missing:
            print("  -", m)
    if not args.go:
        print("\n(dry-run: nothing copied; re-run with --go)")


if __name__ == "__main__":
    main()
