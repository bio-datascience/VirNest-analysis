"""Write data/MANIFEST.tsv: every data file the analysis uses, with size, SHA-256, where it lives
(git or the data deposit), where it comes from and which analyses read it.

    python3 tools/make_data_manifest.py            # rewrite data/MANIFEST.tsv
    python3 tools/make_data_manifest.py --check    # verify files on disk against the manifest

Rows:
  * every file under data/ tracked by git (individually);
  * every file in DEPOSIT (too large for git; distributed through the data deposit), one row per
    file, or one row per directory for directories of many files (sha256 over the sorted
    per-file hashes, so the row is reproducible);
  * every file in DOWNLOAD (third-party, not redistributable; fetched from its provider).
Regenerated outputs (data/downstream) are not listed: `make` rebuilds them.
Source and accession columns hold only what the manuscript states; "to confirm" marks what the
authors still have to fill in. Nothing here is guessed.
"""
import argparse
import csv
import hashlib
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = DATA / "MANIFEST.tsv"

# Files and directories that are too large for git (data/README.md, "In the data deposit only").
DEPOSIT = [
    "data/input/ibd/IBD_virus.fasta",
    "data/input/crc/CRC_virus.fasta",
    "data/input/simulation/fullgenome/contigs.fasta.gz",
    "data/input/ibd/vcontact2_network/protein_network.tab.gz",
    "data/input/ibd/vcontact2_network/protein_mapping.tab.gz",
    "data/input/crc/vcontact2_network",
    "data/votus/ibd/vcontact2_pronet_reuse_full/VirNest/vOTU/intermediate/unifrac",
    "data/votus/crc/vcontact2_pronet_reuse_full/VirNest/vOTU/intermediate/unifrac",
    "data/votus/simulation/camisim600/virnest_unifrac/unifrac_unweighted_results",
    "data/votus/simulation/fullgenome/virnest_unifrac/unifrac_unweighted_results",
]

# Third-party files that may not go into the CC BY 4.0 deposit: readers download them from the
# provider (`make fetch-data`). Virus-Host DB is CC BY-NC-SA 4.0 (genome.jp/virushostdb/about).
DOWNLOAD = [
    "data/reference/virushostdb.tsv.gz",
]

# (path prefix, source, accession / version, redistribution) -- first match wins.
SOURCES = [
    ("data/input/ibd/", "Norman et al. 2015 virome (virus-like particles), processed with ViroProfiler",
     "ENA PRJEB7772", "derived from public sequencing data"),
    ("data/input/crc/", "Hannigan et al. 2018 virome, processed with ViroProfiler",
     "NCBI SRA BioProject PRJNA389927", "derived from public sequencing data"),
    ("data/input/simulation/camisim600/", "CAMISIM simulation from public complete viral genomes (run A)",
     "genome accessions in taxa_lineage.tsv", "derived from public genomes"),
    ("data/input/simulation/fullgenome/", "public complete viral genomes",
     "genome accessions in taxa_lineage.tsv", "public genomes"),
    ("data/input/simulation/", "contig-length table of the benchmark", "this work", "this work"),
    ("data/votus/", "vOTUs and hierarchies computed for this work (VirNest, VirNest-MG, vConTACT2, vConTACT3)",
     "this work", "this work"),
    ("data/reference/virushostdb.tsv.gz", "Virus-Host DB (Mihara et al. 2016), https://www.genome.jp/ftp/db/virushostdb/",
     "virushostdb.tsv as downloaded for the paper (checksum here; the provider updates it)",
     "CC BY-NC-SA 4.0: not redistributed, download from the provider"),
]

# (path substring, analyses that read it) -- all matches are joined.
USED_BY = [
    ("data/input/ibd/abundance", "prediction, DA, Fig. 5-6, Table 2"),
    ("data/input/crc/abundance", "prediction, DA, Fig. 5, Fig. S14, Table 2"),
    ("data/input/ibd/metadata", "sample selection (113 samples), prediction, DA"),
    ("data/input/crc/metadata", "sample selection (57 samples), prediction, DA"),
    ("data/input/ibd/vcontact2_network/genome_by_genome_overview", "vConTACT2 vOTUs; Table S5 reference genomes"),
    ("data/input/crc/vcontact2_network/genome_by_genome_overview", "vConTACT2 vOTUs; Table S5 reference genomes"),
    ("data/input/simulation/", "simulation benchmark: Table 1, Tables S2-S4, Figs. 4, S5, S7-S9"),
    ("data/votus/simulation/", "simulation benchmark: Table 1, Tables S2-S4, Figs. 2-4, S1-S4, S6-S9"),
    ("data/votus/ibd/", "prediction, DA, Fig. 5-6, Figs. S10-S13, Table S5"),
    ("data/votus/crc/", "prediction, DA, Fig. 5, Figs. S10, S11, S13, S14, Table S5"),
    ("_virus.fasta", "re-running VirNest from contigs; runtime benchmark (Fig. S15)"),
    ("/vcontact2_network/protein_", "re-running VirNest on vConTACT2's protein network, as in the paper"),
    ("data/input/crc/vcontact2_network", "re-running VirNest on vConTACT2's protein network, as in the paper"),
    ("/unifrac", "recomputing Fig. S2 (make figure-threshold) / Fig. S4 (make figure-distances)"),
    ("data/reference/", "Fig. S4 (make figure-distances)"),
]

COLUMNS = ["path", "kind", "n_files", "bytes", "sha256", "location", "source", "accession_or_version",
           "redistribution", "used_by"]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def describe(rel: str) -> dict:
    p = ROOT / rel
    if p.is_dir():
        files = sorted(f for f in p.rglob("*") if f.is_file() and f.name != ".DS_Store")
        listing = "".join(f"{f.relative_to(p)}\t{sha256_file(f)}\n" for f in files)
        return {"kind": "dir", "n_files": len(files), "bytes": sum(f.stat().st_size for f in files),
                "sha256": hashlib.sha256(listing.encode()).hexdigest()}
    return {"kind": "file", "n_files": 1, "bytes": p.stat().st_size, "sha256": sha256_file(p)}


def annotate(rel: str) -> dict:
    src = next((s for s in SOURCES if rel.startswith(s[0])), (None, "to confirm", "to confirm", "to confirm"))
    used = sorted({u for k, u in USED_BY if k in rel})
    return {"source": src[1], "accession_or_version": src[2], "redistribution": src[3],
            "used_by": "; ".join(used) if used else "documentation"}


def rows():
    tracked = subprocess.run(["git", "ls-files", "data"], cwd=ROOT, capture_output=True, text=True,
                             check=True).stdout.split()
    tracked = [t for t in tracked if not t.endswith((".md", "MANIFEST.tsv"))]
    for rel, where in [(t, "git") for t in tracked] + [(d, "deposit") for d in DEPOSIT] + \
            [(d, "download") for d in DOWNLOAD]:
        if not (ROOT / rel).exists():
            print(f"missing on disk: {rel}", file=sys.stderr)
            continue
        yield {"path": rel, **describe(rel), "location": where, **annotate(rel)}


def check() -> int:
    bad = 0
    with open(OUT) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if not (ROOT / r["path"]).exists():
                print("MISSING ", r["path"]); bad += 1
            elif describe(r["path"])["sha256"] != r["sha256"]:
                print("CHANGED ", r["path"]); bad += 1
    print("all files match the manifest" if not bad else f"{bad} file(s) differ")
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="verify files on disk against data/MANIFEST.tsv")
    if ap.parse_args().check:
        sys.exit(check())
    out = list(rows())
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, delimiter="\t")
        w.writeheader()
        w.writerows(out)
    git_b = sum(r["bytes"] for r in out if r["location"] == "git")
    dep_b = sum(r["bytes"] for r in out if r["location"] == "deposit")
    print(f"wrote {OUT.relative_to(ROOT)}: {len(out)} rows; git {git_b / 1e6:.1f} MB, deposit {dep_b / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
