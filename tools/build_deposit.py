"""Build the Zenodo data deposit of VirNest-analysis from the files on disk.

    python3 tools/build_deposit.py <out_dir>

Writes to <out_dir> (outside the repository):
  VirNest-analysis-data.tar.gz   every row of data/MANIFEST.tsv with location "deposit", stored
                                 under its repository path (data/...), plus data/MANIFEST.tsv
                                 and data/README.md
  SHA256SUMS                     checksum of the archive

Readers unpack the archive in the repository root (`make fetch-data` does it) and the files land
where the scripts expect them. Every deposited file is first checked against the manifest, so the
archive can only contain the exact files behind the paper.
"""
import csv
import hashlib
import sys
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "data" / "MANIFEST.tsv"
ARCHIVE = "VirNest-analysis-data.tar.gz"

sys.path.insert(0, str(ROOT / "tools"))
from make_data_manifest import describe  # noqa: E402  (same hashing as the manifest)


def deposit_rows() -> list[dict]:
    with open(MANIFEST) as f:
        return [r for r in csv.DictReader(f, delimiter="\t") if r["location"] == "deposit"]


def verify(rows: list[dict]) -> None:
    bad = [r["path"] for r in rows
           if not (ROOT / r["path"]).exists() or describe(r["path"])["sha256"] != r["sha256"]]
    if bad:
        sys.exit("not matching data/MANIFEST.tsv, deposit not built:\n  " + "\n  ".join(bad))


def no_ds_store(info: tarfile.TarInfo):
    if Path(info.name).name == ".DS_Store":
        return None
    info.uid = info.gid = 0
    info.uname = info.gname = ""
    return info


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    out = Path(sys.argv[1]).resolve()
    if out == ROOT or ROOT in out.parents:
        sys.exit("choose an output directory outside the repository")
    out.mkdir(parents=True, exist_ok=True)

    rows = deposit_rows()
    verify(rows)
    archive = out / ARCHIVE
    with tarfile.open(archive, "w:gz") as tar:
        for rel in [r["path"] for r in rows] + ["data/MANIFEST.tsv", "data/README.md"]:
            tar.add(ROOT / rel, arcname=rel, filter=no_ds_store)
    digest = sha256_file(archive)
    (out / "SHA256SUMS").write_text(f"{digest}  {ARCHIVE}\n")
    size = sum(int(r["bytes"]) for r in rows) / 1e6
    print(f"{archive}: {len(rows)} manifest rows ({size:.0f} MB before compression), "
          f"{archive.stat().st_size / 1e6:.0f} MB\nsha256 {digest}")


if __name__ == "__main__":
    main()
