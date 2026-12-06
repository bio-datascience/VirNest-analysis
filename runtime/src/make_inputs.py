"""Build the nested contig sets for the reference-free runtime comparison.

Run once, locally, from the runtime_noref/ directory:
    python src/make_inputs.py <camisim.fasta> <ibd.fasta> <crc.fasta>

The three sets are pooled (4769 + 4769 + 2891 = 12429 contigs) and shuffled once with
SEED; each size is a prefix of that order, so every smaller set is contained in every
larger one and the curve reflects size only. Writes inputs/contigs_<n>.fasta for every
n in SIZES, plus a SMOKE set (records sorted by identifier, so the files do not depend on the shuffle
order beyond membership). The files are then fixed and checksummed in MANIFEST.sha256.
"""
import random
import sys
from pathlib import Path

SEED = 42
SIZES = (2500, 5000, 7500, 10000, 12429)
SMOKE = 1000         # prefix of the same order: the notebook checks every tool on it first
                     # (200 was too few: no protein component reached the 60-protein minimum)


def read_fasta(path):
    """Return a list of (identifier, sequence) in file order."""
    records, header, seq = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq)))
                header, seq = line[1:].split()[0], []
            elif line:
                seq.append(line)
    if header is not None:
        records.append((header, "".join(seq)))
    return records


def write_fasta(records, path, width=80):
    with open(path, "w") as fh:
        for header, seq in records:
            fh.write(f">{header}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


def main(paths):
    pooled = [r for p in paths for r in read_fasta(p)]
    ids = [h for h, _ in pooled]
    if len(ids) != len(set(ids)):
        raise SystemExit("contig identifiers are not unique across the three inputs")
    if max(SIZES) != len(pooled):
        raise SystemExit(f"largest size {max(SIZES)} != pooled contigs {len(pooled)}")

    order = sorted(pooled)                      # start from a fixed order
    random.Random(SEED).shuffle(order)
    out = Path("inputs")
    out.mkdir(exist_ok=True)
    for n in (SMOKE,) + SIZES:
        records = sorted(order[:n])
        path = out / f"contigs_{n}.fasta"
        write_fasta(records, path)
        print(f"{path}: {len(records)} contigs, {sum(len(s) for _, s in records):,} bp")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    main(sys.argv[1:])
