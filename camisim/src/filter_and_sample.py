#!/usr/bin/env python3
"""Turn CAMISIM per-sample gold-standard contigs into the benchmark query set.

  1. keep contigs >= 5 kb, whole and uncut          -> contigs_all_5kb.fasta
  2. sample them to the IBD length distribution     -> contigs_matched.fasta
  3. write the reports and the distribution figure

BOTH contig sets are kept. The models run on the matched one; the pre-subsample one
is what shows how the simulation itself behaved, which is the whole point of running
A, B and C with different CAMISIM parameters -- matching deliberately erases that
difference, so it has to be preserved upstream of the match.

Usage:
  python3 filter_and_sample.py --gsa "outputs/gsa/*.fasta.gz" \
      --ibd-lengths config/ibd_lengths.txt \
      --lineage config/taxa_lineage_update0925.tsv \
      --outdir outputs --seed 632741178
"""

from __future__ import annotations

import argparse
import collections
import csv
import glob
import gzip
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from length_match import MIN_LEN, length_matched_sample  # noqa: E402

NAME_RE = re.compile(r"^(?P<acc>.+?)_from_(?P<start>\d+)_to_(?P<end>\d+)_total_(?P<total>\d+)$")


def open_maybe_gzip(path: str):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path, "rt")


def read_fasta(path: str):
    """Yield (name, sequence). Name is the first whitespace-delimited token."""
    name, seq = None, []
    with open_maybe_gzip(path) as fh:
        for line in fh:
            if line[:1] == ">":
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].strip().split()[0], []
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def write_fasta(path: str, records: list[tuple[str, str]]) -> None:
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n{seq}\n")


def load_gsa(patterns: list[str]) -> dict[str, str]:
    """Concatenate the per-sample gold standards, keyed by contig name.

    A name collision across samples means two samples assembled the identical
    interval of the same genome. That is real but rare -- none occurred in the
    published set -- so it is counted and reported rather than silently overwritten.
    """
    paths: list[str] = []
    for p in patterns:
        paths += sorted(glob.glob(p))
    if not paths:
        sys.exit(f"no gsa files matched: {patterns}")
    seqs: dict[str, str] = {}
    collisions = 0
    for p in paths:
        for name, seq in read_fasta(p):
            if name in seqs:
                collisions += 1
                continue
            seqs[name] = seq
    extra = f" ({collisions} duplicate names skipped)" if collisions else ""
    print(f"1. read {len(paths)} gsa file(s): {len(seqs)} contigs{extra}")
    return seqs


def load_lineage(path: str | None) -> dict[str, str]:
    """accession -> genus, from the tab-separated lineage table."""
    if not path or not os.path.exists(path):
        print("   WARNING: no lineage table; genus-aware sampling disabled")
        return {}
    with open(path) as fh:
        rdr = csv.reader(fh, delimiter="\t")
        header = next(rdr)
        if "genus" not in header:
            sys.exit(f"{path} has no 'genus' column (columns: {header})")
        gi = header.index("genus")
        return {row[0]: row[gi] for row in rdr if len(row) > gi}


def accession(name: str) -> str:
    m = NAME_RE.match(name)
    return m.group("acc") if m else name


def stage_stats(label: str, names, taxon: dict, source: dict) -> dict[str, object]:
    per = collections.Counter(source[n] for n in names)
    genera = {taxon.get(n) for n in names}
    genera.discard(None)
    genera.discard("")
    counts = sorted(per.values())
    return {
        "stage": label, "contigs": len(names), "genomes": len(per),
        "genera": len(genera),
        "contigs_per_genome_min": counts[0] if counts else 0,
        "contigs_per_genome_median": counts[len(counts) // 2] if counts else 0,
        "contigs_per_genome_max": counts[-1] if counts else 0,
    }


def write_tsv(path: str, fieldnames: list[str], rows: list[dict]) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"   wrote {path}")


def plot_distribution(outdir: str, pre: list[int], matched: list[int],
                      ibd: list[int], tail: int) -> None:
    """Overlay the pre-subsample pool, the matched sample and the cohort.

    Saved so the match can be eyeballed rather than taken on trust from a quantile
    table. Skipped with a warning if matplotlib is unavailable -- a missing figure
    must not cost a multi-hour simulation.
    """
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
    except ImportError:
        print("   WARNING: matplotlib/numpy missing; figure skipped")
        return
    bins = np.logspace(np.log10(MIN_LEN), np.log10(max(max(ibd), max(pre))), 60)
    series = (
        (ibd, f"IBD cohort (n={len(ibd)})", dict(lw=2.2, color="#222222")),
        (pre, f"gsa >= 5 kb, pre-subsample (n={len(pre)})",
         dict(lw=1.6, color="#cc6677", ls="--")),
        (matched, f"length-matched sample (n={len(matched)})",
         dict(lw=2.0, color="#4477aa")),
    )
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    for data, label, style in series:
        ax.hist(data, bins=bins, density=True, histtype="step", label=label, **style)
    ax.axvline(tail, color="#999999", lw=1, ls=":")
    ax.annotate(f"matched to {tail // 1000} kb", xy=(tail, ax.get_ylim()[1] * 0.92),
                ha="right", va="top", fontsize=8, color="#666666", rotation=90)
    ax.set_xscale("log")
    ax.set_xlabel("contig length (bp, log scale)")
    ax.set_ylabel("density")
    ax.legend(frameon=False, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        dest = os.path.join(outdir, f"length_distribution.{ext}")
        fig.savefig(dest, dpi=200)
        print(f"   wrote {dest}")
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gsa", nargs="+", required=True,
                    help="per-sample gold-standard FASTA(s); globs allowed")
    ap.add_argument("--ibd-lengths", required=True, help="one contig length per line")
    ap.add_argument("--lineage", help="tab-separated table with accession col 0 and 'genus'")
    ap.add_argument("--outdir", default="outputs")
    ap.add_argument("--seed", type=int, default=632741178)
    ap.add_argument("--tail", type=int,
                    help="force the upper end of the matched range; omit to discover it")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    seqs = load_gsa(a.gsa)
    ibd = [int(x) for x in open(a.ibd_lengths) if x.strip()]
    genus_of_acc = load_lineage(a.lineage)

    pool = {n: len(s) for n, s in seqs.items() if len(s) >= MIN_LEN}
    print(f"2. >= {MIN_LEN} bp: {len(seqs)} -> {len(pool)} contigs")
    if not pool:
        sys.exit("no contigs survived the length floor; check the gsa files")

    source_all = {n: accession(n) for n in seqs}
    taxon_all = {n: genus_of_acc.get(source_all[n]) for n in seqs}
    source = {n: source_all[n] for n in pool}
    taxon = {n: taxon_all[n] for n in pool}

    picked, rep = length_matched_sample(pool, ibd, a.seed, taxon, source, tail=a.tail)
    print(f"3. length-matched over {MIN_LEN}-{rep.tail} bp: N = {rep.n}"
          f"  (binding bin {rep.binding_lo}-{rep.binding_hi};"
          f" {rep.n_above_tail} contigs above the range,"
          f" cohort share {rep.ibd_above_tail_share:.3f})")

    write_fasta(os.path.join(a.outdir, "contigs_all_5kb.fasta"),
                [(n, seqs[n]) for n in sorted(pool)])
    write_fasta(os.path.join(a.outdir, "contigs_matched.fasta"),
                [(n, seqs[n]) for n in picked])

    write_tsv(os.path.join(a.outdir, "length_match_report.tsv"),
              ["lo", "hi", "ibd_share", "pool_have", "drawn"],
              [r._asdict() for r in rep.rows])
    write_tsv(os.path.join(a.outdir, "tail_curve.tsv"),
              ["tail", "n", "ibd_covered", "binding_lo", "binding_hi"],
              [r._asdict() for r in rep.tail_curve])
    write_tsv(os.path.join(a.outdir, "run_stats.tsv"),
              ["stage", "contigs", "genomes", "genera", "contigs_per_genome_min",
               "contigs_per_genome_median", "contigs_per_genome_max"],
              [stage_stats("gsa_all", list(seqs), taxon_all, source_all),
               stage_stats("ge_5kb", list(pool), taxon, source),
               stage_stats("matched", picked, taxon, source)])

    plot_distribution(a.outdir, list(pool.values()), [pool[n] for n in picked],
                      ibd, rep.tail)
    print(f"=> {a.outdir}/contigs_matched.fasta is what the method notebooks run on")


if __name__ == "__main__":
    main()
