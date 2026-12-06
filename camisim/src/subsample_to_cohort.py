#!/usr/bin/env python3
"""Draw a COHORT-SIZED benchmark from a run's >= 5 kb contig pool.

Step 2 of two. `filter_and_sample.py` turns the gold-standard assemblies into
`contigs_all_5kb.fasta` (the pool) and `contigs_matched.fasta` (the largest sample
that pool can sustain at the cohort's length distribution). This script draws from
that same pool at a FIXED size instead.

WHY A FIXED SIZE. The emergent N differs per run -- 6863 / 14048 / 6850 for A / B / C
-- and AMI and ARI depend on how many contigs and clusters a partition covers. Runs of
different size are therefore not directly comparable, which defeats the point of
running three regimes against one ground truth. A common N leaves the simulation
regime as the only difference between them.

WHY THE COHORT'S OWN COUNT. N defaults to the number of contigs >= 5 kb in
`ibd_lengths.txt` -- the same file that supplies the shape. It is not a remembered
number from an earlier run, which is what the superseded pipeline's fixed `--target`
was; it is a property of the cohort being modelled, so the benchmark ends up matched
to that cohort in shape and in size.

REPRODUCIBLE: same pool + same seed -> the same contigs, byte for byte. The pool is a
saved artefact, so this needs no simulator and no Colab.

Usage:
  python3 subsample_to_cohort.py \
      --contigs outputs/contigs_all_5kb.fasta \
      --ibd-lengths config/ibd_lengths.txt \
      --lineage config/taxa_lineage_update0925.tsv \
      --outdir outputs --seed 632741178
"""

from __future__ import annotations

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from length_match import MIN_LEN, length_matched_sample  # noqa: E402
from filter_and_sample import (  # noqa: E402
    accession, load_lineage, plot_distribution, read_fasta, stage_stats,
    write_fasta, write_tsv,
)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--contigs", required=True,
                    help="the pool: contigs_all_5kb.fasta from filter_and_sample.py")
    ap.add_argument("--ibd-lengths", required=True, help="one contig length per line")
    ap.add_argument("--lineage", help="tab-separated table with accession col 0 and 'genus'")
    ap.add_argument("--outdir", default="outputs")
    ap.add_argument("--seed", type=int, default=632741178)
    ap.add_argument("--n", type=int,
                    help="sample size; default = cohort contigs >= 5 kb in --ibd-lengths")
    ap.add_argument("--tail", type=int,
                    help="force the upper end of the matched range; omit to discover it")
    ap.add_argument("--prefix", default="cohort",
                    help="output basename stem (default: cohort)")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    seqs = dict(read_fasta(a.contigs))
    ibd = [int(x) for x in open(a.ibd_lengths) if x.strip()]
    cohort_n = sum(1 for v in ibd if v >= MIN_LEN)
    n_target = a.n or cohort_n
    why = "" if a.n else f" (cohort contigs >= {MIN_LEN} bp)"
    print(f"1. pool: {len(seqs)} contigs from {a.contigs}")
    print(f"2. target N = {n_target}{why}")

    pool = {n: len(s) for n, s in seqs.items() if len(s) >= MIN_LEN}
    if len(pool) != len(seqs):
        print(f"   NOTE: {len(seqs) - len(pool)} contigs below {MIN_LEN} bp ignored "
              f"-- is this really contigs_all_5kb.fasta?")

    genus_of_acc = load_lineage(a.lineage)
    source = {n: accession(n) for n in pool}
    taxon = {n: genus_of_acc.get(source[n]) for n in pool}

    picked, rep = length_matched_sample(pool, ibd, a.seed, taxon, source,
                                        tail=a.tail, n_target=n_target)
    print(f"3. matched over {MIN_LEN}-{rep.tail} bp: N = {rep.n}"
          f"  (capacity bin {rep.binding_lo}-{rep.binding_hi};"
          f" {rep.n_above_tail} contigs above the range,"
          f" cohort share {rep.ibd_above_tail_share:.3f})")

    fasta = os.path.join(a.outdir, f"contigs_{a.prefix}.fasta")
    write_fasta(fasta, [(n, seqs[n]) for n in picked])
    write_tsv(os.path.join(a.outdir, f"{a.prefix}_match_report.tsv"),
              ["lo", "hi", "ibd_share", "pool_have", "drawn"],
              [r._asdict() for r in rep.rows])
    write_tsv(os.path.join(a.outdir, f"{a.prefix}_stats.tsv"),
              ["stage", "contigs", "genomes", "genera", "contigs_per_genome_min",
               "contigs_per_genome_median", "contigs_per_genome_max"],
              [stage_stats("pool_ge_5kb", list(pool), taxon, source),
               stage_stats(a.prefix, picked, taxon, source)])

    plot_distribution(a.outdir, list(pool.values()), [pool[n] for n in picked],
                      ibd, rep.tail)
    for ext in ("pdf", "png"):
        src = os.path.join(a.outdir, f"length_distribution.{ext}")
        if os.path.exists(src):
            os.replace(src, os.path.join(a.outdir, f"length_distribution_{a.prefix}.{ext}"))
    print(f"=> {fasta} is what the method notebooks run on")


if __name__ == "__main__":
    main()
