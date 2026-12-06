#!/usr/bin/env python3
"""Homogeneity and completeness for every method -- Table S1 of the paper.

    python3 src/simulation/purity_table.py

WHY THE PAPER NEEDS THIS TABLE. Table 2 reports ARI and AMI, and on the CAMISIM
benchmark the two disagree sharply for the comparators: vConTACT3 scores AMI
0.449 but ARI 0.130 at the genus rank, which reads as a method that clusters
badly. It is not. Splitting homogeneity from completeness shows what is actually
happening:

    homogeneity   are the inferred groups PURE -- never mixing two true taxa?
    completeness  is each true taxon KEPT TOGETHER in a single group?

Both comparators are near-perfectly pure and both shatter each taxon across many
groups. ARI counts same-group pairs, so shattering destroys it while AMI, which
is entropy-based, is far more tolerant. The distinguishing property of
VirNest-MG here is therefore COMPLETENESS, not purity -- and that is the claim
the section is really making, since fragmentation is what breaks a method's
ability to recognise two fragments of one genome as related.

Homogeneity alone is meaningless: a method that refuses to group anything scores
1.000 trivially. vConTACT2 does exactly that at the family rank (homogeneity
1.000 across 1467 groups for 22 families), which is why the pair is always
reported together, with the group count beside it.

Scoring comes from score_length_sweep.py -- its loaders, its "singleton"
handling, its ground-truth rule -- so this table cannot disagree with Table 2
about who was compared or on what.

ONE DIFFERENCE FROM TABLE 2, and it is the reason the vOTU counts here are
larger. The group count below is the WHOLE partition, including the singleton
substituted for every contig a method left unclustered, because that is the
partition the three indices are computed on. Table 2 counts only the groups
holding at least two contigs. Both conventions are stated in their own captions.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pandas as pd
from sklearn.metrics import (adjusted_mutual_info_score, adjusted_rand_score,
                             completeness_score, homogeneity_score)

import score_length_sweep as sls

ORDER = [("VirNest", "UniFrac"), ("VirNest", "Jaccard"),
         ("VirNest-MG", "UniFrac"), ("VirNest-MG", "Jaccard"),
         ("vConTACT2", "UniFrac"), ("vConTACT3", "UniFrac")]

OUT = sls.OUT / "purity_table.csv"


def main() -> None:
    parts = sls.load_partitions()
    # Indexed by version-stripped accession, matching sls.source_accession().
    lineage = sls.load_lineage()

    # The contig universe is score_length_sweep.main()'s, verbatim: the UNION over
    # every method's output, not one method's index. Taking the VirNest hierarchy's
    # keys instead silently drops the contigs only a comparator returned, and the
    # table stops matching Table 2's n.
    universe = sorted({c for p in parts.values() for c in p["Genus"]})

    rows = []
    for rank in ("Genus", "Family"):
        raw = {c: lineage.reindex([sls.source_accession(c)])[rank.lower()].iloc[0]
               for c in universe}
        truth = {c: str(v) for c, v in raw.items() if sls.is_known_taxon(v)}

        contigs = sorted(truth)
        labels = [truth[c] for c in contigs]
        print(f"\n[{rank}]  n = {len(contigs)}, {len(set(labels))} true taxa")
        print(f"  {'method':<12} {'distance':<9} {'groups':>7} {'homog':>7}"
              f" {'complete':>9} {'V':>7} {'ARI':>7} {'AMI':>7}")
        for method, distance in ORDER:
            assignment = parts[(method, distance)][rank]
            pred = [str(assignment.get(c, f"_singleton_{c}")) for c in contigs]
            h = homogeneity_score(labels, pred)
            c = completeness_score(labels, pred)
            v = 0.0 if h + c == 0 else 2 * h * c / (h + c)
            row = dict(rank=rank, method=method,
                       distance="--" if method.startswith("vConTACT") else distance,
                       n=len(contigs), groups=len(set(pred)),
                       homogeneity=h, completeness=c, v_measure=v,
                       ari=adjusted_rand_score(labels, pred),
                       ami=adjusted_mutual_info_score(labels, pred))
            rows.append(row)
            print(f"  {method:<12} {row['distance']:<9} {row['groups']:>7} {h:>7.3f}"
                  f" {c:>9.3f} {v:>7.3f} {row['ari']:>7.3f} {row['ami']:>7.3f}")

    Path(OUT).parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
