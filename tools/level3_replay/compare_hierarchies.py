"""Compare two VirNest vOTU hierarchy tables (vOTU_DF_treshold_<t>.csv.gz).

Prints whether the tables are identical, the number of groups at each level, and the adjusted
Rand index (ARI) per level on the sequences both tables contain. Group labels are arbitrary, so
ARI = 1.0 means the same partition even when labels differ.

Usage: python compare_hierarchies.py <reference.csv.gz> <other.csv.gz> [label]
"""
import sys

import pandas as pd
from sklearn.metrics import adjusted_rand_score


def main() -> None:
    ref_path, other_path = sys.argv[1], sys.argv[2]
    label = sys.argv[3] if len(sys.argv) > 3 else "comparison"
    ref = pd.read_csv(ref_path, index_col=0)
    other = pd.read_csv(other_path, index_col=0)
    common = ref.index.intersection(other.index)

    print(f"== {label}")
    print(f"   sequences: reference {len(ref)}, other {len(other)}, shared {len(common)}")
    print(f"   identical table: {ref.equals(other)}")
    for level in [c for c in ref.columns if c in other.columns]:
        ari = adjusted_rand_score(ref.loc[common, level], other.loc[common, level])
        print(f"   {level:9s} groups {ref[level].nunique():5d} vs {other[level].nunique():5d}   ARI {ari:.4f}")


if __name__ == "__main__":
    main()
