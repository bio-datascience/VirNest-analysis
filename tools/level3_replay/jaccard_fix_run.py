"""VirNest (single graph) + Jaccard with VirNest 0.1.0: the manuscript code ("buggy") and the same
code with only the protein-cluster label fix ("fixed"), from ONE protein-clustering fit.

0.1.0 bug: in this mode the per-component protein-cluster tables are concatenated with their labels
as they are; labels restart in every component, so clusters of different components that share a
label are merged. The fix prefixes each label with its component index (as in later VirNest
versions). Both variants reuse the same protein-cluster fit, so every difference between them is
caused by the bug alone.

Usage:
  python jaccard_fix_run.py --protein-network NET --protein-mapping MAP --out OUT \
      --thresholds 0.2 0.25 ... 0.8 [--min-component-size 60]
Writes OUT/protein_step/, OUT/buggy/, OUT/fixed/ (each with vOTU/hierarchy/...) and OUT/report.json.
"""
import argparse
import json
import os
import time
from pathlib import Path

import pandas as pd

from virnest import run_virnest as rv
from virnest.utils.config import get_global_config, set_output_dir

DIST = "jaccard"


class _PandasWithLabelFix:
    """Stands in for the pandas module inside run_virnest during compute_presence_absence: identical,
    except that concatenating protein-cluster tables prefixes every label with its component index."""

    def __init__(self, module):
        self._pd = module

    def __getattr__(self, name):
        return getattr(self._pd, name)

    def concat(self, objs, *args, **kwargs):
        objs = list(objs)
        if objs and all(isinstance(o, self._pd.DataFrame) and "lev0" in o.columns for o in objs):
            objs = [o.apply(lambda col, k=k: col.map(lambda v: v if self._pd.isna(v) else f"c{k}_{v}"))
                    for k, o in enumerate(objs)]
        return self._pd.concat(objs, *args, **kwargs)


def protein_cluster_counts(pc_dir: str) -> dict:
    files = [f for f in os.listdir(pc_dir) if f.endswith((".csv", ".gz"))]
    per_component, raw_labels = [], set()
    for f in files:
        lev0 = pd.read_csv(Path(pc_dir) / f, index_col=0)["lev0"]
        per_component.append(int(lev0.nunique()))
        raw_labels.update(map(str, lev0.unique()))
    return {"components": len(files), "clusters_true": int(sum(per_component)),
            "distinct_labels_after_concat": len(raw_labels)}


def run_variant(name: str, out: Path, mapping: str, pc_df: str, pc_tree: str, thresholds: list) -> dict:
    set_output_dir(str(out / name))
    get_global_config().params.use_reference = False
    t0 = time.time()
    if name == "fixed":
        rv.pd = _PandasWithLabelFix(pd)
    try:
        pa_dir = rv.compute_presence_absence(mapping, False, pc_df, 2, DIST, [2])
    finally:
        rv.pd = pd
    dist_dir = rv.compute_distance(mapping, False, pa_dir, pc_tree, 2, DIST, False, False)
    rv.compute_votu(thresholds, False, dist_dir, DIST)
    pa_files = [f for f in os.listdir(pa_dir) if f.endswith(".gz")]
    pa = pd.read_csv(Path(pa_dir) / pa_files[0], index_col=0)
    return {"presence_absence_clusters": int(pa.shape[0]), "contigs": int(pa.shape[1]),
            "seconds": round(time.time() - t0)}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--protein-network", required=True)
    ap.add_argument("--protein-mapping", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--thresholds", nargs="+", type=float, required=True)
    ap.add_argument("--min-component-size", type=int, default=60)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    set_output_dir(str(out / "protein_step"))
    get_global_config().params.use_reference = False
    pc_df, pc_tree = rv.compute_protein_clusters(a.protein_network, False, 1e-5, 50, 2,
                                                 a.min_component_size, 42, DIST)
    report = {"protein_step_seconds": round(time.time() - t0),
              "PYTHONHASHSEED": os.environ.get("PYTHONHASHSEED"),
              "protein_clusters": protein_cluster_counts(pc_df)}
    for name in ["buggy", "fixed"]:
        report[name] = run_variant(name, out, a.protein_mapping, pc_df, pc_tree, a.thresholds)
    (out / "report.json").write_text(json.dumps(report, indent=1))
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()
