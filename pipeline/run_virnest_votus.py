"""Run the manuscript's VirNest / VirNest-MG vOTU runs (pipeline/votus_runs.tsv) as scripts.

Each row of votus_runs.tsv is one run of run_from_vcontact2_network.py (the manuscript's driver:
the four pipeline steps of VirNest on vConTACT2's protein network). Output goes to
data/votus_rerun/<run_id>/ and never overwrites the archived vOTUs in data/votus/.

    python pipeline/run_virnest_votus.py --list
    python pipeline/run_virnest_votus.py --runs ibd_virnest --dry-run
    python pipeline/run_virnest_votus.py --runs ibd_virnest ibd_virnestmg

Requirements: the VirNest 0.1.0 environment (env/virnest_0.1.0.yml) on Linux for the manuscript's
results (graph-tool partitions differ between Linux and macOS); several hours and up to ~12 GB of
memory per cohort run (more for the simulation runs) -- run on a workstation or HPC node, not a laptop.
PYTHONHASHSEED is fixed (default 0) and recorded: VirNest 0.1.0's partitions depend on it.
The manuscript's runs did not record it; see SCIENTIFIC_PROVENANCE.md.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TABLE = Path(__file__).with_name("votus_runs.tsv")
DRIVER = Path(__file__).with_name("run_from_vcontact2_network.py")


def read_runs(table: Path) -> list[dict]:
    with open(table) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def command(run: dict, out: Path, python: str) -> list[str]:
    return [python, str(DRIVER),
            "--protein-network", str(ROOT / run["protein_network"]),
            "--protein-mapping", str(ROOT / run["protein_mapping"]),
            "--output-dir", str(out),
            "--distance-type", run["distance"],
            "--multigraph" if run["multigraph"] == "true" else "--no-multigraph",
            "--threshold-values", *run["thresholds"].split(","),
            "--min-component-size", "60",
            "--label", run["run_id"]]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--table", type=Path, default=TABLE)
    ap.add_argument("--runs", nargs="*", help="run_id(s) to execute (default: none; use --list)")
    ap.add_argument("--list", action="store_true", help="list the runs and whether their inputs exist")
    ap.add_argument("--dry-run", action="store_true", help="print the commands without running them")
    ap.add_argument("--out-root", type=Path, default=ROOT / "data" / "votus_rerun")
    ap.add_argument("--python", default=sys.executable, help="interpreter of the VirNest 0.1.0 environment")
    ap.add_argument("--hashseed", default="0")
    args = ap.parse_args()

    runs = read_runs(args.table)
    if args.list or not args.runs:
        for r in runs:
            ok = (ROOT / r["protein_network"]).exists() and (ROOT / r["protein_mapping"]).exists()
            print(f"{r['run_id']:30s} {r['method']:10s} {r['distance']:18s} t={r['thresholds']:<14.14s} "
                  f"inputs {'present' if ok else 'MISSING (data deposit)'}")
        return 0

    by_id = {r["run_id"]: r for r in runs}
    unknown = [r for r in args.runs if r not in by_id]
    if unknown:
        ap.error(f"unknown run_id(s): {', '.join(unknown)}")

    for run_id in args.runs:
        run = by_id[run_id]
        out = args.out_root / run_id
        cmd = command(run, out, args.python)
        if args.dry_run:
            print(f"PYTHONHASHSEED={args.hashseed} MPLBACKEND=Agg " + " ".join(cmd))
            continue
        for key in ("protein_network", "protein_mapping"):
            if not (ROOT / run[key]).exists():
                sys.exit(f"{run_id}: input missing: {run[key]} (see data/README.md, data deposit)")
        if out.exists() and any(out.iterdir()):
            sys.exit(f"{run_id}: {out} is not empty; remove it or choose another --out-root")
        out.mkdir(parents=True, exist_ok=True)
        env = dict(os.environ, PYTHONHASHSEED=args.hashseed, MPLBACKEND="Agg")
        version = subprocess.run([args.python, "-c", "import virnest, graph_tool; "
                                  "print(virnest.__version__, graph_tool.__version__.split()[0])"],
                                 capture_output=True, text=True, env=env).stdout.split()
        t0 = time.time()
        with open(out / "run.log", "w") as log:
            rc = subprocess.run(cmd, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
        record = {"run": run, "command": cmd, "PYTHONHASHSEED": args.hashseed, "exit": rc,
                  "seconds": round(time.time() - t0), "platform": platform.platform(),
                  "virnest": version[0] if version else None, "graph_tool": version[1] if len(version) > 1 else None}
        (out / "run_record.json").write_text(json.dumps(record, indent=1))
        print(f"{run_id}: exit {rc} in {record['seconds']} s -> {out}")
        if rc != 0:
            return rc
    return 0


if __name__ == "__main__":
    sys.exit(main())
