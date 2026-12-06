#!/usr/bin/env python3
"""Smoke test: the repo runs data-less on the committed result tables.

Verifies path resolution + self-containment without the Zenodo data by running
the threshold-robustness plotter against data/downstream and checking it writes
its figure into results/figures.
"""
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("VIRNEST_ROOT", str(ROOT))

script = ROOT / "src/simulation/plot_threshold_robustness.py"
out = ROOT / "results/figures/simulation/robustness_parameter.pdf"
# The output is a committed manuscript figure (Fig. S1): keep it and put it back
# afterwards, so running the test never deletes or alters a tracked file.
committed = out.read_bytes() if out.exists() else None
out.unlink(missing_ok=True)

try:
    r = subprocess.run([sys.executable, str(script)], capture_output=True, text=True)
    assert r.returncode == 0, f"script failed:\n{r.stderr}"
    assert out.exists(), "expected output not produced"
finally:
    if committed is not None:
        out.write_bytes(committed)
    else:
        out.unlink(missing_ok=True)
print("SMOKE OK:", script.name, "ran on committed tables and produced its figure")
