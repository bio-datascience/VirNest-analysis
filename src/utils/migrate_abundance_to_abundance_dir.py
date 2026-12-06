"""
Move already-computed vOTU abundance files out of vOTU/hierarchy/ and into the
dedicated abundance/ directory the updated virnest package now writes to.

The abundance values themselves don't need recomputing -- only their location
changed (config.py / run_virnest.py now target output_paths.ABUNDANCE_DIR).
Run this once against the local synced copy of the Drive output tree.
"""
from pathlib import Path
import shutil

ROOT = Path(__file__).resolve().parent.parent / "output"
STUDIES = ["IBD", "CRC", "GvHD"]
VARIANTS = ["VirNest", "VirNestMG"]

for study in STUDIES:
    for variant in VARIANTS:
        hier_dir = ROOT / study / variant / "vOTU" / "hierarchy"
        if not hier_dir.exists():
            continue

        abundance_dir = ROOT / study / variant / "abundance"
        abundance_dir.mkdir(parents=True, exist_ok=True)

        moved = 0
        for f in hier_dir.glob("vOTU_abundance_*"):
            shutil.move(str(f), str(abundance_dir / f.name))
            moved += 1

        if moved:
            print(f"{study}/{variant}: moved {moved} abundance file(s) -> {abundance_dir}")
