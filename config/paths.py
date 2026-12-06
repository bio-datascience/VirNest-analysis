import os
from pathlib import Path

# Repo root -- the SINGLE source of truth for every path in the analysis.
# Resolves from $VIRNEST_ROOT; when unset, falls back to this file's own repo
# root (config/ -> repo root), never a hardcoded machine path.
#   export VIRNEST_ROOT=/path/to/virnest-analysis   # to override
ROOT = Path(os.environ.get("VIRNEST_ROOT", str(Path(__file__).resolve().parents[1])))

# --- Three data stages (pipeline flow: input -> vOTUs -> downstream) ---------
# input/ and votus/ are committed (see data/README.md); downstream/ is regenerated.
DATA = ROOT / "data"
INPUT_DIR = DATA / "input"            # immutable inputs: contigs (FASTA), contig-abundance,
                                      # metadata, vConTACT2 overviews, ground-truth taxa_lineage
VOTUS_DIR = DATA / "votus"            # per-method vOTU assignments + hierarchies + trees
                                      # (VirNest, VirNest-MG, vConTACT2, vConTACT3)
DOWNSTREAM_DIR = DATA / "downstream"  # generated analysis tables: prediction (SLC/trac),
                                      # differential abundance, simulation ARI/AMI

# --- Committed outputs -------------------------------------------------------
RESULTS = ROOT / "results"
FIGURES_DIR = RESULTS / "figures"     # publication figures (committed)

# --- Code --------------------------------------------------------------------
SRC = ROOT / "src"
