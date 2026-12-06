# Repo root -- the SINGLE source of truth for every path. Resolves from
# $VIRNEST_ROOT; when unset, falls back to the current working directory
# (Rscript is launched from the repo root by the Makefile), never a hardcoded
# machine path.  Override with:  export VIRNEST_ROOT=/path/to/repo
ROOT <- Sys.getenv("VIRNEST_ROOT", unset = getwd())

# --- Three data stages (pipeline flow: input -> vOTUs -> downstream) ---------
# input/ and votus/ are committed (see data/README.md); downstream/ is regenerated.
DATA           <- file.path(ROOT, "data")
INPUT_DIR      <- file.path(DATA, "input")       # immutable inputs: contigs, contig-abundance,
                                                 # metadata, vConTACT2 overviews, ground-truth
VOTUS_DIR      <- file.path(DATA, "votus")       # per-method vOTU assignments/hierarchies/trees
DOWNSTREAM_DIR <- file.path(DATA, "downstream")  # generated tables: prediction, DA, ARI/AMI

# --- Committed outputs -------------------------------------------------------
RESULTS        <- file.path(ROOT, "results")
FIGURES_DIR    <- file.path(RESULTS, "figures")  # publication figures (committed)

# --- Code --------------------------------------------------------------------
SRC <- file.path(ROOT, "src")
