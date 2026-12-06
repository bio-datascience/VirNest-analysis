# VirNest analysis

Reproducible analysis behind the manuscript *Learning nested protein and virus representations
from viral metagenomic data with VirNest* (BMC Bioinformatics, submitted).

**VirNest** and **VirNest-MG** infer viral operational taxonomic units (vOTUs) and their hierarchy
from viral contigs, by fitting nested stochastic block models to a protein similarity network and to
a gene-sharing network of contigs. This repository compares them with **vConTACT2** and **vConTACT3**
on a simulated benchmark with known taxonomy and on two human gut virome cohorts (IBD and colorectal
cancer), and builds every table and figure of the manuscript and its Additional file 1.

The VirNest software itself is a separate package,
[bio-datascience/VirNest](https://github.com/bio-datascience/VirNest)
([documentation](https://bio-datascience.github.io/VirNest)). The manuscript's results were
produced with **VirNest 0.1.0**, included here as a wheel (`camisim/package/`).

```{toctree}
:maxdepth: 2
:caption: Contents

overview
methods-math
results
PROJECT_MAP
REPRODUCE
REPO-REFERENCE
```

## At a glance

- **Methods compared:** VirNest, VirNest-MG (multigraph), vConTACT2 and vConTACT3.
- **Analyses:** taxonomic recovery on 4,769 simulated contigs (CAMISIM), protein-cluster and
  hierarchy structure on complete genomes, disease prediction (sparse log-contrast and trac, 50
  train/test splits) and differential abundance (LinDA, DESeq2, Wilcoxon-CLR) in IBD and CRC.
- **Reproduction:** `make paper` draws every manuscript figure from the result files; the full
  prediction rerun reproduces all 45 result files exactly. See {doc}`REPRODUCE` and
  `SCIENTIFIC_PROVENANCE.md` for what is reproduced from which inputs.
