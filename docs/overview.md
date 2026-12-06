# What the study does

## From contigs to a hierarchy of vOTUs

1. **Proteins and protein network.** Proteins of the contigs are compared all-vs-all; hits with
   E-value ≤ 1e-5 and bit score ≥ 50 form a protein similarity network. For the manuscript, VirNest
   was run on vConTACT2's own protein network so that all methods share the same input.
2. **Protein clusters and protein hierarchy.** Components with at least 60 proteins are clustered
   with a degree-corrected nested stochastic block model (nSBM), giving protein clusters (ProCs) and
   a hierarchy of them.
3. **Contig distances.** Each contig is described by the ProCs it contains. **VirNest** joins the
   component hierarchies into one protein tree and computes unweighted UniFrac distances between
   contigs (or Jaccard on ProC presence/absence). **VirNest-MG** keeps one presence/absence matrix and
   one distance matrix per protein component.
4. **Gene-sharing network and vOTUs.** Contigs closer than a threshold t are connected (t = 0.8 for
   VirNest; t = 0.1 for VirNest-MG, where the edges of all components form a multigraph). An nSBM on
   this network gives the vOTU hierarchy: V-R 0 (finest, the vOTUs) and coarser levels V-R 1, 2, ….
5. **Abundance.** Contig abundances are summed per vOTU.

The equations are in {doc}`methods-math`.

## The analyses

| Analysis | Data | Question |
|---|---|---|
| Benchmark | CAMISIM, 4,769 contigs from 602 genomes with known genus and family | Do the vOTUs and the hierarchy recover the known genera and families? (ARI, AMI; Table 1, Fig. 4) |
| Complete genomes | complete viral genomes | What do protein clusters and hierarchies look like? (Figs. 2, 3) |
| IBD cohort | 113 samples (Norman et al. 2015) | Disease prediction and differential abundance (Figs. 5, 6) |
| CRC cohort | 57 samples (Hannigan et al. 2018) | Same, second cohort (Fig. 5, Fig. S14) |

## Why the hierarchy matters

- **trac** selects whole clades of the vOTU hierarchy, sparse log-contrast (SLC) individual vOTUs;
  both are evaluated on the same 50 train/test splits.
- Aggregating at coarser V-R levels changes predictive performance (Fig. S13).

See {doc}`results` for the main numbers and {doc}`PROJECT_MAP` for figure → script → data.
