# Results (as reproduced)

All numbers below are those of the manuscript and are reproduced by this repository
(`make prediction`, `make simulation`, `make paper`).

## Taxonomic recovery (CAMISIM benchmark; Table 1)

VirNest-MG had the highest agreement with the known genera and families: AMI 0.695 (genus, V-R 0)
and 0.784 (family, V-R 3), 0.246 and 0.173 above vConTACT3. vConTACT2 and vConTACT3 produced nearly
homogeneous but incomplete groups (Additional file 1: Table S2). VirNest-MG was the least affected by
contig length (Fig. 4).

```{note}
The VirNest + Jaccard values (Table 1, Tables S2–S4, Figs. 4, S7, S8) come from a corrected run:
VirNest 0.1.0 merged protein clusters of different components in that mode (fixed in the VirNest
package). VirNest + UniFrac and VirNest-MG were not affected. See `SCIENTIFIC_PROVENANCE.md`.
```

## Disease prediction (Fig. 5; mean out-of-sample AUC over 50 splits)

| | VirNest-MG | VirNest | vConTACT3 | vConTACT2 |
|---|---|---|---|---|
| IBD, trac | **0.755** | 0.722 | 0.656 | – |
| IBD, SLC | 0.750 | 0.707 | 0.632 | 0.649 |
| CRC, trac | **0.683** | 0.490 | 0.663 | – |
| CRC, SLC | 0.567 | 0.526 | 0.617 | 0.502 |

Aggregating along the hierarchy with trac improved on SLC for VirNest in IBD and for VirNest-MG in
CRC. vConTACT2 has no hierarchy, so only SLC applies.

## Differential abundance (Fig. 6, Fig. S14)

In IBD, LinDA identified 18 vOTUs with VirNest-MG (3 with VirNest and vConTACT2, none with
vConTACT3); LinDA and DESeq2 agreed on 10 VirNest-MG vOTUs, at most two for the other definitions.
In CRC only DESeq2 identified differentially abundant vOTUs (1, 3, 9 and 10 for VirNest, VirNest-MG,
vConTACT2 and vConTACT3).

## Reproducibility

- Figures and statistics: reproduced exactly from the archived vOTUs (all 21 figures; all 45
  prediction result files and both AUC tables).
- vOTUs: the archived IBD VirNest hierarchy was regenerated exactly on Linux from the archived
  distance matrix (`SCIENTIFIC_PROVENANCE.md`); VirNest 0.1.0 depends on Python's hash seed and on the
  platform, which the released package version addresses.
