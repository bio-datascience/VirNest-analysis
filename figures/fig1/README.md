# Figure 1: pipeline schematic (BioRender)

Created in BioRender. Pugno, D. (2027) https://BioRender.com/j4bznhc
(BioRender Academic Publication License, agreement QY2AIMFBI7, BMC Bioinformatics, open access CC BY 4.0).

- `biorender_export.pdf`: the figure as exported from BioRender (vector PDF).
- `enlarge_fig1_text.py`: makes the manuscript version from the export. Only the text labels change:
  about 25% larger (panel letters 30%), set in Arial; formula labels are enlarged with their text;
  "Unifrac" -> "UniFrac"; "<=" -> "<" in the edge legend (contigs are linked at distance < t, as in
  Equation 1 and the package); tiny edge specks inside two formula images are removed.
- `Pipeline_virnest_fig1.pdf`: the result, placed 6.3 in wide in the manuscript.

Rebuild (PyMuPDF, numpy, scipy, Pillow; any Arial TrueType file):

    python figures/fig1/enlarge_fig1_text.py figures/fig1/biorender_export.pdf \
        figures/fig1/Pipeline_virnest_fig1.pdf /System/Library/Fonts/Supplemental/Arial.ttf
