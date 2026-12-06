# assemble_da_composite.py
#
# Assembles the manuscript DA composite (IBD_DA_panel / CRC_panel_DA) from the
# already-rendered component figures: the LinDA volcano row (a,b,c, from
# plot_da_volcano.R) on top, and the three per-method abundance heatmaps
# (d,e,f, from plot_da_heatmaps.R) below. No montage tools (magick/pdftools)
# are installed, so components are rasterized to PNG (sips, done in the shell
# wrapper) and tiled with matplotlib.
#
# Usage: sips-convert the component PDFs to PNG into a temp dir, then
#   python assemble_da_composite.py <study> <png_dir> <out_pdf>

import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from pathlib import Path

study, png_dir, out_pdf = sys.argv[1], Path(sys.argv[2]), sys.argv[3]

volcano = png_dir / f"volcano_da_{study}.png"
heats = [png_dir / f"heatmap_da_{m}_{study}.png" for m in ("virnest", "virnestmg", "vcontact2")]
heats = [h for h in heats if h.exists()]

fig = plt.figure(figsize=(13, 12))
gs = fig.add_gridspec(2, len(heats), height_ratios=[1.0, 2.2], hspace=0.04, wspace=0.03)

# top row: volcano spanning full width
axv = fig.add_subplot(gs[0, :])
axv.imshow(mpimg.imread(volcano)); axv.axis("off")

# bottom row: the per-method heatmaps
for i, h in enumerate(heats):
    ax = fig.add_subplot(gs[1, i])
    ax.imshow(mpimg.imread(h)); ax.axis("off")

fig.savefig(out_pdf, bbox_inches="tight", dpi=200)
print("saved ->", out_pdf)
