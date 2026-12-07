"""Render the README images (docs/img/) from the manuscript's figure PDFs.

    make readme-figures        # draws the IBD-only Fig. 5, then runs this script

Every README image is a PNG of a figure the paper uses, so the README cannot drift from the
paper. Needs PyMuPDF (pip install pymupdf), as figures/fig1/fig1_thresholds.py.
"""
import sys
from pathlib import Path

import fitz

ROOT = Path(__file__).resolve().parents[1]
WIDTH_PX = 2000
FIGURES = {  # README image -> source PDF
    "docs/img/pipeline.png": "figures/fig1/Pipeline_virnest_fig1.pdf",
    "docs/img/fig4_camisim_benchmark.png": "results/figures/paper/Length_sweep_lengths_AMI.pdf",
    "docs/img/fig5_ibd_prediction.png": "results/figures/readme/fig5_ibd_prediction.pdf",
    "docs/img/fig6_ibd_differential_abundance.png": "results/figures/paper/DA_panel_ibd.pdf",
}


def render(src: Path, out: Path) -> None:
    page = fitz.open(src)[0]
    zoom = WIDTH_PX / page.rect.width
    page.get_pixmap(matrix=fitz.Matrix(zoom, zoom), alpha=False).save(out)


def main() -> None:
    missing = [s for s in FIGURES.values() if not (ROOT / s).exists()]
    if missing:
        sys.exit("missing figure PDFs (run make paper first):\n  " + "\n  ".join(missing))
    for out, src in FIGURES.items():
        render(ROOT / src, ROOT / out)
        print(f"{out}  <-  {src}")


if __name__ == "__main__":
    main()
