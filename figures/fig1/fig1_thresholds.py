"""Name the thresholds and the protein set in Fig. 1 as in the manuscript.

Edge legend of panel h: "D_U,ij < t" -> "< t_v" (VirNest), the two component edges
"D_U^(k),ij < t" -> "< t_mg" (VirNest-MG). Panel b: "(P_t)" -> "(P)".
Every other mark of the figure is copied unchanged (vectors, images and text): the legend
entries are copied from the input page without their "t" and shifted only as much as the
longer symbol needs, and the new symbols are typeset as vector math (Computer Modern, as
the other formulas of the figure) on the baseline of the glyph they replace.

Usage: python fig1_thresholds.py IN.pdf OUT.pdf ARIAL.ttf
"""
import io
import sys

import fitz
import matplotlib

matplotlib.use("pdf")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.font_manager import FontProperties  # noqa: E402
from matplotlib.mathtext import MathTextParser  # noqa: E402

SRC, OUT, ARIAL = sys.argv[1:4]
matplotlib.rcParams["mathtext.fontset"] = "cm"
PARSER = MathTextParser("path")

LEGEND_ROW = fitz.Rect(125, 1003, 345, 1030)   # the three edge entries; "Edges" above ends at y = 1001.6
GROUPS = [  # (clip of the entry without its "t", x where the "t" started, baseline, new symbol)
    (fitz.Rect(130, 1003, 186.6, 1029), 188.6, 1019.74, r"$t_v$"),
    (fitz.Rect(200, 1003, 260.7, 1029), 262.8, 1019.83, r"$t_{mg}$"),
    (fitz.Rect(272, 1003, 333.0, 1029), 335.0, 1019.22, r"$t_{mg}$"),
]
OLD_T_WIDTH = 3.2
LEGEND_SIZE = 11.3
PT_IMAGE = fitz.Rect(533.5, 60.5, 549.4, 74.5)     # the "P_t" formula image of panel b
CLOSE_PAREN = fitz.Rect(549.5, 60, 553.8, 74)
PANEL_B = dict(x=534.0, baseline=71.356, size=12.5)


def math_pdf(tex: str, size: float):
    """Vector PDF of a math string; returns (pdf bytes, width, height, depth) in points."""
    width, height, depth, _, _ = PARSER.parse(tex, dpi=72, prop=FontProperties(size=size))
    fig = plt.figure(figsize=(width / 72, height / 72))
    fig.text(0, depth / height, tex, fontsize=size, va="baseline", ha="left")
    buf = io.BytesIO()
    fig.savefig(buf, format="pdf", transparent=True)
    plt.close(fig)
    return buf.getvalue(), width, height, depth


def place_math(page, tex: str, size: float, x: float, baseline: float) -> float:
    data, width, height, depth = math_pdf(tex, size)
    sym = fitz.open("pdf", data)
    page.show_pdf_page(fitz.Rect(x, baseline - (height - depth), x + width, baseline + depth), sym, 0)
    return width


def main() -> None:
    src = fitz.open(SRC)
    doc = fitz.open(SRC)
    page = doc[0]

    # Remove the legend row and the panel-b label, then rebuild them.
    for rect in (LEGEND_ROW, PT_IMAGE, CLOSE_PAREN):
        page.add_redact_annot(rect, fill=(1, 1, 1))
    page.apply_redactions(images=fitz.PDF_REDACT_IMAGE_REMOVE,
                          graphics=fitz.PDF_REDACT_LINE_ART_REMOVE_IF_TOUCHED)

    widths = [math_pdf(tex, LEGEND_SIZE)[1] for *_, tex in GROUPS]
    extra = [w - OLD_T_WIDTH for w in widths]
    offset = -sum(extra) / 2             # keep the row centred under "Edges"
    for (clip, t_x, baseline, tex), grow in zip(GROUPS, extra):
        page.show_pdf_page(clip + (offset, 0, offset, 0), src, 0, clip=clip)
        place_math(page, tex, LEGEND_SIZE, t_x + offset, baseline)
        offset += grow

    w = place_math(page, r"$P$", PANEL_B["size"], PANEL_B["x"], PANEL_B["baseline"])
    page.insert_text((PANEL_B["x"] + w + 0.6, PANEL_B["baseline"]), ")", fontsize=PANEL_B["size"],
                     fontname="ArialFig1", fontfile=ARIAL)

    doc.save(OUT, garbage=3, deflate=True)


if __name__ == "__main__":
    main()
