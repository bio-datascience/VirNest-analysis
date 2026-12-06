#!/usr/bin/env python3
"""Copy every pipeline figure to the manuscript under the name the manuscript uses.

    python3 src/export_paper_figures.py --check          report drift, change nothing
    python3 src/export_paper_figures.py --to <paper_dir> copy into <paper_dir>/img/

WHY THIS EXISTS. Five of the manuscript's figures are renamed on their way out of
this repository. That mapping lived nowhere: it was a manual copy, so img/ could
drift from the pipeline with nothing to notice. It had drifted -- four manuscript
figures were a day older than the scripts that produce them, because regenerating
the simulation outputs rewrote the repository copies and nothing propagated them.

    Protein_contigs_overview.pdf           <- procs_heatmap_with_hierarchy.pdf
    distance_panel_fullgenome.pdf          <- three_distances_panel.pdf
    hierarchies_comparison.pdf             <- hierarchies_comparison_sankey_full.pdf
    length_distribution_IBD_vs_CAMISIM.pdf <- contig_length_distribution.pdf

NOTE ON multi_scale. The manuscript used to include multi_scale.PNG while the
pipeline emits multi_scale.PDF. Converting would put a platform-specific tool
(sips, pdftoppm, ImageMagick -- whichever the machine happens to have) inside the
reproduction path for one figure. The manuscript includes the PDF instead, so no
conversion happens anywhere.

FIGURE 1 IS NOT PRODUCED HERE. Pipeline_virnest_fig1.pdf is a drawn
schematic with no generating script. It is listed below as SCHEMATIC so --check
accounts for all 21 figures instead of silently ignoring one.
"""

from __future__ import annotations

import argparse
import hashlib
import os
import re
import shutil
import sys
import zlib
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
FIGURES = REPO / "results" / "figures"

SCHEMATIC = "SCHEMATIC"

# manuscript filename -> path under results/figures/, or SCHEMATIC if hand-drawn.
MANIFEST = {
    # drawn by `make paper` (src/paper/) under the manuscript's own names
    **{n: f"paper/{n}" for n in (
        "Protein_contigs_overview.pdf", "Protein_contigs_overview_supp.pdf",
        "hierarchies_comparison.pdf", "Length_sweep_lengths_AMI.pdf", "Length_sweep_levels_AMI.pdf",
        "Length_sweep_ARI.pdf", "Aggregation_profile.pdf", "family_scale_levels.pdf",
        "prediction_ibd_crc_combined.pdf", "clade_clr_boxplots.pdf", "abundance_vcontact2_supp.pdf",
        "UC_CD_ROC.pdf", "multi_scale.pdf", "DA_panel_ibd.pdf", "DA_panel_crc.pdf",
        "runtime_noref_scatter.pdf")},
    # drawn by `make figures-sim`
    "threshold_network_diagnostics.pdf": "simulation/threshold_network_diagnostics.pdf",
    "robustness_parameter.pdf": "simulation/robustness_parameter.pdf",
    "distance_panel_fullgenome.pdf": "simulation/three_distances_panel.pdf",
    "length_distribution_IBD_vs_CAMISIM.pdf": "contig_length_distribution.pdf",
    "Pipeline_virnest_fig1.pdf": SCHEMATIC,  # BioRender; built in figures/fig1/
}

# The manuscript lives outside this repo. Point at it with --to or VIRNEST_PAPER_DIR.
DEFAULT_PAPER = Path(os.environ["VIRNEST_PAPER_DIR"]) if os.environ.get("VIRNEST_PAPER_DIR") else None


# A PDF records when it was written, so two runs of the same script over the same
# data produce files that differ in exactly those bytes and nowhere else. Hashing
# raw bytes therefore reports drift after every `make figures`, which makes
# --check useless: the first run of this script called six figures stale when the
# drawings were byte-identical and only /CreationDate had moved on by a day.
#
# Normalising strips the timestamps -- from the raw bytes and, because some
# writers leave the info dictionary uncompressed inside a stream, from the
# decompressed stream content as well -- then hashes what is left. What remains
# is the drawing, so "stale" comes to mean the picture changed.
_PDF_DATE = re.compile(rb'/(?:CreationDate|ModDate)\s*\([^)]*\)')
_PDF_ID = re.compile(rb'/ID\s*\[[^\]]*\]')
_ANY_DATE = re.compile(rb'\(D:\d{4,14}[^)]*\)')


def _normalise(raw: bytes) -> bytes:
    """The drawing, with every timestamp removed.

    Only the DECOMPRESSED stream content is hashed. Keeping the raw bytes as well
    defeats the purpose: the info dictionary is itself Flate-compressed, so two
    runs differ in the compressed bytes even after the decompressed copy has been
    stripped -- which is exactly what left three figures reading "stale" when
    their drawings were identical.
    """
    body = []
    for match in re.finditer(rb'stream\r?\n(.*?)endstream', raw, re.S):
        # A cross-reference stream is a table of byte offsets: when a compressed
        # timestamp changes length, every later offset moves, though nothing
        # drawn has changed. It describes the file layout, not the picture.
        header = raw[max(0, match.start() - 300):match.start()]
        if b'/XRef' in header[header.rfind(b'obj'):]:
            continue
        chunk = match.group(1)
        try:
            body.append(zlib.decompress(chunk))
        except zlib.error:
            body.append(chunk)
    blob = b''.join(body) if body else raw
    for pattern in (_PDF_DATE, _PDF_ID, _ANY_DATE):
        blob = pattern.sub(b'', blob)
    return blob


def digest(path: Path):
    try:
        raw = path.read_bytes()
    except OSError:
        return None
    if path.suffix.lower() == '.pdf':
        return hashlib.md5(_normalise(raw)).hexdigest()
    return hashlib.md5(raw).hexdigest()


def classify(name, source, img):
    """One of: schematic, missing-source, absent, stale, current."""
    dest = img / name
    if source == SCHEMATIC:
        return ("schematic" if dest.is_file() else "absent"), None
    src = FIGURES / source
    if not src.is_file():
        return "missing-source", src
    if not dest.is_file():
        return "absent", src
    return ("current" if digest(src) == digest(dest) else "stale"), src


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--to", type=Path, default=DEFAULT_PAPER,
                    help="manuscript directory holding img/ (default: $VIRNEST_PAPER_DIR)")
    ap.add_argument("--check", action="store_true",
                    help="report status and exit non-zero on drift, copying nothing")
    args = ap.parse_args()
    if args.to is None:
        sys.exit("give the manuscript directory with --to or set VIRNEST_PAPER_DIR")

    img = args.to / "img"
    if not img.is_dir():
        sys.exit(f"no img/ directory under {args.to}")

    print(f"repo   {FIGURES}")
    print(f"paper  {img}\n")

    counts = {}
    copied = 0
    for name, source in MANIFEST.items():
        status, src = classify(name, source, img)
        counts[status] = counts.get(status, 0) + 1
        note = ""
        if status in ("stale", "absent") and src is not None and not args.check:
            shutil.copy2(src, img / name)
            copied += 1
            note = " -> copied"
        renamed = src is not None and src.name != name
        print(f"  {status:<14} {name:<40}"
              f"{'  (from ' + src.name + ')' if renamed else ''}{note}")

    print()
    print("  " + ", ".join(f"{v} {k}" for k, v in sorted(counts.items())))
    drift = counts.get("stale", 0) + counts.get("absent", 0) + counts.get("missing-source", 0)
    if args.check:
        if drift:
            print(f"\n{drift} figure(s) out of date. Run without --check to refresh.")
            return 1
        print("\nevery manuscript figure matches the pipeline output.")
        return 0
    print(f"\ncopied {copied} figure(s).")
    if counts.get("missing-source"):
        print("some sources are missing -- run `make figures` first.")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
