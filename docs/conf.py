# Sphinx configuration for the VirNest analysis narrative site.
# Build:  pip install -r docs/requirements.txt && sphinx-build -b html docs docs/_build/html
# (or:    make docs)

project = "VirNest analysis"
author = "VirNest authors"
copyright = "2026, VirNest authors"

extensions = ["myst_parser"]

# MyST: dollar math (methods-math.md uses $...$/$$...$$), plus a few niceties.
myst_enable_extensions = ["dollarmath", "amsmath", "colon_fence", "deflist", "linkify"]
myst_heading_anchors = 3          # auto-anchor h1..h3 so cross-doc #links resolve

source_suffix = {".md": "markdown", ".rst": "restructuredtext"}
master_doc = "index"

# Files under docs/ that are not part of the site tree.
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]

html_theme = "furo"
html_title = "VirNest analysis"
html_static_path = []
