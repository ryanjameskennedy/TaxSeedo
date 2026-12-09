"""Sphinx configuration."""

import datetime

from taxseedo import __version__

project = "TaxSeedo"
author = "Ryan James Kennedy"
copyright = f"{datetime.date.today().year}, {author}"  # pylint: disable=redefined-builtin
version = release = __version__

extensions = [
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "sphinxarg.ext",
]

source_suffix = {".md": "markdown"}
root_doc = "index"
exclude_patterns = ["_build"]

myst_enable_extensions = ["colon_fence", "deflist"]
myst_heading_anchors = 3

autodoc_member_order = "bysource"
autodoc_typehints = "description"

html_theme = "sphinx_rtd_theme"
html_title = f"TaxSeedo {release}"
