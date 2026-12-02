# Configuration file for the Sphinx documentation builder.
#
# Build locally with
#     make docs
# or
#     sphinx-build -W --keep-going -b html docs/source docs/_build

import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

# Make the package importable so autodoc can find it without installing it
sys.path.insert(0, str(ROOT))

# Version is taken from pyproject.toml, so it never has to be bumped here
with open(ROOT / "pyproject.toml", "rb") as f:
    release = tomllib.load(f)["project"]["version"]
version = release

project = "FFiTS"
copyright = "2026, Daria Babushkina"
author = "Daria Babushkina"

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",  # Google/NumPy-style docstrings
    "sphinx.ext.viewcode",  # links to highlighted source
    "sphinx.ext.autosummary",  # generates per-module summary tables
    "sphinx.ext.mathjax",  # renders the math in the theory page
    "myst_parser",  # lets Sphinx read Markdown
]

# Auto-generate stub pages for autosummary directives
autosummary_generate = True

# The compiled Fortran extension is not needed (and usually not built) for docs
autodoc_mock_imports = [
    "ffits.forcefield.fortran.fortran_forcefield",
]

# By default autodoc only shows a class's own docstring, not its methods.
# These options make it recurse into members so methods/functions inside
# classes actually show up.
autodoc_default_options = {
    "members": True,  # include methods/attributes, not just the class docstring
    "undoc-members": True,  # include members even if they have no docstring yet
    "show-inheritance": True,  # show base classes
    "inherited-members": True,  # include methods inherited from base classes
}

# Show type hints in the description body rather than cluttering the signature
autodoc_typehints = "description"

# Show default arguments as written in the source (e.g.
# ``CalculationData.from_default()`` or ``anc_optimizer``) instead of the
# repr() of the evaluated object.
autodoc_preserve_defaults = True

# The dataclasses document their fields in an "Attributes:" docstring section
# and autodoc also documents the fields themselves (undoc-members). Rendering
# the docstring section as an :ivar: field list avoids describing every field
# twice ("duplicate object description" warnings, fatal with -W).
napoleon_use_ivar = True

# MyST: $...$ / $$...$$ math, ::: fences for admonitions, and
# GitHub-style heading anchors for in-page links
myst_enable_extensions = [
    "dollarmath",
    "amsmath",
    "colon_fence",
    "deflist",
]
myst_heading_anchors = 3

source_suffix = {
    ".rst": "restructuredtext",
    ".md": "markdown",
}

templates_path = ["_templates"]
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]

html_theme = "sphinx_rtd_theme"
html_static_path = ["_static"]
html_logo = str(ROOT / "logo.png")
html_title = f"FFiTS {release}"
html_theme_options = {
    "navigation_depth": 3,
    "collapse_navigation": False,
}
