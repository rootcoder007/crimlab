# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
# The manual of the Python package crimlab. Build (dev/pydoc.sh):
#   sphinx-build -W --keep-going -b html py/docs py/docs/_build/html
# with crimlab installed (its compiled module is needed to import it).
# gen.py writes _gen/ first: the family pages from the reference index
# of _pkgdown.yml (so the R and Python manuals list the same groups),
# the notation, changelog, proofs and cross-language pages.
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
import gen  # noqa: E402

import crimlab  # noqa: E402

gen.main()

project = "crimlab"
author = "Vansh Singh Ruhela"
copyright = "2026, Vansh Singh Ruhela"
release = crimlab.__version__
version = release

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.napoleon",
    "sphinx.ext.mathjax",
    "sphinx.ext.intersphinx",
    "sphinx.ext.viewcode",
    "sphinx.ext.doctest",
    "sphinxcontrib.bibtex",
    "sphinx_copybutton",
    "myst_parser",
]
source_suffix = {".rst": "restructuredtext", ".md": "markdown"}
exclude_patterns = ["_build"]
templates_path = ["_templates"]
nitpicky = True
autosummary_generate = True
autodoc_typehints = "none"
autodoc_default_options = {"members": False}
# the docstrings are NumPy style; their Returns sections are prose (the R
# help page's value), so napoleon shows them as text, not as a type
napoleon_google_docstring = False
napoleon_numpy_docstring = True
napoleon_custom_sections = ["Returns"]
napoleon_use_param = False
intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
    "numpy": ("https://numpy.org/doc/stable", None),
}
bibtex_bibfiles = ["refs.bib"]
bibtex_default_style = "plain"
doctest_global_setup = "import crimlab\nfrom crimlab import *"
# as the package's own doctest run (py/pyproject.toml)
import doctest  # noqa: E402

doctest_default_flags = (doctest.ELLIPSIS | doctest.IGNORE_EXCEPTION_DETAIL
                         | doctest.DONT_ACCEPT_TRUE_FOR_1 | doctest.NORMALIZE_WHITESPACE)
myst_enable_extensions = ["dollarmath"]
linkcheck_timeout = 20
linkcheck_workers = 2
linkcheck_retries = 2
linkcheck_rate_limit_timeout = 60.0

html_theme = "furo"
html_title = f"crimlab {release}"
html_logo = "../../man/figures/logo.svg"
html_favicon = "../../pkgdown/favicon/favicon.ico"
# the colours of crimlab.dev
html_theme_options = {
    "light_css_variables": {"color-brand-primary": "#b8432a",
                            "color-brand-content": "#b8432a"},
    "dark_css_variables": {"color-brand-primary": "#f0795c",
                           "color-brand-content": "#f0795c"},
}
latex_documents = [("index", "crimlab.tex", "crimlab for Python", author, "manual")]
latex_elements = {"preamble": r"\usepackage{amsmath,amssymb}"}
