#!/bin/sh
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
# The manual of the Python package (py/docs), with crimlab importable
# (installed, or PYTHONPATH naming a built copy) and the docs extra
# (pip install "./py[docs]"). Warnings are errors.
#   sh dev/pydoc.sh [html|doctest|linkcheck|latexpdf] ...   (default html)
# Output: py/docs/_build/<builder>; the HTML is py/docs/_build/html.
set -eu
cd "$(dirname "$0")/../py/docs"
py=${PYTHON:-python3}
[ $# -gt 0 ] || set -- html
for b in "$@"; do
  case $b in
  latexpdf)
    $py -m sphinx -W --keep-going -b latex . _build/latex
    cd _build/latex
    # pdflatex three times and makeindex: no latexmk needed
    for i in 1 2; do pdflatex -interaction=nonstopmode -halt-on-error crimlab.tex >/dev/null; done
    makeindex -s python.ist crimlab.idx >/dev/null 2>&1 || true
    pdflatex -interaction=nonstopmode -halt-on-error crimlab.tex >/dev/null
    echo "pydoc.sh: $(pwd)/crimlab.pdf"
    cd ../.. ;;
  *) $py -m sphinx -W --keep-going -b "$b" . "_build/$b" ;;
  esac
done
