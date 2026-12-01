#!/bin/sh
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
# Prints the GVF tables of the R package (inst/presets/gvf.tsv and
# inst/presets/gvfrho.tsv, made by dev/ncvgvf.R) as the C++ arrays that
# cli/gvf.inc holds (ncvgvf() of cli/jpnl.inc):
#   sh cli/gvf.sh > cli/gvf.inc
# CI checks that gvf.inc is up to date (pkg.yml).
set -eu
here=$(cd "$(dirname "$0")" && pwd)
p=${1:-$here/../inst/presets/gvf.tsv}
r=${2:-$here/../inst/presets/gvfrho.tsv}
echo "// made by cli/gvf.sh from inst/presets/gvf.tsv and gvfrho.tsv"
echo "static const Gvfp gvfpar[] = {"
LC_ALL=C awk -F "\t" 'NR > 1 { sub(/\r$/, ""); printf "    {%s, \"%s\", %s, %s, %s},\n", $1, $2, $3, $4, $5 }' "$p"
echo "};"
LC_ALL=C awk -F "\t" 'NR == 1 {
  sub(/\r$/, "")
  printf "static const std::size_t gvfnp = %d;\n", NF - 1
  printf "static const char *const gvfpr[] = {"
  for (i = 2; i <= NF; i++) printf "%s\"%s\"", (i > 2 ? ", " : ""), $i
  print "};"
  print "static const Gvfr gvfrho[] = {"
}
NR > 1 {
  sub(/\r$/, "")
  printf "    {\"%s\", {", $1
  for (i = 2; i <= NF; i++) printf "%s%s", (i > 2 ? ", " : ""), $i
  print "}},"
}
END { print "};" }' "$r"
