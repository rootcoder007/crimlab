#!/bin/sh
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
# Copies the kernels (every .cpp and .h of ../../src that does not include
# R's headers, the rule py/setup.py follows) and cli/jrun.cpp with its
# headers into csrc/, writes one k_<file>.cpp per source that includes
# it, and writes fns.go, one Go function per entry of the table in
# jrun.cpp, documented by its entry of cli/fdoc.txt (dev/rdoc.R). cgo
# compiles only the files in the package's own folder, and a module
# fetched with `go get` holds only bindings/go, so the copy is committed;
# pkg.yml fails when it is out of date. Rerun after any change to the
# kernels, to cli/jrun.cpp or to cli/fdoc.txt.
set -eu
here=$(cd "$(dirname "$0")/.." && pwd)
top=$(cd "$here/../.." && pwd)
rm -rf "$here/csrc"
rm -f "$here"/k_*.cpp
mkdir -p "$here/csrc/src" "$here/csrc/cli"
grep -L -E '#[[:space:]]*include[[:space:]]*[<"](R\.h|Rinternals\.h|Rmath\.h|R_ext/|rchk\.h)' \
  "$top"/src/*.cpp "$top"/src/*.h | while read -r f; do cp "$f" "$here/csrc/src/"; done
cp "$top/cli/jrun.cpp" "$top/cli/jrun.h" "$top/cli/jweb.h" "$top"/cli/*.inc "$here/csrc/cli/"
# No contraction of a * b + c into a fused multiply-add, as every other
# build has with -ffp-contract=off (the R package's Makevars, CMake,
# cli/Makefile, setup.py, npm, build.rs): cgo refuses that flag in a #cgo
# line, so each wrapper turns contraction off for its file, before any
# header: GCC (Linux, MinGW) by its optimize pragma, clang (macOS, the
# arm64 Macs where the table cases differed) by the standard pragma.
fpc='#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif'
for f in "$here"/csrc/src/*.cpp "$here/csrc/cli/jrun.cpp"; do
  d=$(basename "$(dirname "$f")")
  b=$(basename "$f" .cpp)
  {
    printf '// SPDX-License-Identifier: GPL-3.0-or-later\n// Copyright 2026 Vansh Singh Ruhela (rootcoder007)\n// Made by tools/vendor.sh; do not edit.\n'
    printf '%s\n' "$fpc"
    printf '#include "csrc/%s/%s.cpp"\n' "$d" "$b"
  } > "$here/k_$b.cpp"
done
{
  printf '// SPDX-License-Identifier: GPL-3.0-or-later\n// Copyright 2026 Vansh Singh Ruhela (rootcoder007)\n\n'
  printf '// Made by tools/vendor.sh from the table of cli/jrun.cpp; do not edit.\n\n'
  printf 'package crimlab\n'
  awk -F'"' '
    FNR == NR {
      if (substr($0, 1, 3) == "@@ ") { cur = substr($0, 4); next }
      # a line that starts with + - or * and a space is a list item to
      # gofmt, which turns its sign into "-"; close the gap so a formula
      # that wraps before a sign keeps it
      l = $0
      if (match(l, /^[ \t]*[-+*][ \t]/)) l = substr(l, 1, RLENGTH - 1) substr(l, RLENGTH + 1)
      if (cur != "") d[cur] = d[cur] (l == "" ? "//" : "// " l) "\n"
      next
    }
    /const Ent ents\[\] = \{/ { on = 1; next }
    on && /^};/ { exit }
    on && NF >= 5 {
      n = $2; a = $4; f = toupper(substr(n, 1, 1)) substr(n, 2)
      t = a == "" ? "no arguments" : "arguments: " a
      printf "\n// %s runs %s() of the R package (%s; ? marks an optional one).\n", f, n, t
      if (n in d) printf "//\n%s", d[n]
      printf "func %s(args string) (string, error) { return Jrun(\"%s\", args) }\n", f, n
    }' "$top/cli/fdoc.txt" "$top/cli/jrun.cpp"
} > "$here/fns.go"
# the documentation of fdoc.txt (dev/rdoc.R writes it from the R help
# pages) in the layout gofmt gives doc comments
if command -v gofmt >/dev/null 2>&1; then gofmt -w "$here/fns.go"; fi
cp "$top/COPYING" "$top/NOTICE" "$here/"
echo "vendor.sh: $(find "$here/csrc/src" -type f | wc -l | tr -d ' ') kernel files, $(grep -c '^func' "$here/fns.go") functions"
