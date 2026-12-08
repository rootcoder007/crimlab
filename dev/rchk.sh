#!/bin/sh
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
# rchk (Kalibera's bug finder for R's C API, the check CRAN runs as
# "rchk") over this working tree, in its container (docker or podman):
# fails on an R object left unprotected while R may allocate, the error
# class that corrupts memory. The PROTECT stack balance it also reports is
# not used: in a C++ package it follows paths that end in a throw, and
# reports every function that calls one as unbalanced (src/glue.cpp's
# entry points restore the stack whatever path is taken). The reports are
# left in DIR/packages/libsonly/crimlab/libs/*check.
#   sh dev/rchk.sh DIR
set -eu
top=$(cd "$(dirname "$0")/.." && pwd)
dir=${1:?usage: rchk.sh DIR}
img=docker.io/kalibera/rchk@sha256:e46dbf12a0ede05f6ef678e2fb7a7fd6e9f2cfd5414df3f4dba0a92e1f81a416
run=$(command -v podman || command -v docker)
mkdir -p "$dir/packages"
pk=$dir/packages
rm -rf "$pk/libsonly" "$pk/libs" "$pk/build"
v=$(sed -n 's/^Version: *//p' "$top/DESCRIPTION")
git -C "$top" archive --prefix=crimlab/ -o "$pk/crimlab_$v.tar.gz" HEAD src DESCRIPTION NAMESPACE R
# src/Makevars drops the debug information, which rchk reads for the
# names and lines it reports (make's variables, not the shell's)
# shellcheck disable=SC2016
printf '%s\n' '%.o: %.cpp' '	$(CXX) $(ALL_CPPFLAGS) $(ALL_CXXFLAGS) -c $< -o $@' > "$pk/Makevars.user"
"$run" run --rm --security-opt label=disable -e MAKEFLAGS="${MAKEFLAGS:--j2}" \
  -e R_MAKEVARS_USER=/rchk/packages/Makevars.user -v "$pk:/rchk/packages" "$img" \
  "/rchk/packages/crimlab_$v.tar.gz" > "$dir/rchk.log" 2>&1 || { tail -40 "$dir/rchk.log"; exit 1; }
out=$pk/libsonly/crimlab/libs
test -s "$out/crimlab.so.bcheck" || { tail -40 "$dir/rchk.log"; echo "rchk.sh: no report" >&2; exit 1; }
cat "$out/crimlab.so.fficheck"
bad=$(grep -E '\[UP\] unprotected variable|\[UP\] calling allocating function|\[UP\] protect stack is too deep|fresh pointer' \
  "$out/crimlab.so.bcheck" "$out/crimlab.so.maacheck" || true)
if [ -n "$bad" ]; then
  # each report with the function it is in
  awk '/^Function /{f=$0} /\[UP\] unprotected variable|\[UP\] calling allocating function|\[UP\] protect stack is too deep|fresh pointer/{print f; print}' \
    "$out/crimlab.so.bcheck" "$out/crimlab.so.maacheck"
  echo "rchk.sh: an R object unprotected across an allocation" >&2
  exit 1
fi
grep -h '^Analyzed' "$out/crimlab.so.bcheck" || true
echo "rchk.sh: no unprotected object"
