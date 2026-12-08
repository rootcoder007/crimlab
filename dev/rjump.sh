#!/bin/sh
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)
# No R call that long-jumps from a C++ frame of src/: an R error, warning
# or interrupt check there skips the destructors of every C++ object alive
# (a leak, and undefined behaviour for the standard containers). The
# binding throws clab::Err (clab::fail(), clab::err()), keeps warnings with
# clab::warn() and polls interrupts with rintr(); the entry points of
# glue.cpp raise them once the C++ frames are gone. Only rchk.cpp (raise()
# and flush(), called there), glue.cpp (the entry points, and
# R_CheckUserInterrupt() under R_ToplevelExec()) and bcbk.cpp (guard(),
# after the kernel has returned) may call them.
#   sh dev/rjump.sh
cd "$(dirname "$0")/../src" || exit 2
hits=$(grep -nE '(^|[^_A-Za-z0-9.:])(Rf_error|Rf_errorcall|Rf_warning|Rf_warningcall|error|warning|R_CheckUserInterrupt)[[:space:]]*\(' -- *.cpp *.h |
  grep -vE '^(rchk\.cpp|glue\.cpp|bcbk\.cpp):' | grep -vE '^[^:]+:[0-9]+:[[:space:]]*(//|/?\*)')
if [ -n "$hits" ]; then
  printf '%s\n' "$hits"
  echo "rjump.sh: an R error or warning from C++ code; throw clab::Err or keep it with clab::warn()" >&2
  exit 1
fi
echo "rjump.sh: no R long jump outside the entry points"
