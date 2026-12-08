// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// One translation unit of the R package's build (src/Makevars): the kernels
// below, compiled together so that the headers are read once for the
// group and not once per file. Made by dev/unity.py; a new source file
// is added to a group there. The header below marks the file as part of
// the R build for the other builds, which take each source by itself.
#include <R_ext/Visibility.h>

#include "env.cpp"
#include "eof.cpp"
#include "erlcyc.cpp"
#include "fair.cpp"
#include "fls.cpp"
#include "flw.cpp"
#include "fp.cpp"
#include "fpdat.cpp"
#include "fpio.cpp"
#include "fsim.cpp"
#include "gamfit.cpp"
#include "gasel.cpp"
#include "gbtk.cpp"
#include "geo.cpp"
#include "geou.cpp"
#include "gfk.cpp"
#include "gla.cpp"
#include "gmx.cpp"
#include "gol.cpp"
