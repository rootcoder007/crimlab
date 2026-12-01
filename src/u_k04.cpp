// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// One translation unit of the R package's build (src/Makevars): the kernels
// below, compiled together so that the headers are read once for the
// group and not once per file. Made by dev/unity.py; a new source file
// is added to a group there. The header below marks the file as part of
// the R build for the other builds, which take each source by itself.
#include <R_ext/Visibility.h>

#include "jtc.cpp"
#include "kmr.cpp"
#include "knx.cpp"
#include "krg.cpp"
#include "kscn.cpp"
#include "kutil.cpp"
#include "lab.cpp"
#include "lcr.cpp"
#include "learn.cpp"
#include "lnk.cpp"
#include "lnr.cpp"
#include "lrnbart.cpp"
#include "lrnbst.cpp"
#include "lrnmlp.cpp"
#include "lrnrf.cpp"
#include "lrnsvm.cpp"
#include "lsa.cpp"
#include "lws.cpp"
#include "map.cpp"
