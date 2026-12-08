// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// One translation unit of the R package's build (src/Makevars): the kernels
// below, compiled together so that the headers are read once for the
// group and not once per file. Made by dev/unity.py; a new source file
// is added to a group there. The header below marks the file as part of
// the R build for the other builds, which take each source by itself.
#include <R_ext/Visibility.h>

#include "kmr.cpp"
#include "knnfit.cpp"
#include "knnsm.cpp"
#include "knx.cpp"
#include "kreg.cpp"
#include "krg.cpp"
#include "krrfit.cpp"
#include "kscn.cpp"
#include "kutil.cpp"
#include "lab.cpp"
#include "lank.cpp"
#include "lcr.cpp"
#include "ldafit.cpp"
#include "learn.cpp"
#include "lnk.cpp"
#include "lnr.cpp"
#include "losx.cpp"
#include "lrnbart.cpp"
#include "lrnbst.cpp"
#include "lrnmlp.cpp"
#include "lrnrf.cpp"
