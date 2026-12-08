// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// One translation unit of the R package's build (src/Makevars): the kernels
// below, compiled together so that the headers are read once for the
// group and not once per file. Made by dev/unity.py; a new source file
// is added to a group there. The header below marks the file as part of
// the R build for the other builds, which take each source by itself.
#include <R_ext/Visibility.h>

#include "rf.cpp"
#include "rfijv.cpp"
#include "rk.cpp"
#include "rnd.cpp"
#include "rpk.cpp"
#include "rpt.cpp"
#include "rpv.cpp"
#include "rsc.cpp"
#include "rsfk.cpp"
#include "rsfor.cpp"
#include "rtm.cpp"
#include "sar.cpp"
#include "scx.cpp"
#include "sdb.cpp"
#include "selftest.cpp"
#include "sens.cpp"
#include "sev.cpp"
#include "sfont.cpp"
#include "sfx.cpp"
#include "sgnl.cpp"
