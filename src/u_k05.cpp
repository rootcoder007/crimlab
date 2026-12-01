// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// One translation unit of the R package's build (src/Makevars): the kernels
// below, compiled together so that the headers are read once for the
// group and not once per file. Made by dev/unity.py; a new source file
// is added to a group there. The header below marks the file as part of
// the R build for the other builds, which take each source by itself.
#include <R_ext/Visibility.h>

#include "mnd.cpp"
#include "mtr.cpp"
#include "mvt.cpp"
#include "net.cpp"
#include "nnd.cpp"
#include "oax.cpp"
#include "ovr.cpp"
#include "ped.cpp"
#include "plf.cpp"
#include "plp.cpp"
#include "plr.cpp"
#include "ppx.cpp"
#include "prh.cpp"
#include "prim.cpp"
#include "psc.cpp"
#include "pub.cpp"
#include "pwa.cpp"
#include "pwr.cpp"
#include "pwrd.cpp"
#include "pwrmac.cpp"
#include "pwrwin.cpp"
#include "pws.cpp"
