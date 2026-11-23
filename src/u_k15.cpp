// SPDX-License-Identifier: GPL-3.0-or-later
//
// One translation unit of the R package's build (src/Makevars): the kernels
// below, compiled together so that the headers are read once for the
// group and not once per file. Made by dev/unity.py; a new source file
// is added to a group there. The header below marks the file as part of
// the R build for the other builds, which take each source by itself.
#include <R_ext/Visibility.h>

#include "t_ped.cpp"
#include "t_ppx.cpp"
#include "t_rf.cpp"
#include "cem.cpp"
#include "dfit.cpp"
#include "dscd.cpp"
#include "igm.cpp"
