// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// One translation unit of the R package's build (src/Makevars): the kernels
// below, compiled together so that the headers are read once for the
// group and not once per file. Made by dev/unity.py; a new source file
// is added to a group there. The header below marks the file as part of
// the R build for the other builds, which take each source by itself.
#include <R_ext/Visibility.h>

#include "t_geou.cpp"
#include "t_gmx.cpp"
#include "t_gol.cpp"
#include "t_hsa.cpp"
#include "t_hwk.cpp"
#include "t_hyq.cpp"
#include "t_ibn.cpp"
#include "t_igh.cpp"
#include "t_jdg.cpp"
#include "t_kmr.cpp"
#include "t_krg.cpp"
#include "t_lab.cpp"
#include "t_lcr.cpp"
#include "t_learn.cpp"
#include "t_lnk.cpp"
#include "t_lnr.cpp"
