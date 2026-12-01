// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// One translation unit of the R package's build (src/Makevars): the kernels
// below, compiled together so that the headers are read once for the
// group and not once per file. Made by dev/unity.py; a new source file
// is added to a group there. The header below marks the file as part of
// the R build for the other builds, which take each source by itself.
#include <R_ext/Visibility.h>

#include "spr.cpp"
#include "spt.cpp"
#include "sreg.cpp"
#include "stg.cpp"
#include "stm.cpp"
#include "svb.cpp"
#include "svg.cpp"
#include "svla.cpp"
#include "svy.cpp"
#include "swt.cpp"
#include "t_aor.cpp"
#include "t_apc.cpp"
#include "t_apol.cpp"
#include "t_apx.cpp"
#include "t_buf.cpp"
