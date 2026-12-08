// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// One translation unit of the R package's build (src/Makevars): the R glue
// below, compiled together so that the headers are read once for the
// group and not once per file. Made by dev/unity.py; a new source file
// is added to a group there. The header below marks the file as part of
// the R build for the other builds, which take each source by itself.
#include <R_ext/Visibility.h>

#include "benv.cpp"
#include "bf4.cpp"
#include "bflw.cpp"
#include "bfmt.cpp"
#include "bfp.cpp"
#include "bfpio.cpp"
#include "bfrx.cpp"
#include "bgol.cpp"
#include "bgrpmv.cpp"
#include "bhlm.cpp"
#include "bhsa.cpp"
#include "bibn.cpp"
#include "bind.cpp"
#include "blnk.cpp"
#include "blnr.cpp"
#include "blrn.cpp"
#include "bmap.cpp"
#include "bmat.cpp"
#include "bmlvlgt.cpp"
