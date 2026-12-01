// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry of svgpng(): an SVG document drawn as PNG (src/svgr.cpp).
#include <vector>

#include "crimlab.h"
#include "rast.h"
#include "rchk.h"

extern "C" SEXP C_clab_r_svgpng(SEXP svg, SEXP scale, SEXP dpi) {
  clab::who = "svgpng";
  if (TYPEOF(svg) != STRSXP || XLENGTH(svg) != 1) {
    clab::fail("internal: the document must be one string.");
  }
  const SEXP s = STRING_ELT(svg, 0);
  std::vector<unsigned char> png;
  int wh[2] = {0, 0};
  const int r = rast::svgpng(CHAR(s), static_cast<std::size_t>(XLENGTH(s)),
                             Rf_asReal(scale), Rf_asReal(dpi), png, wh);
  if (r == CLAB_EDOM) {
    clab::fail(
        "the document has no <svg> root of positive width and height, or "
        "the image would be larger than 2^25 pixels: lower `scale`.");
  }
  if (r != CLAB_OK) clab::fail("%s", clab_strerror(r));
  SEXP b = PROTECT(Rf_allocVector(RAWSXP, static_cast<R_xlen_t>(png.size())));
  for (std::size_t i = 0; i < png.size(); ++i) RAW(b)[i] = png[i];
  SEXP d = PROTECT(Rf_allocVector(INTSXP, 2));
  INTEGER(d)[0] = wh[0];
  INTEGER(d)[1] = wh[1];
  Rf_setAttrib(b, Rf_install("size"), d);
  UNPROTECT(2);
  return b;
}
