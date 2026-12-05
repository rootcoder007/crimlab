// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry point of the offline map (src/svgmap.cpp, svgmap.h). R checks the
// specification and writes the file; this hands the two coordinate vectors to
// the kernel that clab_jrun() calls too and returns the document as one string.
#include "bcol.h"
#include "rchk.h"

#include <string>
#include <vector>

#include "svgmap.h"

extern "C" {

SEXP C_clab_r_svgmap(SEXP lon, SEXP lat, SEXP title, SEXP radius) {
  const R_xlen_t n = XLENGTH(lon);
  if (XLENGTH(lat) != n) {
    clab::fail("`lon` and `lat` differ in length: %lld and %lld.",
               static_cast<long long>(n),
               static_cast<long long>(XLENGTH(lat)));
  }
  SEXP a = PROTECT(Rf_coerceVector(lon, REALSXP));
  SEXP b = PROTECT(Rf_coerceVector(lat, REALSXP));
  const std::string t =
      Rf_isNull(title) ? std::string("Crime points")
                       : std::string(Rf_translateCharUTF8(STRING_ELT(title, 0)));
  const double r = Rf_asReal(radius);
  const std::string h =
      svgmap::html(REAL(a), REAL(b), static_cast<std::size_t>(n), t,
                   std::isfinite(r) && r > 0 ? r : 4.0);
  SEXP out = PROTECT(Rf_allocVector(STRSXP, 1));
  SET_STRING_ELT(out, 0, Rf_mkCharCE(h.c_str(), CE_UTF8));
  UNPROTECT(3);
  return out;
}

} // extern "C"
