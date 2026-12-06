// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry point of point geometry (src/ptwkt.cpp, ptwkt.h). The R wrapper
// (R/ptwkt.R) checks the arguments and records the crs; this takes the two
// vectors apart, calls the work that clab_jrun() calls too, and hands back a
// character vector. An empty string from the kernel is a missing coordinate,
// which R sees as NA.
#include "bcol.h"
#include "rchk.h"

#include <string>
#include <vector>

#include "ptwkt.h"

extern "C" {

SEXP C_clab_r_ptwkt(SEXP lon, SEXP lat) {
  const R_xlen_t n = XLENGTH(lon);
  if (XLENGTH(lat) != n) {
    clab::fail("`lon` and `lat` differ in length: %lld and %lld.",
               static_cast<long long>(n),
               static_cast<long long>(XLENGTH(lat)));
  }
  SEXP a = PROTECT(Rf_coerceVector(lon, REALSXP));
  SEXP b = PROTECT(Rf_coerceVector(lat, REALSXP));
  const std::vector<std::string> s =
      ptwkt::wkt(REAL(a), REAL(b), static_cast<std::size_t>(n));
  SEXP v = PROTECT(Rf_allocVector(STRSXP, n));
  for (R_xlen_t i = 0; i < n; ++i) {
    const std::string &e = s[static_cast<std::size_t>(i)];
    SET_STRING_ELT(v, i,
                   e.empty() ? NA_STRING : Rf_mkCharCE(e.c_str(), CE_UTF8));
  }
  UNPROTECT(3);
  return v;
}

} // extern "C"
