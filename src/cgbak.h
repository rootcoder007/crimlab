// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// cgba() of R/cgba.R: the comparison-group counts of each treated site
// and the weighted log odds ratio, in R's order of operations (long
// double where sum() adds). Included from bapx.cpp.
#ifndef CLAB_CGBAK_H
#define CLAB_CGBAK_H

#include <R.h>
#include <Rinternals.h>

#include <cmath>

#include "rchk.h"

// t, k: list(xb, xa, pb, pa) of the treated and the comparison sites; y
// the four years. list(cb, ca, r, ex, or, lr, s2, w, sw, rr).
extern "C" SEXP C_clab_r_cgba(SEXP t, SEXP k, SEXP y) {
  const R_xlen_t n = XLENGTH(VECTOR_ELT(t, 0)), m = XLENGTH(VECTOR_ELT(k, 0));
  const double *xb = REAL(VECTOR_ELT(t, 0)), *xa = REAL(VECTOR_ELT(t, 1));
  const double *pb = REAL(VECTOR_ELT(t, 2)), *pa = REAL(VECTOR_ELT(t, 3));
  const double *kxb = REAL(VECTOR_ELT(k, 0)), *kxa = REAL(VECTOR_ELT(k, 1));
  const double *kpb = REAL(VECTOR_ELT(k, 2)), *kpa = REAL(VECTOR_ELT(k, 3));
  const double *yr = REAL(y);
  const double fb = yr[0] / yr[2], fa = yr[1] / yr[3];
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 10));
  double *v[8];
  for (int j = 0; j < 8; ++j) v[j] = REAL(SET_VECTOR_ELT(r, j, Rf_allocVector(REALSXP, n)));
  long double sw = 0.0, swr = 0.0;
  for (R_xlen_t i = 0; i < n; ++i) {
    long double sb = 0.0, sa = 0.0;
    for (R_xlen_t j = 0; j < m; ++j) {
      sb += static_cast<long double>(kxb[j]) * (pb[i] / kpb[j]) * fb;
      sa += static_cast<long double>(kxa[j]) * (pa[i] / kpa[j]) * fa;
    }
    const double cb = static_cast<double>(sb), ca = static_cast<double>(sa);
    const double rt = ca / cb, ex = xb[i] * rt;
    v[0][i] = cb;
    v[1][i] = ca;
    v[2][i] = rt;
    v[3][i] = ex;
    for (int j = 4; j < 8; ++j) v[j][i] = NA_REAL;
    if (xb[i] > 0 && xa[i] > 0) {
      v[4][i] = xa[i] / ex;
      v[5][i] = std::log(v[4][i]);
      v[6][i] = 1 / xb[i] + 1 / xa[i] + 1 / cb + 1 / ca;
      v[7][i] = 1 / v[6][i];
      sw += v[7][i];
    }
  }
  for (R_xlen_t i = 0; i < n; ++i) {
    if (xb[i] > 0 && xa[i] > 0) swr += static_cast<long double>(v[7][i]) * v[5][i];
  }
  SET_VECTOR_ELT(r, 8, Rf_ScalarReal(static_cast<double>(sw)));
  SET_VECTOR_ELT(r, 9, Rf_ScalarReal(static_cast<double>(swr) / static_cast<double>(sw)));
  static const char *const nm[] = {"cb", "ca", "r", "ex", "or", "lr", "s2", "w", "sw", "rr"};
  clab::nlist(r, nm);
  UNPROTECT(1);
  return r;
}

#endif
