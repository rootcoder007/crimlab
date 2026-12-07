// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// .cfsum() of R/cfair.R: per group the count, mean, mean absolute value,
// largest absolute value and share above tol of the differences that are
// not missing. Included from bapx.cpp (after axk.h).
#ifndef CLAB_CFAIRK_H
#define CLAB_CFAIRK_H

#include <R.h>
#include <Rinternals.h>

#include <cmath>
#include <vector>

#include "axk.h"

// x the differences, g the groups (codes from 1, ng of them): the
// (1 + ng) x 5 matrix, the first row over all.
extern "C" SEXP C_clab_r_cfsum(SEXP x, SEXP g, SEXP ng, SEXP tol) {
  const R_xlen_t n = XLENGTH(x);
  const int k = Rf_asInteger(ng);
  const double t = Rf_asReal(tol);
  std::vector<std::vector<double>> v(static_cast<std::size_t>(k) + 1);
  for (R_xlen_t i = 0; i < n; ++i) {
    const double e = REAL(x)[i];
    if (std::isnan(e)) continue;
    v[0].push_back(e);
    if (INTEGER(g)[i] != NA_INTEGER) v[static_cast<std::size_t>(INTEGER(g)[i])].push_back(e);
  }
  SEXP r = PROTECT(Rf_allocMatrix(REALSXP, k + 1, 5));
  double *m = REAL(r);
  for (int q = 0; q <= k; ++q) {
    const std::vector<double> &a = v[static_cast<std::size_t>(q)];
    for (int j = 1; j < 5; ++j) m[q + j * (k + 1)] = NA_REAL;
    m[q] = static_cast<double>(a.size());
    if (a.empty()) continue;
    std::vector<double> b(a.size());
    double mx = R_NegInf;
    long double s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
      b[i] = std::fabs(a[i]);
      if (b[i] > mx) mx = b[i];
      s += b[i] > t ? 1 : 0;
    }
    m[q + 1 * (k + 1)] = axk::lmean(a);
    m[q + 2 * (k + 1)] = axk::lmean(b);
    m[q + 3 * (k + 1)] = mx;
    m[q + 4 * (k + 1)] = static_cast<double>(s / static_cast<long double>(a.size()));
  }
  UNPROTECT(1);
  return r;
}

#endif
