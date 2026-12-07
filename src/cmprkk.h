// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// .crone() of R/cmprk.R: the cumulative incidence of each cause in one
// group and its variance, in R's order of operations: rowsum() adding in
// double in the order of the rows, sum(), rowSums(), cumsum() and
// cumprod() in long double, x^3 as pow(). Included from bapx.cpp.
#ifndef CLAB_CMPRKK_H
#define CLAB_CMPRKK_H

#include <R.h>
#include <Rinternals.h>

#include <algorithm>
#include <cmath>
#include <vector>

#include "rchk.h"

// t the times, k the causes (from 1, 0 censored), nc causes, w the
// weights: list(time, nr, dk, F, V).
extern "C" SEXP C_clab_r_crone(SEXP t_, SEXP k_, SEXP nc_, SEXP w_) {
  const R_xlen_t n = XLENGTH(t_);
  const double *t = REAL(t_), *w = REAL(w_);
  const int *k = INTEGER(k_);
  const int nc = Rf_asInteger(nc_);
  std::vector<double> tm(t, t + n);
  std::sort(tm.begin(), tm.end());
  tm.erase(std::unique(tm.begin(), tm.end()), tm.end());
  const std::size_t J = tm.size(), C = static_cast<std::size_t>(nc);
  std::vector<std::size_t> j(static_cast<std::size_t>(n));
  for (R_xlen_t i = 0; i < n; ++i) j[i] = static_cast<std::size_t>(std::lower_bound(tm.begin(), tm.end(), t[i]) - tm.begin());
  std::vector<double> all(J, 0.0);
  long double W = 0.0;
  for (R_xlen_t i = 0; i < n; ++i) {
    all[j[i]] += w[i];
    W += w[i];
  }
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 5));
  double *tv = REAL(SET_VECTOR_ELT(r, 0, Rf_allocVector(REALSXP, static_cast<R_xlen_t>(J))));
  double *nr = REAL(SET_VECTOR_ELT(r, 1, Rf_allocVector(REALSXP, static_cast<R_xlen_t>(J))));
  double *dk = REAL(SET_VECTOR_ELT(r, 2, Rf_allocMatrix(REALSXP, static_cast<int>(J), nc)));
  double *F = REAL(SET_VECTOR_ELT(r, 3, Rf_allocMatrix(REALSXP, static_cast<int>(J), nc)));
  double *V = REAL(SET_VECTOR_ELT(r, 4, Rf_allocMatrix(REALSXP, static_cast<int>(J), nc)));
  std::copy(tm.begin(), tm.end(), tv);
  long double cs = 0.0;
  for (std::size_t m = 0; m < J; ++m) {
    nr[m] = static_cast<double>(W) - static_cast<double>(cs);
    cs += all[m];
  }
  std::fill(dk, dk + J * C, 0.0);
  for (R_xlen_t i = 0; i < n; ++i) {
    if (k[i] >= 1 && k[i] <= nc) dk[j[i] + static_cast<std::size_t>(k[i] - 1) * J] += w[i];
  }
  std::vector<double> dj(J), Sm(J), a(J);
  for (std::size_t m = 0; m < J; ++m) {
    long double s = 0.0;
    for (std::size_t c = 0; c < C; ++c) s += dk[m + c * J];
    dj[m] = static_cast<double>(s);
  }
  long double S = 1.0;
  for (std::size_t m = 0; m < J; ++m) {
    Sm[m] = static_cast<double>(S);
    S *= 1 - dj[m] / nr[m];
    a[m] = nr[m] > dj[m] ? dj[m] / (nr[m] * (nr[m] - dj[m])) : 0;
  }
  for (std::size_t c = 0; c < C; ++c) {
    const double *d = dk + c * J;
    double *f = F + c * J, *v = V + c * J;
    long double cf = 0.0, ca = 0.0, cfa = 0.0, cf2a = 0.0, cb = 0.0, cfb = 0.0, cc = 0.0;
    for (std::size_t m = 0; m < J; ++m) {
      cf += Sm[m] * d[m] / nr[m];
      f[m] = static_cast<double>(cf);
    }
    for (std::size_t m = 0; m < J; ++m) {
      const double b = Sm[m] * d[m] / (nr[m] * nr[m]);
      ca += a[m];
      cfa += f[m] * a[m];
      cf2a += f[m] * f[m] * a[m];
      cb += b;
      cfb += f[m] * b;
      cc += Sm[m] * Sm[m] * d[m] * (nr[m] - d[m]) / std::pow(nr[m], 3.0);
      const double e = f[m] * f[m] * static_cast<double>(ca) - 2 * f[m] * static_cast<double>(cfa) +
                       static_cast<double>(cf2a) - 2 * f[m] * static_cast<double>(cb) + 2 * static_cast<double>(cfb) +
                       static_cast<double>(cc);
      v[m] = std::isnan(e) ? e : std::max(e, 0.0);
    }
  }
  static const char *const nm[] = {"time", "nr", "dk", "F", "V"};
  clab::nlist(r, nm);
  UNPROTECT(1);
  return r;
}

#endif
