// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry point of the group means and variances that tapply(x, g,
// mean) and tapply(x, g, var) gave the heterogeneity summaries
// (R/ctrhon.R, R/cateq.R): mean() in long double with its second pass,
// var() as cov.c takes it, NA for a group without rows (tapply()'s fill)
// and var() NA below two rows or with a missing value.
#include <cmath>
#include <vector>

#include "rchk.h"

extern "C" {

// x the values, g their groups (from 1), ng groups: list(n, mean, var).
SEXP C_clab_r_grpmv(SEXP x_, SEXP g_, SEXP ng_) {
  const R_xlen_t len = XLENGTH(x_);
  const double *x = REAL(x_);
  const int *g = INTEGER(g_);
  const std::size_t ng = static_cast<std::size_t>(Rf_asInteger(ng_));
  std::vector<std::vector<double>> v(ng);
  for (R_xlen_t i = 0; i < len; ++i) v[static_cast<std::size_t>(g[i] - 1)].push_back(x[i]);
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
  int *n = INTEGER(SET_VECTOR_ELT(out, 0, Rf_allocVector(INTSXP, static_cast<R_xlen_t>(ng))));
  double *m = REAL(SET_VECTOR_ELT(out, 1, Rf_allocVector(REALSXP, static_cast<R_xlen_t>(ng))));
  double *s2 = REAL(SET_VECTOR_ELT(out, 2, Rf_allocVector(REALSXP, static_cast<R_xlen_t>(ng))));
  for (std::size_t k = 0; k < ng; ++k) {
    const std::vector<double> &a = v[k];
    const long double c = static_cast<long double>(a.size());
    n[k] = static_cast<int>(a.size());
    m[k] = s2[k] = NA_REAL;
    if (a.empty()) continue;
    long double s = 0.0;
    bool nan = false;
    for (double e : a) {
      s += e;
      nan = nan || std::isnan(e);
    }
    s /= c;
    if (std::isfinite(static_cast<double>(s))) {
      long double t = 0.0;
      for (double e : a) t += e - s;
      s += t / c;
    }
    m[k] = static_cast<double>(s);
    if (a.size() < 2 || nan) continue;
    // cov.c: its own mean, the products of the deviations in long double
    const double mu = m[k];
    long double q = 0.0;
    for (double e : a) q += (static_cast<long double>(e) - mu) * (static_cast<long double>(e) - mu);
    s2[k] = static_cast<double>(q / (c - 1));
  }
  static const char *const nm[] = {"n", "mean", "var"};
  clab::nlist(out, nm);
  UNPROTECT(1);
  return out;
}

}  // extern "C"
