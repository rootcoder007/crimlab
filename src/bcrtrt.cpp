// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry point of the rates of crtrt() (R/crtrt.R): per group the
// average rate, the total count over the total exposure (sums in long
// double as sum() makes them, ave() handing each row its group's), and
// each row's critical rate.
#include <cmath>
#include <vector>

#include "rchk.h"

extern "C" {

// n counts, expo exposures, g groups (from 1, ng of them), pp the normal
// quantile: list(ra, rc).
SEXP C_clab_r_crtrt(SEXP n_, SEXP expo_, SEXP g_, SEXP ng_, SEXP pp_) {
  const R_xlen_t len = XLENGTH(n_);
  const double *n = REAL(n_), *e = REAL(expo_), pp = Rf_asReal(pp_);
  const int *g = INTEGER(g_);
  const std::size_t ng = static_cast<std::size_t>(Rf_asInteger(ng_));
  std::vector<long double> sn(ng, 0.0), se(ng, 0.0);
  for (R_xlen_t i = 0; i < len; ++i) {
    sn[static_cast<std::size_t>(g[i] - 1)] += n[i];
    se[static_cast<std::size_t>(g[i] - 1)] += e[i];
  }
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  double *ra = REAL(SET_VECTOR_ELT(out, 0, Rf_allocVector(REALSXP, len)));
  double *rc = REAL(SET_VECTOR_ELT(out, 1, Rf_allocVector(REALSXP, len)));
  for (R_xlen_t i = 0; i < len; ++i) {
    const std::size_t k = static_cast<std::size_t>(g[i] - 1);
    ra[i] = static_cast<double>(sn[k]) / static_cast<double>(se[k]);
    rc[i] = ra[i] + pp * std::sqrt(ra[i] / e[i]) + 1 / (2 * e[i]);
  }
  static const char *const nm[] = {"ra", "rc"};
  clab::nlist(out, nm);
  UNPROTECT(1);
  return out;
}

}  // extern "C"
