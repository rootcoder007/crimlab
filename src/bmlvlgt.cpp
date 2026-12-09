// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry point of the profile probabilities of mlvlgt()
// (R/mlvlgt.R, .mlvprb()): the integrals over the random intercept by
// the trapezoid rule, with R's plogis() and dnorm() and sums in long
// double as sum() makes them.
#include "rchk.h"

extern "C" double Rf_plogis(double, double, double, int, int);
extern "C" double Rf_dnorm4(double, double, double, int);

extern "C" {

// For each linear predictor a and the standard deviation s: the mean of
// F(a + s u) over u ~ N(0, 1), the mean of F (1 - F) and s times the mean
// of u F (1 - F), on the 2001 points (-1000:1000) * 0.009. A length(a)
// x 3 matrix.
SEXP C_clab_r_mlvprb(SEXP a_, SEXP s_) {
  const R_xlen_t n = XLENGTH(a_);
  const double *a = REAL(a_), s = Rf_asReal(s_);
  double u[2001], wk[2001];
  for (int i = 0; i < 2001; ++i) {
    u[i] = (i - 1000) * 0.009;
    wk[i] = Rf_dnorm4(u[i], 0.0, 1.0, 0) * 0.009;
  }
  wk[0] = wk[0] / 2;
  wk[2000] = wk[2000] / 2;
  SEXP r = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(n), 3));
  double *o = REAL(r);
  for (R_xlen_t j = 0; j < n; ++j) {
    long double s1 = 0.0, s2 = 0.0, s3 = 0.0;
    for (int i = 0; i < 2001; ++i) {
      const double pk = Rf_plogis(a[j] + s * u[i], 0.0, 1.0, 1, 0);
      s1 += static_cast<long double>(wk[i]) * pk;
      s2 += static_cast<long double>(wk[i]) * pk * (1 - pk);
      s3 += static_cast<long double>(wk[i]) * u[i] * pk * (1 - pk);
    }
    o[j] = static_cast<double>(s1);
    o[j + n] = static_cast<double>(s2);
    o[j + 2 * n] = s * static_cast<double>(s3);
  }
  UNPROTECT(1);
  return r;
}

}  // extern "C"
