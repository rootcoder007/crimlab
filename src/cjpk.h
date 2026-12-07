// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// .cjpost2() of R/cjpost.R: the conjugate beta-binomial or gamma-Poisson
// posterior, its summaries and tail probabilities, by R's own
// distribution functions. Included from bapx.cpp.
#ifndef CLAB_CJPK_H
#define CLAB_CJPK_H

#include <R.h>
#include <Rinternals.h>

#include <algorithm>
#include <cmath>

#include "rchk.h"

extern "C" double Rf_qbeta(double, double, double, int, int);
extern "C" double Rf_pbeta(double, double, double, int, int);
extern "C" double Rf_qgamma(double, double, double, int, int);
extern "C" double Rf_pgamma(double, double, double, int, int);
extern "C" double Rf_pnbinom(double, double, double, int, int);
extern "C" double Rf_lchoose(double, double);
extern "C" double Rf_lbeta(double, double);

// list(pa, pb, mu, v, wt, pt, md, lo, hi, pthr); bin TRUE for the
// binomial, q the lower tail of the interval, thr NULL or thresholds.
extern "C" SEXP C_clab_r_cjpost(SEXP x_, SEXP n_, SEXP bin_, SEXP a_, SEXP b_, SEXP q_, SEXP thr) {
  const double x = Rf_asReal(x_), n = Rf_asReal(n_), a = Rf_asReal(a_), b = Rf_asReal(b_), q = Rf_asReal(q_);
  const bool bin = Rf_asLogical(bin_) == 1;
  double pa, pb, mu, v, wt, pt;
  if (bin) {
    pa = a + x;
    pb = b + n - x;
    mu = pa / (pa + pb);
    v = pa * pb / ((pa + pb) * (pa + pb) * (pa + pb + 1));
    wt = (a + b) / (a + b + n);
    long double s = 0.0;
    for (double k = x; k <= n; ++k) s += std::exp(Rf_lchoose(n, k) + Rf_lbeta(k + a, n - k + b) - Rf_lbeta(a, b));
    const double sd = static_cast<double>(s);
    pt = std::isnan(sd) ? sd : std::min(1.0, sd);
  } else {
    pa = a + x;
    pb = b + n;
    mu = pa / pb;
    v = pa / (pb * pb);
    wt = b / (b + n);
    pt = x == 0 ? 1 : Rf_pnbinom(x - 1, a, b / (b + n), 0, 0);
  }
  // stats::qgamma(p, pa, pb): the rate pb, a scale 1 / pb in Rmath
  auto qf = [&](double p) { return bin ? Rf_qbeta(p, pa, pb, 1, 0) : Rf_qgamma(p, pa, 1 / pb, 1, 0); };
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 10));
  const double o[] = {pa, pb, mu, v, wt, pt, qf(0.5), qf(q), qf(1 - q)};
  for (int i = 0; i < 9; ++i) SET_VECTOR_ELT(r, i, Rf_ScalarReal(o[i]));
  if (!Rf_isNull(thr)) {
    const R_xlen_t m = XLENGTH(thr);
    double *u = REAL(SET_VECTOR_ELT(r, 9, Rf_allocVector(REALSXP, m)));
    for (R_xlen_t i = 0; i < m; ++i) {
      const double t = REAL(thr)[i];
      u[i] = bin ? Rf_pbeta(t, pa, pb, 0, 0) : Rf_pgamma(t, pa, 1 / pb, 0, 0);
    }
  }
  static const char *const nm[] = {"pa", "pb", "mu", "v", "wt", "pt", "md", "lo", "hi", "pthr"};
  clab::nlist(r, nm);
  UNPROTECT(1);
  return r;
}

#endif
