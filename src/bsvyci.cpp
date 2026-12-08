// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry point of the intervals of svypci() (R/svyci.R): the
// effective sample size and the four intervals, with R's qt(), qbeta()
// and qnorm() and its arithmetic in the order of the R it replaced. The
// wrapper checks and recycles the arguments.
#include <cmath>

#include "rchk.h"

extern "C" double Rf_qt(double, double, int, int);
extern "C" double Rf_qbeta(double, double, double, int, int);

namespace {

bool na(double x) { return std::isnan(x); }

// exp() as R's math1() takes it: a missing value is returned as it is.
double rexp(double x) { return na(x) ? x : std::exp(x); }

// a + b and a - b as R gives them when both are missing: the first one
// (the compiler may swap the operands of +, and x86 keeps the first NaN).
double radd(double a, double b) { return na(a) ? a : a + b; }
double rsub(double a, double b) { return na(a) ? a : a - b; }

// ifelse(test, yes, 0 or 1) of a test that is NA where x is: a logical
// vector of NA when every test is NA, as ifelse() leaves it.
SEXP lglna(R_xlen_t k) {
  SEXP r = Rf_allocVector(LGLSXP, k);
  for (R_xlen_t i = 0; i < k; ++i) LOGICAL(r)[i] = NA_LOGICAL;
  return r;
}

}  // namespace

extern "C" {

// est, se, n, df of one length k; method 0 beta, 1 wilson, 2 logit,
// 3 wald. list(lo, hi, neff). qbeta() may warn (the wrapper muffles it
// as the R did): no object with a destructor lives here.
SEXP C_clab_r_svypci(SEXP est_, SEXP se_, SEXP n_, SEXP df_, SEXP method_, SEXP level_, SEXP trunc_) {
  const R_xlen_t k = XLENGTH(est_);
  const double *est = REAL(est_), *se = REAL(se_), *n = REAL(n_), *df = REAL(df_);
  const int method = Rf_asInteger(method_);
  const double a = 1 - Rf_asReal(level_);
  const bool trunc = Rf_asLogical(trunc_) == 1;
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
  SEXP lo = PROTECT(Rf_allocVector(REALSXP, k)), hi = PROTECT(Rf_allocVector(REALSXP, k));
  double *ne = REAL(SET_VECTOR_ELT(out, 2, Rf_allocVector(REALSXP, k)));
  double *l = REAL(lo), *h = REAL(hi);
  bool allna = k > 0;
  const double z = Rf_qnorm5(1 - a / 2, 0.0, 1.0, 1, 0);
  for (R_xlen_t i = 0; i < k; ++i) {
    const double t = Rf_qt(1 - a / 2, df[i], 1, 0);
    const double e = est[i], s = se[i];
    const bool own = !na(e) && !na(s) && e > 0 && e < 1 && s > 0;
    const double r = Rf_qt(1 - a / 2, n[i] - 1, 1, 0) / t;
    double v = e * (1 - e) / (s * s) * (r * r);
    // pmin(n, v): a missing one is overwritten with NA below
    v = own ? (trunc && !(v < n[i]) ? n[i] : v) : n[i];
    if (na(e) || na(s) || na(n[i]) || na(t)) v = NA_REAL;
    ne[i] = v;
    const double x = e * v;
    allna = allna && na(x);
    switch (method) {
      case 0:
        l[i] = na(x) ? NA_REAL : (x > 0 ? Rf_qbeta(a / 2, x, v - x + 1, 1, 0) : 0.0);
        h[i] = na(x) ? NA_REAL : (x < v ? Rf_qbeta(1 - a / 2, x + 1, v - x, 1, 0) : 1.0);
        break;
      case 1: {
        const double mid = e + z * z / (2 * v);
        const double half = z * std::sqrt(e * (1 - e) / v + z * z / (4 * (v * v)));
        l[i] = (mid - half) / (1 + z * z / v);
        h[i] = (mid + half) / (1 + z * z / v);
        break;
      }
      case 2: {
        const bool in01 = !na(e) && e > 0 && e < 1;
        const double lg = in01 ? std::log(e / (1 - e)) : NA_REAL;
        const double hw = t * s / (e * (1 - e));
        l[i] = 1 / (1 + rexp(-rsub(lg, hw)));
        h[i] = 1 / (1 + rexp(-radd(lg, hw)));
        break;
      }
      default:
        l[i] = e - t * s;
        h[i] = e + t * s;
    }
  }
  if (method == 0 && allna) {
    SET_VECTOR_ELT(out, 0, lglna(k));
    SET_VECTOR_ELT(out, 1, lglna(k));
  } else {
    SET_VECTOR_ELT(out, 0, lo);
    SET_VECTOR_ELT(out, 1, hi);
  }
  static const char *const nm[] = {"lo", "hi", "neff"};
  clab::nlist(out, nm);
  UNPROTECT(3);
  return out;
}

}  // extern "C"
