// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// .paper() and .pabal() of R/panatt.R: the numbers of one period of the
// attrition weights (response, design effect, weighted means and their
// bounds) and the balance of the baseline covariates, in R's order of
// operations (sum() and colSums() in long double).
#include <algorithm>
#include <cmath>
#include <vector>

#include <Rinternals.h>  // R only: CMakeLists.txt leaves out a file that includes R
#include "f3r.h"

extern "C" double Rf_qnorm5(double, double, double, int, int);

namespace pan {
inline double nn(double v) { return std::isfinite(v) ? v : NA_REAL; }
}  // namespace pan

extern "C" {

// b the baseline weights, a the attrition factors, E eligible, R
// responding, y the outcome of the period (NULL without one), rng its
// range (NULL for none), level. Returns rate, cum, effn, deff, cv and,
// with y, raw, est, lo, hi, blo, bhi.
SEXP C_clab_r_paper(SEXP b_, SEXP a_, SEXP E_, SEXP R_, SEXP y_, SEXP rng_, SEXP level_) {
  using std::size_t;
  const size_t n = static_cast<size_t>(XLENGTH(b_));
  const double *b = REAL(b_), *a = REAL(a_);
  const int *E = LOGICAL(E_), *R = LOGICAL(R_);
  long double sw = 0, sw2 = 0, ser = 0, se = 0, sr = 0, sb = 0;
  int nr = 0;
  for (size_t i = 0; i < n; ++i) {
    const double ba = b[i] * a[i];
    sb += b[i];
    if (E[i]) se += b[i];
    if (R[i]) {
      ++nr;
      sw += ba;
      sw2 += static_cast<long double>(ba) * ba;
      sr += b[i];
      if (E[i]) ser += b[i];
    }
  }
  const double swd = static_cast<double>(sw);
  const double deff = pan::nn(nr * static_cast<double>(sw2) / (swd * swd));
  const bool hasy = y_ != R_NilValue;
  SEXP o = PROTECT(Rf_allocVector(REALSXP, hasy ? 11 : 5));
  double *v = REAL(o);
  v[0] = pan::nn(static_cast<double>(ser) / static_cast<double>(se));
  v[1] = static_cast<double>(sr) / static_cast<double>(sb);
  v[2] = nr / deff;
  v[3] = deff;
  // equal weights: 0, not the rounding of deff
  v[4] = ISNAN(deff) || deff - 1 < 1e-12 ? 0 * deff : 100 * std::sqrt(deff - 1);
  if (!hasy) {
    UNPROTECT(1);
    return o;
  }
  const double *y = REAL(y_);
  long double s1 = 0, s2 = 0, s3 = 0, s4 = 0;
  bool any = false;
  for (size_t i = 0; i < n; ++i) {
    if (!R[i] || ISNAN(y[i])) continue;
    any = true;
    s1 += static_cast<long double>(b[i]) * y[i];
    s2 += b[i];
    const double ba = b[i] * a[i];
    s3 += static_cast<long double>(ba) * y[i];
    s4 += ba;
  }
  v[5] = pan::nn(static_cast<double>(s1) / static_cast<double>(s2));
  v[6] = pan::nn(static_cast<double>(s3) / static_cast<double>(s4));
  for (int k = 7; k < 11; ++k) v[k] = NA_REAL;
  if (rng_ != R_NilValue && any) {
    const double *rg = REAL(rng_);
    const double z = Rf_qnorm5(0.5 + Rf_asReal(level_) / 2, 0.0, 1.0, 1, 0);
    double m[2], s[2];
    std::vector<double> vv(n);
    for (int k = 0; k < 2; ++k) {
      for (size_t i = 0; i < n; ++i) vv[i] = R[i] && !ISNAN(y[i]) ? y[i] : rg[k];
      long double t = 0, u = 0;
      for (size_t i = 0; i < n; ++i) t += static_cast<long double>(b[i]) * vv[i];
      m[k] = static_cast<double>(t) / static_cast<double>(sb);
      for (size_t i = 0; i < n; ++i) {
        const double d = b[i] * (vv[i] - m[k]);
        u += static_cast<long double>(d) * d;
      }
      const int ni = static_cast<int>(n);
      s[k] = std::sqrt(static_cast<double>(ni) / (ni - 1) * static_cast<double>(u)) / static_cast<double>(sb);
    }
    const double l = m[0] - z * s[0], h = m[1] + z * s[1];
    v[7] = m[0];
    v[8] = m[1];
    v[9] = ISNAN(l) ? l : std::max(l, rg[0]);
    v[10] = ISNAN(h) ? h : std::min(h, rg[1]);
    for (int k = 7; k < 11; ++k) {
      if (!std::isfinite(v[k])) v[k] = NA_REAL;
    }
  }
  UNPROTECT(1);
  return o;
}

// .pabal(): the means of the covariates X (no intercept) at baseline, in
// the respondents R raw and weighted by b * a, and their standardised
// differences from baseline; each named by the columns.
SEXP C_clab_r_pabal(SEXP X_, SEXP b_, SEXP a_, SEXP R_) {
  using std::size_t;
  SEXP Xr = PROTECT(Rf_coerceVector(X_, REALSXP));
  const size_t n = static_cast<size_t>(Rf_nrows(X_)), p = static_cast<size_t>(Rf_ncols(X_));
  const double *X = REAL(Xr), *b = REAL(b_), *a = REAL(a_);
  const int *R = LOGICAL(R_);
  SEXP cn = Rf_isNull(Rf_getAttrib(X_, R_DimNamesSymbol)) ? R_NilValue
                                                           : VECTOR_ELT(Rf_getAttrib(X_, R_DimNamesSymbol), 1);
  f3r::Out o({"base", "raw", "adj", "smd0", "smd1"});
  double *m0 = o.real(0, static_cast<R_xlen_t>(p)), *m1 = o.real(1, static_cast<R_xlen_t>(p));
  double *m2 = o.real(2, static_cast<R_xlen_t>(p)), *z0 = o.real(3, static_cast<R_xlen_t>(p));
  double *z1 = o.real(4, static_cast<R_xlen_t>(p));
  long double t0 = 0, t1 = 0, t2 = 0;
  for (size_t i = 0; i < n; ++i) {
    t0 += b[i];
    if (R[i]) {
      t1 += b[i];
      t2 += static_cast<long double>(b[i]) * a[i];
    }
  }
  const double sb = static_cast<double>(t0), sr = static_cast<double>(t1), sa = static_cast<double>(t2);
  // a difference within rounding of 0 (exact balance) is 0
  const auto smd = [](double m, double c, double sd) {
    const double z = (m - c) / sd;
    return std::fabs(z) < 1e-12 ? 0.0 : z;
  };
  for (size_t j = 0; j < p; ++j) {
    const double *x = X + j * n;
    long double u0 = 0, u1 = 0, u2 = 0, q = 0;
    for (size_t i = 0; i < n; ++i) {
      u0 += static_cast<long double>(x[i]) * b[i];
      if (R[i]) {
        u1 += static_cast<long double>(x[i]) * b[i];
        u2 += static_cast<long double>(x[i]) * (static_cast<long double>(b[i]) * a[i]);
      }
    }
    m0[j] = static_cast<double>(u0) / sb;
    m1[j] = static_cast<double>(u1) / sr;
    m2[j] = static_cast<double>(u2) / sa;
    for (size_t i = 0; i < n; ++i) {
      const double d = x[i] - m0[j];
      q += static_cast<long double>(d) * d * b[i];
    }
    double sd = std::sqrt(static_cast<double>(q) / sb);
    if (sd == 0) sd = NA_REAL;
    z0[j] = smd(m1[j], m0[j], sd);
    z1[j] = smd(m2[j], m0[j], sd);
  }
  for (int k = 0; k < 5; ++k) Rf_setAttrib(VECTOR_ELT(o.v, k), R_NamesSymbol, cn);
  UNPROTECT(1);
  return o.done();
}

}  // extern "C"
