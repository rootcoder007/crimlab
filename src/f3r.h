// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Small builders of R results shared by the entry points that took over
// internal helpers of R/ (bcxr.cpp and its siblings), and the arithmetic
// of R's own summaries in R's order: sum(), cumsum(), cumprod() and mean()
// accumulate in long double, rowsum() adds in double in row order. The
// arguments arrive with the types the R wrappers gave them. Header only.
#ifndef CLAB_F3R_H
#define CLAB_F3R_H

#include <R.h>
#include <Rinternals.h>

#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <vector>

namespace f3r {

// A named list made first (protected), its elements allocated into it.
struct Out {
  SEXP v;
  explicit Out(std::initializer_list<const char *> nm) {
    v = PROTECT(Rf_allocVector(VECSXP, static_cast<R_xlen_t>(nm.size())));
    SEXP s = PROTECT(Rf_allocVector(STRSXP, static_cast<R_xlen_t>(nm.size())));
    R_xlen_t i = 0;
    for (const char *c : nm) SET_STRING_ELT(s, i++, Rf_mkChar(c));
    Rf_setAttrib(v, R_NamesSymbol, s);
    UNPROTECT(1);
  }
  SEXP set(R_xlen_t i, SEXP x) { return SET_VECTOR_ELT(v, i, x); }
  double *real(R_xlen_t i, R_xlen_t n) { return REAL(set(i, Rf_allocVector(REALSXP, n))); }
  int *integer(R_xlen_t i, R_xlen_t n) { return INTEGER(set(i, Rf_allocVector(INTSXP, n))); }
  double *mat(R_xlen_t i, R_xlen_t r, R_xlen_t c) {
    return REAL(set(i, Rf_allocMatrix(REALSXP, static_cast<int>(r), static_cast<int>(c))));
  }
  SEXP done() {
    UNPROTECT(1);
    return v;
  }
};

// mean() of R: the long double sum over n, then the mean of the
// remainders added.
inline double lmean(const double *x, std::size_t n) {
  long double s = 0.0;
  for (std::size_t i = 0; i < n; ++i) s += x[i];
  s /= static_cast<long double>(n);
  if (std::isfinite(static_cast<double>(s))) {
    long double t = 0.0;
    for (std::size_t i = 0; i < n; ++i) t += x[i] - s;
    s += t / static_cast<long double>(n);
  }
  return static_cast<double>(s);
}

// sum() of R over a double vector.
inline double lsum(const double *x, std::size_t n) {
  long double s = 0.0;
  for (std::size_t i = 0; i < n; ++i) s += x[i];
  return static_cast<double>(s);
}
inline double lsum(const std::vector<double> &x) { return lsum(x.data(), x.size()); }

inline SEXP dvec(const std::vector<double> &x) {
  SEXP r = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(x.size()));
  for (std::size_t i = 0; i < x.size(); ++i) REAL(r)[i] = x[i];
  return r;
}
inline SEXP ivec(const std::vector<int> &x) {
  SEXP r = Rf_allocVector(INTSXP, static_cast<R_xlen_t>(x.size()));
  for (std::size_t i = 0; i < x.size(); ++i) INTEGER(r)[i] = x[i];
  return r;
}

}  // namespace f3r

#endif
