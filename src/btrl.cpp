// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry points of the arithmetic of R/trl.R: the design, defining
// relation and alias chains of fct2k(), the sums of squares of a Latin
// square, and the standard errors from replicates and of a difference in
// means. The R wrappers check the arguments. Sums are R's: sum() and
// mean() in long double, var() as cov.c takes it.
#include <cmath>
#include <string>
#include <vector>

#include "rchk.h"

namespace {

// .trlwd(): the letters of word m (bit j for factor j + 1).
std::string wd(int m) {
  std::string s;
  for (int j = 0; j < 15; ++j) {
    if (m & (1 << j)) s += static_cast<char>('A' + j);
  }
  return s;
}

SEXP strv(const std::vector<std::string> &v) {
  SEXP r = PROTECT(Rf_allocVector(STRSXP, static_cast<R_xlen_t>(v.size())));
  for (std::size_t i = 0; i < v.size(); ++i) SET_STRING_ELT(r, static_cast<R_xlen_t>(i), Rf_mkChar(v[i].c_str()));
  UNPROTECT(1);
  return r;
}

double lsum(const std::vector<double> &x) {
  long double s = 0.0;
  for (double v : x) s += v;
  return static_cast<double>(s);
}

// var() of R (cov.c): the mean with its second pass, the squares summed
// in long double over n - 1.
double rvar(const std::vector<double> &x) {
  const std::size_t n = x.size();
  if (n < 2) return NA_REAL;
  long double s = 0.0;
  for (double v : x) s += v;
  long double t = s / static_cast<long double>(n);
  if (std::isfinite(static_cast<double>(t))) {
    s = 0.0;
    for (double v : x) s += v - t;
    t = t + s / static_cast<long double>(n);
  }
  const double m = static_cast<double>(t);
  long double q = 0.0;
  for (double v : x) q += (static_cast<long double>(v) - m) * (static_cast<long double>(v) - m);
  return static_cast<double>(q / static_cast<long double>(n - 1));
}

}  // namespace

extern "C" {

// fct2k(): the nr x k design x of the 2^(k - p) runs (the first kb columns
// +-1 in standard order, each added factor its sign times the product of
// the columns its word w names), the defining relation (dm, ds, txt:
// every product of the generators, in the binary count of the subsets),
// the estimable effects and their alias chains, and the resolution res
// (NA without generators).
SEXP C_clab_r_fct2k(SEXP k_, SEXP m_, SEXP w_, SEXP s_) {
  const int k = Rf_asInteger(k_), p = Rf_length(m_), kb = k - p;
  const int nr = 1 << kb;
  const int *gm = INTEGER(m_), *gw = INTEGER(w_);
  const double *gs = REAL(s_);
  SEXP x = PROTECT(Rf_allocMatrix(REALSXP, nr, k));
  double *xv = REAL(x);
  const std::size_t r = static_cast<std::size_t>(nr);
  for (int j = 0; j < kb; ++j) {
    for (int i = 0; i < nr; ++i) xv[static_cast<std::size_t>(j) * r + static_cast<std::size_t>(i)] = (i & (1 << j)) ? 1.0 : -1.0;
  }
  for (int a = 0; a < p; ++a) {
    double *c = xv + static_cast<std::size_t>(kb + a) * r;
    for (int i = 0; i < nr; ++i) {
      double v = 1.0;
      for (int j = 0; j < kb; ++j) {
        if (gw[a] & (1 << j)) v = v * xv[static_cast<std::size_t>(j) * r + static_cast<std::size_t>(i)];
      }
      c[i] = gs[a] * v;
    }
  }
  const int nd = p ? (1 << p) - 1 : 0;
  std::vector<int> dm(static_cast<std::size_t>(nd));
  std::vector<double> ds(static_cast<std::size_t>(nd));
  std::vector<std::string> txt(static_cast<std::size_t>(nd));
  int res = NA_INTEGER;
  for (int u = 1; u <= nd; ++u) {
    int m = 0;
    long double s = 1.0;
    for (int a = 0; a < p; ++a) {
      if (u & (1 << a)) {
        m ^= gm[a];
        s *= gs[a];
      }
    }
    const std::size_t i = static_cast<std::size_t>(u - 1);
    dm[i] = m;
    ds[i] = static_cast<double>(s);
    txt[i] = (ds[i] < 0 ? "-" : "") + wd(m);
    int b = 0;
    for (int j = 0; j < 15; ++j) b += (m & (1 << j)) ? 1 : 0;
    if (res == NA_INTEGER || b < res) res = b;
  }
  std::vector<std::string> eff(static_cast<std::size_t>(nr - 1)), al(eff.size());
  for (int e = 1; e < nr; ++e) {
    const std::size_t i = static_cast<std::size_t>(e - 1);
    eff[i] = wd(e);
    for (int d = 0; d < nd; ++d) {
      if (d) al[i] += " = ";
      al[i] += (ds[static_cast<std::size_t>(d)] < 0 ? "-" : "") + wd(e ^ dm[static_cast<std::size_t>(d)]);
    }
  }
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 7));
  SET_VECTOR_ELT(out, 0, x);
  SEXP dmv = SET_VECTOR_ELT(out, 1, Rf_allocVector(INTSXP, nd));
  SEXP dsv = SET_VECTOR_ELT(out, 2, Rf_allocVector(REALSXP, nd));
  for (int i = 0; i < nd; ++i) {
    INTEGER(dmv)[i] = dm[static_cast<std::size_t>(i)];
    REAL(dsv)[i] = ds[static_cast<std::size_t>(i)];
  }
  SET_VECTOR_ELT(out, 3, strv(txt));
  SET_VECTOR_ELT(out, 4, strv(eff));
  SET_VECTOR_ELT(out, 5, strv(al));
  SET_VECTOR_ELT(out, 6, Rf_ScalarInteger(res));
  static const char *const nm[] = {"x", "m", "s", "txt", "effect", "alias", "res"};
  clab::nlist(out, nm);
  UNPROTECT(2);
  return out;
}

// .trlanv(): the k means of y in each level of each factor (codes cd from
// 1, a list) and the sums of squares of the factors and the residual.
SEXP C_clab_r_trlanv(SEXP y_, SEXP cd, SEXP k_) {
  const std::size_t n = static_cast<std::size_t>(XLENGTH(y_));
  const double *y = REAL(y_);
  const int k = Rf_asInteger(k_);
  const double dk = k;
  const std::vector<double> yv(y, y + n);
  const double gm = lsum(yv) / static_cast<double>(n);
  const R_xlen_t nf = XLENGTH(cd);
  SEXP mu = PROTECT(Rf_allocVector(VECSXP, nf));
  std::vector<double> ss;
  for (R_xlen_t f = 0; f < nf; ++f) {
    const int *c = INTEGER(VECTOR_ELT(cd, f));
    std::vector<long double> s(static_cast<std::size_t>(k), 0.0);
    for (std::size_t i = 0; i < n; ++i) s[static_cast<std::size_t>(c[i] - 1)] += y[i];
    SEXP m = SET_VECTOR_ELT(mu, f, Rf_allocVector(REALSXP, k));
    long double q = 0.0;
    for (int j = 0; j < k; ++j) {
      const double v = static_cast<double>(s[static_cast<std::size_t>(j)]) / dk;
      REAL(m)[j] = v;
      q += static_cast<long double>(v - gm) * (v - gm);
    }
    ss.push_back(dk * static_cast<double>(q));
  }
  long double t = 0.0;
  for (double v : yv) t += static_cast<long double>(v - gm) * (v - gm);
  const double rs = static_cast<double>(t) - lsum(ss);
  ss.push_back(rs > 0 || std::isnan(rs) ? rs : 0.0);
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, mu);
  SEXP sv = SET_VECTOR_ELT(out, 1, Rf_allocVector(REALSXP, static_cast<R_xlen_t>(ss.size())));
  for (std::size_t i = 0; i < ss.size(); ++i) REAL(sv)[i] = ss[i];
  static const char *const nm[] = {"mu", "ss"};
  clab::nlist(out, nm);
  UNPROTECT(2);
  return out;
}

// .trlrep(): the standard error of the effects from the replicates of
// the nr runs (y run-major within each replicate).
SEXP C_clab_r_trlrep(SEXP y_, SEXP nr_) {
  const std::size_t n = static_cast<std::size_t>(XLENGTH(y_)), nr = static_cast<std::size_t>(Rf_asInteger(nr_));
  const double *y = REAL(y_);
  std::vector<long double> s(nr, 0.0);
  for (std::size_t i = 0; i < n; ++i) s[i % nr] += y[i];
  const double per = static_cast<double>(n / nr);
  std::vector<double> mu(nr);
  for (std::size_t j = 0; j < nr; ++j) mu[j] = static_cast<double>(s[j]) / per;
  long double q = 0.0;
  for (std::size_t i = 0; i < n; ++i) q += static_cast<long double>(y[i] - mu[i % nr]) * (y[i] - mu[i % nr]);
  const double df = static_cast<double>(n - nr);
  return Rf_ScalarReal(2 * std::sqrt(static_cast<double>(q) / df) / std::sqrt(static_cast<double>(n)));
}

// .trlney(): the difference in means of y between tr 1 and tr 0 and
// Neyman's standard error.
SEXP C_clab_r_trlney(SEXP y_, SEXP tr_) {
  const R_xlen_t n = XLENGTH(y_);
  const double *y = REAL(y_), *tr = REAL(tr_);
  std::vector<double> a, b;
  for (R_xlen_t i = 0; i < n; ++i) {
    if (tr[i] == 1) a.push_back(y[i]);
    if (tr[i] == 0) b.push_back(y[i]);
  }
  const double na = static_cast<double>(a.size()), nb = static_cast<double>(b.size());
  SEXP r = PROTECT(Rf_allocVector(REALSXP, 2));
  REAL(r)[0] = lsum(a) / na - lsum(b) / nb;
  REAL(r)[1] = std::sqrt(rvar(a) / na + rvar(b) / nb);
  UNPROTECT(1);
  return r;
}

}  // extern "C"
