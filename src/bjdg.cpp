// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// .j2rr1() of R/rernkr.R with .j2bud(), .j2con() and .j2rcv(): the crime
// and release rates of a rule that releases by risk score, for each
// factor alpha, on the helpers of src/jd2.h that the command line uses.
#include <vector>

#include "f3r.h"
#include "jd2.h"

namespace bjd {
inline std::vector<double> dv(SEXP x) {
  return x == R_NilValue ? std::vector<double>() : std::vector<double>(REAL(x), REAL(x) + XLENGTH(x));
}
inline std::vector<char> lv(SEXP x) {
  std::vector<char> r;
  if (x == R_NilValue) return r;
  for (R_xlen_t i = 0; i < XLENGTH(x); ++i) r.push_back(LOGICAL(x)[i] != 0);
  return r;
}
}  // namespace bjd

extern "C" {

// w, rel (0/1), y, v (the imputed outcome), sc the score, a the factors,
// bins, rmax (NULL or one rate per bin), rg (NULL or the cases of the
// reference group), rule (NULL or the cases the rule detains): one row
// per factor of rj, cj and crel, unobs, rcrime (or rrule, crule, unobs
// with a rule).
SEXP C_clab_r_j2rr1(SEXP w_, SEXP rel_, SEXP y_, SEXP v_, SEXP sc_, SEXP a_, SEXP bins_, SEXP rmax_, SEXP rg_,
                    SEXP rule_) {
  using std::size_t;
  const std::vector<double> w = bjd::dv(w_), rel = bjd::dv(rel_), y = bjd::dv(y_), v = bjd::dv(v_);
  const std::vector<double> sc = bjd::dv(sc_), a = bjd::dv(a_), rmax = bjd::dv(rmax_);
  const std::vector<char> rg = bjd::lv(rg_), rule = bjd::lv(rule_);
  const size_t n = w.size(), na = a.size();
  long double t0 = 0, t1 = 0, t2 = 0;
  for (size_t i = 0; i < n; ++i) t0 += w[i];
  for (size_t i = 0; i < n; ++i) t1 += w[i] * rel[i];
  for (size_t i = 0; i < n; ++i) t2 += w[i] * rel[i] * y[i];
  const double tw = static_cast<double>(t0), rj = static_cast<double>(t1) / tw;
  const double cj = static_cast<double>(t2) / tw;
  const jdg::Bud B = jdg::budget(w, rel, v, Rf_asInteger(bins_), rmax, rg);
  const std::vector<char> e = rule.empty() ? std::vector<char>(n, 1) : rule;
  SEXP o = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(na), 5));
  double *m = REAL(o);
  for (size_t k = 0; k < na; ++k) {
    const std::vector<double> con = jdg::contrib(w, rel, y, v, sc, a[k], B, e);
    m[k] = rj;
    m[k + na] = cj;
    if (!rule.empty()) {
      long double r = 0, c = 0, u = 0;
      for (size_t i = 0; i < n; ++i) {
        if (rule[i]) r += w[i];
      }
      for (size_t i = 0; i < n; ++i) c += con[i];
      for (size_t i = 0; i < n; ++i) {
        if (rule[i] && rel[i] == 0) u += w[i];
      }
      m[k + 2 * na] = static_cast<double>(r) / tw;
      m[k + 3 * na] = static_cast<double>(c) / tw;
      m[k + 4 * na] = static_cast<double>(u) / tw;
      continue;
    }
    std::vector<double> s, cr, un;
    jdg::knots(w, rel, sc, con, s, cr, un);
    m[k + 2 * na] = jdg::at(s, cr, rj);
    m[k + 3 * na] = jdg::at(s, un, rj);
    m[k + 4 * na] = jdg::last(s, cr, cj);
  }
  UNPROTECT(1);
  return o;
}

}  // extern "C"
