// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// .j2ctr() and .j2cmp1() of R/cntrct.R, with .j2at() and .j2inv() of
// R/jdg2.R: the contraction curve of the reference group and its
// comparison with every other group, in R's order of operations: sum()
// and cumsum() in long double, rowsum() in double in row order, max()
// and min() keeping NaN. The CLI twin (cli/jjdg2.inc) sums in double, so
// it stays apart. Included from bapx.cpp.
#ifndef CLAB_CNTRK_H
#define CLAB_CNTRK_H

#include <R.h>
#include <Rinternals.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <vector>

namespace cntrk {
using Dv = std::vector<double>;

// .j2at(): xs increasing, at least two knots where it is called.
inline double at(const Dv &xs, const Dv &ys, double x) {
  const std::size_t n = xs.size();
  if (std::isnan(x) || x < xs[0] - 1e-12 || x > xs[n - 1] + 1e-12) return NA_REAL;
  x = std::min(std::max(x, xs[0]), xs[n - 1]);
  // findInterval(rightmost.closed = TRUE): n - 1 at the last knot
  std::size_t j = static_cast<std::size_t>(std::upper_bound(xs.begin(), xs.end(), x) - xs.begin());
  if (x == xs[n - 1]) j = n - 1;
  if (j >= n) return ys[n - 1];
  return ys[j - 1] + (ys[j] - ys[j - 1]) * (x - xs[j - 1]) / (xs[j] - xs[j - 1]);
}

// .j2inv()
inline double inv(const Dv &xs, const Dv &ys, double v, bool down) {
  std::size_t j = 0;
  for (; j < ys.size(); ++j) {
    if (down ? ys[j] <= v + 1e-12 : ys[j] >= v - 1e-12) break;
  }
  if (j == ys.size()) return NA_REAL;
  if (j == 0) return xs[0];
  const double q = (v - ys[j - 1]) / (ys[j] - ys[j - 1]);
  const double f = std::isnan(q) ? q : std::min(1.0, std::max(0.0, q));
  return xs[j - 1] + f * (xs[j] - xs[j - 1]);
}
}  // namespace cntrk

// w the weights, rel 0/1, y the outcome times rel, s the priorities, gc
// the group codes (NA for none), nl groups, ref the reference, fb the
// followed group as 0/1 or NULL: list(x, cr, bj, cmp, nl, rl, cl), cmp
// one row per group but ref with the 13 (19 with fb) numeric columns of
// .j2cmp1() after grp.
extern "C" SEXP C_clab_r_j2ctr(SEXP w_, SEXP rel_, SEXP y_, SEXP s_, SEXP gc_, SEXP nl_, SEXP ref_, SEXP fb_) {
  using cntrk::Dv;
  const R_xlen_t n = XLENGTH(w_);
  const double *w = REAL(w_), *rel = REAL(rel_), *y = REAL(y_), *s = REAL(s_);
  const int *gc = INTEGER(gc_);
  const int nl = Rf_asInteger(nl_), ref = Rf_asInteger(ref_);
  const bool hf = !Rf_isNull(fb_);
  const double *fb = hf ? REAL(fb_) : nullptr;
  std::vector<R_xlen_t> L, ii;
  long double a = 0;
  for (R_xlen_t i = 0; i < n; ++i) {
    if (gc[i] != ref) continue;
    L.push_back(i);
    a += w[i];
    if (rel[i] != 0 && w[i] > 0) ii.push_back(i);
  }
  const double nL = static_cast<double>(a);
  long double sr = 0, sc = 0;
  for (R_xlen_t i : ii) sr += w[i];
  for (R_xlen_t i : ii) sc += static_cast<long double>(w[i]) * y[i];
  const double rl = static_cast<double>(sr) / nL, cl = static_cast<double>(sc) / nL;
  Dv u;
  for (R_xlen_t i : ii) u.push_back(s[i]);
  std::sort(u.begin(), u.end(), std::greater<double>());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  const std::size_t K = u.size();
  Dv bw(K, 0.0), by(K, 0.0), bf(K, 0.0);
  for (R_xlen_t i : ii) {
    const std::size_t k = static_cast<std::size_t>(std::lower_bound(u.begin(), u.end(), s[i], std::greater<double>()) - u.begin());
    bw[k] += w[i];
    by[k] += w[i] * y[i];
    if (hf) bf[k] += w[i] * fb[i];
  }
  // cumsum(c(0, rowsum(...))) / nL
  Dv x(K + 1), cr(K + 1), bj(K + 1);
  long double cw = 0, cy = 0, cf = 0;
  x[0] = 0 / nL;
  cr[0] = cl - 0 / nL;
  bj[0] = 0 / nL;
  for (std::size_t k = 0; k < K; ++k) {
    cw += bw[k];
    cy += by[k];
    cf += bf[k];
    x[k + 1] = static_cast<double>(cw) / nL;
    cr[k + 1] = cl - static_cast<double>(cy) / nL;
    bj[k + 1] = static_cast<double>(cf) / nL;
  }
  const int nc = hf ? 19 : 13, no = nl - (ref >= 1 && ref <= nl ? 1 : 0);
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 7));
  std::copy(x.begin(), x.end(), REAL(SET_VECTOR_ELT(r, 0, Rf_allocVector(REALSXP, static_cast<R_xlen_t>(K + 1)))));
  std::copy(cr.begin(), cr.end(), REAL(SET_VECTOR_ELT(r, 1, Rf_allocVector(REALSXP, static_cast<R_xlen_t>(K + 1)))));
  if (hf) std::copy(bj.begin(), bj.end(), REAL(SET_VECTOR_ELT(r, 2, Rf_allocVector(REALSXP, static_cast<R_xlen_t>(K + 1)))));
  double *cm = REAL(SET_VECTOR_ELT(r, 3, Rf_allocMatrix(REALSXP, no, nc)));
  SET_VECTOR_ELT(r, 4, Rf_ScalarReal(nL));
  SET_VECTOR_ELT(r, 5, Rf_ScalarReal(rl));
  SET_VECTOR_ELT(r, 6, Rf_ScalarReal(cl));
  // sum(w[I] * (!rel[I]) [* t[I]]) over I
  auto sm = [&](const std::vector<R_xlen_t> &I, const double *t, bool tt, double cc) {
    long double z = 0;
    for (R_xlen_t i : I) {
      double v = w[i] * (rel[i] != 0 ? 0.0 : 1.0);
      if (t) v = v * t[i];
      if (tt) v = v * (s[i] >= cc ? 1.0 : 0.0);
      z += v;
    }
    return static_cast<double>(z);
  };
  int row = 0;
  std::vector<R_xlen_t> G;
  for (int h = 1; h <= nl; ++h) {
    if (h == ref) continue;
    G.clear();
    for (R_xlen_t i = 0; i < n; ++i) {
      if (gc[i] == h) G.push_back(i);
    }
    long double z1 = 0, z2 = 0, z3 = 0;
    for (R_xlen_t i : G) z1 += w[i];
    for (R_xlen_t i : G) z2 += static_cast<long double>(w[i]) * rel[i];
    for (R_xlen_t i : G) z3 += static_cast<long double>(w[i]) * y[i];
    const double nh = static_cast<double>(z1), rh = static_cast<double>(z2) / nh, ch = static_cast<double>(z3) / nh;
    const double dj = rl - rh;
    const bool st = std::isfinite(dj) && dj > 1e-12;
    const double cj = st ? cntrk::at(x, cr, dj) : NA_REAL;
    const double xc = st ? cntrk::inv(x, cr, ch, true) : NA_REAL;
    double tl = NA_REAL, it = NA_REAL;
    if (st) {
      std::size_t m = 1;
      while (m < x.size() && !(x[m] >= dj - 1e-12)) ++m;
      if (m >= x.size() || m > K) clab::err("subscript out of bounds");
      const double cc = u[m - 1];
      long double t = 0;
      for (R_xlen_t i : L) t += static_cast<long double>(w[i]) * (s[i] >= cc ? 1.0 : 0.0);
      tl = static_cast<double>(t) / nL;
      it = (sm(G, nullptr, true, cc) / nh - sm(L, nullptr, true, cc) / nL) / dj;
    }
    // n rel crime djail dcrime cjail rcrime xcrime jratio cratio random
    // tail intail
    const double cv[13] = {nh, rh, ch, dj, cl - ch, cj, cl - cj, xc, st ? xc / dj : NA_REAL,
                           st ? (cl - cj) / (cl - ch) : NA_REAL, st ? cl * (1 - dj / rl) : NA_REAL, tl, it};
    for (int j = 0; j < 13; ++j) cm[row + static_cast<R_xlen_t>(j) * no] = cv[j];
    if (hf) {
      const double fj = sm(G, fb, false, 0) / nh - sm(L, fb, false, 0) / nL;
      const double xi = st ? cntrk::inv(x, bj, fj, false) : NA_REAL;
      const double xp = st ? std::min(dj, std::isnan(xi) ? dj : xi) : NA_REAL;
      const double f[6] = {fj, fj / dj, st ? cntrk::at(x, bj, dj) : NA_REAL, st ? cntrk::at(x, bj, xc) : NA_REAL, xp,
                           st ? cntrk::at(x, cr, xp) : NA_REAL};
      for (int j = 0; j < 6; ++j) cm[row + static_cast<R_xlen_t>(13 + j) * no] = f[j];
    }
    ++row;
  }
  UNPROTECT(1);
  return r;
}

#endif
