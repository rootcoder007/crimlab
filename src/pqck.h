// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// .pqcst() of R/cstcrv.R: the area, and the cumulative gain and cost
// per row at the shares q, of treating in order of priority, in R's
// order of operations: order(decreasing = TRUE) stable, rowsum() in
// double in row order, cumsum() and sum() in long double. The CLI twin
// (cli/jpq.inc) sums in double, so it stays apart. Included from
// bapx.cpp.
#ifndef CLAB_PQCK_H
#define CLAB_PQCK_H

#include <R.h>
#include <Rinternals.h>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

// g the effect scores, cs the costs, s the priorities, q the shares:
// c(area, gain at q, cost at q).
extern "C" SEXP C_clab_r_pqcst(SEXP g_, SEXP cs_, SEXP s_, SEXP q_) {
  const R_xlen_t n = XLENGTH(g_), nq = XLENGTH(q_);
  const double *g0 = REAL(g_), *c0 = REAL(cs_), *s = REAL(s_), *q = REAL(q_);
  std::vector<R_xlen_t> o(static_cast<std::size_t>(n));
  std::iota(o.begin(), o.end(), 0);
  std::stable_sort(o.begin(), o.end(), [&](R_xlen_t a, R_xlen_t b) { return s[a] > s[b]; });
  std::vector<double> g(static_cast<std::size_t>(n)), cs(static_cast<std::size_t>(n));
  for (R_xlen_t i = 0; i < n; ++i) {
    g[i] = g0[o[i]];
    cs[i] = c0[o[i]];
  }
  // tied priorities share the mean of their run
  for (R_xlen_t a = 0; a < n;) {
    R_xlen_t b = a + 1;
    while (b < n && s[o[b]] == s[o[a]]) ++b;
    if (b - a > 1) {
      double sg = 0, sc = 0;
      for (R_xlen_t i = a; i < b; ++i) {
        sg += g[i];
        sc += cs[i];
      }
      const double len = static_cast<double>(b - a);
      for (R_xlen_t i = a; i < b; ++i) {
        g[i] = sg / len;
        cs[i] = sc / len;
      }
    }
    a = b;
  }
  std::vector<double> cg(static_cast<std::size_t>(n) + 1), cc(static_cast<std::size_t>(n) + 1);
  long double ag = 0, ac = 0;
  cg[0] = cc[0] = 0;
  for (R_xlen_t i = 0; i < n; ++i) {
    cg[i + 1] = static_cast<double>(ag += g[i]);
    cc[i + 1] = static_cast<double>(ac += cs[i]);
  }
  long double ar = 0;
  for (R_xlen_t i = 0; i < n; ++i) {
    const double dx = cc[i + 1] / cc[n] - cc[i] / cc[n];
    ar += dx * (cg[i + 1] / cg[n] + cg[i] / cg[n]) / 2;
  }
  SEXP r = PROTECT(Rf_allocVector(REALSXP, 1 + 2 * nq));
  double *rv = REAL(r);
  rv[0] = static_cast<double>(ar) - 0.5;
  for (R_xlen_t j = 0; j < nq; ++j) {
    const double e = q[j] * static_cast<double>(n), k = std::floor(e + 1e-9);
    const R_xlen_t ki = static_cast<R_xlen_t>(k), h = std::min(ki + 1, n) - 1;
    rv[1 + j] = (cg[ki] + (e - k) * g[h]) / static_cast<double>(n);
    rv[1 + nq + j] = (cc[ki] + (e - k) * cs[h]) / static_cast<double>(n);
  }
  UNPROTECT(1);
  return r;
}

#endif
