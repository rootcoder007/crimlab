// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// .bdq2() of R/bdq.R: the birth-death queue M/M/c/k/src (service rate mu0
// below ks present), its stationary law and measures in R's order of
// operations (long double where cumsum() and sum() add). Included from
// bapx.cpp.
#ifndef CLAB_BDQK_H
#define CLAB_BDQK_H

#include <R.h>
#include <Rinternals.h>

#include <algorithm>
#include <cmath>
#include <vector>

#include "rchk.h"

// list(p, ptail, l, lq, w, wq, leff, pk, lost, idle); top the smaller of
// k and src (Inf for none).
extern "C" SEXP C_clab_r_bdq(SEXP lam_, SEXP mu_, SEXP c_, SEXP src_, SEXP mu0_, SEXP ks_, SEXP top_, SEXP rho_) {
  const double lam = Rf_asReal(lam_), mu = Rf_asReal(mu_), c = Rf_asReal(c_), src = Rf_asReal(src_);
  const double mu0 = Rf_asReal(mu0_), ks = Rf_asReal(ks_), top = Rf_asReal(top_), rho = Rf_asReal(rho_);
  const bool fin = std::isfinite(top);
  const std::size_t nn = static_cast<std::size_t>(fin ? top : std::max(c, ks));
  std::vector<double> bir(nn + 1), p(nn + 1);
  for (std::size_t n = 0; n <= nn; ++n) bir[n] = std::isfinite(src) ? (src - static_cast<double>(n)) * lam : lam;
  long double cs = 0.0;
  p[0] = 0.0;
  for (std::size_t n = 1; n <= nn; ++n) {
    const double dn = static_cast<double>(n);
    const double de = std::min(dn, c) * (dn < ks ? mu0 : mu);
    cs += std::log(bir[n - 1]) - std::log(de);
    p[n] = static_cast<double>(cs);
  }
  const double mx = *std::max_element(p.begin(), p.end());
  for (double &e : p) e = std::exp(e - mx);
  const double g = fin ? 0 : rho / (1 - rho), g2 = fin ? 0 : rho / ((1 - rho) * (1 - rho));
  long double s = 0.0;
  for (double e : p) s += e;
  const double tot = static_cast<double>(s) + p[nn] * g;
  for (double &e : p) e = e / tot;
  const double pn = p[nn], tl = pn * g, nnd = static_cast<double>(nn);
  long double l = 0.0, lq = 0.0, bs = 0.0, le = 0.0;
  for (std::size_t n = 0; n <= nn; ++n) {
    const double dn = static_cast<double>(n);
    l += static_cast<long double>(dn) * p[n];
    lq += static_cast<long double>(std::max(dn - c, 0.0)) * p[n];
    bs += static_cast<long double>(std::min(dn, c)) * p[n];
    if (n < nn) le += static_cast<long double>(bir[n]) * p[n];
  }
  const double L = static_cast<double>(l) + pn * (nnd * g + g2);
  const double Lq = static_cast<double>(lq) + pn * ((nnd - c) * g + g2);
  const double B = static_cast<double>(bs) + c * tl;
  const double leff = fin ? static_cast<double>(le) : lam;
  const double v[] = {tl, L, Lq, L / leff, Lq / leff, leff, fin ? pn : 0, fin ? bir[nn] * pn : 0, 1 - B / c};
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 10));
  SEXP pv = SET_VECTOR_ELT(r, 0, Rf_allocVector(REALSXP, static_cast<R_xlen_t>(nn + 1)));
  std::copy(p.begin(), p.end(), REAL(pv));
  for (int i = 0; i < 9; ++i) SET_VECTOR_ELT(r, i + 1, Rf_ScalarReal(v[i]));
  static const char *const nm[] = {"p", "ptail", "l", "lq", "w", "wq", "leff", "pk", "lost", "idle"};
  clab::nlist(r, nm);
  UNPROTECT(1);
  return r;
}

#endif
