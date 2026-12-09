// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// .cmlap() of R/cntmix.R: the Laplace approximation of the marginal
// log-likelihood of the Poisson or negative binomial random-intercept
// model, in R's arithmetic: %*% as the reference dgemv adds it, lgamma()
// as Rmath, rowsum() in double in row order, sum() in long double, pmin()
// and pmax() keeping NaN. The CLI twin (cli/jcnt.inc) uses std::lgamma,
// so it stays apart. Included from bapx.cpp.
#ifndef CLAB_CNTMK_H
#define CLAB_CNTMK_H

#include <R.h>
#include <Rinternals.h>

#include <algorithm>
#include <cmath>
#include <vector>

extern "C" double Rf_lgammafn(double);

// par = (beta, log sigma[, log theta]), y the counts, X the n x p design,
// g the clusters 1..G, w the weights, nb the family, off the offset
// (length 1 or n): the log-likelihood, -1e300 where it is not finite.
extern "C" SEXP C_clab_r_cmlap(SEXP par_, SEXP y_, SEXP X_, SEXP g_, SEXP w_, SEXP nb_, SEXP off_) {
  const int n = Rf_nrows(X_), p = Rf_ncols(X_);
  const double *par = REAL(par_), *y = REAL(y_), *X = REAL(X_), *w = REAL(w_), *off = REAL(off_);
  const int *g = INTEGER(g_);
  const bool nb = Rf_asLogical(nb_) == TRUE;
  const R_xlen_t no = XLENGTH(off_);
  int G = 0;
  for (int i = 0; i < n; ++i) G = g[i] > G ? g[i] : G;
  const double s2 = std::exp(2 * par[p]);
  const double th = nb ? std::exp(par[p + 1]) : NA_REAL;
  std::vector<double> eta0(n), u(G, 0.0), gr(G), h(G), l(n);
  for (int i = 0; i < n; ++i) {
    double z = 0;
    for (int j = 0; j < p; ++j) z = z + par[j] * X[i + static_cast<R_xlen_t>(j) * n];
    eta0[i] = z + off[no == 1 ? 0 : i];
  }
  auto step = [&]() {
    std::fill(gr.begin(), gr.end(), 0.0);
    std::fill(h.begin(), h.end(), 0.0);
    for (int i = 0; i < n; ++i) {
      const double eta = eta0[i] + u[g[i] - 1], mu = std::exp(eta), yi = y[i];
      double d1, d2;
      if (!nb) {
        l[i] = yi * eta - mu - Rf_lgammafn(yi + 1);
        d1 = yi - mu;
        d2 = -mu;
      } else {
        const double tm = th + mu;
        l[i] = Rf_lgammafn(yi + th) - Rf_lgammafn(th) - Rf_lgammafn(yi + 1) + th * std::log(th / tm) +
               yi * (eta - std::log(tm));
        d1 = th * (yi - mu) / tm;
        d2 = -th * mu * (yi + th) / (tm * tm);
      }
      gr[g[i] - 1] += w[i] * d1;
      h[g[i] - 1] += w[i] * d2;
    }
    for (int k = 0; k < G; ++k) {
      gr[k] = gr[k] - u[k] / s2;
      h[k] = h[k] - 1 / s2;
    }
  };
  for (int it = 0; it < 200; ++it) {
    step();
    bool fin = true;
    double mx = 0;
    for (int k = 0; k < G; ++k) {
      double v = gr[k] / h[k];
      if (!std::isnan(v)) v = v > 1 ? 1 : (v < -1 ? -1 : v);
      u[k] = u[k] - v;
      fin = fin && std::isfinite(u[k]);
      const double ag = std::fabs(gr[k]);
      if (ag > mx) mx = ag;
    }
    if (!fin || mx < 1e-10) break;
  }
  step();
  long double a1 = 0, a2 = 0;
  for (int i = 0; i < n; ++i) a1 += static_cast<long double>(w[i]) * l[i];
  for (int k = 0; k < G; ++k) a2 += -(u[k] * u[k]) / (2 * s2) - 0.5 * std::log(s2) - 0.5 * std::log(-h[k]);
  const double ll = static_cast<double>(a1) + static_cast<double>(a2);
  return Rf_ScalarReal(std::isfinite(ll) ? ll : -1e300);
}

#endif
