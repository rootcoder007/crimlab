// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// A random intercept by REML or ML (hlm.h).
#include "hlm.h"

#include <cmath>
#include <limits>

namespace hlm {

namespace {

using std::size_t;

// The profile likelihood needs the log of the determinant of a p x p matrix
// and a solve against it, both by Gaussian elimination with partial pivoting.
// p is the number of fixed effects, small by construction.
bool solve_sym(std::vector<double> a, size_t p, const std::vector<double> &b,
               std::vector<double> &out, double *logdet) {
  std::vector<double> m = a;
  out = b;
  double ld = 0.0;
  for (size_t c = 0; c < p; ++c) {
    size_t piv = c;
    double best = std::fabs(m[c + p * c]);
    for (size_t r = c + 1; r < p; ++r) {
      const double v = std::fabs(m[r + p * c]);
      if (v > best) {
        best = v;
        piv = r;
      }
    }
    if (!(best > 0.0) || !std::isfinite(best)) return false;
    if (piv != c) {
      for (size_t k = 0; k < p; ++k) std::swap(m[c + p * k], m[piv + p * k]);
      std::swap(out[c], out[piv]);
      ld = 0.0 - ld; // a row swap changes the sign of the determinant
    }
    const double d = m[c + p * c];
    ld += std::log(std::fabs(d));
    for (size_t r = c + 1; r < p; ++r) {
      const double f = m[r + p * c] / d;
      if (f == 0.0) continue;
      for (size_t k = c; k < p; ++k) m[r + p * k] -= f * m[c + p * k];
      out[r] -= f * out[c];
    }
  }
  for (size_t i = p; i-- > 0;) {
    double s = out[i];
    for (size_t k = i + 1; k < p; ++k) s -= m[i + p * k] * out[k];
    out[i] = s / m[i + p * i];
  }
  if (logdet != nullptr) *logdet = ld;
  return true;
}

// the fit at one lambda: fixed effects, residual variance and the likelihood
bool at_lambda(double lambda, const double *y, const double *x, size_t n,
               size_t p, const int *group, size_t ngroups, bool reml,
               std::vector<double> &beta, std::vector<double> &se,
               double &sigma2, double &loglik) {
  // n_j, and the group totals of X and y
  std::vector<double> nj(ngroups, 0.0);
  for (size_t i = 0; i < n; ++i) nj[static_cast<size_t>(group[i])] += 1.0;
  std::vector<double> zx(ngroups * p, 0.0);
  std::vector<double> zy(ngroups, 0.0);
  for (size_t i = 0; i < n; ++i) {
    const size_t j = static_cast<size_t>(group[i]);
    for (size_t c = 0; c < p; ++c) zx[j + ngroups * c] += x[i + n * c];
    zy[j] += y[i];
  }
  // A_j = 1 / (1/lambda + n_j), and log|V| = k log lambda + sum log(1/lambda + n_j)
  std::vector<double> a(ngroups);
  double logdetv = 0.0;
  for (size_t j = 0; j < ngroups; ++j) {
    const double d = 1.0 / lambda + nj[j];
    a[j] = 1.0 / d;
    logdetv += std::log(d);
  }
  logdetv += static_cast<double>(ngroups) * std::log(lambda);

  // X'V^-1 X and X'V^-1 y
  std::vector<double> xtvx(p * p, 0.0);
  std::vector<double> xtvy(p, 0.0);
  for (size_t i = 0; i < n; ++i) {
    for (size_t c = 0; c < p; ++c) {
      const double xc = x[i + n * c];
      xtvy[c] += xc * y[i];
      for (size_t k = 0; k < p; ++k) xtvx[c + p * k] += xc * x[i + n * k];
    }
  }
  for (size_t c = 0; c < p; ++c) {
    for (size_t k = 0; k < p; ++k) {
      double s = 0.0;
      for (size_t j = 0; j < ngroups; ++j) {
        s += a[j] * zx[j + ngroups * c] * zx[j + ngroups * k];
      }
      xtvx[c + p * k] -= s;
    }
    double s = 0.0;
    for (size_t j = 0; j < ngroups; ++j) s += a[j] * zx[j + ngroups * c] * zy[j];
    xtvy[c] -= s;
  }

  double logdetx = 0.0;
  if (!solve_sym(xtvx, p, xtvy, beta, &logdetx)) return false;

  // residual and r'V^-1 r
  std::vector<double> r(n);
  double rvir = 0.0;
  for (size_t i = 0; i < n; ++i) {
    double f = 0.0;
    for (size_t c = 0; c < p; ++c) f += x[i + n * c] * beta[c];
    r[i] = y[i] - f;
    rvir += r[i] * r[i];
  }
  std::vector<double> zr(ngroups, 0.0);
  for (size_t i = 0; i < n; ++i) zr[static_cast<size_t>(group[i])] += r[i];
  for (size_t j = 0; j < ngroups; ++j) rvir -= a[j] * zr[j] * zr[j];
  if (!(rvir > 0.0)) return false;

  const double df = reml ? static_cast<double>(n) - static_cast<double>(p)
                         : static_cast<double>(n);
  if (!(df > 0.0)) return false;
  sigma2 = rvir / df;

  const double twopi = 6.283185307179586;
  if (reml) {
    loglik = -0.5 * (df * std::log(twopi * sigma2) + logdetv + logdetx + df);
  } else {
    // profiled: r'V^-1 r / sigma2 = n at sigma2 = r'V^-1 r / n
    loglik = -0.5 * (static_cast<double>(n) * std::log(twopi * sigma2) +
                     logdetv + static_cast<double>(n));
  }
  if (!std::isfinite(loglik)) return false;

  // the standard errors: diag((X'V^-1 X)^-1) sigma^2, by solving against each
  // column of the identity
  se.assign(p, 0.0);
  std::vector<double> e(p, 0.0);
  for (size_t c = 0; c < p; ++c) {
    for (size_t k = 0; k < p; ++k) e[k] = (k == c) ? 1.0 : 0.0;
    std::vector<double> col;
    if (!solve_sym(xtvx, p, e, col, nullptr)) return false;
    se[c] = std::sqrt(col[c] * sigma2);
  }
  return true;
}

} // namespace

fit reml(const double *y, const double *x, size_t n, size_t p,
         const int *group, size_t ngroups, bool reml) {
  fit out;
  // one group leaves lambda unidentified (the search would stop at its bound)
  if (n == 0 || p == 0 || ngroups < 2 || p >= n) return out;

  // golden-section search on log lambda, which is a one-dimensional problem
  // with a single well-behaved maximum
  double lo = std::log(1e-8), hi = std::log(1e8);
  const double gr = 0.6180339887498949;
  auto nll = [&](double t, double *ll) {
    std::vector<double> b, s;
    double v = 0.0, l = 0.0;
    if (!at_lambda(std::exp(t), y, x, n, p, group, ngroups, reml, b, s, v, l)) {
      return false;
    }
    *ll = l;
    return true;
  };

  double c = hi - gr * (hi - lo), d = lo + gr * (hi - lo);
  double fc = 0.0, fd = 0.0;
  if (!nll(c, &fc) || !nll(d, &fd)) return out;
  for (int it = 0; it < 200 && (hi - lo) > 1e-10; ++it) {
    if (fc > fd) {
      hi = d;
      d = c;
      fd = fc;
      c = hi - gr * (hi - lo);
      if (!nll(c, &fc)) return out;
    } else {
      lo = c;
      c = d;
      fc = fd;
      d = lo + gr * (hi - lo);
      if (!nll(d, &fd)) return out;
    }
  }
  const double best = (fc > fd) ? c : d;
  double ll = 0.0;
  std::vector<double> b, s;
  double v = 0.0;
  if (!nll(best, &ll)) return out;
  if (!at_lambda(std::exp(best), y, x, n, p, group, ngroups, reml, b, s, v, ll)) {
    return out;
  }
  out.beta = b;
  out.se = s;
  out.lambda = std::exp(best);
  out.sigma2 = v;
  out.loglik = ll;
  out.ok = true;
  return out;
}

} // namespace hlm
