// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// A random intercept by REML or ML (hlm.h).
#include "hlm.h"

#include <climits>
#include <cmath>
#include <vector>

#include "dstd.h"
#include "its.h"

namespace hlm {

namespace {

using std::size_t;

// The data of the profile likelihood: y, the standardised design z (n x p),
// the 0-based group of each row and the group sizes.
struct Dat {
  const double *y;
  const std::vector<double> *z;
  size_t n, p, ng;
  const int *group;
  bool reml;
  std::vector<double> nj;
};

// The fit at one lambda >= 0: the fixed effects on the scale of z, their
// covariance, the residual variance and the likelihood. Generalised least
// squares is least squares of V^-1/2 y on V^-1/2 X; within group j,
// V^-1/2 = I - c_j 11'/n_j with c_j = 1 - 1/sqrt(1 + lambda n_j), so a
// transformed row is the row less c_j times its group mean. The least
// squares are by Householder QR (its::qr), never by the normal equations,
// whose condition number is the square of the design's.
bool at_lambda(double lambda, const Dat &d, std::vector<double> &beta,
               std::vector<double> &cov, double &sigma2, double &loglik) {
  const size_t n = d.n, p = d.p, ng = d.ng;
  const std::vector<double> &z = *d.z;
  std::vector<double> c(ng), mx(ng * p, 0.0), my(ng, 0.0);
  double logdetv = 0.0;
  for (size_t j = 0; j < ng; ++j) {
    const double ln = lambda * d.nj[j];
    c[j] = 1.0 - 1.0 / std::sqrt(1.0 + ln);
    logdetv += std::log1p(ln);
  }
  for (size_t i = 0; i < n; ++i) {
    const size_t j = static_cast<size_t>(d.group[i]);
    for (size_t k = 0; k < p; ++k) mx[j + ng * k] += z[i + n * k];
    my[j] += d.y[i];
  }
  for (size_t j = 0; j < ng; ++j) {
    for (size_t k = 0; k < p; ++k) mx[j + ng * k] /= d.nj[j];
    my[j] /= d.nj[j];
  }
  std::vector<double> xt(n * p), yt(n);
  for (size_t i = 0; i < n; ++i) {
    const size_t j = static_cast<size_t>(d.group[i]);
    for (size_t k = 0; k < p; ++k) xt[i + n * k] = z[i + n * k] - c[j] * mx[j + ng * k];
    yt[i] = d.y[i] - c[j] * my[j];
  }
  const its::Qr f = its::qr(xt, static_cast<int>(n), static_cast<int>(p));
  if (f.bad >= 0) return false;
  beta = f.coef(yt);
  double rvir = 0.0;
  for (size_t i = 0; i < n; ++i) {
    double e = yt[i];
    for (size_t k = 0; k < p; ++k) e -= xt[i + n * k] * beta[k];
    rvir += e * e;
  }
  if (!(rvir > 0.0) || !std::isfinite(rvir)) return false;
  // log|X'V^-1 X| = 2 sum log|R_kk|, and R^-1 has the diagonal 1 / R_kk
  double logdetx = 0.0;
  for (size_t k = 0; k < p; ++k) logdetx -= 2.0 * std::log(std::fabs(f.ri[k + p * k]));

  const double df = d.reml ? static_cast<double>(n) - static_cast<double>(p)
                           : static_cast<double>(n);
  if (!(df > 0.0)) return false;
  sigma2 = rvir / df;
  const double twopi = 6.283185307179586;
  if (d.reml) {
    loglik = -0.5 * (df * std::log(twopi * sigma2) + logdetv + logdetx + df);
  } else {
    // profiled: r'V^-1 r / sigma2 = n at sigma2 = r'V^-1 r / n
    loglik = -0.5 * (static_cast<double>(n) * std::log(twopi * sigma2) +
                     logdetv + static_cast<double>(n));
  }
  if (!std::isfinite(loglik)) return false;
  cov = f.cov();
  for (double &v : cov) v *= sigma2;
  return true;
}

// The likelihood at lambda = exp(t) (t = -inf: lambda 0); -inf where the
// fit fails.
double prof(double t, const Dat &d) {
  std::vector<double> b, v;
  double s2 = 0.0, ll = 0.0;
  const double lam = std::isinf(t) ? 0.0 : std::exp(t);
  return at_lambda(lam, d, b, v, s2, ll) ? ll : -HUGE_VAL;
}

} // namespace

fit reml(const double *y, const double *x, size_t n, size_t p,
         const int *group, size_t ngroups, bool reml) {
  fit out;
  if (n == 0 || p == 0 || n > static_cast<size_t>(INT_MAX)) return out;
  for (size_t i = 0; i < n; ++i) {
    if (!std::isfinite(y[i])) out.why = 5;
  }
  for (size_t i = 0; i < n * p; ++i) {
    if (!std::isfinite(x[i])) out.why = 5;
  }
  if (out.why == 5) return out;
  // one group, or no group with two rows, leaves sigma_b and sigma_e not
  // separately identified (lme4 asks for fewer levels than observations)
  if (ngroups < 2 || ngroups >= n) {
    out.why = 2;
    return out;
  }
  // the fit is on the columns centred and scaled (dstd.h): the shift of a
  // column into the intercept and its units into its slope, mapped back at
  // the end, so that a year or a timestamp is fitted as well as its
  // deviations from the mean
  std::vector<double> z;
  const dstd::Std sd = dstd::make(x, n, p, false, z);
  out.alias = dstd::alias(x, n, p, false);
  if (!out.alias.empty() || p >= n) {
    out.why = 1;
    return out;
  }
  // y on the scale of its deviations when the intercept can take the shift
  std::vector<double> yc(y, y + n);
  double ym = 0.0;
  if (sd.i0 >= 0) {
    for (size_t i = 0; i < n; ++i) ym += y[i];
    ym /= static_cast<double>(n);
    for (double &e : yc) e -= ym;
  }
  Dat d{yc.data(), &z, n, p, ngroups, group, reml, std::vector<double>(ngroups, 0.0)};
  for (size_t i = 0; i < n; ++i) d.nj[static_cast<size_t>(group[i])] += 1.0;

  // the profile likelihood in t = log lambda: a grid over lambda from 1e-10
  // to 1e40 by factors of 10 brackets the maximum, golden sections narrow
  // it; a maximum at the top of the grid is refused (no ratio is reported
  // that the search stopped at), one at the bottom is compared with
  // lambda = 0, the boundary where sigma_b is 0
  const double l10 = std::log(10.0);
  const int lo10 = -10, hi10 = 40;
  int bi = -1;
  double bl = -HUGE_VAL;
  for (int k = lo10; k <= hi10; ++k) {
    const double l = prof(k * l10, d);
    if (l > bl) {
      bl = l;
      bi = k;
    }
  }
  if (bi < lo10) {
    out.why = 4;
    return out;
  }
  if (bi == hi10) {
    out.why = 3;
    return out;
  }
  double lo = (bi - 1) * l10, hi = (bi + 1) * l10;
  const double gr = 0.6180339887498949;
  double c = hi - gr * (hi - lo), e = lo + gr * (hi - lo);
  double fc = prof(c, d), fe = prof(e, d);
  for (int it = 0; it < 200 && (hi - lo) > 1e-10; ++it) {
    if (fc > fe) {
      hi = e;
      e = c;
      fe = fc;
      c = hi - gr * (hi - lo);
      fc = prof(c, d);
    } else {
      lo = c;
      c = e;
      fc = fe;
      e = lo + gr * (hi - lo);
      fe = prof(e, d);
    }
  }
  double best = (fc > fe) ? c : e, fb = std::fmax(fc, fe);
  if (bl > fb) {
    best = bi * l10;
    fb = bl;
  }
  double lam = std::exp(best);
  if (bi == lo10 && prof(-HUGE_VAL, d) >= fb) lam = 0.0;
  std::vector<double> b, v;
  double s2 = 0.0, ll = 0.0;
  if (!at_lambda(lam, d, b, v, s2, ll)) {
    out.why = 4;
    return out;
  }
  // back to the columns of x: the intercept takes the mean of y back, the
  // REML likelihood the log of the determinant of the map (2 sum log s_j)
  if (sd.i0 >= 0) b[static_cast<size_t>(sd.i0)] += ym;
  dstd::Map m(p);
  m.cols(sd, 0);
  m.back(b.data(), v.data());
  if (reml) {
    for (size_t k = 0; k < p; ++k) ll -= std::log(std::fabs(sd.s[k]));
    // orthogonalised columns: the map's determinant has U's diagonal too
    if (sd.orth) {
      for (size_t k = 0; k < p; ++k) ll -= std::log(std::fabs(sd.U[k + p * k]));
    }
  }
  out.se.assign(p, 0.0);
  for (size_t k = 0; k < p; ++k) out.se[k] = std::sqrt(v[k + p * k]);
  out.beta = b;
  out.lambda = lam;
  out.sigma2 = s2;
  out.loglik = ll;
  out.ok = true;
  return out;
}

} // namespace hlm
