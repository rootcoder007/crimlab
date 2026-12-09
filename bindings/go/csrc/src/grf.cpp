// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// grfsim(): conditional simulation of a Gaussian random field by kriging
// (Schabenberger and Gotway 2005, sec. 7.1-7.2.2, pp. 406-409): an
// unconditional simulation S at the data and target locations by the
// Cholesky factor of their joint covariance, then Z_c(s0) = p(s0; Z) +
// S(s0) - p(s0; S_m) with p the simple or ordinary kriging predictor from
// the data locations. Normal draws as R's rnorm() after set.seed(seed).
#include <algorithm>
#include <cmath>
#include <limits>

#include "kutil.h"
#include "sp4.h"

namespace svk {

namespace {

using sp4::z;

// The covariance c1 rho(h) of the model, plus c0 on the diagonal only.
double cov(int md, double h, double c1, double a) {
  const double r = h / a;
  if (md == 0) return c1 * std::exp(-r);
  if (md == 1) return r >= 1 ? 0.0 : c1 * (1 - 1.5 * r + 0.5 * r * r * r);
  return c1 * std::exp(-r * r);
}

}  // namespace

bool k_grfsim(const Node &a, Node &out, std::string &err) {
  std::vector<double> x, y, v, ax, ay, mu;
  if (!sp4::getxy(a, x, y, 2, err) || !getv(a, "v", v, err) || !getv(a, "ax", ax, err) || !getv(a, "ay", ay, err) ||
      !getv(a, "mean", mu, err, false, true)) {
    return false;
  }
  const int n = static_cast<int>(x.size()), m = static_cast<int>(ax.size());
  if (static_cast<int>(v.size()) != n || static_cast<int>(ay.size()) != m) {
    err = "`v` must have one value per data point, and the targets one x and one y each.";
    return false;
  }
  std::string mn, kn;
  double c0 = 0, c1 = 0, rg = 0;
  int ns = 0, sd = 0;
  if (!sp4::getsx(a, "model", "exponential spherical gaussian", mn, err) ||
      !getd(a, "nugget", c0, err, 0, HUGE_VAL) || !getd(a, "psill", c1, err, 0, HUGE_VAL) ||
      !getd(a, "range", rg, err, 0, HUGE_VAL) || !sp4::getsx(a, "krig", "ordinary simple", kn, err) ||
      !geti(a, "nsim", ns, err, 1) || !geti(a, "seed", sd, err, -2147483647)) {
    return false;
  }
  if (!(c1 > 0) || !(rg > 0)) {
    err = "the variogram needs a positive partial sill and range.";
    return false;
  }
  const bool sk = kn == "simple";
  if (sk && mu.size() != 1) {
    err = "simple kriging needs the known `mean` of the field.";
    return false;
  }
  const int N = n + m;
  if (!cap(static_cast<double>(N), 4000, "the data and target points together", err) ||
      !cap(static_cast<double>(m) * ns, kutil::maxcell, "targets times `nsim`", err)) {
    return false;
  }
  const int md = mn == "exponential" ? 0 : (mn == "spherical" ? 1 : 2);
  std::vector<double> px(x), py(y);
  px.insert(px.end(), ax.begin(), ax.end());
  py.insert(py.end(), ay.begin(), ay.end());
  Mat K(N, N);
  for (int i = 0; i < N; ++i) {
    for (int j = 0; j <= i; ++j) {
      const double c = cov(md, std::hypot(px[z(i)] - px[z(j)], py[z(i)] - py[z(j)]), c1, rg) + (i == j ? c0 : 0.0);
      K(i, j) = c;
      K(j, i) = c;
    }
  }
  for (int i = 0; i < N && !(c0 > 0); ++i) {
    for (int j = 0; j < i; ++j) {
      if (px[z(i)] == px[z(j)] && py[z(i)] == py[z(j)]) {
        err = "coincident points make the covariance matrix singular: they need a nugget.";
        return false;
      }
    }
  }
  Mat R;
  if (!chol(K, R)) {
    err = "the covariance matrix is not positive definite: coincident points need a nugget.";
    return false;
  }
  // kriging weights from the data to each target: simple, C L = c; or
  // ordinary, [C 1; 1' 0] [L; mu] = [c; 1]
  const int q = sk ? n : n + 1;
  Mat A(q, q), B(q, m), L;
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) A(i, j) = K(i, j);
    for (int t = 0; t < m; ++t) B(i, t) = K(i, n + t);
  }
  if (!sk) {
    for (int i = 0; i < n; ++i) {
      A(i, n) = 1;
      A(n, i) = 1;
    }
    for (int t = 0; t < m; ++t) B(n, t) = 1;
  }
  if (!solve(A, B, L)) {
    err = "the kriging system is singular.";
    return false;
  }
  const double s2 = c0 + c1, m0 = sk ? mu[0] : 0.0;
  std::vector<double> pr(z(m)), kv(z(m));
  for (int t = 0; t < m; ++t) {
    double p = 0, lc = 0;
    for (int i = 0; i < n; ++i) {
      p += L(i, t) * (v[z(i)] - m0);
      lc += L(i, t) * K(i, n + t);
    }
    pr[z(t)] = sk ? m0 + p : p;
    kv[z(t)] = s2 - lc - (sk ? 0.0 : L(n, t));
  }
  Mat S(m, ns);
  rng r(sd);
  std::vector<double> e(z(N)), u(z(N));
  for (int b = 0; b < ns; ++b) {
    for (int i = 0; i < N; ++i) e[z(i)] = r.norm();
    for (int i = 0; i < N; ++i) {
      double s = 0;
      for (int k = 0; k <= i; ++k) s += R(k, i) * e[z(k)];
      u[z(i)] = s;
    }
    for (int t = 0; t < m; ++t) {
      double p = 0;
      for (int i = 0; i < n; ++i) p += L(i, t) * u[z(i)];
      S(t, b) = pr[z(t)] + u[z(n + t)] - p;
    }
  }
  out.add("sim", mnode(S));
  out.add("pred", vec(pr));
  out.add("var", vec(kv));
  out.add("krig", str(kn));
  out.add("nsim", num(ns));
  // the targets, x and y in the columns
  Mat at(m, 2);
  for (int i = 0; i < m; ++i) {
    at(i, 0) = ax[static_cast<std::size_t>(i)];
    at(i, 1) = ay[static_cast<std::size_t>(i)];
  }
  out.add("at", mnode(at));
  return true;
}

}  // namespace svk
