// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Jackson networks, open (jacknw()) and closed (jackcl()), shared by the
// R package (src/rk.cpp) and the command line (cli/jw6a.inc). The callers
// check the arguments and keep the messages; this is the computation.
#ifndef CLAB_JKN_H
#define CLAB_JKN_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

#include "erk.h"
#include "kutil.h"

namespace jkn {

using V = std::vector<double>;

// Erlang C probability of waiting (.w6erc): erk::w6erc().
inline double erc(double r, double cc) { return erk::w6erc(r, cc); }

// x solving a x = b, a column-major k by k, by Gaussian elimination with
// partial pivoting; false when a pivot is below 1e-12 (singular).
inline bool gsolve(V a, V b, std::size_t k, V &x) {
  for (std::size_t j = 0; j < k; ++j) {
    std::size_t p = j;
    for (std::size_t i = j + 1; i < k; ++i) {
      if (std::fabs(a[i + j * k]) > std::fabs(a[p + j * k])) p = i;
    }
    if (std::fabs(a[p + j * k]) < 1e-12) return false;
    for (std::size_t m = 0; m < k; ++m) std::swap(a[j + m * k], a[p + m * k]);
    std::swap(b[j], b[p]);
    for (std::size_t i = j + 1; i < k; ++i) {
      const double f = a[i + j * k] / a[j + j * k];
      for (std::size_t m = j; m < k; ++m) a[i + m * k] -= f * a[j + m * k];
      b[i] -= f * b[j];
    }
  }
  x.assign(k, 0.0);
  for (std::size_t j = k; j-- > 0;) {
    double s = b[j];
    for (std::size_t m = j + 1; m < k; ++m) s -= a[j + m * k] * x[m];
    x[j] = s / a[j + j * k];
  }
  return true;
}

// jacknw(): the open network of arrivals gam, routing rt (k x k,
// column-major), rates mu and servers cc (k each). Returns -2 when I - rt
// is singular, the 0-based first node with rho >= 1, or -1; the columns
// of the table and the totals l and w in o.
struct Nw {
  V lam, r, rho, pw, lq, l, wq, w;
  double lt = 0, wt = 0;
};
inline long nw(const V &gam, const V &rt, const V &mu, const V &cc, Nw &o) {
  const std::size_t k = gam.size();
  long double sg = 0;
  for (double e : gam) sg += e;
  // t(I - rt), column-major
  V a(k * k);
  for (std::size_t i = 0; i < k; ++i) {
    kutil::intr(static_cast<double>(k));
    for (std::size_t j = 0; j < k; ++j) a[j + i * k] = (i == j ? 1.0 : 0.0) - rt[i + j * k];
  }
  if (!gsolve(a, gam, k, o.lam)) return -2;
  o.r.assign(k, 0);
  o.rho = o.pw = o.lq = o.l = o.wq = o.w = o.r;
  for (std::size_t i = 0; i < k; ++i) {
    o.r[i] = o.lam[i] / mu[i];
    o.rho[i] = o.r[i] / cc[i];
    if (o.rho[i] >= 1) return static_cast<long>(i);
  }
  long double sl = 0;
  for (std::size_t i = 0; i < k; ++i) {
    o.pw[i] = erc(o.r[i], cc[i]);
    o.lq[i] = o.pw[i] * o.rho[i] / (1 - o.rho[i]);
    o.l[i] = o.lq[i] + o.r[i];
    o.wq[i] = o.lq[i] / o.lam[i];
    o.w[i] = o.l[i] / o.lam[i];
    sl += o.l[i];
  }
  o.lt = static_cast<double>(sl);
  o.wt = static_cast<double>(sl / sg);
  return -1;
}

// jackcl(): the closed network of n customers, routing rt (rows summing
// to 1), rates mu and servers cc; false when some node cannot reach
// every other. The visit ratios v, the marginals marg (k x (n + 1)) and
// the columns x, l, w and util.
struct Cl {
  V v, marg, x, l, w, ut;
};
inline bool cl(const V &rt, const V &mu, const V &cc, std::size_t n, Cl &o) {
  const std::size_t k = mu.size();
  // t(I - rt) with its first row replaced by e1, column-major
  V a(k * k), b(k, 0.0);
  for (std::size_t i = 0; i < k; ++i) {
    kutil::intr(static_cast<double>(k));
    for (std::size_t j = 0; j < k; ++j) a[j + i * k] = (i == j ? 1.0 : 0.0) - rt[i + j * k];
  }
  for (std::size_t j = 0; j < k; ++j) a[0 + j * k] = j == 0 ? 1.0 : 0.0;
  b[0] = 1;
  bool ok = gsolve(a, b, k, o.v);
  for (std::size_t i = 0; ok && i < k; ++i) ok = o.v[i] > 1e-12;
  if (!ok) return false;
  V lr(k);
  double mx = -HUGE_VAL;
  for (std::size_t i = 0; i < k; ++i) {
    lr[i] = std::log(o.v[i] / mu[i]);
    mx = std::max(mx, lr[i]);
  }
  std::vector<V> f(k, V(n + 1));
  for (std::size_t i = 0; i < k; ++i) {
    V lf(n + 1);
    double m = -HUGE_VAL;
    for (std::size_t j = 0; j <= n; ++j) {
      const double dj = static_cast<double>(j);
      const double la = dj < cc[i] ? std::lgamma(dj + 1) : (dj - cc[i]) * std::log(cc[i]) + std::lgamma(cc[i] + 1);
      lf[j] = dj * (lr[i] - mx) - la;
      m = std::max(m, lf[j]);
    }
    for (std::size_t j = 0; j <= n; ++j) f[i][j] = std::exp(lf[j] - m);
  }
  o.marg.assign(k * (n + 1), 0);
  o.x.assign(k, 0);
  o.l = o.w = o.ut = o.x;
  for (std::size_t i = 0; i < k; ++i) {
    V g(n + 1, 0.0);
    g[0] = 1;
    for (std::size_t m = 0; m < k; ++m) {
      if (m == i) continue;
      V h(n + 1, 0.0);
      for (std::size_t t = 0; t <= n; ++t) {
        long double s = 0;
        for (std::size_t j = 0; j <= t; ++j) s += static_cast<long double>(g[j]) * f[m][t - j];
        h[t] = static_cast<double>(s);
      }
      g.swap(h);
    }
    long double tot = 0;
    V p(n + 1);
    for (std::size_t j = 0; j <= n; ++j) {
      p[j] = f[i][j] * g[n - j];
      tot += p[j];
    }
    long double sx = 0, sl = 0;
    for (std::size_t j = 0; j <= n; ++j) {
      p[j] = static_cast<double>(p[j] / tot);
      o.marg[i + j * k] = p[j];
      sx += static_cast<long double>(std::min(static_cast<double>(j), cc[i])) * p[j];
      sl += static_cast<long double>(j) * p[j];
    }
    o.x[i] = mu[i] * static_cast<double>(sx);
    o.l[i] = static_cast<double>(sl);
    o.w[i] = o.l[i] / o.x[i];
    o.ut[i] = o.x[i] / (mu[i] * cc[i]);
  }
  return true;
}

}  // namespace jkn

#endif
