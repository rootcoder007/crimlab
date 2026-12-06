// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// locqt() (R/locqt.R): location quotients of an areas by types table, their
// standard errors and limits, shared by the R package (src/rk.cpp) and the
// command line (cli/jplc.inc).
#ifndef CLAB_LQT_H
#define CLAB_LQT_H

#include <cmath>
#include <cstddef>
#include <vector>

#include "crimlab.h"

namespace lqt {

using Dvec = std::vector<double>;

// .lqbase() and the quotients of locqt(): n the nr x nc counts (by
// column); base 0 the table, 1 pop (pr one value per area), 2 ref (pr one
// per type); ci 0 delta, 1 exact (Clopper-Pearson); NaN for missing.
struct Lq {
  Dvec e, lq, s, lo, hi;
};
inline Lq lq(const Dvec &n, int nr, int nc, int base, const Dvec &pr, int ci, double lv) {
  const std::size_t R = static_cast<std::size_t>(nr), C = static_cast<std::size_t>(nc), N = R * C;
  std::vector<long double> rl(R, 0), cl(C, 0);
  long double tl = 0, sp = 0;
  for (std::size_t j = 0; j < C; ++j) {
    for (std::size_t i = 0; i < R; ++i) {
      rl[i] += n[i + R * j];
      cl[j] += n[i + R * j];
      tl += n[i + R * j];
    }
  }
  for (double x : pr) sp += x;
  const double tot = static_cast<double>(tl), spd = static_cast<double>(sp);
  bool known = spd <= 1 + 1e-8;
  for (double x : pr) known = known && x <= 1;
  Lq o;
  o.e.assign(N, 0);
  Dvec v(N), bt(N), q(N);
  for (std::size_t j = 0; j < C; ++j) {
    const double cc = static_cast<double>(cl[j]);
    for (std::size_t i = 0; i < R; ++i) {
      const std::size_t u = i + R * j;
      const double rr = static_cast<double>(rl[i]);
      if (base == 1) {
        q[u] = pr[i] / spd;
        o.e[u] = cc * q[u];
        v[u] = 1 / n[u] - 1 / cc;
        bt[u] = cc;
      } else if (base == 2) {
        q[u] = pr[j] / spd;
        o.e[u] = rr * q[u];
        v[u] = 1 / n[u] - 1 / rr + (known ? 0 * pr[j] : 1 / pr[j] - 1 / spd);
        bt[u] = rr;
      } else {
        q[u] = cc / tot;
        o.e[u] = rr * q[u];
        v[u] = 1 / n[u] - 1 / rr - 1 / cc - 1 / tot + 2 * n[u] / (rr * cc);
        bt[u] = rr;
      }
    }
  }
  const double a = 1 - lv, z = clab_qnorm(1 - a / 2);
  o.lq.assign(N, 0);
  o.s.assign(N, 0);
  o.lo.assign(N, 0);
  o.hi.assign(N, 0);
  for (std::size_t u = 0; u < N; ++u) {
    double l = n[u] / o.e[u];
    if (!std::isfinite(l)) l = NAN;
    o.lq[u] = l;
    o.s[u] = std::isnan(v[u]) ? NAN : std::sqrt(std::fmax(v[u], 0.0));
    if (std::isnan(l) || n[u] == 0) o.s[u] = NAN;
    if (ci == 0) {
      if (!std::isnan(l) && n[u] == 0) {
        o.lo[u] = 0;
        o.hi[u] = -std::log(a / 2) / o.e[u];
      } else {
        o.lo[u] = l * std::exp(-z * o.s[u]);
        o.hi[u] = l * std::exp(z * o.s[u]);
      }
    } else {
      const double m = bt[u], x = n[u];
      double lo = NAN, hi = NAN;
      if (m > 0) {
        lo = x > 0 ? clab_qbeta(a / 2, x, m - x + 1, 1) : 0;
        hi = x < m ? clab_qbeta(1 - a / 2, x + 1, m - x, 1) : 1;
      }
      o.lo[u] = std::isnan(l) ? NAN : lo / q[u];
      o.hi[u] = std::isnan(l) ? NAN : hi / q[u];
    }
  }
  return o;
}

}  // namespace lqt

#endif
