// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The arithmetic of smlci() (R/esta.R), altz() and benm() (R/fac.R),
// shared by the R package (the kernels of eszk.h) and clab_jrun()
// (cli/jesta.inc, cli/jval.inc), which check the arguments in R's words
// first. The operations run in the order R ran them. Header only.
#ifndef CLAB_ESAK_H
#define CLAB_ESAK_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "crimlab.h"
#include "json.h"

namespace esak {

using clabj::NA;

// v[i], or v[0] when v has one value (R recycling a scalar).
inline double at(const std::vector<double> &v, std::size_t i) { return v.size() == 1 ? v[0] : v[i]; }

// One end of the mid-p interval of x of n by bisection (low: the lower).
inline double esbis(double x, double n, double a, bool low) {
  if ((low && x == 0) || (!low && x == n)) return low ? 0 : 1;
  double l = 0, h = 1;
  for (int k = 0; k < 200; ++k) {
    const double m = (l + h) / 2;
    if (m <= l || m >= h) break;
    const double f = low ? 0.5 * clab_dbinom(x, n, m) + clab_pbinom(x, n, m, 0)
                         : clab_pbinom(x - 1, n, m, 1) + 0.5 * clab_dbinom(x, n, m);
    if (low == (f < a / 2)) l = m;
    else h = m;
  }
  return (l + h) / 2;
}

// The limits of x of n by method m (0 wilson, 1 cp, 2 ac, 3 jeffreys,
// 4 midp, 5 garwood, 6 byar; n unused for a count).
inline void esci(int m, double x, double n, double a, double z, double &lo, double &hi) {
  if (m == 0 || m == 1) {
    const double p = x / n, e = n, xx = p * e;
    if (m == 1) {
      lo = xx > 0 ? clab_qbeta(a / 2, xx, e - xx + 1, 1) : 0;
      hi = xx < e ? clab_qbeta(1 - a / 2, xx + 1, e - xx, 1) : 1;
      return;
    }
    const double zz = clab_qnorm(1 - a / 2);
    const double mid = p + zz * zz / (2 * e), half = zz * std::sqrt(p * (1 - p) / e + zz * zz / (4 * (e * e)));
    // the limits the formula gives at 0 and n, up to rounding
    lo = x == 0 ? 0 : (mid - half) / (1 + zz * zz / e);
    hi = x == n ? 1 : (mid + half) / (1 + zz * zz / e);
  } else if (m == 2) {
    const double nt = n + z * z, pt = (x + z * z / 2) / nt, h = z * std::sqrt(pt * (1 - pt) / nt);
    lo = std::fmax(0, pt - h);
    hi = std::fmin(1, pt + h);
  } else if (m == 3) {
    lo = x > 0 ? clab_qbeta(a / 2, x + 0.5, n - x + 0.5, 1) : 0;
    hi = x < n ? clab_qbeta(1 - a / 2, x + 0.5, n - x + 0.5, 1) : 1;
  } else if (m == 4) {
    lo = esbis(x, n, a, true);
    hi = esbis(x, n, a, false);
  } else if (m == 5) {
    lo = x > 0 ? clab_qgamma(a / 2, x, 1) : 0;
    hi = clab_qgamma(1 - a / 2, x + 1, 1);
  } else {
    const double x1 = x + 1, l = x * std::pow(1 - 1 / (9 * x) - z / (3 * std::sqrt(x)), 3);
    lo = x > 0 ? std::fmax(0, l) : 0;
    hi = x1 * std::pow(1 - 1 / (9 * x1) + z / (3 * std::sqrt(x1)), 3);
  }
}

// smlci(): method m of esci() on x (of n when m < 5; over exposure e,
// none when e is empty) at a = 1 - level, scaled by per; NA rows stay NA.
inline void smlci(int m, const std::vector<double> &x, const std::vector<double> &n, const std::vector<double> &e,
                  double a, double per, std::vector<double> &es, std::vector<double> &lo, std::vector<double> &hi) {
  const std::size_t k = x.size();
  const bool bin = m < 5, he = !e.empty();
  const double z = clab_qnorm(1 - a / 2);
  es.assign(k, NA);
  lo.assign(k, NA);
  hi.assign(k, NA);
  for (std::size_t i = 0; i < k; ++i) {
    const double xi = x[i], ni = bin ? at(n, i) : 0, ei = he ? at(e, i) : 1;
    if (std::isnan(xi) || std::isnan(ni) || std::isnan(ei)) continue;
    double l = 0, h = 0;
    esci(m, xi, ni, a, z, l, h);
    const double sc = bin ? per : (he ? per / ei : 1);
    es[i] = (bin ? xi / ni : xi) * sc;
    lo[i] = l * sc;
    hi[i] = h * sc;
  }
}

// altz() (R/fac.R): model m (0 public, 1 private, 2 nonmfg) on the
// columns a = wc, re, ebit, eq, ta, tl (and sales but for m 2), of one
// length; z (NA where it is missing) and the zone (0 distress, 1 grey,
// 2 safe, -1 where z is missing). ta and tl from 0 down count as missing.
inline void altz(int m, const std::vector<std::vector<double>> &a, std::vector<double> &z, std::vector<int> &zone) {
  static const double w[3][7] = {{1.2, 1.4, 3.3, 0.6, 1.0, 1.81, 2.99},
                                 {0.717, 0.847, 3.107, 0.420, 0.998, 1.23, 2.90},
                                 {6.56, 3.26, 6.72, 1.05, 0, 1.10, 2.60}};
  const std::size_t k = a[0].size();
  z.assign(k, NA);
  zone.assign(k, -1);
  for (std::size_t i = 0; i < k; ++i) {
    const double ta = a[4][i] <= 0 ? NA : a[4][i], tl = a[5][i] <= 0 ? NA : a[5][i];
    double v = w[m][0] * a[0][i] / ta + w[m][1] * a[1][i] / ta + w[m][2] * a[2][i] / ta + w[m][3] * a[3][i] / tl;
    if (m != 2) v = v + w[m][4] * a[6][i] / ta;
    if (std::isnan(v)) continue;
    z[i] = v;
    zone[i] = v > w[m][6] ? 2 : (v >= w[m][5] ? 1 : 0);
  }
}

// .facyoy(): the ratio of each year to the year before (inv: of the year
// before to it); NA where it does not exist.
inline std::vector<double> facyoy(const std::vector<double> &v, bool inv) {
  std::vector<double> r(v.size() - 1, NA);
  for (std::size_t t = 1; t < v.size(); ++t) {
    if (!std::isfinite(v[t]) || !std::isfinite(v[t - 1])) continue;
    const double q = inv ? v[t - 1] / v[t] : v[t] / v[t - 1];
    if (std::isfinite(q)) r[t - 1] = q;
  }
  return r;
}

// benm() (R/fac.R): the columns a = rec, sales, cogs, ca, ppe, ta, dep,
// sga, debt, ni, cfo of n >= 2 years; the eight indices ix (dsri gmi aqi
// sgi depi sgai tata lvgi), the M-score ms and the flag fl (-1 missing).
inline void benm(const std::vector<std::vector<double>> &a, double cut, std::vector<std::vector<double>> &ix,
                 std::vector<double> &ms, std::vector<int> &fl) {
  const std::size_t n = a[0].size();
  std::vector<std::vector<double>> s(7, std::vector<double>(n, NA));
  std::vector<double> tata(n - 1, NA);
  for (std::size_t t = 0; t < n; ++t) {
    const double sl = a[1][t];
    s[0][t] = a[0][t] / sl;
    s[1][t] = (sl - a[2][t]) / sl;
    s[2][t] = 1 - (a[3][t] + a[4][t]) / a[5][t];
    s[3][t] = sl;
    s[4][t] = a[6][t] / (a[6][t] + a[4][t]);
    s[5][t] = a[7][t] / sl;
    s[6][t] = a[8][t] / a[5][t];
    const double q = (a[9][t] - a[10][t]) / a[5][t];
    if (t > 0 && std::isfinite(q)) tata[t - 1] = q;
  }
  ix = {facyoy(s[0], false), facyoy(s[1], true),  facyoy(s[2], false), facyoy(s[3], false),
        facyoy(s[4], true),  facyoy(s[5], false), tata,                facyoy(s[6], false)};
  static const double w[8] = {0.920, 0.528, 0.404, 0.892, 0.115, -0.172, 4.679, -0.327};
  ms.assign(n - 1, NA);
  fl.assign(n - 1, -1);
  for (std::size_t t = 0; t + 1 < n; ++t) {
    double v = 0;
    for (int j = 0; j < 8; ++j) v = v + w[j] * ix[j][t];
    v = -4.84 + v;
    if (std::isnan(v)) continue;
    ms[t] = v;
    fl[t] = v > cut;
  }
}

}  // namespace esak

#endif
