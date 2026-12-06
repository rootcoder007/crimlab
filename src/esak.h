// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The arithmetic of smlci(), mnarsn(), hjkipw(), aipwx(), psmtch() and
// nbreg() (R/esta.R), shared by the R package (the kernels of eszk.h) and
// clab_jrun() (cli/jesta.inc), which check the arguments in R's words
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

//@@MORE@@
}  // namespace esak

#endif
