// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The ratio and regression estimators of svyrat() (R/svyrat.R): the R
// package's kernel svrat (svla.cpp) and the command-line program
// (cli/jw6b.inc) both call these. Sums and means are R's: long double,
// the mean with its second pass. Nothing here knows about R.
#ifndef CLAB_SRAT_H
#define CLAB_SRAT_H

#include <cmath>
#include <cstddef>
#include <map>
#include <utility>
#include <vector>

namespace srat {

// The checked data of .sratd(): values, weights, the stratum h and the
// first-stage unit j of each row, and the population sizes fpc (hasf).
struct Sd {
  std::vector<double> y, x, w, fpc;
  std::vector<int> h, j;
  bool hasf = false;
};

// The refusals, in the words of the R function: none, `fpc` not constant
// within a stratum, `fpc` below the units of a stratum, a stratum of one
// unit with lonely "fail", `x` summing to 0, `x` constant.
enum { OK = 0, FPCVAR, FPCLOW, LONE, XZERO, XCONST };

inline double lsum(const std::vector<double> &x) {
  long double s = 0;
  for (double v : x) s += v;
  return static_cast<double>(s);
}
inline double lmean(const std::vector<double> &x) {
  long double s = 0;
  for (double v : x) s += v;
  s /= static_cast<long double>(x.size());
  if (std::isfinite(static_cast<double>(s))) {
    long double t = 0;
    for (double v : x) t += v - s;
    s += t / static_cast<long double>(x.size());
  }
  return static_cast<double>(s);
}
// var(): the mean, then the long double sum of squares over n - 1.
inline double lvar(const std::vector<double> &x) {
  const double m = lmean(x);
  long double s = 0;
  for (double v : x) s += static_cast<long double>(v - m) * (v - m);
  return static_cast<double>(s / static_cast<long double>(x.size() - 1));
}

// .sratv(): the design variance v of the total of u, and df, the units
// less the strata; lonely 0 fail, 1 certainty, 2 adjust.
inline int srvar(const std::vector<double> &u, const Sd &d, int lonely, double &v, double &df) {
  std::map<std::pair<int, int>, long double> tot;
  for (std::size_t i = 0; i < u.size(); ++i) tot[{d.h[i], d.j[i]}] += u[i];
  std::map<int, double> fh;
  if (d.hasf) {
    for (std::size_t i = 0; i < u.size(); ++i) {
      auto it = fh.find(d.h[i]);
      if (it == fh.end()) {
        fh[d.h[i]] = d.fpc[i];
      } else if (it->second != d.fpc[i]) {
        return FPCVAR;
      }
    }
  }
  std::map<int, std::vector<double>> by;
  std::vector<double> all;
  for (const auto &e : tot) {
    by[e.first.first].push_back(static_cast<double>(e.second));
    all.push_back(static_cast<double>(e.second));
  }
  const double ubar = lmean(all);
  double s = 0;
  for (const auto &e : by) {
    const std::vector<double> &us = e.second;
    const double nh = static_cast<double>(us.size());
    double f = 0;
    if (d.hasf) {
      const double big = fh[e.first];
      if (big < nh) return FPCLOW;
      f = nh / big;
    }
    if (us.size() == 1) {
      if (lonely == 0) return LONE;
      if (lonely == 2) s = s + (1 - f) * ((us[0] - ubar) * (us[0] - ubar));
    } else {
      const double m = lmean(us);
      std::vector<double> q(us.size());
      for (std::size_t i = 0; i < us.size(); ++i) q[i] = (us[i] - m) * (us[i] - m);
      s = s + (1 - f) * nh / (nh - 1) * lsum(q);
    }
  }
  v = s;
  df = static_cast<double>(all.size()) - static_cast<double>(by.size());
  return OK;
}

// An estimate: the slope (or ratio), the total and the mean (NaN without
// N) with their standard errors, the line b0 + b1 x, the weighted means
// xb and yb, the population mean xu of x and df.
struct Rat {
  double est[3], se[3], b0 = 0, b1 = 0, xb = 0, yb = 0, xu = 0, df = 0;
};

// .svyrat2(): the one-phase estimator, ratio (reg false) or regression,
// with the population total tx of x and the population size N (NaN when
// not given).
inline int rat1(const Sd &d, bool reg, double tx, double N, int lonely, Rat &r) {
  const std::size_t m = d.y.size();
  const bool hasN = !std::isnan(N);
  std::vector<double> t(m);
  for (std::size_t i = 0; i < m; ++i) t[i] = d.w[i] * d.y[i];
  const double wy = lsum(t);
  for (std::size_t i = 0; i < m; ++i) t[i] = d.w[i] * d.x[i];
  const double wx = lsum(t), nh = lsum(d.w), nk = hasN ? N : nh;
  std::vector<double> u1(m), u2(m);
  double tot;
  if (!reg) {
    if (wx == 0) return XZERO;
    r.b0 = 0;
    r.b1 = wy / wx;
    tot = r.b1 * tx;
    for (std::size_t i = 0; i < m; ++i) {
      const double e = d.y[i] - r.b1 * d.x[i];
      u1[i] = d.w[i] * e / wx;
      u2[i] = d.w[i] * e * tx / wx;
    }
  } else {
    const double xw = wx / nh, yw = wy / nh;
    for (std::size_t i = 0; i < m; ++i) t[i] = d.w[i] * ((d.x[i] - xw) * (d.x[i] - xw));
    const double sxx = lsum(t);
    if (sxx == 0) return XCONST;
    for (std::size_t i = 0; i < m; ++i) t[i] = d.w[i] * (d.x[i] - xw) * (d.y[i] - yw);
    r.b1 = lsum(t) / sxx;
    r.b0 = yw - r.b1 * xw;
    tot = wy + r.b0 * (nk - nh) + r.b1 * (tx - wx);
    for (std::size_t i = 0; i < m; ++i) {
      const double e = d.y[i] - r.b0 - r.b1 * d.x[i];
      u1[i] = d.w[i] * (d.x[i] - xw) * e / sxx;
      u2[i] = d.w[i] * e;
    }
  }
  double v1 = 0, v2 = 0, df = 0;
  int rc = srvar(u1, d, lonely, v1, df);
  if (rc == OK) rc = srvar(u2, d, lonely, v2, df);
  if (rc != OK) return rc;
  r.est[0] = r.b1;
  r.est[1] = tot;
  r.est[2] = hasN ? tot / N : NAN;
  r.se[0] = std::sqrt(v1);
  r.se[1] = std::sqrt(v2);
  r.se[2] = hasN ? std::sqrt(v2 / (N * N)) : NAN;
  r.xb = wx / nh;
  r.yb = wy / nh;
  r.xu = hasN ? tx / N : NAN;
  r.df = df;
  return OK;
}

// .sr2ph(): the two-phase ratio estimator from the first phase x1 and the
// population size N.
inline int rat2(const Sd &d, const std::vector<double> &x1, double N, Rat &r) {
  const double n1 = static_cast<double>(x1.size()), n2 = static_cast<double>(d.y.size());
  const double xb = lmean(d.x);
  if (xb == 0) return XZERO;
  const double yb = lmean(d.y), b = yb / xb;
  std::vector<double> e2(d.y.size());
  for (std::size_t i = 0; i < d.y.size(); ++i) {
    const double e = d.y[i] - b * d.x[i];
    e2[i] = e * e;
  }
  const double x1b = lmean(x1), tot = N * x1b * b;
  const double v = N * N * (1 - n1 / N) * lvar(d.y) / n1 + N * N * (1 - n2 / n1) * (lsum(e2) / (n2 - 1)) / n2;
  r.est[0] = b;
  r.est[1] = tot;
  r.est[2] = tot / N;
  r.se[0] = NAN;
  r.se[1] = std::sqrt(v);
  r.se[2] = std::sqrt(v) / N;
  r.b0 = 0;
  r.b1 = b;
  r.xb = xb;
  r.yb = yb;
  r.xu = x1b;
  r.df = n2 - 1;
  return OK;
}

}  // namespace srat

#endif
