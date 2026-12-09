// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// lrperf() (R/lrperf.R): the Brier score, the AUC with its DeLong
// interval, the DET points and their equal error rate, the rates of
// misleading evidence and the bounds, shared by the R package
// (src/rk.cpp) and the command line (cli/jfra.inc).
#ifndef CLAB_LPF_H
#define CLAB_LPF_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "crimlab.h"

namespace lpf {

using Dvec = std::vector<double>;

// mean() of doubles: a long double sum over n, then the mean of the
// residuals.
inline double mean(const Dvec &x) {
  const long double n = static_cast<long double>(x.size());
  long double s = 0;
  for (double e : x) s += e;
  s /= n;
  if (std::isfinite(static_cast<double>(s))) {
    long double t = 0;
    for (double e : x) t += e - s;
    s += t / n;
  }
  return static_cast<double>(s);
}

// stats::var(): the mean as above, the squares summed in long double.
inline double var(const Dvec &x) {
  const double m = mean(x);
  long double s = 0;
  for (double e : x) s += static_cast<long double>(e - m) * (e - m);
  return static_cast<double>(s / static_cast<long double>(x.size() - 1));
}

// mean() of a logical vector: the count over n in long double.
template <class F>
inline double share(const Dvec &x, F f) {
  long double s = 0;
  for (double e : x) s += f(e) ? 1 : 0;
  return static_cast<double>(s / static_cast<long double>(x.size()));
}

// .lpauc(): the Mann-Whitney AUC of same s over different d and its
// DeLong interval at the normal quantile z: r = auc, lo, hi.
inline void auc(const Dvec &s, const Dvec &d, double z, double r[3]) {
  const std::size_t ns = s.size(), nd = d.size();
  Dvec psi(ns * nd);
  for (std::size_t j = 0; j < nd; ++j) {
    for (std::size_t i = 0; i < ns; ++i) psi[j * ns + i] = (s[i] > d[j] ? 1 : 0) + 0.5 * (s[i] == d[j] ? 1 : 0);
  }
  const double a = mean(psi);
  // rowMeans() and colMeans(): long double sums over n
  Dvec v(ns), w(nd);
  for (std::size_t i = 0; i < ns; ++i) {
    long double t = 0;
    for (std::size_t j = 0; j < nd; ++j) t += psi[j * ns + i];
    v[i] = static_cast<double>(t / static_cast<long double>(nd));
  }
  for (std::size_t j = 0; j < nd; ++j) {
    long double t = 0;
    for (std::size_t i = 0; i < ns; ++i) t += psi[j * ns + i];
    w[j] = static_cast<double>(t / static_cast<long double>(ns));
  }
  const double vs = ns > 1 ? var(v) / static_cast<double>(ns) : 0;
  const double vd = nd > 1 ? var(w) / static_cast<double>(nd) : 0;
  const double se = std::sqrt(vs + vd);
  r[0] = a;
  r[1] = std::max(0.0, a - z * se);
  r[2] = std::min(1.0, a + z * se);
}

// .lpdet(): log10 of every distinct ratio with -Inf and Inf at the ends,
// the false positive and false negative rates there.
inline void det(const Dvec &s, const Dvec &d, Dvec &dl, Dvec &fp, Dvec &fn) {
  Dvec t(s);
  t.insert(t.end(), d.begin(), d.end());
  std::sort(t.begin(), t.end());
  t.erase(std::unique(t.begin(), t.end()), t.end());
  dl = {-HUGE_VAL};
  fp = {1};
  fn = {0};
  for (double u : t) {
    dl.push_back(std::log10(u));
    fp.push_back(share(d, [u](double e) { return e >= u; }));
    fn.push_back(share(s, [u](double e) { return e < u; }));
  }
  dl.push_back(HUGE_VAL);
  fp.push_back(0);
  fn.push_back(1);
}

// .lpeer(): the equal error rate of the lower convex hull of the points
// (fp, fn).
inline double eer(const Dvec &fp, const Dvec &fn) {
  std::vector<std::size_t> o(fp.size());
  for (std::size_t i = 0; i < o.size(); ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t i, std::size_t j) {
    return fp[i] < fp[j] || (fp[i] == fp[j] && -fn[i] < -fn[j]);
  });
  Dvec x, y;
  for (std::size_t q : o) {
    const double xi = fp[q], yi = fn[q];
    while (x.size() >= 2) {
      const std::size_t a = x.size() - 2, b = x.size() - 1;
      if ((x[b] - x[a]) * (yi - y[a]) - (y[b] - y[a]) * (xi - x[a]) <= 0) {
        x.pop_back();
        y.pop_back();
      } else {
        break;
      }
    }
    x.push_back(xi);
    y.push_back(yi);
  }
  for (std::size_t j = 0; j < x.size(); ++j) {
    const double f = y[j] - x[j];
    if (f <= 0) {
      if (j == 0) return x[0];
      const double f0 = y[j - 1] - x[j - 1], t = f0 / (f0 - f);
      return x[j - 1] + t * (x[j] - x[j - 1]);
    }
  }
  return NAN;
}

struct Pf {
  double br = 0, a[3] = {0, 0, 0}, eer = 0;
  Dvec dl, fp, fn, bd, bs, rx, rn, rlo, rhi;
};

// lrperf() but for cllrmin() and lrcal(): s and d the same- and
// different-source ratios, p0 the prior, k the bounds, lv the level.
inline Pf perf(const Dvec &s, const Dvec &d, double p0, const Dvec &k, double lv) {
  Pf r;
  Dvec bs(s.size()), bd(d.size());
  for (std::size_t i = 0; i < s.size(); ++i) {
    const double p = p0 * s[i] / (p0 * s[i] + 1 - p0);
    bs[i] = (1 - p) * (1 - p);
  }
  for (std::size_t j = 0; j < d.size(); ++j) {
    const double p = p0 * d[j] / (p0 * d[j] + 1 - p0);
    bd[j] = p * p;
  }
  r.br = p0 * mean(bs) + (1 - p0) * mean(bd);
  auc(s, d, clab_qnorm((1 + lv) / 2), r.a);
  det(s, d, r.dl, r.fp, r.fn);
  r.eer = eer(r.fp, r.fn);
  double xs = 0, xd = 0;
  for (double v : s) xs += v < 1;
  for (double v : d) xd += v > 1;
  r.rx = {xs, xd};
  r.rn = {static_cast<double>(s.size()), static_cast<double>(d.size())};
  const double al = 1 - lv;
  for (int i = 0; i < 2; ++i) {
    const double x = r.rx[i], n = r.rn[i];
    r.rlo.push_back(x > 0 ? clab_qbeta(al / 2, x, n - x + 1, 1) : 0);
    r.rhi.push_back(x < n ? clab_qbeta(1 - al / 2, x + 1, n - x, 1) : 1);
  }
  for (double t : k) {
    r.bd.push_back(share(d, [t](double e) { return e >= t; }));
    r.bs.push_back(share(s, [t](double e) { return e <= 1 / t; }));
  }
  return r;
}

}  // namespace lpf

#endif
