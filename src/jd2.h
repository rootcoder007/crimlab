// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The helpers of R/jdg2.R (decisions against rules), shared by the R
// package (src/rk.cpp) and the command line (cli/jjdg2.inc).
#ifndef CLAB_JD2_H
#define CLAB_JD2_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "crimlab.h"

namespace jdg {

using Dvec = std::vector<double>;

// cunif(n, seed).
inline Dvec unif(std::size_t n, double seed) {
  Dvec u(n);
  if (n) clab_unif(seed, static_cast<int>(n), u.data());
  return u;
}
inline Dvec each(std::size_t n, double seed) {
  Dvec u = unif(n, seed);
  for (double &x : u) x = std::floor(x * 4503599627370496.0);
  return u;
}

// .j2bins(): bins 1..nb of x, ceiling(nb F(x)), equal values together.
inline std::vector<int> bins(const Dvec &x, const Dvec &w, int nb) {
  const std::size_t n = x.size();
  Dvec u(x);
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  Dvec cw(u.size(), 0.0);
  std::vector<std::size_t> k(n);
  for (std::size_t i = 0; i < n; ++i) {
    k[i] = static_cast<std::size_t>(std::lower_bound(u.begin(), u.end(), x[i]) - u.begin());
    cw[k[i]] += w[i];
  }
  for (std::size_t j = 1; j < cw.size(); ++j) cw[j] += cw[j - 1];
  std::vector<int> b(n);
  const double tot = cw.empty() ? 0 : cw.back();
  for (std::size_t i = 0; i < n; ++i) {
    const double v = std::ceil(nb * cw[k[i]] / tot - 1e-9);
    b[i] = static_cast<int>(std::fmin(nb, std::fmax(1.0, v)));
  }
  return b;
}

// .j2len(): leniency groups of decision-makers within cells (codes from
// 1); 0 for none. bad: the cells (from 1) without groups.
inline void len(const std::vector<int> &dm, const Dvec &rel, const std::vector<int> &cell, const Dvec &w, int q,
                int minj, std::vector<int> &g, std::vector<int> &bad) {
  const std::size_t n = dm.size();
  long long nd = 0;
  for (int d : dm) nd = std::max<long long>(nd, d);
  std::vector<long long> u(n);
  for (std::size_t i = 0; i < n; ++i) u[i] = (cell[i] - 1) * nd + dm[i];
  std::vector<long long> uc(u);
  std::sort(uc.begin(), uc.end());
  uc.erase(std::unique(uc.begin(), uc.end()), uc.end());
  Dvec ws(uc.size(), 0), rs(uc.size(), 0);
  std::vector<std::size_t> k(n);
  for (std::size_t i = 0; i < n; ++i) {
    k[i] = static_cast<std::size_t>(std::lower_bound(uc.begin(), uc.end(), u[i]) - uc.begin());
    ws[k[i]] += w[i];
    rs[k[i]] += w[i] * rel[i];
  }
  std::vector<int> gu(uc.size(), 0);
  bad.clear();
  std::size_t a = 0;
  while (a < uc.size()) {
    const long long cc = (uc[a] - 1) / nd;
    std::size_t b = a;
    std::vector<std::size_t> ii;
    while (b < uc.size() && (uc[b] - 1) / nd == cc) {
      if (ws[b] > 0) ii.push_back(b);
      ++b;
    }
    if (static_cast<int>(ii.size()) < minj) {
      bad.push_back(static_cast<int>(cc + 1));
    } else {
      std::stable_sort(ii.begin(), ii.end(), [&](std::size_t x, std::size_t y) {
        const double rx = rs[x] / ws[x], ry = rs[y] / ws[y];
        if (rx != ry) return rx > ry;
        return (uc[x] - 1) % nd < (uc[y] - 1) % nd;
      });
      const double J = static_cast<double>(ii.size());
      for (std::size_t p = 0; p < ii.size(); ++p) gu[ii[p]] = static_cast<int>(std::ceil(q * (p + 1.0) / J - 1e-9));
    }
    a = b;
  }
  g.assign(n, 0);
  for (std::size_t i = 0; i < n; ++i) g[i] = gu[k[i]];
}

// .j2at(), .j2inv(), .j2last() on knots (xs, ys).
inline double at(const Dvec &xs, const Dvec &ys, double x) {
  const std::size_t n = xs.size();
  if (std::isnan(x) || x < xs[0] - 1e-12 || x > xs[n - 1] + 1e-12) return NAN;
  x = std::fmin(std::fmax(x, xs[0]), xs[n - 1]);
  // findInterval(x, xs, rightmost.closed = TRUE)
  std::size_t j = static_cast<std::size_t>(std::upper_bound(xs.begin(), xs.end(), x) - xs.begin());
  if (j == n && x == xs[n - 1]) {
    j = n - 1;
    while (j > 1 && xs[j - 1] == x) --j;
  }
  if (j >= n) return ys[n - 1];
  return ys[j - 1] + (ys[j] - ys[j - 1]) * (x - xs[j - 1]) / (xs[j] - xs[j - 1]);
}
inline double inv(const Dvec &xs, const Dvec &ys, double v, bool down) {
  std::size_t j = 0;
  for (; j < ys.size(); ++j) {
    if (down ? ys[j] <= v + 1e-12 : ys[j] >= v - 1e-12) break;
  }
  if (j == ys.size()) return NAN;
  if (j == 0) return xs[0];
  const double d = ys[j] - ys[j - 1];
  const double f = d == 0 ? 1.0 : std::fmin(1.0, std::fmax(0.0, (v - ys[j - 1]) / d));
  return xs[j - 1] + f * (xs[j] - xs[j - 1]);
}
inline double last(const Dvec &xs, const Dvec &ys, double v) {
  if (ys.empty() || !(ys[0] <= v + 1e-12)) return NAN;
  std::size_t k = 0;
  for (std::size_t j = 0; j < ys.size(); ++j) {
    if (ys[j] <= v + 1e-12) k = j;
  }
  if (k == xs.size() - 1) return xs[k];
  return xs[k] + (xs[k + 1] - xs[k]) * (v - ys[k]) / (ys[k + 1] - ys[k]);
}

// .j2ci(): type-7 percentile limits of the finite values.
inline void ci(Dvec v, double level, double &lo, double &hi) {
  Dvec f;
  for (double x : v) {
    if (std::isfinite(x)) f.push_back(x);
  }
  if (f.size() < 2) {
    lo = hi = NAN;
    return;
  }
  std::sort(f.begin(), f.end());
  auto q = [&f](double p) {
    const double idx = 1 + (f.size() - 1) * p;
    const double l = std::floor(idx);
    const double h = idx - l;
    const double a = f[static_cast<std::size_t>(l) - 1];
    const double b = f[static_cast<std::size_t>(std::ceil(idx)) - 1];
    return h > 0 && b != a ? (1 - h) * a + h * b : a;
  };
  const double al = (1 - level) / 2;
  lo = q(al);
  hi = q(1 - al);
}

// .j2bw(): the replicate weights of the bootstrap of decision-makers
// (codes dm from 1) within cells, one vector per draw: .j2unit(), then
// .j2bc() on the stream of each draw.
inline std::vector<Dvec> bw(const std::vector<int> &dm, const std::vector<int> &cell, const Dvec &w, double nboot,
                            double seed) {
  const std::size_t n = dm.size();
  std::vector<Dvec> o;
  long long nd = 0;
  for (int d : dm) nd = std::max<long long>(nd, d);
  std::vector<long long> u(n);
  for (std::size_t i = 0; i < n; ++i) u[i] = (cell[i] - 1) * nd + dm[i];
  std::vector<long long> uc(u);
  std::sort(uc.begin(), uc.end());
  uc.erase(std::unique(uc.begin(), uc.end()), uc.end());
  std::vector<std::size_t> unit(n);
  for (std::size_t i = 0; i < n; ++i) {
    unit[i] = static_cast<std::size_t>(std::lower_bound(uc.begin(), uc.end(), u[i]) - uc.begin());
  }
  for (double e : each(static_cast<std::size_t>(nboot), seed)) {
    const Dvec uu = unif(uc.size(), e);
    std::vector<double> cnt(uc.size(), 0);
    std::size_t a = 0, pos = 0;
    while (a < uc.size()) {
      std::size_t b = a;
      while (b < uc.size() && (uc[b] - 1) / nd == (uc[a] - 1) / nd) ++b;
      const std::size_t gs = b - a;
      for (std::size_t t = 0; t < gs; ++t) {
        const double d = std::fmin(static_cast<double>(gs), std::floor(uu[pos + t] * gs) + 1);
        cnt[a + static_cast<std::size_t>(d) - 1] += 1;
      }
      pos += gs;
      a = b;
    }
    Dvec wb(n);
    for (std::size_t i = 0; i < n; ++i) wb[i] = w[i] * cnt[unit[i]];
    o.push_back(wb);
  }
  return o;
}

}  // namespace jdg

#endif
