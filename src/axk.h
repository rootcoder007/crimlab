// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The arithmetic of the exposure designs of R/apx2.R shared by the R
// package (src/bapx.cpp) and clab_jrun() (cli/jax2.inc, cli/jestb.inc),
// in R's order of operations. Header only.
#ifndef CLAB_AXK_H
#define CLAB_AXK_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <utility>
#include <vector>

namespace axk {

// .axrcs(): x and the k - 2 cubic terms of the restricted cubic spline at
// the knots t, column-major n x (k - 1); x alone for fewer than 3 knots.
inline std::vector<double> rcs(const std::vector<double> &x, const std::vector<double> &t, int &nc) {
  const std::size_t n = x.size(), k = t.size();
  nc = k < 3 ? 1 : static_cast<int>(k) - 1;
  std::vector<double> m(n * static_cast<std::size_t>(nc));
  for (std::size_t i = 0; i < n; ++i) m[i] = x[i];
  if (k < 3) return m;
  // pmax(u, 0)^3 as a product (u^3 is pow(), or powl() on x86-64, which
  // differ in the last bit); NA stays NA
  const auto p = [](double u) {
    const double v = std::isnan(u) || u > 0 ? u : 0.0;
    return v * v * v;
  };
  const double tk = t[k - 1], tk1 = t[k - 2], d = tk - t[0], d2 = d * d;
  for (std::size_t j = 0; j + 2 < k; ++j) {
    for (std::size_t i = 0; i < n; ++i) {
      m[(j + 1) * n + i] = (p(x[i] - t[j]) - p(x[i] - tk1) * (tk - t[j]) / (tk - tk1) +
                            p(x[i] - tk) * (tk1 - t[j]) / (tk - tk1)) /
                           d2;
    }
  }
  return m;
}

// x %% y of R (myfmod() of arithmetic.c): the remainder in long double.
inline double rmod(double x, double y) {
  const double q = x / y;
  const long double t = static_cast<long double>(x) - std::floor(q) * static_cast<long double>(y);
  return static_cast<double>(t - std::floor(t / y) * y);
}

// .axsec(): the sector (1..nb) of direction dir for sectors of width
// degrees from start, by the kernel's edges (paper: a direction on an
// edge falls in the sector below it). A missing direction is returned
// as it came out of %% (the caller writes its NA).
inline double sec(double dir, double width, double start, bool paper) {
  const double a = rmod(dir - start, 360);
  if (std::isnan(a)) return a;
  const double b = paper ? (a == 0 ? 0 : std::ceil(a / width) - 1) : std::floor(a / width);
  return std::min(b, std::nearbyint(360 / width) - 1) + 1;
}

// .axnwlag(): the bandwidth of Newey and West (1994) for the Bartlett
// kernel from the rows' scores sco (n x p, column-major), the units u
// (codes from 0, ng of them) and the days tv. rowSums() and sum() add in
// long double, the products are R's doubles.
inline double nwlag(const std::vector<double> &sco, std::size_t n, int p, const std::vector<int> &u, int ng,
                    const std::vector<double> &tv) {
  // ponytail: no rows is an error in R (0:NaN); 0 here
  if (n == 0 || ng < 1) return 0;
  const std::size_t pp = static_cast<std::size_t>(p);
  std::vector<double> h(n);
  for (std::size_t i = 0; i < n; ++i) {
    long double s = 0.0;
    for (std::size_t j = 0; j < pp; ++j) s += sco[j * n + i];
    h[i] = static_cast<double>(s);
  }
  std::vector<int> tab(static_cast<std::size_t>(ng), 0);
  for (int v : u) ++tab[static_cast<std::size_t>(v)];
  const double tt = *std::max_element(tab.begin(), tab.end());
  const int nn = static_cast<int>(std::floor(4 * std::pow(tt / 100, 2.0 / 9)));
  // match(paste(u, tv - j), paste(u, tv)): the first row of a unit and day
  std::map<std::pair<int, double>, std::size_t> key;
  for (std::size_t i = 0; i < n; ++i) key.emplace(std::make_pair(u[i], tv[i]), i);
  std::vector<double> sg;
  for (int j = 0; j <= nn; ++j) {
    long double s = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      const auto it = key.find(std::make_pair(u[i], tv[i] - j));
      if (it != key.end()) s += h[i] * h[it->second];
    }
    sg.push_back(static_cast<double>(s));
  }
  long double a = 0.0, b = 0.0;
  for (int j = 1; j <= nn; ++j) {
    a += j * sg[static_cast<std::size_t>(j)];
    b += sg[static_cast<std::size_t>(j)];
  }
  const double s1 = 2 * static_cast<double>(a), s0 = sg[0] + 2 * static_cast<double>(b);
  if (!std::isfinite(s1 / s0)) return 0;
  const double r = s1 / s0;
  return std::floor(1.1447 * std::pow(r * r, 1.0 / 3) * std::pow(tt, 1.0 / 3));
}

// .axdklag(): nwlag() of the one series of the scores sco (n x p) summed
// over the rows of each time tv (rowsum() adds in double, in row order).
inline double dklag(const std::vector<double> &sco, std::size_t n, int p, const std::vector<double> &tv) {
  std::vector<double> ut = tv;
  std::sort(ut.begin(), ut.end());
  ut.erase(std::unique(ut.begin(), ut.end()), ut.end());
  const std::size_t nt = ut.size(), pp = static_cast<std::size_t>(p);
  std::vector<double> h(nt * pp, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    const auto t = static_cast<std::size_t>(std::lower_bound(ut.begin(), ut.end(), tv[i]) - ut.begin());
    for (std::size_t j = 0; j < pp; ++j) h[j * nt + t] += sco[j * n + i];
  }
  return nwlag(h, nt, p, std::vector<int>(nt, 0), 1, ut);
}

}  // namespace axk

#endif
