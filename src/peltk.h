// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The search of cpelt() (R/cpelt.R), shared by the R package (src/btm.cpp)
// and clab_jrun() (cli/jw6a.inc), which check the arguments in R's words
// first. mean() and cumsum() of R work in long double, and so do these.
// Header only.
#ifndef CLAB_PELTK_H
#define CLAB_PELTK_H

#include <cmath>
#include <cstddef>
#include <vector>

#include "frak.h"

namespace peltk {

// PELT for changes in the mean of y (known variance s2, penalty pen,
// segments of ms values at least): the cost f[n], the change points (the
// last index of each segment but the final one, from 1) and the mean of
// each segment.
struct Pelt {
  double cost = 0;
  std::vector<std::size_t> cp;
  std::vector<double> mn;
};
inline Pelt pelt(const std::vector<double> &y, double pen, double s2, double ms) {
  const std::size_t n = y.size();
  const double mu = frak::rmean(y);
  std::vector<double> s1(n + 1, 0.0), sq(n + 1, 0.0);
  long double a1 = 0, a2 = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const double v = y[i] - mu;
    a1 += v, a2 += static_cast<long double>(v) * v;
    s1[i + 1] = static_cast<double>(a1);
    sq[i + 1] = static_cast<double>(a2);
  }
  auto cst = [&](std::size_t s, std::size_t t) {
    const double d = s1[t] - s1[s];
    return (sq[t] - sq[s] - d * d / static_cast<double>(t - s)) / s2;
  };
  std::vector<double> f(n + 1, HUGE_VAL);
  std::vector<std::size_t> last(n + 1, 0), r{0}, k;
  f[0] = -pen;
  for (std::size_t t = 1; t <= n; ++t) {
    // which.min() over the candidates far enough from t
    bool any = false;
    for (std::size_t s : r) {
      if (static_cast<double>(t - s) < ms) continue;
      const double v = f[s] + cst(s, t) + pen;
      if (!any || v < f[t]) f[t] = v, last[t] = s, any = true;
    }
    if (!any) continue;
    // candidates still too close to t stay; the rest are pruned
    k.clear();
    for (std::size_t s : r) {
      if (static_cast<double>(t - s) < ms || f[s] + cst(s, t) <= f[t]) k.push_back(s);
    }
    if (static_cast<double>(t) <= static_cast<double>(n) - ms) k.push_back(t);
    r.swap(k);
  }
  Pelt o;
  o.cost = f[n];
  for (std::size_t t = n; t > 0;) {
    const std::size_t s = last[t];
    if (s > 0) o.cp.insert(o.cp.begin(), s);
    t = s;
  }
  std::size_t b = 0;
  for (std::size_t i = 0; i <= o.cp.size(); ++i) {
    const std::size_t e = i < o.cp.size() ? o.cp[i] : n;
    o.mn.push_back(frak::rmean(std::vector<double>(y.begin() + static_cast<long>(b), y.begin() + static_cast<long>(e))));
    b = e;
  }
  return o;
}

}  // namespace peltk

#endif
