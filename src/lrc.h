// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// lrcce() (R/lrc.R): the unit long-run effects and their mean group
// estimates, shared by the R package (src/rk.cpp) and the command line
// (cli/jspi.inc).
#ifndef CLAB_LRC_H
#define CLAB_LRC_H

#include <cmath>
#include <cstddef>
#include <vector>

namespace lrc {

using Dvec = std::vector<double>;
using Ivec = std::vector<std::size_t>;

// b the n units x p estimates (by column); xs the column sets of the
// terms, yl those of the lags of y. u gets n x (k + 1) (by column, phi
// last), mu the column means, se the mean group standard errors. False
// when a unit value is not finite.
inline bool lr(const double *b, std::size_t n, const std::vector<Ivec> &xs, const Ivec &yl, Dvec &u, Dvec &mu,
               Dvec &se) {
  // rowSums() in long double
  auto rs = [&](const Ivec &s, std::size_t i) {
    long double v = 0;
    for (std::size_t k : s) v += b[k * n + i];
    return static_cast<double>(v);
  };
  const std::size_t k = xs.size(), m = k + 1;
  u.assign(n * m, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    const double phi = 1 - rs(yl, i);
    for (std::size_t j = 0; j < k; ++j) u[j * n + i] = rs(xs[j], i) / phi;
    u[k * n + i] = phi;
  }
  for (double v : u) {
    if (!std::isfinite(v)) return false;
  }
  mu.assign(m, 0.0);
  se.assign(m, 0.0);
  for (std::size_t j = 0; j < m; ++j) {
    long double s = 0, q = 0;
    for (std::size_t i = 0; i < n; ++i) s += u[j * n + i];
    mu[j] = static_cast<double>(s / static_cast<long double>(n));
    for (std::size_t i = 0; i < n; ++i) {
      const double d = u[j * n + i] - mu[j];
      q += static_cast<long double>(d) * d;
    }
    se[j] = std::sqrt(static_cast<double>(q) / static_cast<double>(n * (n - 1)));
  }
  return true;
}

}  // namespace lrc

#endif
