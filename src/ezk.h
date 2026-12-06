// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Kernels of enfal() and the files after it in R/ (enforcement, queue and
// fitting helpers) on the svk table; included by rsfk.cpp. Sums in long
// double as R takes them.
#ifndef CLAB_EZK_H
#define CLAB_EZK_H

#include <algorithm>
#include <cmath>
#include <numeric>
#include <string>
#include <vector>

#include "svk.h"

namespace svk {

// R's sum(): long double accumulation.
inline double ezsum(const std::vector<double> &v) {
  long double s = 0;
  for (double x : v) s += x;
  return static_cast<double>(s);
}

// enfal(): w, total and f (one per site), checked in R; share, exact
// and int by largest remainders, ties to the earlier site.
bool k_enfal(const Node &a, Node &out, std::string &err) {
  std::vector<double> w, f;
  double tot = 0;
  if (!getv(a, "w", w, err) || !getv(a, "f", f, err) || !getd(a, "total", tot, err, 0, HUGE_VAL)) return false;
  const std::size_t n = w.size();
  if (f.size() != n) {
    err = msg("`min` must be one number or one per site, %d", static_cast<int>(n));
    return false;
  }
  const double sw = ezsum(w), h = tot - ezsum(f);
  std::vector<double> q(n), b(n), rem(n), sh(n), ex(n), in(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    q[i] = h * w[i] / sw;
    b[i] = std::floor(q[i] + 1e-9);
    rem[i] = q[i] - b[i];
  }
  const double left = h - ezsum(b);
  std::vector<std::size_t> o(n);
  std::iota(o.begin(), o.end(), 0);
  std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t y) { return -rem[x] < -rem[y]; });
  for (std::size_t j = 0; left > 0 && j < n && static_cast<double>(j) < std::floor(left); ++j) in[o[j]] = 1;
  for (std::size_t i = 0; i < n; ++i) {
    sh[i] = w[i] / sw;
    ex[i] = f[i] + q[i];
    in[i] = f[i] + b[i] + in[i];
  }
  out = list();
  out.add("share", vec(sh));
  out.add("exact", vec(ex));
  out.add("int", vec(in));
  return true;
}

}  // namespace svk

#endif
