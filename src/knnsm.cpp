// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, smoothing: knnsm(), the nearest-neighbour smoother (Berk
// 2016, sec. 2.5.1): the fitted value at z is the mean of y over the rows
// whose Euclidean distance to z is at most the k-th smallest distance
// (ties at it all kept, so the result does not depend on the row order).
// At a row of the data the row is its own neighbour. Also the trace of
// the smoother matrix (the degrees of freedom), the residual sum of
// squares and GCV. Time O(n (n + nz) p).
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "svk.h"

namespace svk {

namespace {

// the rows within the k-th smallest distance of z (row zi of zm)
std::vector<int> nbr(const Mat &x, const Mat &zm, int zi, int k, std::vector<double> &d) {
  for (int i = 0; i < x.r; ++i) {
    double s = 0.0;
    for (int j = 0; j < x.c; ++j) {
      const double e = x(i, j) - zm(zi, j);
      s += e * e;
    }
    d[static_cast<std::size_t>(i)] = s;
  }
  std::vector<double> t = d;
  std::nth_element(t.begin(), t.begin() + (k - 1), t.end());
  const double dk = t[static_cast<std::size_t>(k - 1)];
  std::vector<int> o;
  for (int i = 0; i < x.r; ++i) {
    if (d[static_cast<std::size_t>(i)] <= dk) o.push_back(i);
  }
  return o;
}

}  // namespace

bool k_knnsm(const Node &a, Node &out, std::string &err) {
  Mat x, z;
  std::vector<double> y;
  double span = 0.0;
  if (!getm(a, "x", x, err) || !getv(a, "y", y, err) || !getm(a, "newx", z, err, false, true)) return false;
  const int n = x.r;
  if (static_cast<int>(y.size()) != n || n < 2) {
    err = msg("`y` must have one value per row of `x`, at least two rows.");
    return false;
  }
  int k = 0;
  if (has(a, "k")) {
    if (!geti(a, "k", k, err, 1)) return false;
  } else {
    if (!getd(a, "span", span, err, 0.0, 1.0)) return false;
    k = std::max(1, static_cast<int>(std::floor(span * n + 0.5)));
  }
  if (k > n) {
    err = msg("`k` must be at most the %d rows.", n);
    return false;
  }
  if (z.r > 0 && z.c != x.c) {
    err = msg("`newx` must have the %d columns of `x`.", x.c);
    return false;
  }
  if (!cap(static_cast<double>(n) * (n + z.r) * x.c, 1e11, "the distances to compute", err)) return false;
  std::vector<double> d(static_cast<std::size_t>(n)), fit(static_cast<std::size_t>(n)), nn(fit.size());
  double df = 0.0, rss = 0.0;
  for (int i = 0; i < n; ++i) {
    const std::vector<int> o = nbr(x, x, i, k, d);
    double s = 0.0;
    for (int r : o) s += y[static_cast<std::size_t>(r)];
    fit[static_cast<std::size_t>(i)] = s / o.size();
    nn[static_cast<std::size_t>(i)] = static_cast<double>(o.size());
    df += 1.0 / o.size();  // S_ii: the row is among its own neighbours
    const double e = y[static_cast<std::size_t>(i)] - fit[static_cast<std::size_t>(i)];
    rss += e * e;
  }
  std::vector<double> pr;
  for (int i = 0; i < z.r; ++i) {
    const std::vector<int> o = nbr(x, z, i, k, d);
    double s = 0.0;
    for (int r : o) s += y[static_cast<std::size_t>(r)];
    pr.push_back(s / o.size());
  }
  out.add("fit", vec(fit));
  out.add("nn", ivec(nn));
  if (z.r > 0) out.add("pred", vec(pr));
  out.add("k", ival(k));
  out.add("df", num(df));
  out.add("rss", num(rss));
  out.add("gcv", num(df < n ? n * rss / ((n - df) * (n - df)) : NAN));
  // the data as given, for the plot
  out.add("x", *a.at("x"));
  out.add("y", *a.at("y"));
  return true;
}

}  // namespace svk
