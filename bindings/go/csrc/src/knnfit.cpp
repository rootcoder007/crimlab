// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, knnfit(): k nearest neighbours (Hastie, Tibshirani and
// Friedman 2009, section 13.3) for classes (the share of each class among
// the neighbours) or a number (their mean). Columns centred and divided by
// their standard deviation when scale (a constant column is left out);
// squared Euclidean distances summed term by term; every row at the k-th
// smallest distance (to 1e-12 of it) is a neighbour, so ties are kept.
// On the rows of x the fit leaves each row out of its own neighbours.
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "lrn2k.h"
#include "svk.h"

namespace knnk {
using svk::Mat;
using svk::Node;

struct M {
  Mat x;  // the training rows, as given
  std::vector<double> y, ctr, scl;  // scl 0: a column left out
  int k = 5, K = 0;  // K 0: a number
};

// The forecasts at the rows of z (loo: z is x, each row left out): K
// columns of class shares, or one of means.
Mat run(const M &m, const Mat &z, bool loo) {
  const int n = m.x.r, p = m.x.c;
  Mat X(n, p), Z(z.r, p), F(z.r, m.K ? m.K : 1);
  for (int j = 0; j < p; ++j) {
    const double s = m.scl[static_cast<std::size_t>(j)], c = m.ctr[static_cast<std::size_t>(j)];
    for (int i = 0; i < n; ++i) X(i, j) = s > 0 ? (m.x(i, j) - c) / s : 0;
    for (int i = 0; i < z.r; ++i) Z(i, j) = s > 0 ? (z(i, j) - c) / s : 0;
  }
  std::vector<double> d(static_cast<std::size_t>(n)), e;
  for (int r = 0; r < z.r; ++r) {
    for (int i = 0; i < n; ++i) {
      double s = 0;
      for (int j = 0; j < p; ++j) s += (X(i, j) - Z(r, j)) * (X(i, j) - Z(r, j));
      d[static_cast<std::size_t>(i)] = s;
    }
    if (loo) d[static_cast<std::size_t>(r)] = std::numeric_limits<double>::infinity();
    e = d;
    std::nth_element(e.begin(), e.begin() + (m.k - 1), e.end());
    const double dk = e[static_cast<std::size_t>(m.k - 1)], lim = dk + 1e-12 * std::max(dk, 1.0);
    int cnt = 0;
    for (int i = 0; i < n; ++i) {
      if (!(d[static_cast<std::size_t>(i)] <= lim)) continue;
      ++cnt;
      if (m.K) {
        F(r, static_cast<int>(m.y[static_cast<std::size_t>(i)])) += 1;
      } else {
        F(r, 0) += m.y[static_cast<std::size_t>(i)];
      }
    }
    for (int c = 0; c < F.c; ++c) F(r, c) /= cnt;
  }
  return F;
}

void fore(const M &m, const Mat &z, bool loo, Node &out, const char *pn, const char *cn) {
  const Mat F = run(m, z, loo);
  if (!m.K) {
    out.add(pn, svk::vec(F.v));
    return;
  }
  std::vector<double> c(static_cast<std::size_t>(z.r));
  for (int i = 0; i < z.r; ++i) c[static_cast<std::size_t>(i)] = lrn2k::amax(F, i);
  out.add(pn, svk::mnode(F));
  out.add(cn, svk::ivec(c));
}

}  // namespace knnk

namespace svk {

// knnfit: x (n x p), y (class codes 0..K-1 with task "class", numbers
// with "numeric"), k (1..n-1), scale, newx; or mdl and newx.
bool k_knnfit(const Node &a, Node &out, std::string &err) {
  using namespace knnk;
  M m;
  Mat z;
  if (has(a, "mdl")) {
    const Node *md = nullptr;
    int p = 0;
    double kk = 0, KK = 0;
    if (!lrn2k::mread(a, "knnfit", md, p, err) || !getm(*md, "x", m.x, err) || !getv(*md, "y", m.y, err) ||
        !getv(*md, "ctr", m.ctr, err) || !getv(*md, "scl", m.scl, err) || !getd(*md, "k", kk, err, 1, 1e9) ||
        !getd(*md, "K", KK, err, 0, 1e6))
      return false;
    m.k = static_cast<int>(kk);
    m.K = static_cast<int>(KK);
    bool ok = m.x.c == p && static_cast<int>(m.y.size()) == m.x.r && static_cast<int>(m.ctr.size()) == p &&
              static_cast<int>(m.scl.size()) == p && m.k < m.x.r && m.K != 1;
    for (double v : m.y) ok = ok && (!m.K || (v >= 0 && v < m.K && v == std::floor(v)));
    for (double v : m.scl) ok = ok && v >= 0;
    if (!ok) {
      err = "`mdl`: `x`, `y`, `ctr`, `scl`, `k` and `K` do not agree.";
      return false;
    }
    if (!lrn2k::newx(a, p, z, err)) return false;
    if (z.r == 0) {
      err = "`newx` must be a numeric matrix.";
      return false;
    }
    fore(m, z, false, out, m.K ? "prob" : "pred", "class");
    return true;
  }
  if (!getm(a, "x", m.x, err)) return false;
  const int n = m.x.r, p = m.x.c;
  const std::string task = lrn2k::gstr(a, "task", "class");
  if (task != "class" && task != "numeric") {
    err = "`task` must be \"class\" or \"numeric\".";
    return false;
  }
  if (task == "class") {
    std::vector<int> y;
    if (!lrn2k::ycode(a, "y", n, m.K, y, err)) return false;
    m.y.assign(y.begin(), y.end());
  } else {
    if (!getv(a, "y", m.y, err)) return false;
    if (static_cast<int>(m.y.size()) != n) {
      err = msg("`y` must have one value per row of `x`, %d.", n);
      return false;
    }
  }
  // in the words of R's checks: the range, then wholeness
  double kd = 0;
  if (!getd(a, "k", kd, err, -HUGE_VAL, HUGE_VAL)) return false;
  if (!(kd >= 1 && kd <= n - 1)) {
    err = msg("`k` must be between 1 and %d.", n - 1);
    return false;
  }
  if (kd != std::floor(kd)) {
    err = "`k` must be a whole number.";
    return false;
  }
  m.k = static_cast<int>(kd);
  bool scale = true;
  if (has(a, "scale") && !getb(a, "scale", scale, err)) return false;
  m.ctr.assign(static_cast<std::size_t>(p), 0.0);
  m.scl.assign(static_cast<std::size_t>(p), 1.0);
  bool any = false;
  for (int j = 0; scale && j < p; ++j) {
    m.ctr[static_cast<std::size_t>(j)] = 0;
    for (int i = 0; i < n; ++i) m.ctr[static_cast<std::size_t>(j)] += m.x(i, j);
    m.ctr[static_cast<std::size_t>(j)] /= n;
    m.scl[static_cast<std::size_t>(j)] = sdv(&m.x.v[static_cast<std::size_t>(j) * n], n);
  }
  for (double s : m.scl) any = any || s > 0;
  if (!any) {
    err = "every column of `x` is constant.";
    return false;
  }
  out.add("ctr", vec(m.ctr));
  out.add("scl", vec(m.scl));
  if (m.K) {
    fore(m, m.x, true, out, "prob", "class");
  } else {
    const Mat F = run(m, m.x, true);
    double s = 0;
    for (int i = 0; i < n; ++i) s += (F(i, 0) - m.y[static_cast<std::size_t>(i)]) * (F(i, 0) - m.y[static_cast<std::size_t>(i)]);
    out.add("fit", vec(F.v));
    out.add("mse", num(s / n));
  }
  if (!lrn2k::newx(a, p, z, err)) return false;
  if (z.r > 0) fore(m, z, false, out, m.K ? "pprob" : "pred", "pred");
  Node md = lrn2k::mhead("knnfit", p, a);
  md.add("k", ival(m.k));
  md.add("K", ival(m.K));
  md.add("ctr", vec(m.ctr));
  md.add("scl", vec(m.scl));
  md.add("x", mnode(m.x));
  md.add("y", vec(m.y));
  if (m.K) lrn2k::mlev(md, a, m.K);
  out.add("mdl", md);
  return true;
}

}  // namespace svk
