// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, learning: krrfit(), kernelised (kernel ridge) regression
// (Berk 2016, sec. 2.9): f(x) = b + sum_i alpha_i k(x, x_i) minimising
// |y - f|^2 + lambda alpha' K alpha (the squared norm of the kernel part),
// the intercept b not penalised, by kreg() with T = 1. Kernels: radial
// exp(-sigma |u - v|^2), ANOVA (sum_j exp(-sigma (u_j - v_j)^2))^degree
// (as kernlab's anovadot), linear u'v (ridge regression).
#include <cmath>
#include <cstring>
#include <string>
#include <vector>

#include "kreg.h"
#include "svk.h"
#include "kutil.h"

namespace svk {

namespace {

// kind 0 radial, 1 ANOVA, 2 linear; u row i of a (stride ra), v row j of b
double kern(int kind, double sg, int dg, const Mat &a, int i, const Mat &b, int j) {
  double s = 0;
  for (int c = 0; c < a.c; ++c) {
    const double d = a(i, c) - b(j, c);
    if (kind == 0) s += d * d;
    else if (kind == 1) s += std::exp(-sg * d * d);
    else s += a(i, c) * b(j, c);
  }
  if (kind == 0) return std::exp(-sg * s);
  return kind == 1 ? std::pow(s, dg) : s;
}

}  // namespace

bool k_krrfit(const Node &a, Node &out, std::string &err) {
  Mat x, nx;
  std::vector<double> y;
  double sg = 0;
  int dg = 1;
  if (!getm(a, "x", x, err) || !getv(a, "y", y, err) || !getm(a, "newx", nx, err, false, true) ||
      !geti(a, "degree", dg, err, 1)) {
    return false;
  }
  // sigma defaults to 1/p, as in the R function (one over the columns of x)
  if (has(a, "sigma")) {
    if (!getd(a, "sigma", sg, err, 0.0, HUGE_VAL)) return false;
  } else {
    sg = x.c > 0 ? 1.0 / x.c : 1.0;
  }
  std::string kc;
  if (!getch(a, "kern", {"radial", "anova", "linear"}, kc, err)) return false;
  const int kind = kc == "radial" ? 0 : kc == "anova" ? 1 : 2;
  if (kind < 2 && !(sg > 0)) {
    err = "`sigma` must be positive.";
    return false;
  }
  const int n = x.r;
  if (static_cast<int>(y.size()) != n) {
    err = msg("`y` must have one value per row of `x`, %d.", n);
    return false;
  }
  if (nx.r > 0 && nx.c != x.c) {
    err = msg("`newx` must have the %d columns of `x`.", x.c);
    return false;
  }
  if (!cap(n, 3000, "the rows of `x`", err)) return false;
  int mode = 2;
  double lam = 0;
  if (has(a, "lambda")) {
    if (!getd(a, "lambda", lam, err, 0.0, HUGE_VAL) || !(lam > 0)) {
      err = "`lambda` must be one positive number.";
      return false;
    }
    mode = 0;
  } else if (has(a, "df")) {
    if (!getd(a, "df", lam, err, 1.0, n)) return false;
    mode = 1;
  }
  Mat K(n, n), T(n, 1, 1.0);
  for (int j = 0; j < n; ++j) {
    kutil::intr(static_cast<double>(n));
    for (int i = j; i < n; ++i) K(i, j) = K(j, i) = kern(kind, sg, dg, x, i, x, j);
  }
  Kreg o;
  if (!kreg(K, T, y, mode, lam, o, err)) return false;
  std::vector<double> pr;
  for (int k = 0; k < nx.r; ++k) {
    double f = o.a[0];
    for (int i = 0; i < n; ++i) f += o.delta[static_cast<std::size_t>(i)] * kern(kind, sg, dg, nx, k, x, i);
    pr.push_back(f);
  }
  out.add("fit", vec(o.fit));
  out.add("pred", vec(pr));
  out.add("alpha", vec(o.delta));
  out.add("b", num(o.a[0]));
  out.add("lambda", num(o.lambda));
  out.add("df", num(o.df));
  out.add("rss", num(o.rss));
  out.add("gcv", num(o.gcv));
  Node g = list();
  g.add("lambda", vec(o.gl));
  g.add("df", vec(o.gd));
  g.add("gcv", vec(o.gg));
  out.add("grid", g);
  return true;
}

}  // namespace svk
