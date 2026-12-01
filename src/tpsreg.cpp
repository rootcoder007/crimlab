// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, smoothing: tpsreg(), the thin-plate smoothing spline of a
// response on two predictors (Berk 2016, sec. 2.6.1; Wahba 1990, ch. 2;
// Green and Silverman 1994, ch. 7): f(t) = sum_i delta_i eta(|t - t_i|) +
// a0 + a1 t1 + a2 t2 with eta(r) = r^2 log(r) / (8 pi), minimising
// |y - f|^2 + lambda J(f), J the integral of f11^2 + 2 f12^2 + f22^2,
// by kreg() (src/kreg.cpp); lambda given, by degrees of freedom or GCV.
#include <cmath>
#include <string>
#include <vector>

#include "kreg.h"
#include "svk.h"

namespace svk {

namespace {

inline double eta(double r2) { return r2 > 0 ? r2 * std::log(r2) / (16.0 * 3.14159265358979323846) : 0.0; }

}  // namespace

bool k_tpsreg(const Node &a, Node &out, std::string &err) {
  Mat x, nx;
  std::vector<double> y;
  if (!getm(a, "x", x, err) || !getv(a, "y", y, err) || !getm(a, "newx", nx, err, false, true)) return false;
  const int n = x.r;
  if (x.c != 2 || (nx.r > 0 && nx.c != 2)) {
    err = "`x` (and `newx`) must have two columns.";
    return false;
  }
  if (static_cast<int>(y.size()) != n) {
    err = msg("`y` must have one value per row of `x`, %d.", n);
    return false;
  }
  if (!cap(n, 3000, "the rows of `x`", err)) return false;
  int mode = 2;
  double lam = 0;
  if (has(a, "lambda")) {
    if (!getd(a, "lambda", lam, err, 0.0, HUGE_VAL)) return false;
    if (!(lam > 0)) {
      err = "`lambda` must be positive.";
      return false;
    }
    mode = 0;
  } else if (has(a, "df")) {
    if (!getd(a, "df", lam, err, 3.0, n)) return false;
    mode = 1;
  }
  Mat E(n, n), T(n, 3);
  for (int i = 0; i < n; ++i) {
    T(i, 0) = 1.0, T(i, 1) = x(i, 0), T(i, 2) = x(i, 1);
    for (int j = 0; j < n; ++j) {
      const double d0 = x(i, 0) - x(j, 0), d1 = x(i, 1) - x(j, 1);
      E(i, j) = eta(d0 * d0 + d1 * d1);
    }
  }
  Kreg o;
  if (!kreg(E, T, y, mode, lam, o, err)) return false;
  std::vector<double> pr;
  for (int k = 0; k < nx.r; ++k) {
    double f = o.a[0] + o.a[1] * nx(k, 0) + o.a[2] * nx(k, 1);
    for (int i = 0; i < n; ++i) {
      const double d0 = nx(k, 0) - x(i, 0), d1 = nx(k, 1) - x(i, 1);
      f += o.delta[static_cast<std::size_t>(i)] * eta(d0 * d0 + d1 * d1);
    }
    pr.push_back(f);
  }
  out.add("fit", vec(o.fit));
  out.add("pred", vec(pr));
  out.add("delta", vec(o.delta));
  out.add("a", vec(o.a));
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
