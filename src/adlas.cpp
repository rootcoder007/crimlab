// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, learning: adlas(), the adaptive lasso (Zou 2006) and the
// lasso with penalty factors, for a numeric response: the path over
// lambda of
//   (1 / 2n) sum_i (y_i - a0 - x_i' b)^2 + lambda sum_j w_j |b_j|
// on the columns as given (not standardised), with w_j = |b~_j|^-gamma
// from initial estimates b~ (least squares by default) or given penalty
// factors; w_j = 0 leaves b_j unpenalised, an infinite weight (b~_j = 0)
// keeps b_j = 0. Cyclical coordinate descent with soft thresholding and
// warm starts (Friedman, Hastie and Tibshirani 2010); K-fold
// cross-validation on folds dealt from R's sample.int(n) after
// set.seed(seed). Berk (2016, sec. 2.8 and ch. 2 notes on penalised fits).
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "svk.h"

namespace svk {

namespace {

inline std::size_t z(int i) { return static_cast<std::size_t>(i); }

struct Path {
  std::vector<double> a0, b;  // nl intercepts; p x nl coefficients
  int pass = 0;
  bool conv = true;
};

// The path on rows r at the lambdas lam (decreasing), warm started.
void cdpath(const Mat &x, const std::vector<double> &y, const std::vector<int> &r, const std::vector<double> &w,
            const std::vector<double> &lam, double tol, int maxit, Path &o) {
  const int n = static_cast<int>(r.size()), p = x.c, nl = static_cast<int>(lam.size());
  std::vector<double> mx(z(p), 0.0), ss(z(p), 0.0), b(z(p), 0.0), res(z(n));
  double my = 0;
  for (int i = 0; i < n; ++i) my += y[z(r[z(i)])] / n;
  for (int j = 0; j < p; ++j) {
    for (int i = 0; i < n; ++i) mx[z(j)] += x(r[z(i)], j) / n;
    for (int i = 0; i < n; ++i) {
      const double d = x(r[z(i)], j) - mx[z(j)];
      ss[z(j)] += d * d / n;
    }
  }
  for (int i = 0; i < n; ++i) res[z(i)] = y[z(r[z(i)])] - my;
  o.a0.assign(z(nl), 0.0);
  o.b.assign(z(p) * z(nl), 0.0);
  for (int l = 0; l < nl; ++l) {
    for (;;) {
      double dmax = 0;
      for (int j = 0; j < p; ++j) {
        if (std::isinf(w[z(j)]) || ss[z(j)] == 0) continue;
        double g = 0;
        for (int i = 0; i < n; ++i) g += (x(r[z(i)], j) - mx[z(j)]) * res[z(i)] / n;
        const double u = g + ss[z(j)] * b[z(j)], t = lam[z(l)] * w[z(j)];
        const double nb = (u > t ? u - t : u < -t ? u + t : 0.0) / ss[z(j)];
        const double d = nb - b[z(j)];
        if (d != 0) {
          for (int i = 0; i < n; ++i) res[z(i)] -= d * (x(r[z(i)], j) - mx[z(j)]);
          b[z(j)] = nb;
          dmax = std::max(dmax, ss[z(j)] * d * d);
        }
      }
      if (++o.pass >= maxit) o.conv = false;
      if (dmax < tol || !o.conv) break;
    }
    double a = my;
    for (int j = 0; j < p; ++j) a -= mx[z(j)] * b[z(j)];
    o.a0[z(l)] = a;
    for (int j = 0; j < p; ++j) o.b[z(l) * z(p) + z(j)] = b[z(j)];
  }
}

}  // namespace

bool k_adlas(const Node &a, Node &out, std::string &err) {
  Mat x;
  std::vector<double> y, ini, pf, lam;
  double gam = 1, lmr = 0, tol = 0;
  int nl = 0, nf = 0, seed = 0, mxit = 0;
  if (!getm(a, "x", x, err) || !getv(a, "y", y, err) || !getd(a, "gamma", gam, err, 0.0, HUGE_VAL) ||
      !getv(a, "init", ini, err, false, true) || !getv(a, "pf", pf, err, false, true) ||
      !getv(a, "lambda", lam, err, false, true) || !geti(a, "nlam", nl, err, 1) ||
      !getd(a, "lmr", lmr, err, 0.0, 1.0) || !geti(a, "fold", nf, err, 0) || !geti(a, "seed", seed, err, 0) ||
      !getd(a, "tol", tol, err, 0.0, HUGE_VAL) || !geti(a, "maxit", mxit, err, 1)) {
    return false;
  }
  const int n = x.r, p = x.c;
  if (static_cast<int>(y.size()) != n || n < 3) {
    err = msg("`y` must have one value per row of `x`, %d, at least 3.", n);
    return false;
  }
  if ((!ini.empty() && static_cast<int>(ini.size()) != p) || (!pf.empty() && static_cast<int>(pf.size()) != p)) {
    err = msg("`init` and `pf` must have one value per column of `x`, %d.", p);
    return false;
  }
  if (nf == 1 || nf > n) {
    err = msg("`fold` must be 0 (no cross-validation) or from 2 to the %d rows.", n);
    return false;
  }
  std::vector<double> w(z(p));
  if (!pf.empty()) {
    for (int j = 0; j < p; ++j) {
      if (!(pf[z(j)] >= 0)) {
        err = "`pf` must hold numbers from 0.";
        return false;
      }
      w[z(j)] = pf[z(j)];
    }
  } else {
    if (ini.empty()) {
      Mat X(n, p + 1);
      for (int i = 0; i < n; ++i) {
        X(i, 0) = 1.0;
        for (int j = 0; j < p; ++j) X(i, j + 1) = x(i, j);
      }
      std::vector<double> b;
      if (n <= p + 1 || !lsq(X, y, b)) {
        err = "least squares, the default `init`, needs more rows than columns and no collinear column: give `init`.";
        return false;
      }
      ini.assign(b.begin() + 1, b.end());
    }
    for (int j = 0; j < p; ++j) w[z(j)] = ini[z(j)] == 0 ? HUGE_VAL : std::pow(std::fabs(ini[z(j)]), -gam);
  }
  std::vector<int> all(z(n));
  for (int i = 0; i < n; ++i) all[z(i)] = i;
  if (lam.empty()) {
    double my = 0, lmax = 0;
    for (double e : y) my += e / n;
    for (int j = 0; j < p; ++j) {
      if (!(w[z(j)] > 0) || std::isinf(w[z(j)])) continue;
      double mx = 0, g = 0;
      for (int i = 0; i < n; ++i) mx += x(i, j) / n;
      for (int i = 0; i < n; ++i) g += (x(i, j) - mx) * (y[z(i)] - my) / n;
      lmax = std::max(lmax, std::fabs(g) / w[z(j)]);
    }
    if (!(lmax > 0)) lmax = 1;
    for (int l = 0; l < nl; ++l) lam.push_back(nl == 1 ? lmax : lmax * std::pow(lmr, static_cast<double>(l) / (nl - 1)));
  } else {
    for (std::size_t l = 0; l < lam.size(); ++l) {
      if (!(lam[l] >= 0) || (l > 0 && lam[l] > lam[l - 1])) {
        err = "`lambda` must be decreasing numbers from 0.";
        return false;
      }
    }
  }
  if (!(lmr > 0)) {
    err = "`lmr` must be above 0.";
    return false;
  }
  nl = static_cast<int>(lam.size());
  Path f;
  cdpath(x, y, all, w, lam, tol, mxit, f);
  std::vector<double> dfs(z(nl), 0.0), cvm, cvs;
  for (int l = 0; l < nl; ++l)
    for (int j = 0; j < p; ++j) dfs[z(l)] += f.b[z(l) * z(p) + z(j)] != 0;
  std::vector<double> best;
  bool conv = f.conv;
  if (nf >= 2) {
    // folds: position q of sample.int(n) goes to fold q mod K
    rng g(seed);
    std::vector<int> pool = all, fo(z(n));
    for (int q = 0, m = n; q < n; ++q) {
      const int j = static_cast<int>(g.index(m));
      fo[z(pool[z(j)])] = q % nf;
      pool[z(j)] = pool[z(--m)];
    }
    std::vector<double> e(z(nf) * z(nl), 0.0);
    for (int k = 0; k < nf; ++k) {
      std::vector<int> tr, te;
      for (int i = 0; i < n; ++i) (fo[z(i)] == k ? te : tr).push_back(i);
      Path h;
      cdpath(x, y, tr, w, lam, tol, mxit, h);
      conv = conv && h.conv;
      for (int l = 0; l < nl; ++l) {
        double s = 0;
        for (int i : te) {
          double pr = h.a0[z(l)];
          for (int j = 0; j < p; ++j) pr += x(i, j) * h.b[z(l) * z(p) + z(j)];
          s += (y[z(i)] - pr) * (y[z(i)] - pr);
        }
        e[z(k) * z(nl) + z(l)] = s / te.size();
      }
    }
    int lmin = 0;
    for (int l = 0; l < nl; ++l) {
      double m = 0, v = 0;
      for (int k = 0; k < nf; ++k) m += e[z(k) * z(nl) + z(l)] / nf;
      for (int k = 0; k < nf; ++k) v += (e[z(k) * z(nl) + z(l)] - m) * (e[z(k) * z(nl) + z(l)] - m) / (nf - 1);
      cvm.push_back(m);
      cvs.push_back(std::sqrt(v / nf));
      if (m < cvm[z(lmin)]) lmin = l;
    }
    int l1 = lmin;
    for (int l = 0; l < lmin; ++l) {
      if (cvm[z(l)] <= cvm[z(lmin)] + cvs[z(lmin)]) {
        l1 = l;
        break;
      }
    }
    best = {static_cast<double>(lmin + 1), static_cast<double>(l1 + 1)};
  }
  Node bm = vec(f.b);
  bm.dim = {p, nl};
  out.add("lambda", vec(lam));
  out.add("a0", vec(f.a0));
  out.add("beta", bm);
  out.add("df", ivec(dfs));
  out.add("cvm", vec(cvm));
  out.add("cvse", vec(cvs));
  out.add("best", ivec(best));
  out.add("w", vec(w));
  out.add("init", vec(ini));
  out.add("conv", lgl(conv));
  return true;
}

}  // namespace svk
