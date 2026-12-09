// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, smoothing: rspfit(), regression splines of several
// predictors (Berk 2016, secs. 2.2.1-2.2.2): an additive truncated-power
// basis of degree 1 (piecewise linear) or 3 (cubic) in each column, on the
// scaled value z = (x - a) / s (a the minimum, s the range of the column),
// with knots at given values or at the quantiles j / (k + 1) (type 7),
// fitted by least squares (Householder QR) with the classical covariance
// sigma^2 (X'X)^-1 and t intervals for the fitted values.
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "svk.h"
#include "kutil.h"

namespace svk {

namespace {

inline std::size_t z(int i) { return static_cast<std::size_t>(i); }

struct Rb {
  int deg = 1;
  std::vector<double> a, s;               // the shift and scale of each column
  std::vector<std::vector<double>> kn;    // the knots on the scale of x
  int ncol() const {
    int c = 1;
    for (const auto &k : kn) c += deg + static_cast<int>(k.size());
    return c;
  }
};

// row i of the basis at the point x (p values, stride ld)
void brow(const Rb &b, const double *x, std::size_t ld, double *o) {
  int c = 0;
  o[c++] = 1.0;
  for (std::size_t j = 0; j < b.kn.size(); ++j) {
    const double v = (x[j * ld] - b.a[j]) / b.s[j];
    double p = 1.0;
    for (int d = 1; d <= b.deg; ++d) o[c++] = p *= v;
    for (double k : b.kn[j]) {
      const double t = std::max((x[j * ld] - k) / b.s[j], 0.0);
      o[c++] = b.deg == 1 ? t : t * t * t;
    }
  }
}

}  // namespace

bool k_rspfit(const Node &a, Node &out, std::string &err) {
  Mat x, nx;
  std::vector<double> y;
  int k = 0;
  double lev = 0;
  Rb b;
  if (!getm(a, "x", x, err) || !getv(a, "y", y, err) || !geti(a, "deg", b.deg, err, 1) || !geti(a, "k", k, err, 0) ||
      !getm(a, "newx", nx, err, false, true) || !getd(a, "level", lev, err, 0.0, 1.0)) {
    return false;
  }
  const int n = x.r, p = x.c;
  if (b.deg != 1 && b.deg != 3) {
    err = "`deg` must be 1 (piecewise linear) or 3 (cubic).";
    return false;
  }
  if (static_cast<int>(y.size()) != n) {
    err = msg("`y` must have one value per row of `x`, %d.", n);
    return false;
  }
  if (nx.r > 0 && nx.c != p) {
    err = msg("`newx` must have the %d columns of `x`.", p);
    return false;
  }
  if (!(lev > 0 && lev < 1)) {
    err = "`level` must be a number between 0 and 1.";
    return false;
  }
  const Node *kg = a.at("knots");
  if (kg && !(kg->k == Node::LIST ? static_cast<int>(kg->l.size()) == p : p == 1 && (kg->k == Node::NUM || kg->k == Node::INT))) {
    err = msg("`knots` must be a list of %d vectors of knots, one per column of `x`.", p);
    return false;
  }
  for (int j = 0; j < p; ++j) {
    std::vector<double> c(x.v.begin() + static_cast<long>(z(j) * z(n)), x.v.begin() + static_cast<long>(z(j + 1) * z(n)));
    const double lo = *std::min_element(c.begin(), c.end()), hi = *std::max_element(c.begin(), c.end());
    if (!(hi > lo)) {
      err = msg("column %d of `x` is constant.", j + 1);
      return false;
    }
    b.a.push_back(lo);
    b.s.push_back(hi - lo);
    std::vector<double> kj;
    if (kg) {
      kj = kg->k == Node::LIST ? kg->l[z(j)].d : kg->d;
    } else {
      for (int q = 1; q <= k; ++q) kj.push_back(quant(c, static_cast<double>(q) / (k + 1)));
    }
    std::sort(kj.begin(), kj.end());
    for (double e : kj) {
      if (!(e > lo && e < hi)) {
        err = msg("the knots of column %d must lie strictly inside the range of the column.", j + 1);
        return false;
      }
    }
    b.kn.push_back(kj);
  }
  const int q = b.ncol();
  if (n <= q) {
    err = msg("`x` must have more rows than the %d functions of the basis.", q);
    return false;
  }
  Mat X(n, q);
  std::vector<double> o(z(q));
  for (int i = 0; i < n; ++i) {
    brow(b, &x.v[z(i)], z(n), o.data());
    for (int c = 0; c < q; ++c) X(i, c) = o[z(c)];
  }
  std::vector<double> be;
  Mat V;
  if (!lsq(X, y, be) || !inv(tmul(X, X), V)) {
    err = "the basis is singular at these `x`: use fewer knots.";
    return false;
  }
  std::vector<double> fit(z(n)), sf(z(n)), se(z(q));
  double rss = 0;
  for (int i = 0; i < n; ++i) {
    double f = 0, v = 0;
    for (int c = 0; c < q; ++c) f += X(i, c) * be[z(c)];
    for (int c = 0; c < q; ++c) {
      kutil::intr(static_cast<double>(q));
      for (int d = 0; d < q; ++d) v += X(i, c) * V(c, d) * X(i, d);
    }
    fit[z(i)] = f;
    sf[z(i)] = v;
    rss += (y[z(i)] - f) * (y[z(i)] - f);
  }
  const double s2 = rss / (n - q);
  for (int i = 0; i < n; ++i) sf[z(i)] = std::sqrt(std::max(sf[z(i)], 0.0) * s2);
  for (int c = 0; c < q; ++c) se[z(c)] = std::sqrt(std::max(V(c, c), 0.0) * s2);
  std::vector<double> pf, ps;
  for (int i = 0; i < nx.r; ++i) {
    brow(b, &nx.v[z(i)], z(nx.r), o.data());
    double f = 0, v = 0;
    for (int c = 0; c < q; ++c) f += o[z(c)] * be[z(c)];
    for (int c = 0; c < q; ++c) {
      kutil::intr(static_cast<double>(q));
      for (int d = 0; d < q; ++d) v += o[z(c)] * V(c, d) * o[z(d)];
    }
    pf.push_back(f);
    ps.push_back(std::sqrt(std::max(v, 0.0) * s2));
  }
  out.add("coef", vec(be));
  out.add("se", vec(se));
  out.add("fit", vec(fit));
  out.add("sefit", vec(sf));
  out.add("pred", vec(pf));
  out.add("sepred", vec(ps));
  out.add("sigma", num(std::sqrt(s2)));
  out.add("df", ival(n - q));
  out.add("rss", num(rss));
  Node kn = list();
  for (int j = 0; j < p; ++j) kn.add("", vec(b.kn[z(j)]));
  out.add("knots", kn);
  out.add("shift", vec(b.a));
  out.add("scale", vec(b.s));
  return true;
}

}  // namespace svk
