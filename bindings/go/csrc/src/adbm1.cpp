// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, learning: adbm1(), discrete AdaBoost.M1 (Freund and
// Schapire 1997; Berk 2016, sec. 6.2; Hastie, Tibshirani and Friedman
// 2009, Algorithm 10.1), the kernel of sgbst(fam = "adam1"): weights
// start at w_i / sum w; tree m (weighted Gini, depth at most `depth`, at
// least `minnode` rows a leaf) forecasts G_m, err_m its weighted error,
// alpha_m = log((1 - err_m) / err_m), and the weights of the rows it
// misclassifies are multiplied by exp(alpha_m) and all renormalised. The
// forecast is the class with the largest sum of alpha_m over the trees
// voting for it. Boosting stops when err_m >= 1/2 (the tree is dropped)
// or err_m = 0 (the tree is kept with alpha = log((1 - e) / e), e =
// 1e-10). Nothing random.
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "svk.h"

namespace svk {

namespace {

inline std::size_t z(int i) { return static_cast<std::size_t>(i); }

struct Tr {
  std::vector<int> var, lft, rgt, cls;  // var -1 at a leaf
  std::vector<double> cut;
};

double gini(const std::vector<double> &c, double t) {
  double s = 0;
  for (double e : c) s += e * e;
  return t > 0 ? t - s / t : 0.0;  // t (1 - sum p_k^2)
}

// grows the node of rows idx at depth dp; returns its index
int grow(const Mat &x, const std::vector<int> &k, int K, const std::vector<double> &w, std::vector<int> idx, int dp,
         int mxd, int mn, Tr &t) {
  std::vector<double> c(z(K), 0.0);
  double tot = 0;
  for (int i : idx) c[z(k[z(i)])] += w[z(i)], tot += w[z(i)];
  const int me = static_cast<int>(t.var.size());
  t.var.push_back(-1), t.lft.push_back(-1), t.rgt.push_back(-1), t.cut.push_back(0);
  t.cls.push_back(static_cast<int>(std::max_element(c.begin(), c.end()) - c.begin()));
  const double g0 = gini(c, tot);
  if (dp >= mxd || static_cast<int>(idx.size()) < 2 * mn || g0 <= 0) return me;
  int bj = -1;
  double bc = 0, bg = g0 - 1e-12 * tot;
  for (int j = 0; j < x.c; ++j) {
    std::sort(idx.begin(), idx.end(), [&](int a, int b) { return x(a, j) < x(b, j); });
    std::vector<double> cl(z(K), 0.0), cr = c;
    double tl = 0;
    for (std::size_t q = 0; q + 1 < idx.size(); ++q) {
      const int i = idx[q];
      cl[z(k[z(i)])] += w[z(i)], cr[z(k[z(i)])] -= w[z(i)], tl += w[z(i)];
      const int nl = static_cast<int>(q) + 1, nr = static_cast<int>(idx.size()) - nl;
      if (nl < mn || nr < mn || x(i, j) == x(idx[q + 1], j)) continue;
      const double g = gini(cl, tl) + gini(cr, tot - tl);
      if (g < bg) bg = g, bj = j, bc = 0.5 * (x(i, j) + x(idx[q + 1], j));
    }
  }
  if (bj < 0) return me;
  std::vector<int> L, R;
  for (int i : idx) (x(i, bj) <= bc ? L : R).push_back(i);
  t.var[z(me)] = bj, t.cut[z(me)] = bc;
  const int l = grow(x, k, K, w, L, dp + 1, mxd, mn, t);
  t.lft[z(me)] = l;
  const int r = grow(x, k, K, w, R, dp + 1, mxd, mn, t);
  t.rgt[z(me)] = r;
  return me;
}

int walk(const Tr &t, int off, const Mat &x, int i) {
  int nd = off;
  while (t.var[z(nd)] >= 0) nd = x(i, t.var[z(nd)]) <= t.cut[z(nd)] ? t.lft[z(nd)] : t.rgt[z(nd)];
  return t.cls[z(nd)];
}

}  // namespace

bool k_adbm1(const Node &a, Node &out, std::string &err) {
  Mat x, nx;
  std::vector<double> y, w0;
  int nt = 0, mxd = 0, mn = 0;
  if (!getm(a, "x", x, err) || !getv(a, "y", y, err) || !getv(a, "w", w0, err, false, true) ||
      !geti(a, "ntree", nt, err, 1) || !geti(a, "depth", mxd, err, 1) || !geti(a, "minnode", mn, err, 1) ||
      !getm(a, "newx", nx, err, false, true)) {
    return false;
  }
  const int n = x.r;
  if (static_cast<int>(y.size()) != n || (!w0.empty() && static_cast<int>(w0.size()) != n)) {
    err = msg("`y` (and `w`) must have one value per row of `x`, %d.", n);
    return false;
  }
  if (nx.r > 0 && nx.c != x.c) {
    err = msg("`newx` must have the %d columns of `x`.", x.c);
    return false;
  }
  std::vector<int> k(z(n));
  int K = 0;
  for (int i = 0; i < n; ++i) {
    if (!(y[z(i)] >= 0) || y[z(i)] != std::floor(y[z(i)])) {
      err = "`y` must hold class codes 0, 1, ...";
      return false;
    }
    k[z(i)] = static_cast<int>(y[z(i)]);
    K = std::max(K, k[z(i)] + 1);
  }
  if (K < 2) {
    err = "`y` must have two classes at least.";
    return false;
  }
  std::vector<double> w(z(n), 1.0);
  if (!w0.empty()) w = w0;
  std::vector<int> idx;
  double ws = 0;
  for (int i = 0; i < n; ++i) {
    if (w[z(i)] < 0) {
      err = "`w` must hold weights from 0.";
      return false;
    }
    if (w[z(i)] > 0) idx.push_back(i), ws += w[z(i)];
  }
  if (!(ws > 0)) {
    err = "`w` must be positive in some row.";
    return false;
  }
  for (double &e : w) e /= ws;
  Tr t;
  std::vector<double> off, al, er, vt(z(n) * z(K), 0.0), vn(z(nx.r) * z(K), 0.0);
  std::vector<int> g(z(n));
  for (int m = 0; m < nt; ++m) {
    const int o = static_cast<int>(t.var.size());
    grow(x, k, K, w, idx, 0, mxd, mn, t);
    double e = 0;
    for (int i : idx) {
      g[z(i)] = walk(t, o, x, i);
      if (g[z(i)] != k[z(i)]) e += w[z(i)];
    }
    if (e >= 0.5) {
      t.var.resize(z(o)), t.lft.resize(z(o)), t.rgt.resize(z(o)), t.cut.resize(z(o)), t.cls.resize(z(o));
      break;
    }
    const double ee = std::max(e, 1e-10), am = std::log((1 - ee) / ee);
    off.push_back(o), al.push_back(am), er.push_back(e);
    for (int i = 0; i < n; ++i) vt[z(walk(t, o, x, i)) * z(n) + z(i)] += am;
    for (int i = 0; i < nx.r; ++i) vn[z(walk(t, o, nx, i)) * z(nx.r) + z(i)] += am;
    if (e == 0) break;
    double s = 0;
    for (int i : idx) {
      if (g[z(i)] != k[z(i)]) w[z(i)] *= std::exp(am);
      s += w[z(i)];
    }
    for (double &v : w) v /= s;
  }
  if (al.empty()) {
    err = "the first tree errs on half the weight or more: no boosting is possible.";
    return false;
  }
  std::vector<double> var(t.var.begin(), t.var.end()), lf(t.lft.begin(), t.lft.end()),
      rg(t.rgt.begin(), t.rgt.end()), cl(t.cls.begin(), t.cls.end());
  Node vm = vec(vt), pm = vec(vn);
  vm.dim = {n, K};
  if (nx.r > 0) pm.dim = {nx.r, K};
  out.add("alpha", vec(al));
  out.add("err", vec(er));
  out.add("votes", vm);
  out.add("pvotes", pm);
  out.add("off", ivec(off));
  out.add("var", ivec(var));
  out.add("cut", vec(t.cut));
  out.add("lft", ivec(lf));
  out.add("rgt", ivec(rg));
  out.add("cls", ivec(cl));
  return true;
}

// predict.adbm1(): the votes, one column per class, of the stored trees at
// the rows of x, each tree adding its alpha in turn.
bool k_adbvot(const Node &a, Node &out, std::string &err) {
  Mat x;
  std::vector<double> off, var, cut, lft, rgt, cls, al;
  int K = 0;
  if (!getv(a, "off", off, err) || !getv(a, "var", var, err) || !getv(a, "cut", cut, err) ||
      !getv(a, "lft", lft, err) || !getv(a, "rgt", rgt, err) || !getv(a, "cls", cls, err) ||
      !getv(a, "alpha", al, err) || !getm(a, "z", x, err) || !geti(a, "K", K, err, 1)) {
    return false;
  }
  Tr t;
  // whole numbers sent as doubles; MSVC rejects the implicit conversion
  const auto toi = [](const std::vector<double> &d) {
    std::vector<int> r(d.size());
    for (std::size_t i = 0; i < d.size(); i++) r[i] = static_cast<int>(d[i]);
    return r;
  };
  t.var = toi(var);
  t.lft = toi(lft);
  t.rgt = toi(rgt);
  t.cls = toi(cls);
  t.cut = cut;
  std::vector<double> v(z(x.r) * z(K), 0.0);
  for (std::size_t m = 0; m < al.size(); ++m) {
    for (int i = 0; i < x.r; ++i) v[z(walk(t, static_cast<int>(off[m]), x, i)) * z(x.r) + z(i)] += al[m];
  }
  Node vm = vec(v);
  vm.dim = {x.r, K};
  out.add("votes", vm);
  return true;
}

}  // namespace svk
