// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, qrfor(): quantile regression forests (Meinshausen 2006,
// Journal of Machine Learning Research 7, 983-999) on the regression
// forest of rfor() (lrn::forest, rf.cpp), the same trees for the same
// settings and seed. Each tree b gives training row i the weight
// c_bi 1{l_b(i) = l_b(x)} / sum_j c_bj 1{l_b(j) = l_b(x)}, c_bi the times
// row i is in tree b's bag (honest trees: in its estimation half), so
// only the rows that formed a leaf weigh in it; the weights are averaged
// over the trees whose leaf holds a bag row. The conditional distribution
// function is the weighted share of y at or below a value; the quantile
// at tau the least y whose share reaches tau (to 1e-12).
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <string>
#include <vector>

#include "crimlab.h"
#include "kutil.h"
#include "learn.h"
#include "lrn2k.h"
#include "svk.h"

namespace qrfk {
using svk::Mat;
using svk::Node;

struct Fo {
  std::vector<double> off, var, lft, rgt, cut, val;  // the kept forest
  int p = 0;
  int nt() const { return static_cast<int>(off.size()) - 1; }
};

// The leaf (global node index) of tree t at row i of z.
int leaf(const Fo &f, const Mat &z, int i, int t) {
  int k = static_cast<int>(f.off[static_cast<std::size_t>(t)]);
  while (f.var[static_cast<std::size_t>(k)] >= 0) {
    const std::size_t u = static_cast<std::size_t>(k);
    k = static_cast<int>(z(i, static_cast<int>(f.var[u])) <= f.cut[u] ? f.lft[u] : f.rgt[u]);
  }
  return k;
}

// Quantiles (rows of z by tau) and weighted means from the leaves lx (n
// by B) of the training rows, their bag counts inb and outcomes y.
void qw(const Fo &f, const Mat &z, const Mat &lx, const Mat &inb, const std::vector<double> &y,
        const std::vector<double> &tau, Mat &q, std::vector<double> &mu) {
  const int n = lx.r, B = lx.c, nt = static_cast<int>(tau.size());
  std::vector<double> ls(f.off.empty() ? 0 : static_cast<std::size_t>(f.off.back()), 0.0);
  for (int t = 0; t < B; ++t) {
    for (int i = 0; i < n; ++i) ls[static_cast<std::size_t>(lx(i, t))] += inb(i, t);
  }
  std::vector<int> ord(static_cast<std::size_t>(n));
  std::iota(ord.begin(), ord.end(), 0);
  std::stable_sort(ord.begin(), ord.end(),
                   [&](int a, int b) { return y[static_cast<std::size_t>(a)] < y[static_cast<std::size_t>(b)]; });
  q = Mat(z.r, nt);
  mu.assign(static_cast<std::size_t>(z.r), 0.0);
  std::vector<double> w(static_cast<std::size_t>(n));
  for (int r = 0; r < z.r; ++r) {
    std::fill(w.begin(), w.end(), 0.0);
    int used = 0;
    for (int t = 0; t < B; ++t) {
      const int k = leaf(f, z, r, t);
      const double s = ls[static_cast<std::size_t>(k)];
      if (!(s > 0)) continue;
      ++used;
      for (int i = 0; i < n; ++i) {
        if (lx(i, t) == k) w[static_cast<std::size_t>(i)] += inb(i, t) / s;
      }
    }
    for (int i = 0; i < n; ++i) {
      w[static_cast<std::size_t>(i)] /= used;
      mu[static_cast<std::size_t>(r)] += w[static_cast<std::size_t>(i)] * y[static_cast<std::size_t>(i)];
    }
    for (int c = 0; c < nt; ++c) {
      double F = 0;
      int i = 0;
      for (; i < n - 1; ++i) {
        F += w[static_cast<std::size_t>(ord[static_cast<std::size_t>(i)])];
        if (F >= tau[static_cast<std::size_t>(c)] - 1e-12) break;
      }
      q(r, c) = y[static_cast<std::size_t>(ord[static_cast<std::size_t>(i)])];
    }
  }
}

}  // namespace qrfk

namespace qrfk {

// The forest of a kept model, checked so that every walk ends inside its
// tree: offsets rise, a split's column is one of the p, its children lie
// after it in its tree; lx are leaves of their trees, inb counts.
bool rdfo(const Node &m, int p, Fo &f, Mat &lx, Mat &inb, std::vector<double> &y, std::vector<double> &tau,
          std::string &err) {
  using namespace svk;
  if (!getv(m, "off", f.off, err) || !getv(m, "var", f.var, err) || !getv(m, "cut", f.cut, err) ||
      !getv(m, "lft", f.lft, err) || !getv(m, "rgt", f.rgt, err) || !getv(m, "val", f.val, err) ||
      !getv(m, "y", y, err) || !getv(m, "tau", tau, err) || !getm(m, "lx", lx, err) || !getm(m, "inb", inb, err))
    return false;
  f.p = p;
  const std::size_t nn = f.var.size();
  bool ok = f.off.size() >= 2 && f.off[0] == 0 && f.off.back() == static_cast<double>(nn) && f.cut.size() == nn &&
            f.lft.size() == nn && f.rgt.size() == nn && f.val.size() == nn && lx.r == static_cast<int>(y.size()) &&
            lx.c == f.nt() && inb.r == lx.r && inb.c == lx.c && lx.r >= 1;
  for (int t = 0; ok && t < f.nt(); ++t) {
    const double a = f.off[static_cast<std::size_t>(t)], b = f.off[static_cast<std::size_t>(t) + 1];
    ok = b > a;
    for (double k = a; ok && k < b; ++k) {
      const std::size_t u = static_cast<std::size_t>(k);
      const double v = f.var[u];
      ok = v == std::floor(v) && v >= -1 && v < p &&
           (v < 0 || (f.lft[u] > k && f.lft[u] < b && f.rgt[u] > k && f.rgt[u] < b && f.lft[u] == std::floor(f.lft[u]) &&
                      f.rgt[u] == std::floor(f.rgt[u])));
    }
    for (int i = 0; ok && i < lx.r; ++i) {
      const double k = lx(i, t);
      ok = k >= a && k < b && k == std::floor(k) && f.var[static_cast<std::size_t>(k)] < 0 && inb(i, t) >= 0;
    }
  }
  for (double t : tau) ok = ok && t > 0 && t < 1;
  if (!ok) err = "`mdl`: the forest, `lx`, `inb`, `y` or `tau` is malformed.";
  return ok;
}

// The kept model and the quantiles at z into out.
void put(const Fo &f, const Mat &z, const Mat &lx, const Mat &inb, const std::vector<double> &y,
         const std::vector<double> &tau, Node &out) {
  Mat q;
  std::vector<double> mu;
  qw(f, z, lx, inb, y, tau, q, mu);
  out.add("q", svk::mnode(q));
  out.add("mean", svk::vec(mu));
}

}  // namespace qrfk

namespace svk {

// qrfor: x (n x p), y (n), newx (rows to forecast; NULL: x), tau, and the
// settings of rfor(): ntree, mtry (NULL: min(ceil(sqrt(p) + 20), p)),
// minnode, frac, repl, hon, imb, seed, w; or mdl and newx.
bool k_qrfor(const Node &a, Node &out, std::string &err) {
  using namespace qrfk;
  Fo f;
  Mat x, z, lx, inb;
  std::vector<double> y, tau, w;
  int p = 0;
  if (has(a, "mdl")) {
    const Node *m = nullptr;
    if (!lrn2k::mread(a, "qrfor", m, p, err) || !rdfo(*m, p, f, lx, inb, y, tau, err) ||
        !lrn2k::newx(a, p, z, err))
      return false;
    if (z.r == 0) {
      err = "`newx` must be a numeric matrix.";
      return false;
    }
    put(f, z, lx, inb, y, tau, out);
    return true;
  }
  if (!getm(a, "x", x, err) || !getv(a, "y", y, err)) return false;
  const int n = x.r;
  p = x.c;
  if (n < 2) {
    err = "`x` must have at least two rows.";
    return false;
  }
  if (static_cast<int>(y.size()) != n) {
    err = msg("`y` must have one value per row of `x`, %d.", n);
    return false;
  }
  if (!lrn2k::newx(a, p, z, err)) return false;
  if (z.r == 0) z = x;
  if (!getv(a, "tau", tau, err)) return false;
  for (double t : tau) {
    if (!(t > 0 && t < 1)) {
      err = "`tau` must be strictly between 0 and 1.";
      return false;
    }
  }
  lrn::Forest fs = {500, 0, 5, 1.0, 1, 1u, 0, 0.0};
  double fr = 1, ib = 0, sd = 1;
  bool repl = true, hon = false;
  if (!geti(a, "ntree", fs.ntree, err, 1) || !geti(a, "minnode", fs.minnode, err, 1) ||
      !getd(a, "frac", fr, err, 0, 1) || !getb(a, "repl", repl, err) || !getb(a, "hon", hon, err) ||
      !getd(a, "imb", ib, err, 0, 0.5) || !getd(a, "seed", sd, err, 0, 1e300))
    return false;
  fs.mtry = static_cast<int>(std::fmin(std::ceil(std::sqrt(p) + 20.0), p));
  if (has(a, "mtry") && !geti(a, "mtry", fs.mtry, err, 1)) return false;
  if (fs.mtry > p) {
    err = msg("`mtry` must be at most the %d columns of `x`.", p);
    return false;
  }
  if (!(fr > 0) || !(ib < 0.5)) {
    err = !(fr > 0) ? "`frac` must be above 0." : "`imb` must be below 0.5.";
    return false;
  }
  if (std::lround(fr * n) < (hon ? 2 : 1)) {
    err = "`frac` leaves too few rows in a bag.";
    return false;
  }
  if (!getv(a, "w", w, err, false, true)) return false;
  bool ok = w.empty() || static_cast<int>(w.size()) == n;
  for (double v : w) ok = ok && v > 0;
  if (!ok) {
    err = msg("`w` must be %d positive finite numbers.", n);
    return false;
  }
  fs.frac = fr;
  fs.repl = repl;
  fs.hon = hon;
  fs.imb = ib;
  fs.seed = static_cast<unsigned int>(std::fmod(sd, 4294967296.0));
  fs.w = w.empty() ? nullptr : w.data();
  const int nt = z.r;
  const double room = static_cast<double>(fs.ntree) * (2.0 * static_cast<double>(std::lround(fr * n)) + 1.0);
  if (!cap(room, INT_MAX, "the nodes of the forest", err) ||
      !cap(static_cast<double>(n) * fs.ntree, kutil::maxcell, "`ntree` times the rows of `x`", err))
    return false;
  const std::size_t nr = static_cast<std::size_t>(room);
  std::vector<int> off(static_cast<std::size_t>(fs.ntree) + 1), var(nr), lft(nr), rgt(nr), cb(static_cast<std::size_t>(n) * fs.ntree);
  std::vector<double> cut(nr), val(nr), pred(static_cast<std::size_t>(nt)), oob(static_cast<std::size_t>(n));
  std::vector<double> wk(static_cast<std::size_t>(lrn::fwork(n, p, nt)));
  std::vector<int> iw(static_cast<std::size_t>(lrn::fiwork(n, p, nt))), tr(static_cast<std::size_t>(n)), te(static_cast<std::size_t>(nt));
  std::iota(tr.begin(), tr.end(), 0);
  std::iota(te.begin(), te.end(), 0);
  lrn::Forest::Keep kp = {off.data(), var.data(), lft.data(), rgt.data(), cut.data(), val.data()};
  fs.keep = &kp;
  fs.inb = cb.data();
  const int rc = lrn::forest(x.v.data(), n, p, y.data(), tr.data(), n, z.v.data(), nt, te.data(), nt, fs, pred.data(),
                             oob.data(), wk.data(), iw.data());
  if (rc != CLAB_OK) {
    err = rc == CLAB_EINTR ? "" : "the forest settings are out of range.";
    return false;
  }
  const int nn = off.back();
  f.off.assign(off.begin(), off.end());
  f.var.assign(var.begin(), var.begin() + nn);
  f.lft.assign(lft.begin(), lft.begin() + nn);
  f.rgt.assign(rgt.begin(), rgt.begin() + nn);
  f.cut.assign(cut.begin(), cut.begin() + nn);
  f.val.assign(val.begin(), val.begin() + nn);
  f.p = p;
  lx = Mat(n, fs.ntree);
  inb = Mat(n, fs.ntree);
  for (int t = 0; t < fs.ntree; ++t) {
    for (int i = 0; i < n; ++i) {
      lx(i, t) = leaf(f, x, i, t);
      inb(i, t) = cb[static_cast<std::size_t>(t) * n + i];
    }
  }
  Node fo = list();
  fo.add("pred", vec(pred));
  fo.add("oob", vec(oob));
  Node fm = list();
  fm.add("off", ivec(f.off));
  fm.add("var", ivec(f.var));
  fm.add("cut", vec(f.cut));
  fm.add("lft", ivec(f.lft));
  fm.add("rgt", ivec(f.rgt));
  fm.add("val", vec(f.val));
  fm.add("p", ival(p));
  fo.add("mdl", fm);
  out.add("forest", fo);
  out.add("inb", mnode(inb));
  out.add("lx", mnode(lx));
  put(f, z, lx, inb, y, tau, out);
  Node m = lrn2k::mhead("qrfor", p, a, "V");
  m.add("tau", vec(tau));
  for (const char *k : {"off", "var", "cut", "lft", "rgt", "val"}) m.add(k, *fm.at(k));
  m.add("y", vec(y));
  m.add("lx", mnode(lx));
  m.add("inb", mnode(inb));
  out.add("mdl", m);
  return true;
}

}  // namespace svk
