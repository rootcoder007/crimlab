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
// at tau the least y whose share reaches tau (to 1e-12). Below, the
// linear quantile regression of qntreg() (svk.h).
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

#include "crimlab.h"
#include "dstd.h"
#include "kutil.h"
#include "learn.h"
#include "lrn2k.h"
#include "svk.h"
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

// qntreg() (R/qntreg.R): the exact minimiser of sum_i rho_tau(y_i - x_i'b)
// by the simplex method of its help, the fits at each tau and the
// bootstrap of the coefficients.
namespace svk {

namespace {

// The design X (n x p) on a well-conditioned basis: Q, orthonormal
// columns times sqrt(n), and T (p x p, row-major) with X b = Q g for
// b = T g. The columns are centred and scaled first (dstd.h) and then
// orthogonalised (Gram-Schmidt, twice), so that the simplex's tolerances
// and the covariance's Cholesky factors see columns of one size whatever
// the origin and units of X, and the fit is mapped back exactly; ok false
// when a column is, to 1e-7 of its length, a combination of those before
// it (the design is not of full rank). With case weights w the rows of Q
// are then multiplied by them: the weighted design diag(w) X is diag(w) Q
// T^-1, standardised before it is weighted, so that a large origin of a
// column is centred away whatever the weights (the rows times their
// weights have no constant column to centre on).
struct Qb {
  std::vector<double> Q, T;
  bool ok = false;
};

Qb qbase(const std::vector<double> &X, std::size_t n, std::size_t p, const std::vector<double> *w = nullptr) {
  Qb o;
  std::vector<double> z;
  const dstd::Std sd = dstd::make(X.data(), n, p, false, z);
  const double rn = std::sqrt(static_cast<double>(n));
  // z = Q R with R upper (column-major), Q orthonormal
  std::vector<double> R(p * p, 0.0);
  o.Q.assign(n * p, 0.0);
  for (std::size_t k = 0; k < p; ++k) {
    double *v = o.Q.data() + n * k;
    double n0 = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      v[i] = z[i + n * k];
      n0 += v[i] * v[i];
    }
    for (int pass = 0; pass < 2; ++pass) {
      for (std::size_t l = 0; l < k; ++l) {
        const double *u = o.Q.data() + n * l;
        double d = 0.0;
        for (std::size_t i = 0; i < n; ++i) d += u[i] * v[i];
        R[l + p * k] += d;
        for (std::size_t i = 0; i < n; ++i) v[i] -= d * u[i];
      }
    }
    double n1 = 0.0;
    for (std::size_t i = 0; i < n; ++i) n1 += v[i] * v[i];
    n1 = std::sqrt(n1);
    if (!(n1 > 1e-7 * std::sqrt(n0)) || !std::isfinite(n1)) return o;
    R[k + p * k] = n1;
    for (std::size_t i = 0; i < n; ++i) v[i] /= n1;
  }
  for (double &e : o.Q) e *= rn;
  if (w != nullptr) {
    for (std::size_t k = 0; k < p; ++k) {
      for (std::size_t i = 0; i < n; ++i) o.Q[i + n * k] *= (*w)[i];
    }
  }
  // T = (map of dstd) times (R / sqrt(n))^-1, column by column of R^-1
  std::vector<double> Ri(p * p, 0.0);
  for (std::size_t c = 0; c < p; ++c) {
    for (std::size_t i = c + 1; i-- > 0;) {
      double s = i == c ? 1.0 : 0.0;
      for (std::size_t l = i + 1; l <= c; ++l) s -= R[i + p * l] * Ri[l + p * c];
      Ri[i + p * c] = s / R[i + p * i];
    }
  }
  dstd::Map m(p);
  m.cols(sd, 0);
  o.T.assign(p * p, 0.0);
  for (std::size_t r = 0; r < p; ++r) {
    kutil::intr(static_cast<double>(p));
    for (std::size_t c = 0; c < p; ++c) {
      double s = 0.0;
      for (std::size_t l = 0; l < p; ++l) s += m.T[r * p + l] * Ri[l + p * c];
      o.T[r * p + c] = s * rn;
    }
  }
  o.ok = true;
  return o;
}

// b = T g for one fit (p values)
std::vector<double> tmap(const std::vector<double> &T, const std::vector<double> &g) {
  const std::size_t p = g.size();
  std::vector<double> b(p, 0.0);
  for (std::size_t r = 0; r < p; ++r) {
    kutil::intr(static_cast<double>(p));
    for (std::size_t c = 0; c < p; ++c) b[r] += T[r * p + c] * g[c];
  }
  return b;
}

Qlp qlp0(const std::vector<double> &X, std::size_t n, std::size_t p, const std::vector<double> &y, double tau,
         const std::vector<std::size_t> &h0);

}  // namespace

Qlp qlp(const std::vector<double> &X, std::size_t n, std::size_t p, const std::vector<double> &y, double tau,
        const std::vector<std::size_t> &h0, const std::vector<double> *w) {
  const Qb qb = qbase(X, n, p, w);
  if (!qb.ok) return Qlp();
  Qlp o = qlp0(qb.Q, n, p, y, tau, h0);
  if (o.ok) o.b = tmap(qb.T, o.b);
  return o;
}

namespace {

// The simplex itself, on a design of full column rank.
Qlp qlp0(const std::vector<double> &X, std::size_t n, std::size_t p, const std::vector<double> &y, double tau,
         const std::vector<std::size_t> &h0) {
  Qlp o;
  std::vector<std::size_t> h = h0;
  if (h.empty()) {
    std::vector<std::vector<double>> qv;
    for (std::size_t i = 0; i < n && h.size() < p; ++i) {
      std::vector<double> v(p);
      for (std::size_t m = 0; m < p; ++m) v[m] = X[m * n + i];
      double n0 = 0.0, n1 = 0.0;
      for (double e : v) n0 += e * e;
      for (int pass = 0; pass < 2; ++pass) {
        for (const std::vector<double> &u : qv) {
          double dd = 0.0;
          for (std::size_t m = 0; m < p; ++m) dd += u[m] * v[m];
          for (std::size_t m = 0; m < p; ++m) v[m] -= dd * u[m];
        }
      }
      for (double e : v) n1 += e * e;
      if (n0 == 0.0 || !(std::sqrt(n1) > 1e-7 * std::sqrt(n0))) continue;
      for (double &e : v) e /= std::sqrt(n1);
      qv.push_back(v);
      h.push_back(i);
    }
    if (h.size() < p) return o;
  }
  double ym = 1.0;
  for (double v : y) ym = std::max(ym, std::fabs(v));
  const double tol = 1e-10 * ym;
  std::vector<double> cs(p);
  for (std::size_t m = 0; m < p; ++m) {
    kutil::ksum s;
    for (std::size_t i = 0; i < n; ++i) s.add(X[m * n + i]);
    cs[m] = (1 - tau) * s.val();
  }
  std::vector<double> a(n, 1.0), r(n), b(p), ah(p), v(p), g(n);
  std::vector<char> inh(n, 0);
  Mat Xh(static_cast<int>(p), static_cast<int>(p)), Bi;
  bool bland = false;
  for (std::size_t it = 0; it < 50 * n + 1000; ++it) {
    for (std::size_t k = 0; k < p; ++k) {
      kutil::intr(static_cast<double>(p));
      for (std::size_t m = 0; m < p; ++m) Xh(static_cast<int>(k), static_cast<int>(m)) = X[m * n + h[k]];
    }
    if (!inv(Xh, Bi)) return o;
    for (std::size_t m = 0; m < p; ++m) {
      b[m] = 0.0;
      for (std::size_t k = 0; k < p; ++k) b[m] += Bi(static_cast<int>(m), static_cast<int>(k)) * y[h[k]];
    }
    for (std::size_t i = 0; i < n; ++i) {
      double f = 0.0;
      for (std::size_t m = 0; m < p; ++m) f += X[m * n + i] * b[m];
      r[i] = y[i] - f;
    }
    std::fill(inh.begin(), inh.end(), char(0));
    for (std::size_t k = 0; k < p; ++k) {
      r[h[k]] = 0.0;
      inh[h[k]] = 1;
    }
    for (std::size_t i = 0; i < n; ++i) {
      if (r[i] > tol) a[i] = 1.0;
      if (r[i] < -tol) a[i] = 0.0;
      if (inh[i]) a[i] = 0.0;
    }
    double vmax = -HUGE_VAL;
    for (std::size_t k = 0; k < p; ++k) {
      double s = 0.0;
      for (std::size_t m = 0; m < p; ++m) {
        double xa = 0.0;
        for (std::size_t i = 0; i < n; ++i) xa += X[m * n + i] * a[i];
        s += Bi(static_cast<int>(m), static_cast<int>(k)) * (cs[m] - xa);
      }
      ah[k] = s;
      v[k] = std::max(-s, s - 1);
      vmax = std::max(vmax, v[k]);
    }
    if (vmax <= 1e-10) {
      o.b = b;
      o.h = h;
      o.r = r;
      o.iter = static_cast<int>(it);
      for (std::size_t k = 0; k < p; ++k) o.uniq = o.uniq && std::min(ah[k], 1 - ah[k]) > 1e-8;
      o.ok = true;
      return o;
    }
    // the pivot: the dual value furthest out of [0, 1] (Bland's rule, the
    // least row, after a degenerate step) leaves; the ratio test over the
    // rows whose residual sign the step can change picks the one to enter
    std::size_t l = 0;
    if (bland) {
      bool first = true;
      for (std::size_t k = 0; k < p; ++k) {
        if (v[k] > 1e-10 && (first || h[k] < h[l])) {
          l = k;
          first = false;
        }
      }
    } else {
      for (std::size_t k = 1; k < p; ++k) {
        if (v[k] > v[l]) l = k;
      }
    }
    const bool up = ah[l] > 1;
    double gmax = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      double f = 0.0;
      for (std::size_t m = 0; m < p; ++m) f += X[m * n + i] * Bi(static_cast<int>(m), static_cast<int>(l));
      g[i] = inh[i] ? 0.0 : (up ? -f : f);
      gmax = std::max(gmax, std::fabs(g[i]));
    }
    std::vector<std::size_t> cand, ord;
    std::vector<double> t;
    for (std::size_t i = 0; i < n; ++i) {
      if ((2 * a[i] - 1) * g[i] > 1e-9 * gmax) {
        cand.push_back(i);
        t.push_back(std::max(r[i] / g[i], 0.0));
      }
    }
    for (std::size_t u = 0; u < cand.size(); ++u) ord.push_back(u);
    std::sort(ord.begin(), ord.end(), [&](std::size_t x1, std::size_t x2) {
      return t[x1] < t[x2] || (t[x1] == t[x2] && cand[x1] < cand[x2]);
    });
    double cum = up ? 1 - ah[l] : ah[l];
    std::size_t kk = ord.size();
    for (std::size_t u = 0; u < ord.size(); ++u) {
      cum += std::fabs(g[cand[ord[u]]]);
      if (cum >= -1e-10) {
        kk = u;
        break;
      }
    }
    if (kk == ord.size()) return o;
    for (std::size_t u = 0; u < kk; ++u) a[cand[ord[u]]] = 1 - a[cand[ord[u]]];
    bland = t[ord[kk]] <= 0;
    a[h[l]] = up ? 1.0 : 0.0;
    h[l] = cand[ord[kk]];
  }
  return o;
}

}  // namespace

double qrho(const std::vector<double> &r, double tau) {
  kutil::ksum s;
  for (double e : r) s.add(e * (tau - (e < 0 ? 1.0 : 0.0)));
  return s.val();
}

// The fits at each tau of X b ~ y, each started from the basis of the one
// before when chain; with case weights w, of diag(w) X b ~ y (y the rows
// times their weights, X as it is: qbase() weights it once standardised),
// and the fits of the weights alone (obj0); bad the place from 1 of the
// first tau whose simplex did not end (then nothing else), else 0.
bool k_qntlp(const Node &a, Node &out, std::string &err) {
  Mat X;
  std::vector<double> y, w, tau;
  bool chain = true;
  if (!getm(a, "X", X, err) || !getv(a, "y", y, err) || !getv(a, "w", w, err, false, true) ||
      !getv(a, "tau", tau, err) || (has(a, "chain") && !getb(a, "chain", chain, err))) {
    return false;
  }
  const std::size_t n = static_cast<std::size_t>(X.r), p = static_cast<std::size_t>(X.c), m = tau.size();
  if (y.size() != n || (!w.empty() && w.size() != n)) {
    err = "`y` and `w` must have a value per row of `X`.";
    return false;
  }
  Mat B(static_cast<int>(p), static_cast<int>(m)), R(static_cast<int>(n), static_cast<int>(m));
  std::vector<double> obj(m), obj0(m), it(m), uq(m);
  std::vector<std::size_t> h;
  for (std::size_t i = 0; i < m; ++i) {
    const std::vector<double> *wp = w.empty() ? nullptr : &w;
    const Qlp k = qlp(X.v, n, p, y, tau[i], chain ? h : std::vector<std::size_t>(), wp);
    const Qlp k0 = w.empty() ? k : qlp(std::vector<double>(n, 1.0), n, 1, y, tau[i], std::vector<std::size_t>(), wp);
    if (!k.ok || !k0.ok) {
      out.add("bad", num(static_cast<double>(i + 1)));
      return true;
    }
    h = k.h;
    std::copy(k.b.begin(), k.b.end(), B.v.begin() + static_cast<std::ptrdiff_t>(i * p));
    std::copy(k.r.begin(), k.r.end(), R.v.begin() + static_cast<std::ptrdiff_t>(i * n));
    obj[i] = qrho(k.r, tau[i]);
    obj0[i] = qrho(k0.r, tau[i]);
    it[i] = k.iter;
    uq[i] = k.uniq;
  }
  Node u = vec(uq);
  u.k = Node::LGL;
  out.add("B", mnode(B));
  out.add("R", mnode(R));
  out.add("obj", vec(obj));
  if (!w.empty()) out.add("obj0", vec(obj0));
  out.add("iter", vec(it));
  out.add("uniq", u);
  out.add("bad", num(0));
  return true;
}

// chol2inv(r): (r'r)^-1 from the upper Cholesky factor r.
Mat c2inv(const Mat &r) {
  const int p = r.r;
  Mat ri(p, p);
  for (int j = p - 1; j >= 0; --j) {
    ri(j, j) = 1 / r(j, j);
    for (int i = j - 1; i >= 0; --i) {
      double s = 0;
      for (int k = i + 1; k <= j; ++k) s += r(i, k) * ri(k, j);
      ri(i, j) = -s / r(i, i);
    }
  }
  return mult(ri, ri);
}

// The asymptotic covariance of the fits at each tau (qntreg(), se "iid"
// or "nid"): the bandwidth of Hall and Sheather, the sparsity from the
// quantiles of the residuals R (iid) or the fits at tau +- h (nid), and
// the blocks om_ij H_i J H_j; NaN blocks and bad[i] where the density
// at tau_i cannot be estimated.
bool k_qntan(const Node &a, Node &out, std::string &err) {
  Mat X, R;
  std::vector<double> y, tau, w;
  std::string se;
  if (!getm(a, "X", X, err) || !getv(a, "y", y, err) || !getm(a, "R", R, err) || !getv(a, "tau", tau, err) ||
      !getch(a, "se", {"iid", "nid"}, se, err) || !getv(a, "w", w, err, false, true)) {
    return false;
  }
  const int n = X.r, p = X.c, m = static_cast<int>(tau.size());
  const double eps = std::sqrt(std::numeric_limits<double>::epsilon());
  // the covariance of the fit on the well-conditioned basis (qbase()),
  // mapped back block by block below: its Cholesky factors never see the
  // squared condition number of a shifted or rescaled design
  if (!w.empty() && w.size() != static_cast<std::size_t>(n)) {
    err = "`w` must have a value per row of `X`.";
    return false;
  }
  const Qb qb = qbase(X.v, static_cast<std::size_t>(n), static_cast<std::size_t>(p), w.empty() ? nullptr : &w);
  if (!qb.ok) {
    err = "the design is not of full column rank.";
    return false;
  }
  X.v = qb.Q;
  const Mat J = tmul(X, X);
  Mat L;
  chol(J, L);
  const Mat xxi = c2inv(L);
  std::vector<Mat> hi(static_cast<std::size_t>(m));
  std::vector<double> bad(static_cast<std::size_t>(m), 1), sing(static_cast<std::size_t>(m), 0);
  for (int i = 0; i < m; ++i) {
    const double t = tau[static_cast<std::size_t>(i)], x0 = qnorm(t);
    double h = std::pow(n, -1.0 / 3) * std::pow(qnorm(0.975), 2.0 / 3) *
               std::pow(1.5 * std::pow(dnorm(x0), 2) / (2 * x0 * x0 + 1), 1.0 / 3);
    while (t - h <= 0 || t + h >= 1) h = h / 2;
    if (se == "iid") {
      std::vector<double> e;
      for (int k = 0; k < n; ++k) {
        if (std::fabs(R(k, i)) >= eps) e.push_back(R(k, i));
      }
      if (e.size() < 2) continue;
      const double s = (quant(e, t + h) - quant(e, t - h)) / (2 * h);
      Mat H = xxi;
      for (double &v : H.v) v = s * v;
      hi[static_cast<std::size_t>(i)] = H;
    } else {
      const std::size_t un = static_cast<std::size_t>(n), up = static_cast<std::size_t>(p);
      const Qlp k1 = qlp0(X.v, un, up, y, t + h, std::vector<std::size_t>());
      if (!k1.ok) continue;
      const Qlp k2 = qlp0(X.v, un, up, y, t - h, std::vector<std::size_t>());
      if (!k2.ok) continue;
      Mat F(n, p);
      for (int k = 0; k < n; ++k) {
        double dy = 0;
        for (int j = 0; j < p; ++j) dy += X(k, j) * (k1.b[static_cast<std::size_t>(j)] - k2.b[static_cast<std::size_t>(j)]);
        const double fi = std::fmax(0, 2 * h / (dy - eps)), r = std::sqrt(fi);
        for (int j = 0; j < p; ++j) F(k, j) = r * X(k, j);
      }
      // F'F singular to working precision (a column whose rows all have
      // density 0 at the quantile, as a dummy of one row): sing, which the
      // callers refuse as summary.rq() stops on it, rather than 1e18 or NaN
      const Mat FF = tmul(F, F);
      Mat C;
      if (!chol(FF, C)) continue;
      bool sg = false;
      for (int j = 0; j < p; ++j) sg = sg || !(C(j, j) * C(j, j) > 1e-10 * FF(j, j));
      if (sg) {
        sing[static_cast<std::size_t>(i)] = 1;
        continue;
      }
      hi[static_cast<std::size_t>(i)] = c2inv(C);
    }
    bad[static_cast<std::size_t>(i)] = 0;
  }
  Mat v(m * p, m * p, std::numeric_limits<double>::quiet_NaN());
  for (int i = 0; i < m; ++i) {
    kutil::intr(static_cast<double>(m));
    for (int j = 0; j < m; ++j) {
      if (bad[static_cast<std::size_t>(i)] != 0 || bad[static_cast<std::size_t>(j)] != 0) continue;
      const double ti = tau[static_cast<std::size_t>(i)], tj = tau[static_cast<std::size_t>(j)];
      const double om = std::fmin(ti, tj) - ti * tj;
      const Mat b0 = mul(mul(hi[static_cast<std::size_t>(i)], J), hi[static_cast<std::size_t>(j)]);
      // T b0 T'
      const std::size_t up = static_cast<std::size_t>(p);
      for (int c = 0; c < p; ++c) {
        kutil::intr(static_cast<double>(p));
        for (int r = 0; r < p; ++r) {
          double s = 0.0;
          for (std::size_t k = 0; k < up; ++k) {
            kutil::intr(static_cast<double>(up));
            for (std::size_t l = 0; l < up; ++l) {
              s += qb.T[static_cast<std::size_t>(r) * up + k] * b0(static_cast<int>(k), static_cast<int>(l)) *
                   qb.T[static_cast<std::size_t>(c) * up + l];
            }
          }
          v(i * p + r, j * p + c) = om * s;
        }
      }
    }
  }
  Node bn = vec(bad);
  bn.k = Node::LGL;
  out.add("v", mnode(v));
  out.add("bad", bn);
  Node sn = vec(sing);
  sn.k = Node::LGL;
  out.add("sing", sn);
  return true;
}

// The bootstrap of the fits at each tau: nboot samples of the rows (of
// the clusters g, codes from 1, when given) drawn by the uniforms of
// clab_unif() at seed; a row of NA where a sample's design is not of full
// rank.
bool k_qntbt(const Node &a, Node &out, std::string &err) {
  Mat X;
  std::vector<double> y, tau, g, w;
  double nb = 0, seed = 0;
  if (!getm(a, "X", X, err) || !getv(a, "y", y, err) || !getv(a, "tau", tau, err) ||
      !getv(a, "g", g, err, false, true) || !getv(a, "w", w, err, false, true) || !getd(a, "nboot", nb, err, 2, 1e5) ||
      !getd(a, "seed", seed, err, 0, 2147483647.0)) {
    return false;
  }
  const std::size_t n = static_cast<std::size_t>(X.r), p = static_cast<std::size_t>(X.c), m = tau.size(),
                    q = p * m, B = static_cast<std::size_t>(nb);
  std::vector<std::vector<std::size_t>> rows;
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t k = g.empty() ? i : static_cast<std::size_t>(g[i]) - 1;
    if (k >= rows.size()) rows.resize(k + 1);
    rows[k].push_back(i);
  }
  const std::size_t G = rows.size();
  std::vector<double> u(G);
  Mat est(static_cast<int>(B), static_cast<int>(q), kutil::nan());
  for (std::size_t r = 0; r < B; ++r) {
    if (kutil::stop(static_cast<double>(n * p * m))) {
      err.clear();
      return false;
    }
    std::vector<std::size_t> ix;
    kutil::unifs(seed, r * G, G, u.data());  // clab_unif(seed)'s draws r G .. r G + G - 1
    for (std::size_t j = 0; j < G; ++j) {
      const std::size_t pk = std::min(static_cast<std::size_t>(std::floor(u[j] * static_cast<double>(G))), G - 1);
      ix.insert(ix.end(), rows[pk].begin(), rows[pk].end());
    }
    const std::size_t nn = ix.size();
    std::vector<double> Xb(nn * p), yb(nn), wb(w.empty() ? 0 : nn), bb;
    for (std::size_t i = 0; i < nn; ++i) {
      yb[i] = y[ix[i]];
      if (!w.empty()) wb[i] = w[ix[i]];
      for (std::size_t k = 0; k < p; ++k) Xb[k * nn + i] = X.v[k * n + ix[i]];
    }
    std::vector<std::size_t> h;
    for (std::size_t i = 0; i < m; ++i) {
      const Qlp k = qlp(Xb, nn, p, yb, tau[i], h, w.empty() ? nullptr : &wb);
      if (!k.ok) break;
      h = k.h;
      bb.insert(bb.end(), k.b.begin(), k.b.end());
    }
    if (bb.size() == q) {
      for (std::size_t k = 0; k < q; ++k) est(static_cast<int>(r), static_cast<int>(k)) = bb[k];
    }
  }
  out.add("est", mnode(est));
  return true;
}

}  // namespace svk
