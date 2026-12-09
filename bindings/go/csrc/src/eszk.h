// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Kernels of R/esta.R and the files after it on the svk table (the arithmetic
// shared with cli/jesta.inc and cli/jestb.inc is in esak.h and estk.h);
// included by rsfk.cpp. R checks the arguments.
#ifndef CLAB_ESZK_H
#define CLAB_ESZK_H

#include <algorithm>
#include <cmath>
#include <functional>
#include <string>
#include <unordered_map>
#include <vector>

#include "dstd.h"
#include "esak.h"
#include "estk.h"
#include "kutil.h"
#include "svk.h"

namespace svk {

// smlci(): m (0 wilson .. 6 byar), x, n (0 for a count), e (0: no
// exposure), a = 1 - level, per; est, lo, hi.
bool k_esmlk(const Node &a, Node &out, std::string &err) {
  std::vector<double> x, n, e, es, lo, hi;
  double m = 0, al = 0, per = 0;
  if (!getd(a, "m", m, err, 0, 6) || !getv(a, "x", x, err, true) || !getv(a, "n", n, err, true) ||
      !getv(a, "e", e, err, true) || !getd(a, "a", al, err, 0, 1) || !getd(a, "per", per, err, 0, HUGE_VAL)) {
    return false;
  }
  if (e.size() == 1 && e[0] == 0) e.clear();
  esak::smlci(static_cast<int>(m), x, n, e, al, per, es, lo, hi);
  out = list();
  out.add("est", vec(es));
  out.add("lo", vec(lo));
  out.add("hi", vec(hi));
  return true;
}



// R's mean(): the long double sum over n, then the mean residual added.
inline double esrmean(const std::vector<double> &x) {
  const long double n = static_cast<long double>(x.size());
  long double s = 0;
  for (double v : x) s += v;
  s /= n;
  if (std::isfinite(static_cast<double>(s))) {
    long double t = 0;
    for (double v : x) t += v - s;
    s += t / n;
  }
  return static_cast<double>(s);
}

// R's var() of one vector: the refined mean, then the squares about it
// added in long double, over n - 1.
inline double esrvar(const std::vector<double> &x) {
  const double m = esrmean(x);
  long double s = 0;
  for (double v : x) s += static_cast<long double>(v - m) * (v - m);
  return static_cast<double>(s / static_cast<long double>(x.size() - 1));
}

// .estip(): the tipping points of e + c delta against null at z (down,
// up; NA where none).
inline void estip(double e, double c, double q, double v, double z, double null, double *tip) {
  const double u = e - null, qa = c * c - z * z * q, qb = 2 * c * u, qc = u * u - z * z * v;
  std::vector<double> r;
  if (qa == 0) {
    if (qb != 0) r.push_back(-qc / qb);
  } else {
    const double dis = qb * qb - 4 * qa * qc;
    if (dis >= 0) {
      r.push_back((-qb - std::sqrt(dis)) / (2 * qa));
      r.push_back((-qb + std::sqrt(dis)) / (2 * qa));
    }
  }
  tip[0] = tip[1] = NAN;
  bool nd = false, nu = false;
  for (double t : r) {
    if (std::isnan(t)) nd = nu = true;
    if (t < 0 && (std::isnan(tip[0]) || t > tip[0])) tip[0] = t;
    if (t > 0 && (std::isnan(tip[1]) || t < tip[1])) tip[1] = t;
  }
  if (nd) tip[0] = NAN;
  if (nu) tip[1] = NAN;
}

// .estip() alone: e c q v z null; tip (down, up).
bool k_estpk(const Node &a, Node &out, std::string &err) {
  double e = 0, c = 0, q = 0, v = 0, z = 0, nul = 0;
  if (!getd(a, "e", e, err, -HUGE_VAL, HUGE_VAL) || !getd(a, "c", c, err, -HUGE_VAL, HUGE_VAL) ||
      !getd(a, "q", q, err, -HUGE_VAL, HUGE_VAL) || !getd(a, "v", v, err, -HUGE_VAL, HUGE_VAL) ||
      !getd(a, "z", z, err, -HUGE_VAL, HUGE_VAL) || !getd(a, "null", nul, err, -HUGE_VAL, HUGE_VAL)) {
    return false;
  }
  std::vector<double> tip(2);
  estip(e, c, q, v, z, nul, tip.data());
  out = list();
  out.add("tip", vec(tip));
  return true;
}

// One arm of mnarsn() (.esco()): the observed mean m, var / r as v,
// p (1 - p) / n as q, 1 - p as c, the share observed p.
struct Esarm {
  double m = 0, v = 0, q = 0, c = 0, p = 0;
};
inline Esarm esarm(const std::vector<double> &y) {
  std::vector<double> o;
  for (double v : y) {
    if (!std::isnan(v)) o.push_back(v);
  }
  const double r = static_cast<double>(o.size()), n = static_cast<double>(y.size());
  Esarm s;
  s.p = r / n;
  s.m = esrmean(o);
  s.v = esrvar(o) / r;
  s.q = s.p * (1 - s.p) / n;
  s.c = 1 - s.p;
  return s;
}

// .esbnd() of one arm: the mean twice when nothing is missing, else the
// bounds of mtrbnd() with the missing as treatment 0, no assumption.
inline bool esbnd1(const std::vector<double> &y, double lo, double hi, double *b) {
  std::vector<double> yv;
  std::vector<int> zv;
  bool mis = false;
  for (double v : y) {
    mis = mis || std::isnan(v);
    yv.push_back(std::isnan(v) ? lo : v);
    zv.push_back(std::isnan(v) ? 0 : 1);
  }
  if (!mis) {
    b[0] = b[1] = esrmean(y);
    return true;
  }
  double o[12];
  if (clab_mtrbnd(yv.data(), zv.data(), nullptr, static_cast<int>(yv.size()), 2, lo, hi, 0, o) != 0) return false;
  b[0] = o[5];
  b[1] = o[7];
  return true;
}

// mnarsn(): the arms y1 (and y0 when two), arm (0 treated, 1 control,
// 2 both), delta, lim (two numbers, or one: none), z, null; checked in
// R. est se lo hi (one per delta), tip, bnd, pobs.
bool k_esmnk(const Node &a, Node &out, std::string &err) {
  std::vector<double> y1, y0, delta, lim;
  bool two = false;
  double arm = 0, z = 0, nul = 0;
  if (!getv(a, "y1", y1, err, true) || !getv(a, "y0", y0, err, true) || !getb(a, "two", two, err) ||
      !getd(a, "arm", arm, err, 0, 2) || !getv(a, "delta", delta, err) || !getv(a, "lim", lim, err) ||
      !getd(a, "z", z, err, -HUGE_VAL, HUGE_VAL) || !getd(a, "null", nul, err, -HUGE_VAL, HUGE_VAL)) {
    return false;
  }
  const Esarm s1 = esarm(y1);
  Esarm s0;
  double e = s1.m, v = s1.v, q = s1.q, c = s1.c;
  if (two) {
    s0 = esarm(y0);
    const double w1 = arm == 1 ? 0 : 1, w0 = arm == 0 ? 0 : 1;
    e = s1.m - s0.m;
    v = s1.v + s0.v;
    q = w1 * s1.q + w0 * s0.q;
    c = w1 * s1.c - w0 * s0.c;
  }
  const std::size_t k = delta.size();
  std::vector<double> es(k), se(k), lo(k), hi(k), tip(2), bd(2, NAN), po;
  for (std::size_t i = 0; i < k; ++i) {
    se[i] = std::sqrt(v + q * (delta[i] * delta[i]));
    es[i] = e + c * delta[i];
    lo[i] = es[i] - z * se[i];
    hi[i] = es[i] + z * se[i];
  }
  estip(e, c, q, v, z, nul, tip.data());
  if (lim.size() == 2) {
    double b1[2], b0[2];
    if (!esbnd1(y1, lim[0], lim[1], b1) || (two && !esbnd1(y0, lim[0], lim[1], b0))) {
      err = msg("mnarsn: the bounds could not be computed.");
      return false;
    }
    bd[0] = two ? b1[0] - b0[1] : b1[0];
    bd[1] = two ? b1[1] - b0[0] : b1[1];
  }
  const auto share = [](const std::vector<double> &y) {
    long double o = 0;
    for (double x : y) o += !std::isnan(x);
    return static_cast<double>(o / static_cast<long double>(y.size()));
  };
  po.push_back(share(y1));
  if (two) po.push_back(share(y0));
  out = list();
  out.add("est", vec(es));
  out.add("se", vec(se));
  out.add("lo", vec(lo));
  out.add("hi", vec(hi));
  out.add("tip", vec(tip));
  out.add("bnd", vec(bd));
  out.add("pobs", vec(po));
  return true;
}

// R's sum(): long double accumulation.
inline double eslsum(const std::vector<double> &v) {
  long double s = 0;
  for (double x : v) s += x;
  return static_cast<double>(s);
}

// .eshj(): one weighted mean of hjkipw() (Hajek when hj) and its
// influence values phi.
inline double eshj(const std::vector<double> &a, const std::vector<double> &b, const std::vector<double> &y, double pd,
                   double den, bool hj, std::vector<double> &phi) {
  const std::size_t n = y.size();
  std::vector<double> ay(n);
  for (std::size_t i = 0; i < n; ++i) ay[i] = a[i] * y[i];
  const double s = eslsum(ay);
  phi.assign(n, 0.0);
  if (hj) {
    const double mu = s / eslsum(a);
    for (std::size_t i = 0; i < n; ++i) phi[i] = a[i] * (y[i] - mu) / pd;
    return mu;
  }
  const double mu = s / den;
  for (std::size_t i = 0; i < n; ++i) phi[i] = (a[i] * y[i] - b[i] * mu) / pd;
  return mu;
}

// hjkipw(): y, d, the weights w, att, z, checked in R; est se lo hi of
// mu1, mu0 and their difference, Horvitz-Thompson then Hajek.
bool k_eshjk(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, d, w;
  bool att = false;
  double z = 0;
  if (!getv(a, "y", y, err) || !getv(a, "d", d, err) || !getv(a, "w", w, err) || !getb(a, "att", att, err) ||
      !getd(a, "z", z, err, -HUGE_VAL, HUGE_VAL)) {
    return false;
  }
  const std::size_t n = y.size();
  const double nd = static_cast<double>(n);
  std::vector<double> a1(n), a0(n), b(n);
  for (std::size_t i = 0; i < n; ++i) {
    a1[i] = att ? d[i] : d[i] * w[i];
    a0[i] = att ? (1 - d[i]) * (w[i] - 1) : (1 - d[i]) * w[i];
    b[i] = att ? d[i] : 1;
  }
  const double sd = eslsum(d), pd = att ? sd / nd : 1, den = att ? sd : nd;
  std::vector<double> es, se, lo, hi, f(n);
  for (int hj = 0; hj < 2; ++hj) {
    std::vector<double> p1, p0;
    const double m1 = eshj(a1, b, y, pd, den, hj == 1, p1), m0 = eshj(a0, b, y, pd, den, hj == 1, p0);
    const double ms[3] = {m1, m0, m1 - m0};
    for (int k = 0; k < 3; ++k) {
      for (std::size_t i = 0; i < n; ++i) {
        const double v = k == 0 ? p1[i] : (k == 1 ? p0[i] : p1[i] - p0[i]);
        f[i] = v * v;
      }
      es.push_back(ms[k]);
      se.push_back(std::sqrt(eslsum(f)) / nd);
    }
  }
  for (std::size_t i = 0; i < es.size(); ++i) {
    lo.push_back(es[i] - z * se[i]);
    hi.push_back(es[i] + z * se[i]);
  }
  out = list();
  out.add("est", vec(es));
  out.add("se", vec(se));
  out.add("lo", vec(lo));
  out.add("hi", vec(hi));
  return true;
}

// .eschol(): the lower Cholesky factor of the p x p a, R's sums in long
// double; false when a pivot is not above 1e-10 of its diagonal element.
inline bool eschol(const Mat &a, Mat &l) {
  const int p = a.r;
  l = Mat(p, p);
  for (int j = 0; j < p; ++j) {
    long double t = 0;
    for (int h = 0; h < j; ++h) t += static_cast<long double>(l(j, h)) * l(j, h);
    const double s = a(j, j) - static_cast<double>(t);
    if (std::isnan(s) || s <= 1e-10 * a(j, j)) return false;
    l(j, j) = std::sqrt(s);
    for (int i = j + 1; i < p; ++i) {
      long double u = 0;
      for (int h = 0; h < j; ++h) u += static_cast<long double>(l(i, h)) * l(j, h);
      l(i, j) = (a(i, j) - static_cast<double>(u)) / l(j, j);
    }
  }
  return true;
}

// .essol(): forwardsolve(l, b), then backsolve(t(l), .), in the order of
// the reference dtrsm R calls.
inline std::vector<double> essol(const Mat &l, std::vector<double> b) {
  const int p = l.r;
  for (int k = 0; k < p; ++k) {
    if (b[k] == 0) continue;
    b[k] = b[k] / l(k, k);
    for (int i = k + 1; i < p; ++i) b[i] = b[i] - b[k] * l(i, k);
  }
  for (int k = p - 1; k >= 0; --k) {
    if (b[k] == 0) continue;
    b[k] = b[k] / l(k, k);
    for (int i = 0; i < k; ++i) b[i] = b[i] - b[k] * l(k, i);
  }
  return b;
}

// diag(chol2inv(t(l))): the inverse of u = t(l) as the reference dtrti2
// forms it, then the diagonal of u^-1 u^-T as dlauu2 does.
inline std::vector<double> esdinv(const Mat &l) {
  const int p = l.r;
  Mat u(p, p);
  for (int i = 0; i < p; ++i) {
    kutil::intr(static_cast<double>(p));
    for (int j = i; j < p; ++j) u(i, j) = l(j, i);
  }
  for (int j = 0; j < p; ++j) {
    u(j, j) = 1 / u(j, j);
    const double ajj = -u(j, j);
    for (int j2 = 0; j2 < j; ++j2) {
      if (u(j2, j) == 0) continue;
      const double t = u(j2, j);
      for (int i = 0; i < j2; ++i) u(i, j) = u(i, j) + t * u(i, j2);
      u(j2, j) = u(j2, j) * u(j2, j2);
    }
    for (int i = 0; i < j; ++i) u(i, j) = ajj * u(i, j);
  }
  std::vector<double> d(p);
  for (int i = 0; i < p; ++i) {
    double s = 0;
    for (int k = i; k < p; ++k) s = s + u(i, k) * u(i, k);
    d[i] = s;
  }
  return d;
}

// crossprod(x * w, x) and crossprod(x, v) (w, v NULL: 1) of the n x p x,
// the sums in row order as the reference BLAS takes them.
inline Mat escp(const Mat &x, const double *w) {
  Mat a(x.c, x.c);
  for (int i = 0; i < x.c; ++i) {
    kutil::intr(static_cast<double>(x.c));
    for (int j = 0; j < x.c; ++j) {
      double s = 0;
      for (int k = 0; k < x.r; ++k) s = s + (w ? x(k, i) * w[k] : x(k, i)) * x(k, j);
      a(i, j) = s;
    }
  }
  return a;
}
inline std::vector<double> escv(const Mat &x, const std::vector<double> &v) {
  std::vector<double> b(x.c);
  for (int i = 0; i < x.c; ++i) {
    double s = 0;
    for (int k = 0; k < x.r; ++k) s = s + x(k, i) * v[k];
    b[i] = s;
  }
  return b;
}

// .eslin(): off + b[0] + x b[1..], column by column; x without the
// intercept (p may be 0: then the length of off).
inline std::vector<double> eslin(const Mat &x, int p, const std::vector<double> &b, const std::vector<double> &off) {
  const std::size_t n = p ? static_cast<std::size_t>(x.r) : off.size();
  std::vector<double> e(n);
  for (std::size_t i = 0; i < n; ++i) e[i] = (off.size() == 1 ? off[0] : off[i]) + b[0];
  for (int j = 0; j < p; ++j) {
    for (std::size_t i = 0; i < n; ++i) e[i] = e[i] + x(static_cast<int>(i), j) * b[j + 1];
  }
  return e;
}

// .eslin() alone: x with a column of 1 first (dropped), b, off.
bool k_eslnk(const Node &a, Node &out, std::string &err) {
  Mat x;
  std::vector<double> b, off;
  if (!getm(a, "x", x, err) || !getv(a, "b", b, err, true) || !getv(a, "off", off, err, true)) return false;
  Mat x1(x.r, x.c - 1);
  for (int j = 1; j < x.c; ++j) {
    for (int i = 0; i < x.r; ++i) x1(i, j - 1) = x(i, j);
  }
  out = list();
  out.add("eta", vec(eslin(x1, x1.c, b, off)));
  return true;
}

// The gaussian outcome model of .esfit(): least squares of y on the rows
// a of x (with an intercept), fitted on every row; code 1 collinear.
bool k_esolk(const Node &a, Node &out, std::string &err) {
  Mat x;
  std::vector<double> y, sel;
  if (!getm(a, "x", x, err) || !getv(a, "y", y, err) || !getv(a, "a", sel, err)) return false;
  int m = 0;
  for (double s : sel) m += s != 0;
  Mat xx(m, x.c + 1);
  std::vector<double> ya;
  for (int i = 0, r = 0; i < x.r; ++i) {
    if (sel[i] == 0) continue;
    xx(r, 0) = 1;
    for (int j = 0; j < x.c; ++j) xx(r, j + 1) = x(i, j);
    ya.push_back(y[i]);
    ++r;
  }
  Mat l;
  out = list();
  if (!eschol(escp(xx, nullptr), l)) {
    out.add("code", num(1));
    return true;
  }
  out.add("code", num(0));
  out.add("eta", vec(eslin(x, x.c, essol(l, escv(xx, ya)), std::vector<double>(1, 0.0))));
  return true;
}

// The AIPW scores of aipwx(): y, d, the weights w, the outcome models m1
// and m0, z; est se lo hi of mu1, mu0, ate.
bool k_esaik(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, d, w, m1, m0;
  double z = 0;
  if (!getv(a, "y", y, err) || !getv(a, "d", d, err) || !getv(a, "w", w, err) || !getv(a, "m1", m1, err) ||
      !getv(a, "m0", m0, err) || !getd(a, "z", z, err, -HUGE_VAL, HUGE_VAL)) {
    return false;
  }
  const std::size_t n = y.size();
  std::vector<std::vector<double>> s(3, std::vector<double>(n));
  for (std::size_t i = 0; i < n; ++i) {
    s[0][i] = m1[i] + d[i] * w[i] * (y[i] - m1[i]);
    s[1][i] = m0[i] + (1 - d[i]) * w[i] * (y[i] - m0[i]);
    s[2][i] = s[0][i] - s[1][i];
  }
  std::vector<double> es(3), se(3), lo(3), hi(3);
  for (int k = 0; k < 3; ++k) {
    es[k] = esrmean(s[k]);
    se[k] = std::sqrt(esrvar(s[k])) / std::sqrt(static_cast<double>(n));
    lo[k] = es[k] - z * se[k];
    hi[k] = es[k] + z * se[k];
  }
  out = list();
  out.add("est", vec(es));
  out.add("se", vec(se));
  out.add("lo", vec(lo));
  out.add("hi", vec(hi));
  return true;
}

// psmtch(): d, ps (in (0, 1)), y (hy false: none), k, calip (0: none),
// checked in R. The pairs (treated, control from 1, dist), w, est, se,
// width, n1 n0 nun; code 1 when no treated unit has a control within the
// caliper.
bool k_espmk(const Node &a, Node &out, std::string &err) {
  std::vector<double> d, ps, y;
  bool hy = false;
  double kk = 0, cal = 0;
  if (!getv(a, "d", d, err) || !getv(a, "ps", ps, err) || !getv(a, "y", y, err) || !getb(a, "hy", hy, err) ||
      !getd(a, "k", kk, err, 1, HUGE_VAL) || !getd(a, "calip", cal, err, 0, HUGE_VAL)) {
    return false;
  }
  const std::size_t n = d.size(), k = static_cast<std::size_t>(kk);
  std::vector<double> l(n);
  for (std::size_t i = 0; i < n; ++i) l[i] = std::log(ps[i] / (1 - ps[i]));
  const double wd = cal > 0 ? cal * std::sqrt(esrvar(l)) : NAN;
  std::vector<std::size_t> co;
  for (std::size_t i = 0; i < n; ++i) {
    if (d[i] == 0) co.push_back(i);
  }
  // .espair(): the k nearest controls by |logit| distance, ties in order
  std::vector<double> pt, pc, pd;
  std::vector<std::size_t> o(co.size());
  std::vector<double> dd(co.size());
  for (std::size_t i = 0; i < n; ++i) {
    if (d[i] != 1) continue;
    kutil::intr(static_cast<double>(co.size()) * 20);
    for (std::size_t j = 0; j < co.size(); ++j) {
      dd[j] = std::fabs(l[co[j]] - l[i]);
      o[j] = j;
    }
    std::stable_sort(o.begin(), o.end(), [&](std::size_t u, std::size_t v) { return dd[u] < dd[v]; });
    std::size_t m = 0;
    for (std::size_t j : o) {
      if (m == k) break;
      if (!std::isnan(wd) && !(dd[j] <= wd)) continue;
      pt.push_back(static_cast<double>(i + 1));
      pc.push_back(static_cast<double>(co[j] + 1));
      pd.push_back(dd[j]);
      ++m;
    }
  }
  out = list();
  if (pt.empty()) {
    out.add("code", num(1));
    return true;
  }
  // .esmw(): the matching weights, kk the matches of each pair's treated
  std::vector<double> cnt(n, 0), kw(n, 0), k2(n, 0), kq(n), w(n), kp(pt.size());
  for (double t : pt) cnt[static_cast<std::size_t>(t) - 1] += 1;
  for (std::size_t q = 0; q < pt.size(); ++q) {
    kp[q] = cnt[static_cast<std::size_t>(pt[q]) - 1];
    const std::size_t j = static_cast<std::size_t>(pc[q]) - 1;
    kw[j] = kw[j] + 1 / kp[q];
    k2[j] = k2[j] + 1 / (kp[q] * kp[q]);
  }
  for (std::size_t i = 0; i < n; ++i) {
    w[i] = (cnt[i] > 0 ? 1.0 : 0.0) + kw[i];
    kq[i] = kw[i] * kw[i] - k2[i];
  }
  double est = NAN, se = NAN;
  if (hy) {
    // .esai(): the mean difference over the matched treated, and the
    // variance of Abadie and Imbens with each control's nearest control
    std::vector<double> dif;
    for (std::size_t q = 0; q < pt.size();) {
      std::vector<double> yc;
      const double t = pt[q];
      for (; q < pt.size() && pt[q] == t; ++q) yc.push_back(y[static_cast<std::size_t>(pc[q]) - 1]);
      dif.push_back(y[static_cast<std::size_t>(t) - 1] - esrmean(yc));
    }
    const double tau = esrmean(dif);
    std::vector<double> sq(dif.size());
    for (std::size_t i = 0; i < dif.size(); ++i) sq[i] = (dif[i] - tau) * (dif[i] - tau);
    double v = eslsum(sq);
    for (std::size_t j : co) {
      if (!(kq[j] > 0)) continue;
      std::size_t b = co.size();
      double bd = HUGE_VAL;
      kutil::intr(static_cast<double>(co.size()));
      for (std::size_t h = 0; h < co.size(); ++h) {
        const double e = co[h] == j ? HUGE_VAL : std::fabs(l[co[h]] - l[j]);
        if (b == co.size() || e < bd) {
          b = h;
          bd = e;
        }
      }
      const double df = y[j] - y[co[b]];
      v = v + kq[j] * (df * df) / 2;
    }
    est = tau;
    se = std::sqrt(v) / static_cast<double>(dif.size());
  }
  double n1 = 0, n0 = 0, nt = 0;
  for (std::size_t i = 0; i < n; ++i) {
    nt += d[i];
    if (w[i] > 0) (d[i] == 1 ? n1 : n0) += 1;
  }
  out.add("code", num(0));
  out.add("treated", ivec(pt));
  out.add("control", ivec(pc));
  out.add("dist", vec(pd));
  out.add("w", vec(w));
  out.add("est", num(est));
  out.add("se", num(se));
  out.add("width", num(wd));
  out.add("n1", ival(n1));
  out.add("n0", ival(n0));
  out.add("nun", num(nt - n1));
  return true;
}

// .esnbll(): the NB2 log-likelihood at t = log(alpha).
inline double esnbll(double t, const std::vector<double> &y, const std::vector<double> &mu) {
  const double th = std::exp(-t);
  long double s = 0;
  for (std::size_t i = 0; i < y.size(); ++i) {
    s += std::lgamma(y[i] + th) - std::lgamma(th) - std::lgamma(y[i] + 1) + th * std::log(th / (th + mu[i])) +
         y[i] * std::log(mu[i] / (th + mu[i]));
  }
  return static_cast<double>(s);
}

// .esnbg(): its first and second derivatives in t.
inline void esnbg(double t, const std::vector<double> &y, const std::vector<double> &mu, double *gh) {
  const double th = std::exp(-t);
  long double g = 0, h = 0;
  for (std::size_t i = 0; i < y.size(); ++i) {
    const double tm = th + mu[i];
    g += kutil::digam(y[i] + th) - kutil::digam(th) + std::log(th) + 1 - std::log(tm) - (y[i] + th) / tm;
    h += kutil::trigam(y[i] + th) - kutil::trigam(th) + 1 / th - 2 / tm + (y[i] + th) / (tm * tm);
  }
  const double gd = static_cast<double>(g), hd = static_cast<double>(h);
  gh[0] = -th * gd;
  gh[1] = th * th * hd + th * gd;
}

// .esnbt(): one Newton step on t, halved until the likelihood does not
// fall beyond the rounding of the sum.
inline double esnbt(double t, const std::vector<double> &y, const std::vector<double> &mu) {
  double gh[2];
  esnbg(t, y, mu, gh);
  double st = gh[1] < 0 ? -gh[0] / gh[1] : (gh[0] > 0 ? 1.0 : (gh[0] < 0 ? -1.0 : gh[0]));
  double l0 = esnbll(t, y, mu);
  l0 = l0 - 1e-10 * (1 + std::fabs(l0));
  for (int j = 0; j < 31; ++j) {
    if (esnbll(t + st, y, mu) >= l0) break;
    st = st / 2;
  }
  return t + st;
}

// .esnbll(), .esnbg() and .esnbt() alone: t, y, mu.
inline bool esnbget(const Node &a, double &t, std::vector<double> &y, std::vector<double> &mu, std::string &err) {
  return getd(a, "t", t, err, -HUGE_VAL, HUGE_VAL) && getv(a, "y", y, err, true) && getv(a, "mu", mu, err, true);
}
bool k_esnbl(const Node &a, Node &out, std::string &err) {
  double t = 0;
  std::vector<double> y, mu;
  if (!esnbget(a, t, y, mu, err)) return false;
  out = list();
  out.add("ll", num(esnbll(t, y, mu)));
  return true;
}
bool k_esnbd(const Node &a, Node &out, std::string &err) {
  double t = 0;
  std::vector<double> y, mu, gh(2);
  if (!esnbget(a, t, y, mu, err)) return false;
  esnbg(t, y, mu, gh.data());
  out = list();
  out.add("gh", vec(gh));
  return true;
}
bool k_esnbn(const Node &a, Node &out, std::string &err) {
  double t = 0;
  std::vector<double> y, mu;
  if (!esnbget(a, t, y, mu, err)) return false;
  out = list();
  out.add("t", num(esnbt(t, y, mu)));
  return true;
}

// .esnbi(): reweighted least squares at alpha exp(t) (0 without ht), t
// by esnbt() between the steps when ht; code 1 collinear, 2 no finite
// fit, 3 the means leave the finite range.
struct Esnb {
  std::vector<double> b, mu;
  double t = 0;
  int it = 0;
  bool cv = false;
};
inline int esnbi(const Mat &x, const std::vector<double> &y, const std::vector<double> &off, std::vector<double> mu,
                 bool ht, double t, double tol, double maxit, Esnb &f) {
  const std::size_t n = y.size();
  const int p = x.c;
  std::vector<double> b(p, NAN), wt(n), zz(n);
  Mat x1(x.r, p - 1);
  for (int j = 1; j < p; ++j) {
    for (int i = 0; i < x.r; ++i) x1(i, j - 1) = x(i, j);
  }
  bool cv = false;
  int it = 0;
  while (!cv && it < maxit) {
    ++it;
    const double al = ht ? std::exp(t) : 0;
    for (std::size_t i = 0; i < n; ++i) wt[i] = mu[i] / (1 + al * mu[i]);
    Mat l;
    if (!eschol(escp(x, wt.data()), l)) return it == 1 && !ht ? 1 : 2;
    for (std::size_t i = 0; i < n; ++i) zz[i] = wt[i] * (std::log(mu[i]) - off[i] + (y[i] - mu[i]) / mu[i]);
    const std::vector<double> sb = essol(l, escv(x, zz));
    mu = eslin(x1, p - 1, sb, off);
    for (double &m : mu) {
      m = std::exp(m);
      if (!std::isfinite(m) || m <= 0) return 3;
    }
    const double tn = ht ? esnbt(t, y, mu) : 0;
    cv = true;
    for (int j = 0; j < p; ++j) cv = cv && std::fabs(sb[j] - b[j]) <= tol * (1 + std::fabs(b[j]));
    cv = cv && (!ht || std::fabs(tn - t) <= tol);
    b = sb;
    t = tn;
  }
  f.b = b;
  f.mu = mu;
  f.t = t;
  f.it = it;
  f.cv = cv;
  return 0;
}

// nbreg() (.esnbf()): y, x (a column of 1 first), off, tol, maxit,
// checked in R; code (as esnbi()), b se alpha sealpha theta setheta ll llp
// iter conv.
bool k_esnbk(const Node &a, Node &out, std::string &err) {
  Mat x;
  std::vector<double> y, off;
  double tol = 0, maxit = 0;
  if (!getv(a, "y", y, err) || !getm(a, "x", x, err) || !getv(a, "off", off, err) ||
      !getd(a, "tol", tol, err, 0, HUGE_VAL) || !getd(a, "maxit", maxit, err, 1, HUGE_VAL)) {
    return false;
  }
  const std::size_t n = y.size();
  // the fit is on the columns centred and scaled (dstd.h), its estimate and
  // covariance mapped back below: iteratively reweighted least squares
  // solve the normal equations, whose condition number a column with a
  // large offset or scale would square
  std::vector<double> xz;
  const dstd::Std sd = dstd::make(x.v.data(), n, static_cast<std::size_t>(x.c), false, xz);
  x.v = xz;
  std::vector<double> mu(n), v(n);
  for (std::size_t i = 0; i < n; ++i) mu[i] = y[i] + 0.1;
  Esnb f;
  out = list();
  int code = esnbi(x, y, off, mu, false, 0, tol, maxit, f);
  if (code) {
    out.add("code", num(code));
    return true;
  }
  for (std::size_t i = 0; i < n; ++i) v[i] = y[i] * std::log(f.mu[i]) - f.mu[i] - std::lgamma(y[i] + 1);
  const double llp = eslsum(v);
  for (std::size_t i = 0; i < n; ++i) v[i] = (y[i] - f.mu[i]) * (y[i] - f.mu[i]) - y[i];
  const double s0 = eslsum(v);
  bool cv = f.cv;
  int it = f.it;
  if (s0 > 0) {
    for (std::size_t i = 0; i < n; ++i) v[i] = f.mu[i] * f.mu[i];
    Esnb g;
    code = esnbi(x, y, off, f.mu, true, std::log(s0 / eslsum(v)), tol, maxit, g);
    if (code) {
      out.add("code", num(code));
      return true;
    }
    f = g;
    cv = cv && g.cv;
    it += g.it;
  }
  const double al = s0 > 0 ? std::exp(f.t) : 0;
  for (std::size_t i = 0; i < n; ++i) v[i] = f.mu[i] / (1 + al * f.mu[i]);
  Mat l;
  if (!eschol(escp(x, v.data()), l)) {
    out.add("code", num(2));
    return true;
  }
  // the covariance, column by column of the inverse, on the scale of x
  const std::size_t pc = static_cast<std::size_t>(x.c);
  std::vector<double> V(pc * pc), se(pc);
  for (std::size_t k = 0; k < pc; ++k) {
    std::vector<double> e(pc, 0.0);
    e[k] = 1.0;
    const std::vector<double> col = essol(l, e);
    for (std::size_t j = 0; j < pc; ++j) V[k * pc + j] = col[j];
  }
  dstd::Map mp(pc);
  mp.cols(sd, 0);
  mp.back(f.b.data(), V.data());
  for (std::size_t k = 0; k < pc; ++k) se[k] = std::sqrt(V[k * pc + k]);
  double h = NAN;
  if (s0 > 0) {
    double gh[2];
    esnbg(f.t, y, f.mu, gh);
    h = gh[1];
  }
  const double st = !std::isnan(h) && h < 0 ? 1 / std::sqrt(-h) : NAN;
  out.add("code", num(0));
  out.add("b", vec(f.b));
  out.add("se", vec(se));
  out.add("alpha", num(al));
  out.add("sealpha", num(al * st));
  out.add("theta", num(1 / al));
  out.add("setheta", num(st / al));
  out.add("ll", num(s0 > 0 ? esnbll(f.t, y, f.mu) : llp));
  out.add("llp", num(llp));
  out.add("iter", ival(it));
  out.add("conv", lgl(cv));
  return true;
}

// .ebbsp() (estk::esbsp()): x, lo, hi, nseg; the basis matrix.
bool k_ebbsk(const Node &a, Node &out, std::string &err) {
  std::vector<double> x;
  double lo = 0, hi = 0, ns = 0;
  if (!getv(a, "x", x, err, true) || !getd(a, "lo", lo, err, -HUGE_VAL, HUGE_VAL) ||
      !getd(a, "hi", hi, err, -HUGE_VAL, HUGE_VAL) || !getd(a, "nseg", ns, err, 1, 1e6)) {
    return false;
  }
  const estk::Esm b = estk::esbsp(x, lo, hi, static_cast<int>(ns));
  Mat m(static_cast<int>(b.nr), static_cast<int>(b.nc));
  m.v = b.v;
  out = mnode(m);
  return true;
}

// .eb1st() (estk::eb1st()): size (0 equal), ms, nclus, u; sel (from 1)
// and pi1.
bool k_eb1sk(const Node &a, Node &out, std::string &err) {
  std::vector<double> ms, u, p1;
  double size = 0, nc = 0;
  if (!getd(a, "size", size, err, 0, 1) || !getv(a, "ms", ms, err) || !getd(a, "nclus", nc, err, 1, HUGE_VAL) ||
      !getv(a, "u", u, err)) {
    return false;
  }
  std::vector<std::size_t> sel;
  estk::eb1st(static_cast<int>(size), ms, nc, u.data(), ms.size(), sel, p1);
  std::vector<double> s;
  for (std::size_t i : sel) s.push_back(static_cast<double>(i) + 1);
  out = list();
  out.add("sel", ivec(s));
  out.add("pi1", vec(p1));
  return true;
}

// jdgdsp() after its counts (.ebjtab(), .ebgap()): n, o, e, vs of each
// judge, z, the codes jc and gc (from 1; hg false: no groups) and d.
bool k_ebjdk(const Node &a, Node &out, std::string &err) {
  std::vector<double> nr, o, e, vs, jc, gc, d;
  double z = 0;
  bool hg = false;
  if (!getv(a, "n", nr, err) || !getv(a, "o", o, err) || !getv(a, "e", e, err) || !getv(a, "vs", vs, err) ||
      !getd(a, "z", z, err, -HUGE_VAL, HUGE_VAL) || !getv(a, "jc", jc, err) || !getv(a, "gc", gc, err) ||
      !getv(a, "d", d, err) || !getb(a, "hg", hg, err)) {
    return false;
  }
  const estk::Ebj r = estk::ebjtab(nr, o, e, vs, z);
  out = list();
  out.add("rate", vec(r.rate));
  out.add("lo", vec(r.lo));
  out.add("hi", vec(r.hi));
  out.add("ex", vec(r.ex));
  out.add("eff", vec(r.eff));
  out.add("se", vec(r.se));
  out.add("b", vec(r.b));
  out.add("shr", vec(r.shr));
  out.add("tau2", num(r.tau2));
  out.add("sdnet", num(std::sqrt(r.tau2)));
  out.add("sdraw", num(r.sdraw));
  out.add("range", num(r.range));
  out.add("rangeshr", num(r.rshr));
  if (hg) {
    std::vector<int> j(jc.size()), g(jc.size());
    for (std::size_t i = 0; i < jc.size(); ++i) {
      j[i] = static_cast<int>(jc[i]) - 1;
      g[i] = gc[i] == 1 ? 0 : 1;
    }
    const estk::Ebg p = estk::ebgap(j, g, d, nr.size());
    out.add("n1", ivec(p.n1));
    out.add("n2", ivec(p.n2));
    out.add("r1", vec(p.r1));
    out.add("r2", vec(p.r2));
    out.add("gap", vec(p.gap));
    out.add("gse", vec(p.se));
    out.add("q", num(p.test.q));
    out.add("df", num(p.test.df));
    out.add("p", num(p.test.p));
    out.add("htau2", num(p.test.tau2));
    out.add("pooled", num(p.test.pooled));
  }
  return true;
}

// One step of the ETS recursions of .etsrun() and .etsstep(): the state
// l, b and the seasonal sv at j, alpha a, beta bt, gamma g, phi ph; the
// mean mu is formed by the caller.
struct Etsm {
  char e = 'A', t = 'N', s = 'N';
};
inline void etsupd(const Etsm &md, double a, double bt, double g, double ph, double bb, double sm, double ep,
                   double &l, double &b, double &sj) {
  const double q = md.e == 'A' ? 1 : (md.s == 'A' ? bb + sm : bb);
  l = bb + a * q * ep;
  if (md.t != 'N') b = ph * b + bt * q * ep;
  if (md.s == 'A') sj = sm + g * (md.e == 'A' ? ep : (bb + sm) * ep);
  if (md.s == 'M') sj = sm * (1 + g * ep);
}

inline bool etsmod(const Node &a, Etsm &md, std::string &err) {
  std::string e, t, s;
  if (!getch(a, "e", {"A", "M"}, e, err) || !getch(a, "t", {"N", "A"}, t, err) ||
      !getch(a, "s", {"N", "A", "M"}, s, err)) {
    return false;
  }
  md.e = e[0];
  md.t = t[0];
  md.s = s[0];
  return true;
}

// .etsrun(): y, m, e, t, s, p (alpha, beta, gamma, phi), l0, b0, s0;
// ok false (m2l Inf) when a mean leaves the admissible range, else m2l,
// fit, res, s2 and the last l, b, s.
bool k_etsrk(const Node &a, Node &out, std::string &err) {
  Etsm md;
  std::vector<double> y, p, sv;
  double m = 0, l = 0, b = 0;
  if (!getv(a, "y", y, err) || !getd(a, "m", m, err, 1, HUGE_VAL) || !etsmod(a, md, err) ||
      !getv(a, "p", p, err, true) || !getd(a, "l0", l, err, -HUGE_VAL, HUGE_VAL) ||
      !getd(a, "b0", b, err, -HUGE_VAL, HUGE_VAL) || !getv(a, "s0", sv, err, true)) {
    return false;
  }
  if (p.size() < 4) {
    err = msg("`p` must hold four numbers.");
    return false;
  }
  const std::size_t n = y.size(), mm = static_cast<std::size_t>(m);
  const double ph = md.t == 'N' ? 0 : p[3];
  if (md.t == 'N') b = 0;
  const bool mul = md.e == 'M' || md.s == 'M';
  std::vector<double> fit(n), res(n), r2(n);
  double lr = 0;
  out = list();
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t j = i % mm;
    const double bb = l + ph * b, sm = md.s == 'N' ? 0 : sv[j];
    const double mu = md.s == 'M' ? bb * sm : bb + sm;
    if (!std::isfinite(mu) || (mul && (mu <= 0 || bb <= 0))) {
      out.add("ok", lgl(false));
      out.add("m2l", num(HUGE_VAL));
      return true;
    }
    const double ep = md.e == 'A' ? y[i] - mu : (y[i] - mu) / mu;
    fit[i] = mu;
    res[i] = ep;
    r2[i] = ep * ep;
    if (md.e == 'M') lr = lr + std::log(std::fabs(mu));
    double sj = md.s == 'N' ? 0 : sv[j];
    etsupd(md, p[0], p[1], p[2], ph, bb, sm, ep, l, b, sj);
    if (md.s != 'N') sv[j] = sj;
  }
  const double nd = static_cast<double>(n), s2 = std::fmax(eslsum(r2) / nd, 1e-300);
  out.add("ok", lgl(true));
  out.add("m2l", num(nd * std::log(2 * 3.14159265358979323846 * s2) + nd + 2 * lr));
  out.add("fit", vec(fit));
  out.add("res", vec(res));
  out.add("s2", num(s2));
  out.add("l", num(l));
  out.add("b", num(b));
  out.add("s", vec(sv));
  return true;
}

// quantile(type = 7, na.rm = TRUE) at p.
inline double esq7(std::vector<double> x, double p) {
  x.erase(std::remove_if(x.begin(), x.end(), [](double v) { return std::isnan(v); }), x.end());
  if (x.empty()) return NAN;
  std::sort(x.begin(), x.end());
  const double idx = 1 + static_cast<double>(x.size() - 1) * p, lo = std::floor(idx), hi = std::ceil(idx);
  const double qs = x[static_cast<std::size_t>(lo) - 1], qh = x[static_cast<std::size_t>(hi) - 1];
  if (idx > lo && qh != qs) {
    const double h = idx - lo;
    return (1 - h) * qs + h * qh;
  }
  return qs;
}

// .etsfc() with .etsstep(): e, t, s, par (alpha, beta, gamma, phi), m,
// n (the values fitted), the last l, b, sv, h, level and the shocks z
// (nsim rows of h, by row); the mean path and the simulated limits.
bool k_etsfk(const Node &a, Node &out, std::string &err) {
  Etsm md;
  std::vector<double> p, s0, z;
  double m = 0, n = 0, l0 = 0, b0 = 0, h = 0, level = 0, nsim = 0;
  if (!etsmod(a, md, err) || !getv(a, "par", p, err, true) || !getd(a, "m", m, err, 1, HUGE_VAL) ||
      !getd(a, "n", n, err, 0, HUGE_VAL) || !getd(a, "l", l0, err, -HUGE_VAL, HUGE_VAL) ||
      !getd(a, "b", b0, err, -HUGE_VAL, HUGE_VAL) || !getv(a, "sv", s0, err, true) ||
      !getd(a, "h", h, err, 1, HUGE_VAL) || !getd(a, "level", level, err, 0, 1) || !getv(a, "z", z, err, true) ||
      !getd(a, "nsim", nsim, err, 1, HUGE_VAL)) {
    return false;
  }
  if (p.size() < 4) {
    err = msg("`par` must hold four numbers.");
    return false;
  }
  const std::size_t hh = static_cast<std::size_t>(h), ns = static_cast<std::size_t>(nsim),
                    mm = static_cast<std::size_t>(m), nn = static_cast<std::size_t>(n);
  if (z.size() != ns * hh) {
    err = msg("`z` must hold nsim * h numbers.");
    return false;
  }
  const double ph = md.t == 'N' ? 0 : p[3];
  // .etsstep(): the value at j with shock ep, the state moved on
  const auto step = [&](double &l, double &b, std::vector<double> &sv, std::size_t j, double ep) {
    const double bb = l + ph * b, sm = md.s == 'N' ? 0 : sv[j];
    const double mu = md.s == 'M' ? bb * sm : bb + sm;
    const double yv = md.e == 'A' ? mu + ep : mu * (1 + ep);
    double sj = sm;
    etsupd(md, p[0], p[1], p[2], ph, bb, sm, ep, l, b, sj);
    if (md.s != 'N') sv[j] = sj;
    return yv;
  };
  std::vector<double> mn(hh), lo(hh), hi(hh);
  std::vector<std::vector<double>> sim(hh, std::vector<double>(ns));
  {
    double l = l0, b = b0;
    std::vector<double> sv = s0;
    for (std::size_t i = 0; i < hh; ++i) mn[i] = step(l, b, sv, (nn + i) % mm, 0);
  }
  for (std::size_t k = 0; k < ns; ++k) {
    double l = l0, b = b0;
    std::vector<double> sv = s0;
    for (std::size_t i = 0; i < hh; ++i) sim[i][k] = step(l, b, sv, (nn + i) % mm, z[k * hh + i]);
  }
  const double al = (1 - level) / 2;
  for (std::size_t i = 0; i < hh; ++i) {
    lo[i] = esq7(sim[i], al);
    hi[i] = esq7(sim[i], 1 - al);
  }
  out = list();
  out.add("mean", vec(mn));
  out.add("lo", vec(lo));
  out.add("hi", vec(hi));
  return true;
}

// .eftpm(): the truncated product P-value of each row of pm at tau, with
// R's choose() and its scalar total in double.
bool k_evtpk(const Node &a, Node &out, std::string &err) {
  Mat pm;
  double tau = 0;
  if (!getm(a, "pm", pm, err) || !getd(a, "tau", tau, err, 0, 1)) return false;
  const int k = pm.c;
  std::vector<double> comb(static_cast<std::size_t>(pm.r));
  for (int i = 0; i < pm.r; ++i) {
    std::vector<double> lg;
    bool zero = false;
    for (int c = 0; c < k; ++c) {
      const double v = pm(i, c);
      if (v <= tau) {
        zero = zero || v == 0;
        lg.push_back(std::log(v));
      }
    }
    if (lg.empty() || zero) {
      comb[static_cast<std::size_t>(i)] = lg.empty() ? 1 : 0;
      continue;
    }
    const double lw = eslsum(lg);
    double tot = 0;
    for (int j = 1; j <= k; ++j) {
      // choose(k, j) of R: the product, rounded to a whole number
      const int jj = k - j < j ? k - j : j;
      double ch = jj == 0 ? 1 : k;
      for (int h = 2; h <= jj; ++h) ch *= static_cast<double>(k - h + 1) / h;
      const double cf = std::nearbyint(ch) * std::pow(1 - tau, k - j);
      if (lw <= j * std::log(tau)) {
        const double q = j * std::log(tau) - lw;
        std::vector<double> tm(static_cast<std::size_t>(j));
        for (int s = 0; s < j; ++s) {
          tm[static_cast<std::size_t>(s)] = std::exp(lw + (s == 0 ? 0.0 : s * std::log(q)) - std::lgamma(s + 1.0));
        }
        tot = tot + cf * eslsum(tm);
      } else {
        tot = tot + cf * std::pow(tau, j);
      }
    }
    comb[static_cast<std::size_t>(i)] = std::fmin(1.0, tot);
  }
  out = list();
  out.add("comb", vec(comb));
  return true;
}

// rank() of R, the mean rank on ties.
inline std::vector<double> esrank(const std::vector<double> &x) {
  const std::size_t n = x.size();
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&x](std::size_t a, std::size_t b) { return x[a] < x[b]; });
  std::vector<double> r(n);
  for (std::size_t i = 0; i < n;) {
    std::size_t j = i;
    while (j + 1 < n && x[o[j + 1]] == x[o[i]]) ++j;
    const double v = static_cast<double>(i + j + 2) / 2;
    for (std::size_t h = i; h <= j; ++h) r[o[h]] = v;
    i = j + 1;
  }
  return r;
}

// .efrank(): for j = ncol(y), ..., 2 the ranks of the first j groups in
// each block (row): the rank sum of group j, its mean and variance, z.
bool k_evrkk(const Node &a, Node &out, std::string &err) {
  Mat y;
  if (!getm(a, "y", y, err)) return false;
  std::vector<double> st, mn, va, zs;
  for (int j = y.c; j >= 2; --j) {
    std::vector<double> sa, am, rv;
    for (int i = 0; i < y.r; ++i) {
      std::vector<double> row(static_cast<std::size_t>(j));
      for (int c = 0; c < j; ++c) row[static_cast<std::size_t>(c)] = y(i, c);
      const std::vector<double> rk = esrank(row);
      long double sm = 0;
      for (double r : rk) sm += r;
      const double m = static_cast<double>(sm / j);
      long double s2 = 0;
      for (double r : rk) s2 += static_cast<long double>(r - m) * (r - m);
      sa.push_back(rk[static_cast<std::size_t>(j) - 1]);
      am.push_back(m);
      rv.push_back(static_cast<double>(s2) / j);
    }
    const double s = eslsum(sa), m = eslsum(am), v = eslsum(rv);
    st.push_back(s);
    mn.push_back(m);
    va.push_back(v);
    zs.push_back((s - m) / std::sqrt(v));
  }
  out = list();
  out.add("stat", vec(st));
  out.add("mean", vec(mn));
  out.add("var", vec(va));
  out.add("z", vec(zs));
  return true;
}

// .ewfit() of ewacc(): x (0/1), p1, p2, a1 and q = qchisq(level, 1),
// checked in R. code 1 theta not identified, 2 no theta gives every choice
// a positive chance; else theta (.ewmax()), se, lo, hi (.ewend() by
// uniroot()), acc, loglik, n.
bool k_ewfk(const Node &a, Node &out, std::string &err) {
  std::vector<double> x, p1, p2, a1;
  double q = 0;
  if (!getv(a, "x", x, err) || !getv(a, "p1", p1, err) || !getv(a, "p2", p2, err) || !getv(a, "a1", a1, err) ||
      !getd(a, "q", q, err, -HUGE_VAL, HUGE_VAL)) {
    return false;
  }
  const std::size_t n = x.size();
  std::vector<double> al(n), b(n), v(n);
  bool allz = true;
  for (std::size_t i = 0; i < n; ++i) {
    al[i] = 1 - a1[i];
    b[i] = p1[i] + p2[i] + a1[i] - 1;
    allz = allz && b[i] == 0;
  }
  out = list();
  if (allz) {
    out.add("code", num(1));
    return true;
  }
  const auto ll = [&](double t) {
    for (std::size_t i = 0; i < n; ++i) {
      const double p = al[i] + b[i] * t;
      v[i] = x[i] == 1 ? std::log(p) : std::log1p(-p);
    }
    return eslsum(v);
  };
  if (!std::isfinite(ll(0)) && !std::isfinite(ll(1)) && !std::isfinite(ll(0.5))) {
    out.add("code", num(2));
    return true;
  }
  const auto sc = [&](double t) {
    for (std::size_t i = 0; i < n; ++i) {
      const double p = al[i] + b[i] * t;
      v[i] = b[i] == 0 ? 0 : (x[i] == 1 ? b[i] / p : -b[i] / (1 - p));
    }
    return eslsum(v);
  };
  double th = 0;
  if (sc(0) <= 0) {
    th = 0;
  } else if (sc(1) >= 0) {
    th = 1;
  } else {
    double lo = 0, hi = 1;
    while (hi - lo > 1e-14) {
      const double md = (lo + hi) / 2;
      if (sc(md) > 0) lo = md;
      else hi = md;
    }
    th = (lo + hi) / 2;
  }
  const double l0 = ll(th);
  for (std::size_t i = 0; i < n; ++i) {
    const double p = al[i] + b[i] * th;
    v[i] = b[i] * b[i] * (x[i] == 1 ? 1 / (p * p) : 1 / ((1 - p) * (1 - p)));
  }
  const double info = eslsum(v), se = th > 0 && th < 1 ? 1 / std::sqrt(info) : NAN;
  const auto dv = [&](double t) { return 2 * (l0 - ll(t)) - q; };
  const auto end = [&](double e) {
    if (e == th) return e;
    if (std::isfinite(dv(e)) && !(dv(e) > 0)) return e;
    const auto f = [&](double t) {
      const double d = dv(t);
      return std::isfinite(d) ? d : 1e300;
    };
    const double lo = std::min(th, e), hi = std::max(th, e);
    return kutil::zeroin(lo, hi, f(lo), f(hi), f, 1e-12);
  };
  std::vector<double> acc(n), ci{end(0), end(1)};
  for (std::size_t i = 0; i < n; ++i) acc[i] = p1[i] * th + a1[i] * (1 - th);
  out.add("code", num(0));
  out.add("theta", num(th));
  out.add("se", num(se));
  out.add("ci", vec(ci));
  out.add("acc", vec(acc));
  out.add("loglik", num(l0));
  out.add("n", ival(static_cast<double>(n)));
  return true;
}

// The columns of the n x k matrix nm (any doubles: R checked them).
inline std::vector<std::vector<double>> escols(const Node &a, const char *nm) {
  const Node *x = a.at(nm);
  const std::size_t n = x->dim.empty() ? x->d.size() : static_cast<std::size_t>(x->dim[0]);
  const std::size_t k = n ? x->d.size() / n : 0;
  std::vector<std::vector<double>> c(k);
  for (std::size_t j = 0; j < k; ++j) {
    const auto b = x->d.begin() + static_cast<std::ptrdiff_t>(j * n);
    c[j].assign(b, b + static_cast<std::ptrdiff_t>(n));
  }
  return c;
}

// altz() (esak::altz()): m (0 public, 1 private, 2 nonmfg) and x, the
// columns wc re ebit eq ta tl (sales); z and zone (0, 1, 2; NA).
bool k_altzk(const Node &a, Node &out, std::string &err) {
  double m = 0;
  if (!getd(a, "m", m, err, 0, 2) || !a.at("x")) {
    if (err.empty()) err = msg("`x` must be given.");
    return false;
  }
  const std::vector<std::vector<double>> c = escols(a, "x");
  if (c.size() < (m == 2 ? 6u : 7u)) {
    err = msg("`x` must have %d columns.", m == 2 ? 6 : 7);
    return false;
  }
  std::vector<double> z, zd;
  std::vector<int> zone;
  esak::altz(static_cast<int>(m), c, z, zone);
  for (int v : zone) zd.push_back(v < 0 ? NAN : v);
  out = list();
  out.add("z", vec(z));
  out.add("zone", vec(zd));
  return true;
}

// benm() (esak::benm()): x, the eleven columns, and cut; m, flag (1, 0,
// NA) and the eight indices.
bool k_benmk(const Node &a, Node &out, std::string &err) {
  double cut = 0;
  if (!getd(a, "cut", cut, err, -HUGE_VAL, HUGE_VAL) || !a.at("x")) {
    if (err.empty()) err = msg("`x` must be given.");
    return false;
  }
  const std::vector<std::vector<double>> c = escols(a, "x");
  if (c.size() != 11 || c[0].size() < 2) {
    err = msg("`x` must have eleven columns and two rows.");
    return false;
  }
  std::vector<std::vector<double>> ix;
  std::vector<double> ms, fd;
  std::vector<int> fl;
  esak::benm(c, cut, ix, ms, fl);
  for (int v : fl) fd.push_back(v < 0 ? NAN : v);
  static const char *const in[8] = {"dsri", "gmi", "aqi", "sgi", "depi", "sgai", "tata", "lvgi"};
  out = list();
  out.add("m", vec(ms));
  out.add("flag", vec(fd));
  for (int j = 0; j < 8; ++j) out.add(in[j], vec(ix[static_cast<std::size_t>(j)]));
  return true;
}

// The session's generator from .cbst(): its state c(kind, position, 624
// words), or a seed when R's generator is of other kinds.
inline void esrng(rng &g, const std::vector<double> &st) {
  if (st.size() == 626) {
    g.mti = static_cast<int>(st[1]);
    for (int j = 0; j < 624; ++j) g.mt[j] = static_cast<std::uint32_t>(static_cast<std::int32_t>(st[j + 2]));
  }
}
// The state for .cbrs() (empty when the kernel drew from a seed).
inline std::vector<double> esrst(const rng &g, const std::vector<double> &st) {
  if (st.size() != 626) return {};
  std::vector<double> o(626);
  o[0] = st[0];
  o[1] = g.mti;
  for (int j = 0; j < 624; ++j) o[j + 2] = static_cast<std::int32_t>(g.mt[j]);
  return o;
}

// fbloop() with .fbrun(): lam, days, prior (one per region), fix, nrep,
// level, st (.cbst()); the mean and type-7 limits of each region's share
// by day (days by regions), the final shares (nrep by regions), their
// mean, sd and limits, and st.
bool k_fblpk(const Node &a, Node &out, std::string &err) {
  std::vector<double> lam, prior, st;
  double days = 0, nrep = 0, level = 0;
  bool fix = false;
  if (!getv(a, "lam", lam, err) || !getd(a, "days", days, err, 1, 1e7) || !getv(a, "prior", prior, err) ||
      !getb(a, "fix", fix, err) || !getd(a, "nrep", nrep, err, 1, 1e7) || !getd(a, "level", level, err, 0, 1) ||
      !getv(a, "st", st, err)) {
    return false;
  }
  const std::size_t R = lam.size(), T = static_cast<std::size_t>(days), M = static_cast<std::size_t>(nrep);
  rng g(st.size() == 626 ? 1 : static_cast<int>(st[0]));
  esrng(g, st);
  std::vector<double> N(M * R), P(M * R), u(M), v(M), sh(M * R), col(M);
  for (std::size_t i = 0; i < M; ++i) {
    for (std::size_t j = 0; j < R; ++j) N[i * R + j] = prior[j];
  }
  const double al = (1 - level) / 2;
  std::vector<double> mn(T * R), lo(T * R), hi(T * R);
  const auto rsum = [&](std::size_t i) {
    long double s = 0;
    for (std::size_t j = 0; j < R; ++j) s += N[i * R + j];
    return static_cast<double>(s);
  };
  for (std::size_t t = 0; t < T; ++t) {
    for (std::size_t i = 0; i < M; ++i) {
      const double tot = rsum(i);
      for (std::size_t j = 0; j < R; ++j) P[i * R + j] = N[i * R + j] / tot;
    }
    for (std::size_t i = 0; i < M; ++i) u[i] = g.unif();
    for (std::size_t i = 0; i < M; ++i) v[i] = g.unif();
    for (std::size_t i = 0; i < M; ++i) {
      // r: 1 + the cumulative shares at or below u, at most R
      double cp = 0;
      std::size_t r = 1;
      for (std::size_t j = 0; j < R; ++j) {
        cp = cp + P[i * R + j];
        r += u[i] >= cp;
      }
      r = std::min(r, R) - 1;
      if (v[i] < lam[r]) N[i * R + r] = N[i * R + r] + (fix ? 1 / P[i * R + r] : 1.0);
    }
    for (std::size_t i = 0; i < M; ++i) {
      const double s = rsum(i);
      for (std::size_t j = 0; j < R; ++j) sh[i * R + j] = N[i * R + j] / s;
    }
    for (std::size_t j = 0; j < R; ++j) {
      for (std::size_t i = 0; i < M; ++i) col[i] = sh[i * R + j];
      mn[t + T * j] = esrmean(col);
      lo[t + T * j] = esq7(col, al);
      hi[t + T * j] = esq7(col, 1 - al);
    }
  }
  Mat fin(static_cast<int>(M), static_cast<int>(R));
  std::vector<double> fm(R), fs(R), fl(R), fh(R);
  for (std::size_t j = 0; j < R; ++j) {
    long double s = 0;
    for (std::size_t i = 0; i < M; ++i) {
      col[i] = sh[i * R + j];
      fin(static_cast<int>(i), static_cast<int>(j)) = col[i];
      s += col[i];
    }
    fm[j] = static_cast<double>(s / static_cast<long double>(M));
    fs[j] = M > 1 ? std::sqrt(esrvar(col)) : NAN;
    fl[j] = esq7(col, al);
    fh[j] = esq7(col, 1 - al);
  }
  out = list();
  out.add("mean", vec(mn));
  out.add("lo", vec(lo));
  out.add("hi", vec(hi));
  out.add("final", mnode(fin));
  out.add("fmean", vec(fm));
  out.add("fsd", vec(fs));
  out.add("flo", vec(fl));
  out.add("fhi", vec(fh));
  out.add("st", ivec(esrst(g, st)));
  return true;
}

// nigtst() with .fatsec(), .fatsum(), .fatlast() and .fatdup(): v (the
// amounts), d2 (their first two digits), top; the second-digit MAD, the
// counts and sums of the first two digits (10 to 99) and their shares,
// the last two digits (0 to 99) with chisq and p, and the top repeated
// amounts with their counts.
bool k_fatnk(const Node &a, Node &out, std::string &err) {
  std::vector<double> v, d2;
  double top = 0;
  if (!getv(a, "v", v, err) || !getv(a, "d2", d2, err, true) || !getd(a, "top", top, err, 1, HUGE_VAL)) return false;
  const std::size_t n = v.size();
  // .fatsec(): the second digits against their Benford shares
  std::vector<double> c10(10, 0.0);
  double ns = 0;
  for (double d : d2) {
    if (d > 0) {
      c10[static_cast<std::size_t>(std::fmod(d, 10.0))] += 1;
      ns += 1;
    }
  }
  long double md = 0;
  for (int d = 0; d < 10; ++d) {
    long double e = 0;
    for (int i = 1; i <= 9; ++i) e += std::log10(1 + 1.0 / (10 * i + d));
    md += std::fabs(c10[d] / ns - static_cast<double>(e));
  }
  // .fatsum()
  std::vector<double> cn(90, 0.0), sm(90), sh(90);
  std::vector<long double> ls(90, 0.0L);
  for (std::size_t i = 0; i < n; ++i) {
    if (d2[i] >= 10 && d2[i] <= 99) {
      const auto j = static_cast<std::size_t>(d2[i]) - 10;
      cn[j] += 1;
      ls[j] += v[i];
    }
  }
  long double tot = 0;
  for (std::size_t j = 0; j < 90; ++j) tot += sm[j] = static_cast<double>(ls[j]);
  for (std::size_t j = 0; j < 90; ++j) sh[j] = sm[j] / static_cast<double>(tot);
  // .fatlast()
  std::vector<double> o(100, 0.0);
  double m = 0;
  for (double x : v) {
    if (x >= 10 && x < 9007199254740992.0) {
      o[static_cast<std::size_t>(std::fmod(std::floor(x), 100.0))] += 1;
      m += 1;
    }
  }
  const double e = m / 100;
  double chi = NAN, p = NAN;
  if (m > 0) {
    long double s = 0;
    for (double c : o) s += (c - e) * (c - e) / e;
    chi = static_cast<double>(s);
    p = clab_pchisq(chi, 99, 0);
  }
  // .fatdup(): the distinct amounts by count (down), then amount
  std::vector<double> u, cnt;
  std::unordered_map<double, std::size_t> at;
  for (double x : v) {
    const auto r = at.emplace(x, u.size());
    if (r.second) {
      u.push_back(x);
      cnt.push_back(0);
    }
    cnt[r.first->second] += 1;
  }
  std::vector<std::size_t> ix;
  for (std::size_t i = 0; i < u.size(); ++i) {
    if (cnt[i] > 1) ix.push_back(i);
  }
  std::sort(ix.begin(), ix.end(), [&](std::size_t x, std::size_t y) {
    return cnt[x] != cnt[y] ? cnt[x] > cnt[y] : u[x] < u[y];
  });
  if (static_cast<double>(ix.size()) > top) ix.resize(static_cast<std::size_t>(top));
  std::vector<double> da, dc, ds;
  for (std::size_t i : ix) {
    da.push_back(u[i]);
    dc.push_back(cnt[i]);
    ds.push_back(cnt[i] / static_cast<double>(n));
  }
  out = list();
  out.add("mad", num(static_cast<double>(md) / 10));
  out.add("n", ivec(cn));
  out.add("sum", vec(sm));
  out.add("share", vec(sh));
  out.add("count", ivec(o));
  out.add("exp", num(e));
  out.add("chisq", num(chi));
  out.add("p", num(p));
  out.add("amount", vec(da));
  out.add("dcount", ivec(dc));
  out.add("dshare", vec(ds));
  return true;
}

// rsfac() with .fatrsf(): x and g (its group, 1 to ng); by group n, the
// total, the largest and second amounts, their ratio and the largest over
// the mean of the others (NA for one amount).
bool k_fatrk(const Node &a, Node &out, std::string &err) {
  std::vector<double> x, g;
  double ng = 0;
  if (!getv(a, "x", x, err) || !getv(a, "g", g, err) || !getd(a, "ng", ng, err, 1, 1e9)) return false;
  const auto G = static_cast<std::size_t>(ng);
  std::vector<std::vector<double>> s(G);
  for (std::size_t i = 0; i < x.size(); ++i) s[static_cast<std::size_t>(g[i]) - 1].push_back(x[i]);
  Mat r(6, static_cast<int>(G), NAN);
  for (std::size_t j = 0; j < G; ++j) {
    std::vector<double> &w = s[j];
    const int c = static_cast<int>(j);
    r(0, c) = static_cast<double>(w.size());
    r(1, c) = eslsum(w);
    std::sort(w.begin(), w.end(), std::greater<double>());
    r(2, c) = w[0];
    if (w.size() < 2) continue;
    long double t = 0;
    for (std::size_t i = 1; i < w.size(); ++i) t += w[i];
    r(3, c) = w[1];
    r(4, c) = w[0] / w[1];
    r(5, c) = w[0] / (static_cast<double>(t) / static_cast<double>(w.size() - 1));
  }
  out = list();
  out.add("r", mnode(r));
  return true;
}

// rndnum() with .fatrnd() and the counts of .fatlim(): x, g (its group,
// 1 to ng), dp, mult, lim and w (lim 0: none); by group (and multiple)
// the amounts round to it and the binomial p, and the amounts within w
// below and above lim with the binomial p.
bool k_fatdk(const Node &a, Node &out, std::string &err) {
  std::vector<double> x, g, mult;
  double ng = 0, dp = 0, lim = 0, w = 0;
  if (!getv(a, "x", x, err) || !getv(a, "g", g, err) || !getd(a, "ng", ng, err, 1, 1e9) ||
      !getd(a, "dp", dp, err, 0, 6) || !getv(a, "mult", mult, err) || !getd(a, "lim", lim, err, 0, HUGE_VAL) ||
      !getd(a, "w", w, err, 0, HUGE_VAL)) {
    return false;
  }
  const auto G = static_cast<std::size_t>(ng);
  const std::size_t M = mult.size();
  const double sc = std::pow(10.0, dp);
  std::vector<double> n(G, 0.0), k(G * M, 0.0), p(G * M), nb(G, 0.0), na(G, 0.0), pl(G);
  for (std::size_t i = 0; i < x.size(); ++i) {
    const auto j = static_cast<std::size_t>(g[i]) - 1;
    n[j] += 1;
    const double q = std::nearbyint(x[i] * sc);
    for (std::size_t h = 0; h < M; ++h) k[j * M + h] += std::fmod(q, mult[h] * sc) == 0;
    nb[j] += x[i] >= lim - w && x[i] < lim;
    na[j] += x[i] >= lim && x[i] < lim + w;
  }
  for (std::size_t j = 0; j < G; ++j) {
    for (std::size_t h = 0; h < M; ++h) p[j * M + h] = clab_pbinom(k[j * M + h] - 1, n[j], 1 / (mult[h] * sc), 0);
    pl[j] = nb[j] + na[j] > 0 ? clab_pbinom(nb[j] - 1, nb[j] + na[j], 0.5, 0) : NAN;
  }
  out = list();
  out.add("n", ivec(n));
  out.add("k", vec(k));
  out.add("p", vec(p));
  out.add("below", ivec(nb));
  out.add("above", ivec(na));
  out.add("pl", vec(pl));
  return true;
}

// fcacc() with .fcscl(), .fcint() and .fcpin(): y, f, ins (NULL: no
// scale), per, lo and hi (NULL: none), level, q (n by tau) and tau (NULL:
// none); the mean, absolute, squared and percentage errors, the zeros of
// y, the MASE scale, the coverage, width and interval score, and the
// pinball losses.
bool k_fcack(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, f, ins, lo, hi, q, tau;
  double per = 0, level = 0;
  if (!getv(a, "y", y, err) || !getv(a, "f", f, err) || !getv(a, "ins", ins, err, false, true) ||
      !getd(a, "per", per, err, 1, HUGE_VAL) || !getv(a, "lo", lo, err, false, true) ||
      !getv(a, "hi", hi, err, false, true) || !getd(a, "level", level, err, 0, 1) ||
      !getv(a, "q", q, err, false, true) || !getv(a, "tau", tau, err, false, true)) {
    return false;
  }
  const std::size_t n = y.size();
  std::vector<double> e(n), ae(n), e2(n), pe;
  double nz = 0;
  for (std::size_t i = 0; i < n; ++i) {
    e[i] = y[i] - f[i];
    ae[i] = std::fabs(e[i]);
    e2[i] = e[i] * e[i];
    if (y[i] != 0) {
      pe.push_back(std::fabs(e[i] / y[i]));
    } else {
      nz += 1;
    }
  }
  double sc = NAN;
  if (!ins.empty()) {
    const auto p = static_cast<std::size_t>(per);
    std::vector<double> d(ins.size() - p);
    for (std::size_t i = 0; i < d.size(); ++i) d[i] = std::fabs(ins[i + p] - ins[i]);
    sc = esrmean(d);
  }
  out = list();
  out.add("me", num(esrmean(e)));
  out.add("mae", num(esrmean(ae)));
  out.add("rmse", num(std::sqrt(esrmean(e2))));
  out.add("mape", num(pe.empty() ? NAN : 100 * esrmean(pe)));
  out.add("nzero", ival(nz));
  out.add("sc", num(sc));
  if (!lo.empty()) {
    const double al = 1 - level;
    std::vector<double> w(n), s(n);
    long double cv = 0;
    for (std::size_t i = 0; i < n; ++i) {
      w[i] = hi[i] - lo[i];
      s[i] = w[i] + 2 / al * (lo[i] - y[i]) * (y[i] < lo[i]) + 2 / al * (y[i] - hi[i]) * (y[i] > hi[i]);
      cv += lo[i] <= y[i] && y[i] <= hi[i];
    }
    out.add("cover", num(static_cast<double>(cv / static_cast<long double>(n))));
    out.add("width", num(esrmean(w)));
    out.add("score", num(esrmean(s)));
  }
  if (!tau.empty()) {
    std::vector<double> ls(tau.size()), d(n);
    for (std::size_t j = 0; j < tau.size(); ++j) {
      for (std::size_t i = 0; i < n; ++i) {
        const double r = y[i] - q[j * n + i];
        d[i] = r * (tau[j] - (r < 0));
      }
      ls[j] = esrmean(d);
    }
    out.add("loss", vec(ls));
  }
  return true;
}

// The scores of .fcsc() over the errors e[i] (NaN: none) at scales sc[i]:
// n, me, mae, rmse and mase into r.
inline void fcsc(const std::vector<double> &e, const std::vector<double> &sc, double *r) {
  std::vector<double> ok, ae, e2, rs;
  for (std::size_t i = 0; i < e.size(); ++i) {
    if (std::isnan(e[i])) continue;
    ok.push_back(e[i]);
    ae.push_back(std::fabs(e[i]));
    e2.push_back(e[i] * e[i]);
    if (!std::isnan(sc[i]) && sc[i] > 0) rs.push_back(std::fabs(e[i]) / sc[i]);
  }
  r[0] = static_cast<double>(ok.size());
  r[1] = esrmean(ok);
  r[2] = esrmean(ae);
  r[3] = std::sqrt(esrmean(e2));
  r[4] = rs.empty() ? NAN : esrmean(rs);
}

// fcroll() with .fcone() and .fcsc(): y, per, h, mt (the methods, 1 naive
// .. 5 hw), orig (the origins) and hw (the hw forecasts, h by origin, NaN
// past the series; NULL without hw); by method the scores at each horizon
// (rows h) and over all (one row): n, me, mae, rmse, mase.
bool k_fcrlk(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, mt, orig, hw;
  double per = 0, hh = 0;
  if (!getv(a, "y", y, err) || !getd(a, "per", per, err, 1, HUGE_VAL) || !getd(a, "h", hh, err, 1, 1e9) ||
      !getv(a, "mt", mt, err) || !getv(a, "orig", orig, err) || !getv(a, "hw", hw, err, true, true)) {
    return false;
  }
  const auto h = static_cast<std::size_t>(hh), no = orig.size(), nm = mt.size();
  const auto m = static_cast<std::size_t>(per);
  const std::size_t n = y.size();
  std::vector<double> sc(no, NAN), e(nm * h * no, NAN);  // e[(j * no + o) * h + k]
  for (std::size_t o = 0; o < no; ++o) {
    const auto tt = static_cast<std::size_t>(orig[o]);
    if (tt > m) {
      std::vector<double> d(tt - m);
      for (std::size_t i = 0; i < d.size(); ++i) d[i] = std::fabs(y[i + m] - y[i]);
      sc[o] = esrmean(d);
    }
    const std::size_t kmax = std::min(h, n - tt);
    for (std::size_t j = 0; j < nm; ++j) {
      for (std::size_t k = 1; k <= kmax; ++k) {
        double fc = NAN;
        switch (static_cast<int>(mt[j])) {
          case 1:
            fc = y[tt - 1];
            break;
          case 2: {
            const double ix = static_cast<double>(tt + k) - per * std::ceil(static_cast<double>(k) / per);
            if (ix >= 1) fc = y[static_cast<std::size_t>(ix) - 1];
            break;
          }
          case 3: {
            const std::size_t pos = (tt + k - 1) % m;
            std::vector<double> s;
            for (std::size_t i = 0; i < tt; ++i) {
              if (i % m == pos) s.push_back(y[i]);
            }
            fc = esrmean(s);
            break;
          }
          case 4:
            fc = y[tt - 1] + static_cast<double>(k) * (y[tt - 1] - y[0]) / static_cast<double>(tt - 1);
            break;
          default:
            fc = hw[o * h + k - 1];
        }
        e[(j * no + o) * h + k - 1] = y[tt + k - 1] - fc;
      }
    }
  }
  Mat r(static_cast<int>(nm * (h + 1)), 5);
  std::vector<double> ev(no), all(no * h), sa(no * h), st(5);
  for (std::size_t o = 0; o < no; ++o) {
    for (std::size_t k = 0; k < h; ++k) sa[o * h + k] = sc[o];
  }
  const auto put = [&](std::size_t row) {
    for (int c = 0; c < 5; ++c) r(static_cast<int>(row), c) = st[c];
  };
  for (std::size_t j = 0; j < nm; ++j) {
    for (std::size_t k = 0; k < h; ++k) {
      for (std::size_t o = 0; o < no; ++o) ev[o] = e[(j * no + o) * h + k];
      fcsc(ev, sc, st.data());
      put(j * h + k);
    }
    for (std::size_t i = 0; i < no * h; ++i) all[i] = e[j * no * h + i];
    fcsc(all, sa, st.data());
    put(nm * h + j);
  }
  out = list();
  out.add("r", mnode(r));
  return true;
}

// .fdone() of fdrep(): v (the values with a group), g (their groups, 1 to
// ng) and lambda; the values moved by lambda towards the median over the
// groups of each group's quantile at the value's rank in its own group.
bool k_fdrpk(const Node &a, Node &out, std::string &err) {
  std::vector<double> g;
  double ng = 0, lambda = 0;
  const Node *vn = a.at("v");
  if (!vn || vn->k != Node::NUM || !getv(a, "g", g, err) || !getd(a, "ng", ng, err, 1, 1e9) ||
      !getd(a, "lambda", lambda, err, 0, 1)) {
    if (err.empty()) err = "`v` must be numeric.";
    return false;
  }
  const std::vector<double> &v = vn->d;
  const std::size_t n = v.size(), G = static_cast<std::size_t>(ng);
  std::vector<std::vector<std::size_t>> ix(G);
  for (std::size_t i = 0; i < n; ++i) ix[static_cast<std::size_t>(g[i]) - 1].push_back(i);
  // u: the rank (ties averaged) within the group over its size
  std::vector<double> u(n);
  std::vector<std::vector<double>> srt;
  for (auto &k : ix) {
    if (k.empty()) continue;
    std::vector<std::size_t> o(k);
    std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t y) { return v[x] < v[y]; });
    for (std::size_t i = 0; i < o.size();) {
      std::size_t j = i;
      while (j + 1 < o.size() && v[o[j + 1]] == v[o[i]]) ++j;
      for (std::size_t l = i; l <= j; ++l) u[o[l]] = (static_cast<double>(i + j + 2) / 2.) / static_cast<double>(k.size());
      i = j + 1;
    }
    std::vector<double> s;
    for (std::size_t i : o) s.push_back(v[i]);
    srt.push_back(std::move(s));
  }
  std::vector<double> r(n), q(srt.size());
  const std::size_t L = srt.size(), half = (L + 1) / 2;
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t l = 0; l < L; ++l) {
      const double c = std::ceil(u[i] * static_cast<double>(srt[l].size()) - 1e-9);
      q[l] = srt[l][static_cast<std::size_t>(std::max(1.0, c)) - 1];
    }
    // median()
    std::vector<double> w(q);
    std::sort(w.begin(), w.end());
    const double md = L % 2 ? w[half - 1] : esrmean({w[half - 1], w[half]});
    r[i] = (1 - lambda) * v[i] + lambda * md;
  }
  out = list();
  out.add("v", vec(r));
  return true;
}

// .j2top(): the cases score s flags at the top share q of the weight w.
inline std::vector<char> j2top(const double *s, const std::vector<double> &w, double q) {
  const std::size_t n = w.size();
  std::vector<double> u(s, s + n);
  std::sort(u.begin(), u.end(), std::greater<double>());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  std::vector<double> rs(u.size(), 0.0);  // rowsum(): double sums
  for (std::size_t i = 0; i < n; ++i) {
    const auto j = static_cast<std::size_t>(std::lower_bound(u.begin(), u.end(), s[i], std::greater<double>()) - u.begin());
    rs[j] += w[i];
  }
  std::vector<double> cw(u.size());
  long double c = 0;
  for (std::size_t j = 0; j < u.size(); ++j) cw[j] = static_cast<double>(c += rs[j]);
  const double tot = cw.back();
  std::size_t j = 0;
  while (j < cw.size() && !(cw[j] >= q * tot - 1e-9 * tot)) ++j;
  std::vector<char> f(n);
  for (std::size_t i = 0; i < n; ++i) f[i] = j < u.size() ? s[i] >= u[j] : 0;
  return f;
}

// flgcmp() with .j2flg() and .j2sys(): sc (the scores a, b and more, n by
// k), y, o, w, top, g (the group of each case, 1 to ng; 0 for none), ng,
// st (the stratum of each case) and ea (the seeds of the permutations;
// NULL for none); tab (by top share: the weights flagged by a, b and both,
// the overlap, the outcome rates of both, a only, b only, a and b, and
// the counts observed of both, a only and b only) and sys (by top share
// and group, all first: the weight, the share flagged by all, its value
// under independence, their ratio and the permutation p).
bool k_flgck(const Node &a, Node &out, std::string &err) {
  Mat sc;
  std::vector<double> y, o, w, top, g, st, ea;
  double ng = 0;
  if (!getm(a, "sc", sc, err) || !getv(a, "y", y, err) || !getv(a, "o", o, err) || !getv(a, "w", w, err) ||
      !getv(a, "top", top, err) || !getv(a, "g", g, err) || !getd(a, "ng", ng, err, 0, 1e9) ||
      !getv(a, "st", st, err) || !getv(a, "ea", ea, err, false, true)) {
    return false;
  }
  const std::size_t n = w.size(), k = static_cast<std::size_t>(sc.c), G = static_cast<std::size_t>(ng) + 1;
  const std::size_t T = top.size();
  const auto col = [&](std::size_t j) { return &sc.v[j * n]; };
  Mat tb(static_cast<int>(T), 12), sy(static_cast<int>(T * G), 5);
  // the cases of each group (0: all) and the order of the strata
  std::vector<std::vector<char>> ing(G, std::vector<char>(n, 0));
  std::vector<double> gw(G);
  for (std::size_t c = 0; c < G; ++c) {
    long double s = 0;
    for (std::size_t i = 0; i < n; ++i) {
      ing[c][i] = c == 0 || g[i] == static_cast<double>(c);
      if (ing[c][i]) s += w[i];
    }
    gw[c] = static_cast<double>(s);
  }
  std::vector<std::size_t> o0(n);
  for (std::size_t i = 0; i < n; ++i) o0[i] = i;
  std::stable_sort(o0.begin(), o0.end(), [&](std::size_t x, std::size_t z) { return st[x] < st[z]; });
  const auto sh = [&](const std::vector<std::vector<char>> &f, std::vector<double> &r) {
    for (std::size_t c = 0; c < G; ++c) {
      long double s = 0;
      for (std::size_t i = 0; i < n; ++i) {
        if (!ing[c][i]) continue;
        std::size_t m = 0;
        for (std::size_t j = 0; j < k; ++j) m += f[j][i] != 0;
        if (m == k) s += w[i];
      }
      r[c] = static_cast<double>(s) / gw[c];
    }
  };
  std::vector<double> u(k * n), al(G), alp(G), hit(G);
  std::vector<std::size_t> oo(n);
  for (std::size_t t = 0; t < T; ++t) {
    const double q = top[t];
    // .j2flg()
    const std::vector<char> fa = j2top(col(0), w, q), fb = j2top(col(1), w, q);
    long double sa = 0, sb = 0, sab = 0;
    for (std::size_t i = 0; i < n; ++i) {
      if (fa[i]) sa += w[i];
      if (fb[i]) sb += w[i];
      if (fa[i] && fb[i]) sab += w[i];
    }
    const auto rate = [&](int m) {
      long double nu = 0, de = 0;
      double c = 0;
      for (std::size_t i = 0; i < n; ++i) {
        const bool in = m == 0 ? fa[i] && fb[i] : m == 1 ? fa[i] && !fb[i] : m == 2 ? fb[i] && !fa[i] : m == 3 ? fa[i] != 0 : fb[i] != 0;
        if (!in) continue;
        const double ow = w[i] * o[i];
        nu += static_cast<long double>(ow) * y[i];
        de += ow;
        c += o[i] != 0 && w[i] > 0;
      }
      return std::make_pair(static_cast<double>(nu) / static_cast<double>(de), c);
    };
    const int r = static_cast<int>(t);
    tb(r, 0) = static_cast<double>(sa);
    tb(r, 1) = static_cast<double>(sb);
    tb(r, 2) = static_cast<double>(sab);
    tb(r, 3) = static_cast<double>(sab) / static_cast<double>(sa);
    for (int m = 0; m < 5; ++m) {
      const auto rc = rate(m);
      tb(r, 4 + m) = rc.first;
      if (m < 3) tb(r, 9 + m) = rc.second;
    }
    // .j2sys()
    std::vector<std::vector<char>> f(k), fp(k);
    for (std::size_t j = 0; j < k; ++j) f[j] = j2top(col(j), w, q);
    sh(f, al);
    for (std::size_t c = 0; c < G; ++c) {
      long double pr = 1;
      for (std::size_t j = 0; j < k; ++j) {
        long double s = 0;
        for (std::size_t i = 0; i < n; ++i) {
          if (ing[c][i]) s += static_cast<long double>(w[i]) * f[j][i];
        }
        pr *= static_cast<double>(s) / gw[c];
      }
      const int rr = static_cast<int>(t * G + c);
      sy(rr, 0) = gw[c];
      sy(rr, 1) = al[c];
      sy(rr, 2) = static_cast<double>(pr);
      sy(rr, 3) = al[c] / static_cast<double>(pr);
      sy(rr, 4) = NAN;
    }
    if (ea.empty()) continue;
    std::fill(hit.begin(), hit.end(), 0.0);
    fp = f;
    for (double e : ea) {
      clab_unif(e, static_cast<int>(k * n), u.data());
      for (std::size_t j = 0; j < k; ++j) {
        const double *uj = &u[j * n];
        for (std::size_t i = 0; i < n; ++i) oo[i] = i;
        std::stable_sort(oo.begin(), oo.end(), [&](std::size_t x, std::size_t z) {
          return st[x] != st[z] ? st[x] < st[z] : uj[x] < uj[z];
        });
        for (std::size_t i = 0; i < n; ++i) fp[j][oo[i]] = f[j][o0[i]];
      }
      sh(fp, alp);
      for (std::size_t c = 0; c < G; ++c) hit[c] += alp[c] >= al[c] - 1e-9;
    }
    for (std::size_t c = 0; c < G; ++c) sy(static_cast<int>(t * G + c), 4) = (1 + hit[c]) / (1 + static_cast<double>(ea.size()));
  }
  out = list();
  out.add("tab", mnode(tb));
  out.add("sys", mnode(sy));
  return true;
}

// fluidq() with .fluidq2(): tb (the m + 1 breaks), lam and mu (one per
// piece); the path (times t, queue q, arrivals a by approx() at t), the
// area tot, the arrivals n, the clearing time (NaN: none) and the end
// queue.
bool k_fluqk(const Node &a, Node &out, std::string &err) {
  std::vector<double> tb, lam, mu;
  if (!getv(a, "tb", tb, err) || !getv(a, "lam", lam, err) || !getv(a, "mu", mu, err)) return false;
  const std::size_t m = tb.size() - 1;
  std::vector<double> tt{tb[0]}, qq{0.0};
  double q = 0, tot = 0, clr = NAN;
  for (std::size_t j = 0; j < m; ++j) {
    const double d = tb[j + 1] - tb[j], s = lam[j] - mu[j];
    if (q > 0 && s < 0 && q / -s < d) {
      const double te = q / -s;
      tot = tot + q * te / 2;
      tt.push_back(tb[j] + te);
      qq.push_back(0);
      clr = tb[j] + te;
      q = 0;
    } else if (q > 0 || s > 0) {
      const double q1 = std::max(q + s * d, 0.0);
      tot = tot + (q + q1) / 2 * d;
      if (q1 == 0 && q > 0) clr = tb[j + 1];
      q = q1;
    }
    tt.push_back(tb[j + 1]);
    qq.push_back(q);
  }
  if (q > 0) clr = NAN;
  std::vector<double> ac(m + 1, 0.0), av(tt.size());
  long double c = 0;
  for (std::size_t j = 0; j < m; ++j) ac[j + 1] = static_cast<double>(c += static_cast<long double>(lam[j]) * (tb[j + 1] - tb[j]));
  // approx(tb, ac, tt): R's approx1()
  for (std::size_t r = 0; r < tt.size(); ++r) {
    const double v = tt[r];
    std::size_t i = 0, j = m;
    while (i < j - 1) {
      const std::size_t ij = (i + j) / 2;
      if (v < tb[ij]) {
        j = ij;
      } else {
        i = ij;
      }
    }
    av[r] = v == tb[j] ? ac[j] : v == tb[i] ? ac[i] : ac[i] + (ac[j] - ac[i]) * ((v - tb[i]) / (tb[j] - tb[i]));
  }
  out = list();
  out.add("t", vec(tt));
  out.add("q", vec(qq));
  out.add("a", vec(av));
  out.add("tot", num(tot));
  out.add("n", num(ac[m]));
  out.add("clr", num(clr));
  out.add("qend", num(q));
  return true;
}

// .fmpct(): rep (a replicate matrix) and level; by column the standard
// deviation and the type-7 limits, missing values set aside.
bool k_fmpck(const Node &a, Node &out, std::string &err) {
  const Node *rp = a.at("rep");
  double level = 0;
  if (!rp || rp->k != Node::NUM || rp->dim.size() != 2 || !getd(a, "level", level, err, 0, 1)) {
    if (err.empty()) err = "`rep` must be a numeric matrix.";
    return false;
  }
  const auto nr = static_cast<std::size_t>(rp->dim[0]), nc = static_cast<std::size_t>(rp->dim[1]);
  const double al = (1 - level) / 2;
  std::vector<double> se(nc), lo(nc), hi(nc), c;
  for (std::size_t j = 0; j < nc; ++j) {
    c.clear();
    for (std::size_t i = 0; i < nr; ++i) {
      const double x = rp->d[j * nr + i];
      if (!std::isnan(x)) c.push_back(x);
    }
    se[j] = c.size() > 1 ? std::sqrt(esrvar(c)) : NAN;
    lo[j] = esq7(c, al);
    hi[j] = esq7(c, 1 - al);
  }
  out = list();
  out.add("se", vec(se));
  out.add("lo", vec(lo));
  out.add("hi", vec(hi));
  return true;
}

// .frpx(): P (the summed frequency of the mixture's alleles), pu and x;
// P_x(U) by inclusion and exclusion over the subsets of U, taken as
// utils::combn() lists them.
bool k_frpxk(const Node &a, Node &out, std::string &err) {
  std::vector<double> pu;
  double P = 0, x = 0;
  if (!getd(a, "P", P, err, -HUGE_VAL, HUGE_VAL) || !getv(a, "pu", pu, err, false, true) ||
      !getd(a, "x", x, err, 0, HUGE_VAL)) {
    return false;
  }
  const std::size_t k = pu.size();
  double s = 0;
  if (static_cast<double>(k) <= 2 * x) {
    const double e = 2 * x;
    const auto rp = [&](double b) { return e == 2 ? b * b : std::pow(b, e); };
    for (std::size_t m = 0; m <= k; ++m) {
      std::vector<std::size_t> t(m);
      for (std::size_t i = 0; i < m; ++i) t[i] = i;
      const double sg = m % 2 ? -1.0 : 1.0;
      while (true) {
        long double u = 0;
        for (std::size_t i : t) u += pu[i];
        s = s + sg * rp(P - static_cast<double>(u));
        // the next subset in lexicographic order
        std::size_t i = m;
        while (i > 0 && t[i - 1] == k - m + i - 1) --i;
        if (i == 0) break;
        ++t[i - 1];
        for (std::size_t j = i; j < m; ++j) t[j] = t[j - 1] + 1;
      }
    }
    s = std::max(s, 0.0);
  }
  out = num(s);
  return true;
}

// .dbpair() of dbsrch(): m and n; the chance of a matching pair among n
// profiles: the product up to 1e7 profiles (log1p() summed in blocks of
// 1e6), then three terms of its series.
bool k_dbprk(const Node &a, Node &out, std::string &err) {
  double m = 0, n = 0;
  if (!getd(a, "m", m, err, -HUGE_VAL, HUGE_VAL) || !getd(a, "n", n, err, -HUGE_VAL, HUGE_VAL)) return false;
  double r = 0;
  if (n != std::floor(n)) {
    r = NAN;
  } else if (n < 2) {
    r = 0;
  } else if ((n - 1) * m >= 1) {
    r = 1;
  } else if (n > 1e7) {
    const double s1 = n * (n - 1) / 2, s2 = (n - 1) * n * (2 * n - 1) / 6;
    r = -std::expm1(-(m * s1 + m * m * s2 / 2 + std::pow(m, 3.0) * (s1 * s1) / 3));
  } else {
    double s = 0;
    for (double k = 1; k <= n - 1;) {
      const double e = std::min(n - 1, k + 999999);
      long double b = 0;
      for (double i = k; i <= e; ++i) b += std::log1p(-m * i);
      s = s + static_cast<double>(b);
      k = e + 1;
    }
    r = -std::expm1(s);
  }
  out = num(r);
  return true;
}

// frstat(mthd = "emp"): x, same, diff and lo (dir = "high"); by x the
// shares of same at or below it and of diff at or above it (reversed
// for "low").
bool k_frsek(const Node &a, Node &out, std::string &err) {
  std::vector<double> x, s, d;
  bool lo = false;
  if (!getv(a, "x", x, err) || !getv(a, "same", s, err) || !getv(a, "diff", d, err) || !getb(a, "lo", lo, err)) {
    return false;
  }
  std::vector<double> pe(x.size()), pi(x.size());
  for (std::size_t i = 0; i < x.size(); ++i) {
    long double cs = 0, cd = 0;  // mean() of a logical: the sum over n
    for (double v : s) cs += lo ? v <= x[i] : v >= x[i];
    for (double v : d) cd += lo ? v >= x[i] : v <= x[i];
    pe[i] = static_cast<double>(cs / static_cast<long double>(s.size()));
    pi[i] = static_cast<double>(cd / static_cast<long double>(d.size()));
  }
  out = list();
  out.add("pex", vec(pe));
  out.add("pid", vec(pi));
  return true;
}

}  // namespace svk

#endif
