// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Kernels of the reports and small helpers (svk.h), included once from
// svla.cpp: tabrpt() (R/tabrpt.R), trfgr() (R/trfgr.R) and the
// trials of R/trl.R (trlk.h). Nothing here knows about R.
#ifndef CLAB_SK3_H
#define CLAB_SK3_H

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "svk.h"
#include "trlk.h"

namespace svk {

namespace s3 {

// sum() and mean() as R takes them: long double, mean() with its second
// pass.
inline double rsum(const std::vector<double> &x) {
  long double s = 0;
  for (double v : x) s += v;
  return static_cast<double>(s);
}

inline double rmean(const std::vector<double> &x) {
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

}  // namespace s3

// .tbtrnd(): the totals of x (and of pv when given) by period p within
// each group g (from 1, in order of first appearance): the group k, the
// sorted distinct periods t and the sums y and e, summed in row order in
// long double as sum().
bool k_tbtr(const Node &a, Node &out, std::string &err) {
  std::vector<double> x, p, g, pv;
  if (!getv(a, "x", x, err) || !getv(a, "p", p, err) || !getv(a, "g", g, err) ||
      !getv(a, "pv", pv, err, false, true)) {
    return false;
  }
  const std::size_t n = x.size();
  const bool hp = has(a, "pv");
  if (p.size() != n || g.size() != n || (hp && pv.size() != n)) {
    err = "`p`, `g` and `pv` must have one value per value of `x`.";
    return false;
  }
  int ng = 0;
  for (double v : g) ng = std::max(ng, static_cast<int>(v));
  std::vector<double> ok, ot, oy, oe;
  for (int k = 1; k <= ng; ++k) {
    std::vector<double> t;
    for (std::size_t i = 0; i < n; ++i) {
      if (g[i] == k) t.push_back(p[i]);
    }
    std::sort(t.begin(), t.end());
    t.erase(std::unique(t.begin(), t.end()), t.end());
    for (double s : t) {
      long double sy = 0, se = 0;
      for (std::size_t i = 0; i < n; ++i) {
        if (g[i] == k && p[i] == s) {
          sy += x[i];
          if (hp) se += pv[i];
        }
      }
      ok.push_back(k);
      ot.push_back(s);
      oy.push_back(static_cast<double>(sy));
      oe.push_back(static_cast<double>(se));
    }
  }
  out = list();
  out.add("k", ivec(ok));
  out.add("t", vec(ot));
  out.add("y", vec(oy));
  out.add("e", vec(oe));
  return true;
}

// .trfgr1(): the log-linear growth of one station from its years t
// (sorted) and volumes a (n >= 2): b, gr and cagr; with the quantile q
// (NaN below three years) s, se, lo and hi; and the forecasts fit, flo
// and fhi at the years h.
bool k_trfg1(const Node &a, Node &out, std::string &err) {
  std::vector<double> t, av, h, qv;
  if (!getv(a, "t", t, err) || !getv(a, "a", av, err) || !getv(a, "h", h, err, false, true) ||
      !getv(a, "q", qv, err, true)) {
    return false;
  }
  const std::size_t n = t.size();
  if (av.size() != n || n < 2 || qv.size() != 1) {
    err = "`t` and `a` must have one value per year, two at least.";
    return false;
  }
  const double q = qv[0], nan = std::nan("");
  std::vector<double> z(n), e(n);
  for (std::size_t i = 0; i < n; ++i) z[i] = std::log(av[i]);
  const double tb = s3::rmean(t), zb = s3::rmean(z);
  for (std::size_t i = 0; i < n; ++i) e[i] = (t[i] - tb) * (t[i] - tb);
  const double stt = s3::rsum(e);
  for (std::size_t i = 0; i < n; ++i) e[i] = (t[i] - tb) * (z[i] - zb);
  const double b = s3::rsum(e) / stt, a0 = zb - b * tb;
  double s = nan, se = nan, lo = nan, hi = nan;
  if (n >= 3) {
    for (std::size_t i = 0; i < n; ++i) e[i] = (z[i] - a0 - b * t[i]) * (z[i] - a0 - b * t[i]);
    s = std::sqrt(s3::rsum(e) / static_cast<double>(n - 2));
    se = s / std::sqrt(stt);
    lo = std::exp(b - q * se) - 1;
    hi = std::exp(b + q * se) - 1;
  }
  std::vector<double> fit(h.size()), flo(h.size()), fhi(h.size());
  for (std::size_t j = 0; j < h.size(); ++j) {
    const double f = a0 + b * h[j];
    const double ej = q * s * std::sqrt(1 + 1 / static_cast<double>(n) + (h[j] - tb) * (h[j] - tb) / stt);
    fit[j] = std::exp(f);
    flo[j] = std::exp(f - ej);
    fhi[j] = std::exp(f + ej);
  }
  out = list();
  out.add("b", num(b));
  out.add("gr", num(std::exp(b) - 1));
  out.add("cagr", num(std::pow(av[n - 1] / av[0], 1 / (t[n - 1] - t[0])) - 1));
  out.add("se", num(se));
  out.add("lo", num(lo));
  out.add("hi", num(hi));
  out.add("fit", vec(fit));
  out.add("flo", vec(flo));
  out.add("fhi", vec(fhi));
  return true;
}

// .trlptk(): the distribution function of the studentised range of k
// means with nu degrees of freedom at each q.
bool k_trlptk(const Node &a, Node &out, std::string &err) {
  std::vector<double> q;
  double k = 0, nu = 0;
  if (!getv(a, "q", q, err, true) || !getd(a, "k", k, err, 2, HUGE_VAL) || !getd(a, "nu", nu, err, 0, HUGE_VAL)) {
    return false;
  }
  for (double &v : q) v = trk::ptk(v, k, nu);
  out = vec(q);
  return true;
}

// .trlqtk(): its quantile at level.
bool k_trlqtk(const Node &a, Node &out, std::string &err) {
  double l = 0, k = 0, nu = 0;
  if (!getd(a, "level", l, err, 0, 1) || !getd(a, "k", k, err, 2, HUGE_VAL) || !getd(a, "nu", nu, err, 0, HUGE_VAL)) {
    return false;
  }
  out = num(trk::qtk(l, k, nu));
  return true;
}

// .trlsq(): the two base squares of order k (codes from 0).
bool k_trlsq(const Node &a, Node &out, std::string &err) {
  int k = 0;
  bool gr = false;
  if (!geti(a, "k", k, err, 1) || !getb(a, "graeco", gr, err) || !cap(static_cast<double>(k) * k, 1e8, "`k`^2", err)) {
    return false;
  }
  std::vector<int> l1, l2;
  trk::sq(k, gr, l1, l2);
  out = list();
  out.add("l1", ivec(std::vector<double>(l1.begin(), l1.end())));
  out.add("l2", ivec(std::vector<double>(l2.begin(), l2.end())));
  return true;
}

// .trlwht(): the effects from the run totals s over n responses.
bool k_trlwht(const Node &a, Node &out, std::string &err) {
  std::vector<double> s;
  double n = 0;
  if (!getv(a, "s", s, err, true) || !getd(a, "n", n, err, 1, HUGE_VAL)) return false;
  out = vec(trk::wht(s, n));
  return true;
}

// .trljm(): James' index and its standard error from the 2 x 3 table x.
bool k_trljm(const Node &a, Node &out, std::string &err) {
  std::vector<double> x;
  if (!getv(a, "x", x, err)) return false;
  if (x.size() != 6) {
    err = "`x` must be a 2 x 3 table.";
    return false;
  }
  double je = 1, js = 0;
  trk::jm(x, je, js);
  out = vec({je, js});
  return true;
}

// .trlbng(): Bang's index and its standard error for arm a (1, 2) from
// its row r of counts.
bool k_trlbng(const Node &a, Node &out, std::string &err) {
  std::vector<double> r;
  int arm = 0;
  if (!getv(a, "r", r, err) || !geti(a, "a", arm, err, 1)) return false;
  if (r.size() != 3 || arm > 2) {
    err = "`r` must be a row of three counts and `a` 1 or 2.";
    return false;
  }
  std::vector<double> x(6, 0.0);
  for (int g = 0; g < 3; ++g) x[static_cast<std::size_t>(arm - 1 + 2 * g)] = r[static_cast<std::size_t>(g)];
  double e = 0, se = 0, m = 0;
  trk::bng(x, arm - 1, e, se, m);
  out = vec({e, se});
  return true;
}

// .trlchi(): the inverse g of the symmetric a by Cholesky's factor; ok
// FALSE when a column is collinear.
bool k_trlchi(const Node &a, Node &out, std::string &err) {
  Mat m;
  if (!getm(a, "a", m, err, true)) return false;
  if (m.r != m.c) {
    err = "`a` must be square.";
    return false;
  }
  std::vector<double> g;
  const bool ok = trk::chi(m.v, static_cast<std::size_t>(m.r), g);
  Mat gm(m.r, m.c);
  if (ok) gm.v = g;
  out = list();
  out.add("g", mnode(gm));
  out.add("ok", lgl(ok));
  return true;
}

}  // namespace svk

#endif
