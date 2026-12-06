// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Kernels of enfal() and the files after it in R/ (enforcement, queue and
// fitting helpers) on the svk table; included by rsfk.cpp. Sums in long
// double as R takes them.
#ifndef CLAB_EZK_H
#define CLAB_EZK_H

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <string>
#include <vector>

#include "erk.h"
#include "svk.h"

namespace svk {

// R's sum(): long double accumulation.
inline double ezsum(const std::vector<double> &v) {
  long double s = 0;
  for (double x : v) s += x;
  return static_cast<double>(s);
}

// enfal(): w, total and f (one per site), checked in R; share, exact
// and int by largest remainders, ties to the earlier site.
bool k_enfal(const Node &a, Node &out, std::string &err) {
  std::vector<double> w, f;
  double tot = 0;
  if (!getv(a, "w", w, err) || !getv(a, "f", f, err) || !getd(a, "total", tot, err, 0, HUGE_VAL)) return false;
  const std::size_t n = w.size();
  if (f.size() != n) {
    err = msg("`min` must be one number or one per site, %d", static_cast<int>(n));
    return false;
  }
  const double sw = ezsum(w), h = tot - ezsum(f);
  std::vector<double> q(n), b(n), rem(n), sh(n), ex(n), in(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    q[i] = h * w[i] / sw;
    b[i] = std::floor(q[i] + 1e-9);
    rem[i] = q[i] - b[i];
  }
  const double left = h - ezsum(b);
  std::vector<std::size_t> o(n);
  std::iota(o.begin(), o.end(), 0);
  std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t y) { return -rem[x] < -rem[y]; });
  for (std::size_t j = 0; left > 0 && j < n && static_cast<double>(j) < std::floor(left); ++j) in[o[j]] = 1;
  for (std::size_t i = 0; i < n; ++i) {
    sh[i] = w[i] / sw;
    ex[i] = f[i] + q[i];
    in[i] = f[i] + b[i] + in[i];
  }
  out = list();
  out.add("share", vec(sh));
  out.add("exact", vec(ex));
  out.add("int", vec(in));
  return true;
}

// erlcost(): lam mu cs cw on cmax, checked in R; the table and the first
// least cost (i from 1).
bool k_erlcost(const Node &a, Node &out, std::string &err) {
  double lam = 0, mu = 0, cs = 0, cw = 0, cmax = 0;
  std::string on;
  if (!getd(a, "lam", lam, err, 0, HUGE_VAL) || !getd(a, "mu", mu, err, 0, HUGE_VAL) ||
      !getd(a, "cs", cs, err, 0, HUGE_VAL) || !getd(a, "cw", cw, err, 0, HUGE_VAL) ||
      !getch(a, "on", {"l", "lq"}, on, err) || !getd(a, "cmax", cmax, err, 1, HUGE_VAL)) {
    return false;
  }
  const erk::Cost o = erk::erlcost(lam / mu, cmax, cs, cw, on == "lq");
  out = list();
  out.add("c", ivec(o.c));
  out.add("l", vec(o.l));
  out.add("lq", vec(o.lq));
  out.add("cost", vec(o.cost));
  out.add("i", ival(static_cast<double>(o.i + 1)));
  return true;
}

// erlmap(): lbar ra mu tgt np plen days, checked in R; per (ra, mu),
// ra fastest, the SIPP staffing on delay run through erltr(): rel,
// pdmax, pdavg, need and big (the probability at nmax).
bool k_erlmap(const Node &a, Node &out, std::string &err) {
  double lbar = 0, tgt = 0, np = 0, plen = 0, days = 0;
  std::vector<double> ra, mu;
  if (!getd(a, "lbar", lbar, err, 0, HUGE_VAL) || !getv(a, "ra", ra, err) || !getv(a, "mu", mu, err) ||
      !getd(a, "tgt", tgt, err, 0, 1) || !getd(a, "np", np, err, 2, HUGE_VAL) ||
      !getd(a, "plen", plen, err, 0, HUGE_VAL) || !getd(a, "days", days, err, 1, HUGE_VAL)) {
    return false;
  }
  const std::size_t J = static_cast<std::size_t>(np);
  const double pi = 3.141592653589793238462643383280;
  std::vector<double> sh(J), gra, gmu, rel, pmx, pav, need, big;
  for (std::size_t j = 0; j < J; ++j) {
    const double dj = static_cast<double>(j + 1);
    sh[j] = np / (2 * pi) * (std::cos(2 * pi * (dj - 1) / np) - std::cos(2 * pi * dj / np));
  }
  for (double m : mu) {
    for (double r : ra) {
      std::vector<double> lam(J), s(J);
      long double ns = 0;
      for (std::size_t j = 0; j < J; ++j) {
        lam[j] = lbar * (1 + r * sh[j]);
        s[j] = erk::w6sipp(lam[j] / m, tgt);
        ns += s[j];
      }
      const double ml = *std::max_element(lam.begin(), lam.end()), mc = *std::max_element(s.begin(), s.end());
      const double nmax = mc + std::ceil(10 * std::sqrt(ml / m)) + 60;
      erk::Tr o;
      if (!erk::erltr(lam, m, s, plen, static_cast<int>(days), static_cast<std::size_t>(nmax), tgt, o)) {
        err = msg("the rates are too large for the transient solver.");
        return false;
      }
      gra.push_back(r);
      gmu.push_back(m);
      rel.push_back(o.rel);
      pmx.push_back(o.pdmax);
      pav.push_back(o.pdavg);
      need.push_back(static_cast<double>(ns));
      big.push_back(o.big);
    }
  }
  out = list();
  out.add("ra", vec(gra));
  out.add("mu", vec(gmu));
  out.add("rel", vec(rel));
  out.add("pdmax", vec(pmx));
  out.add("pdavg", vec(pav));
  out.add("need", vec(need));
  out.add("big", vec(big));
  return true;
}

// erlpri(): lam (one per class) mu c, checked in R; the non-preemptive
// priority M/M/c queue: sig, wq per class, pw and wfcfs.
bool k_erlpri(const Node &a, Node &out, std::string &err) {
  std::vector<double> l;
  double mu = 0, c = 0;
  if (!getv(a, "lam", l, err) || !getd(a, "mu", mu, err, 0, HUGE_VAL) || !getd(a, "c", c, err, 1, HUGE_VAL)) {
    return false;
  }
  const double sl = ezsum(l), pw = erk::erl1(sl, mu, c, 0, 0)[1];
  const std::size_t n = l.size();
  std::vector<double> sg(n), wq(n);
  long double cs = 0;
  for (std::size_t i = 0; i < n; ++i) {
    cs += l[i];
    sg[i] = static_cast<double>(cs) / (c * mu);
  }
  for (std::size_t i = 0; i < n; ++i) {
    const double s0 = i ? sg[i - 1] : 0;
    wq[i] = pw / (c * mu * (1 - s0) * (1 - sg[i]));
  }
  out = list();
  out.add("sig", vec(sg));
  out.add("wq", vec(wq));
  out.add("pw", num(pw));
  out.add("wfcfs", num(pw / (c * mu - sl)));
  return true;
}

// .erl1() of R/erlq.R: lam mu c t th; the seven values of erk::erl1().
bool k_erl1(const Node &a, Node &out, std::string &err) {
  double lam = 0, mu = 0, c = 0, t = 0, th = 0;
  if (!getd(a, "lam", lam, err, 0, HUGE_VAL) || !getd(a, "mu", mu, err, 0, HUGE_VAL) ||
      !getd(a, "c", c, err, 0, HUGE_VAL) || !getd(a, "t", t, err, 0, HUGE_VAL) ||
      !getd(a, "th", th, err, 0, HUGE_VAL)) {
    return false;
  }
  const std::array<double, 7> r = erk::erl1(lam, mu, c, t, th);
  out = vec(std::vector<double>(r.begin(), r.end()));
  return true;
}

// erlq(): lam mu c (one per period) t th (one per period, 0 for Erlang
// C), checked in R; the n x 7 matrix of erk::erl1() by period.
bool k_erlq(const Node &a, Node &out, std::string &err) {
  std::vector<double> lam, mu, c, th;
  double t = 0;
  if (!getv(a, "lam", lam, err) || !getv(a, "mu", mu, err) || !getv(a, "c", c, err) ||
      !getd(a, "t", t, err, 0, HUGE_VAL) || !getv(a, "th", th, err)) {
    return false;
  }
  const std::size_t n = lam.size();
  if (mu.size() != n || c.size() != n || th.size() != n) {
    err = msg("`mu`, `c` and `th` must have one value per period.");
    return false;
  }
  Mat m(static_cast<int>(n), 7);
  for (std::size_t i = 0; i < n; ++i) {
    const std::array<double, 7> r = erk::erl1(lam[i], mu[i], c[i], t, th[i]);
    for (int j = 0; j < 7; ++j) m(static_cast<int>(i), j) = r[static_cast<std::size_t>(j)];
  }
  out = mnode(m);
  return true;
}

}  // namespace svk

#endif
