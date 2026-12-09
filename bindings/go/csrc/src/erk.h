// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The steady-state Erlang queues of R/erlq.R, R/erlpri.R, R/erlcost.R and
// R/mgq.R (.w6erc): no R headers, so the svk kernels (ezk.h) and the JSON
// entry (cli/jops.inc, cli/jw6a.inc) both call them. Sums and cumulative
// sums in long double as R takes them.
#ifndef CLAB_ERK_H
#define CLAB_ERK_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include "kutil.h"

namespace erk {

// Erlang C probability of waiting, C(c, r), from the Erlang B recursion.
inline double w6erc(double r, double cc) {
  double b = 1;
  for (double k = 1; k <= cc; ++k) b = r * b / (k + r * b);
  return b / (1 - r / cc * (1 - b));
}

// erlcost(): servers c0 = floor(r) + 1 to cmax, their l, lq and cost
// (on lq when onq), and the first least cost at i.
struct Cost {
  std::vector<double> c, l, lq, cost;
  std::size_t i = 0;
};
inline Cost erlcost(double r, double cmax, double cs, double cw, bool onq) {
  Cost o;
  for (double k = std::floor(r) + 1; k <= cmax; ++k) {
    const double q = w6erc(r, k) * (r / k) / (1 - r / k);
    o.c.push_back(k);
    o.lq.push_back(q);
    o.l.push_back(q + r);
    o.cost.push_back(k * cs + cw * (onq ? q : q + r));
  }
  for (std::size_t j = 1; j < o.cost.size(); ++j) {
    if (o.cost[j] < o.cost[o.i] || std::isnan(o.cost[o.i])) o.i = j;
  }
  return o;
}

// .w6sipp(): the fewest stable servers with Erlang C at most tgt.
inline double w6sipp(double r, double tgt) {
  double s = std::max(1.0, std::floor(r) + 1);
  while (w6erc(r, s) > tgt) s = s + 1;
  return s;
}

// .erlrk() of R/erlstf.R: the transient M_t/M/c_t queue by the forward
// equations on 0..top (no arrivals at top), nstep points a period, each
// in sub fourth-order Runge-Kutta steps. From p0 (empty: an empty
// system) the day is run cycles - 1 times, or with cycles 0 until its
// start moves by less than 1e-10 (at most 200), then once more recorded:
// P(N >= c) and Lq at the points of each period (period-major, nstep
// a period) and at its end, and the largest P(N = top) seen. False when
// the sub-steps would pass 1e5 (a run without end).
struct Rk {
  std::vector<double> pd, lq, pde, lqe;
  double big = 0;
};
inline bool erlrk(const std::vector<double> &lam, double mu, const std::vector<double> &cs, double plen, int nstep,
                  std::size_t top, const std::vector<double> &p0, int cycles, Rk &out) {
  const std::size_t n = lam.size(), K = top + 1;
  const double ml = *std::max_element(lam.begin(), lam.end()), mc = *std::max_element(cs.begin(), cs.end());
  const double subd = std::max(1.0, std::ceil(2 * (ml + mc * mu) * plen / nstep));
  if (!(subd <= 1e5)) return false;
  const int sub = static_cast<int>(subd);
  const double h = plen / nstep / sub;
  std::vector<double> k1(K), k2(K), k3(K), k4(K), t(K), b(K), d(K);
  const auto rhs = [&](const std::vector<double> &p, double l, double c, std::vector<double> &q) {
    for (std::size_t k = 0; k < K; ++k) {
      d[k] = std::min(static_cast<double>(k), c) * mu * p[k];
      b[k] = l * p[k];
    }
    b[top] = 0;
    for (std::size_t k = 0; k < K; ++k) q[k] = -b[k] - d[k];
    for (std::size_t k = 1; k < K; ++k) q[k] = q[k] + b[k - 1];
    for (std::size_t k = 0; k + 1 < K; ++k) q[k] = q[k] + d[k + 1];
  };
  const auto meas = [&](const std::vector<double> &p, double c, double &pd, double &lq) {
    long double a = 0, e = 0;
    for (std::size_t k = 0; k < K; ++k) {
      const double kk = static_cast<double>(k);
      if (kk >= c) a += p[k];
      e += static_cast<long double>(std::max(kk - c, 0.0)) * p[k];
    }
    pd = static_cast<double>(a);
    lq = static_cast<double>(e);
  };
  // one day from p; with rec the record into out
  const auto run = [&](std::vector<double> &p, bool rec, double &bg) {
    for (std::size_t i = 0; i < n; ++i) {
      const double l = lam[i], c = cs[i];
      for (int j = 0; j < nstep; ++j) {
        // polled each step (sub RK4 steps over K states): a day of many
        // periods stays interruptible
        kutil::intr(16.0 * sub * static_cast<double>(K));
        if (rec) meas(p, c, out.pd[i * nstep + j], out.lq[i * nstep + j]);
        for (int u = 0; u < sub; ++u) {
          rhs(p, l, c, k1);
          for (std::size_t k = 0; k < K; ++k) t[k] = p[k] + h / 2 * k1[k];
          rhs(t, l, c, k2);
          for (std::size_t k = 0; k < K; ++k) t[k] = p[k] + h / 2 * k2[k];
          rhs(t, l, c, k3);
          for (std::size_t k = 0; k < K; ++k) t[k] = p[k] + h * k3[k];
          rhs(t, l, c, k4);
          for (std::size_t k = 0; k < K; ++k) p[k] = p[k] + h / 6 * (k1[k] + 2 * k2[k] + 2 * k3[k] + k4[k]);
          bg = std::max(bg, p[top]);
        }
      }
      if (rec) meas(p, c, out.pde[i], out.lqe[i]);
    }
  };
  out = Rk();
  std::vector<double> p = p0;
  if (p.empty()) {
    p.assign(K, 0.0);
    p[0] = 1;
  }
  double big = 0;
  if (cycles <= 0) {
    for (int cy = 0; cy < 200; ++cy) {
      std::vector<double> p1 = p;
      double bg = 0;
      run(p1, false, bg);
      big = std::max(big, bg);
      double dm = 0;
      for (std::size_t k = 0; k < K; ++k) dm = std::max(dm, std::fabs(p1[k] - p[k]));
      p = p1;
      if (dm < 1e-10) break;
    }
  } else {
    for (int cy = 1; cy < cycles; ++cy) {
      double bg = 0;
      run(p, false, bg);
      big = std::max(big, bg);
    }
  }
  out.pd.assign(n * nstep, 0.0);
  out.lq.assign(n * nstep, 0.0);
  out.pde.assign(n, 0.0);
  out.lqe.assign(n, 0.0);
  double bg = 0;
  run(p, true, bg);
  out.big = std::max(big, bg);
  return true;
}

// .erltr2() and .erltrout() of R/erltr.R: from the stationary law of
// period 1 on 0..nmax, `days` days of m RK4 steps a period; the period
// means by the trapezoid rule, the path of the last day at t, the
// stationary P(wait) pst, and with tgt > 0 ok, rel; pdmax, pdavg.
struct Tr {
  std::vector<double> pd, lq, pst, ok, pt, pp, pl;
  double big = 0, rel = NAN, pdmax = 0, pdavg = 0;
};
inline bool erltr(const std::vector<double> &lam, double mu, const std::vector<double> &c, double plen, int days,
                  std::size_t nmax, double tgt, Tr &o) {
  const std::size_t np = lam.size(), N = nmax + 1;
  const double ml = *std::max_element(lam.begin(), lam.end()), mc = *std::max_element(c.begin(), c.end());
  const double md = std::max(1.0, std::ceil(4 * plen * (ml + mc * mu)));
  // steps a period past an int (the solver's count) cannot be run
  if (!(md <= 1e8)) return false;
  const std::size_t m = static_cast<std::size_t>(md);
  const double h = plen / md;
  std::vector<double> p(N, 0.0);
  if (lam[0] > 0) {
    std::vector<double> lp(N, 0.0);
    long double cs = 0;
    for (std::size_t k = 1; k < N; ++k) {
      cs += std::log(lam[0]) - std::log(std::min(static_cast<double>(k), c[0]) * mu);
      lp[k] = static_cast<double>(cs);
    }
    const double mx = *std::max_element(lp.begin(), lp.end());
    for (std::size_t k = 0; k < N; ++k) p[k] = std::exp(lp[k] - mx);
  } else {
    p[0] = 1;
  }
  long double sp = 0;
  for (double x : p) sp += x;
  const double s = static_cast<double>(sp);
  for (double &x : p) x = x / s;
  Rk r;
  if (!erlrk(lam, mu, c, plen, static_cast<int>(m), nmax, p, days, r)) return false;
  o = Tr();
  o.big = r.big;
  o.pd.resize(np);
  o.lq.resize(np);
  for (std::size_t j = 0; j < np; ++j) {
    long double a = 0, b = 0;
    for (std::size_t u = 0; u < m; ++u) {
      a += r.pd[j * m + u];
      b += r.lq[j * m + u];
    }
    o.pd[j] = (static_cast<double>(a) - r.pd[j * m] / 2 + r.pde[j] / 2) / md;
    o.lq[j] = (static_cast<double>(b) - r.lq[j * m] / 2 + r.lqe[j] / 2) / md;
    for (std::size_t u = 1; u <= m; ++u) {
      o.pp.push_back(u < m ? r.pd[j * m + u] : r.pde[j]);
      o.pl.push_back(u < m ? r.lq[j * m + u] : r.lqe[j]);
    }
  }
  for (std::size_t i = 1; i <= m * np; ++i) o.pt.push_back(static_cast<double>(i) * h);
  long double nok = 0, sl = 0, sw = 0;
  o.pdmax = -HUGE_VAL;
  for (std::size_t j = 0; j < np; ++j) {
    const double rr = lam[j] / mu;
    o.pst.push_back(rr < c[j] ? w6erc(rr, c[j]) : 1);
    o.ok.push_back(tgt > 0 ? (o.pd[j] <= tgt ? 1 : 0) : NAN);
    nok += o.ok.back();
    o.pdmax = std::max(o.pdmax, o.pd[j]);
    sl += lam[j];
  }
  for (std::size_t j = 0; j < np; ++j) sw += static_cast<long double>(lam[j]) * o.pd[j];
  if (tgt > 0) o.rel = static_cast<double>(nok / static_cast<long double>(np));
  o.pdavg = sl > 0 ? static_cast<double>(sw) / static_cast<double>(sl) : 0;
  return true;
}

// .erlpi(): the stationary law pi_0..pi_K of the Erlang A chain,
// normalised; K the first state past c whose log term is 40 below the
// largest while the terms fall.
inline std::vector<double> erlpi(double lam, double mu, double c, double th) {
  std::vector<double> lt(1, 0.0);
  double l = 0, mx = 0;
  for (double k = 1;; k += 1) {
    if (std::fmod(k, 65536.0) == 0 && kutil::stop(65536)) break;  // the caller sees the stop
    const double d = std::min(k, c) * mu + std::max(k - c, 0.0) * th;
    l = l + std::log(lam) - std::log(d);
    lt.push_back(l);
    mx = std::max(mx, l);
    if (k > c && d > lam && l < mx - 40) break;
  }
  std::vector<double> p(lt.size());
  long double s = 0;
  for (std::size_t i = 0; i < lt.size(); ++i) s += p[i] = std::exp(lt[i] - mx);
  const double sd = static_cast<double>(s);
  for (double &x : p) x = x / sd;
  return p;
}

// .erlsla(): for j = 0..J, P(T_j <= t, T_j < tau) by one uniformisation.
inline std::vector<double> erlsla(double c, double mu, double th, double t, std::size_t J) {
  std::vector<double> q(J + 1), pre(J + 1);
  long double cs = 0;
  for (std::size_t i = 0; i <= J; ++i) {
    const double r = c * mu + static_cast<double>(i) * th;
    q[i] = r + th;
    cs += std::log(r) - std::log(q[i]);
    pre[i] = std::exp(static_cast<double>(cs));
  }
  if (t == 0) {
    for (double &x : pre) x = 0 * x;
    return pre;
  }
  const double lb = q[J] * t;
  std::vector<double> v(J + 2, 0.0), f(J + 2, 0.0), mv(J + 2, 0.0), mvv(J + 2);
  v[0] = 1;
  for (std::size_t i = 0; i <= J; ++i) mv[i] = q[i] / q[J];
  double tot = 0;
  for (double n = 0;; n += 1) {
    if (kutil::stop(static_cast<double>(J) + 2)) break;  // the caller sees the stop
    const double w = std::exp(-lb + n * std::log(lb) - std::lgamma(n + 1));
    for (std::size_t i = 0; i < J + 2; ++i) f[i] = f[i] + w * v[i];
    tot = tot + w;
    if (tot >= 1 - 1e-15 || (n > lb && w < 1e-300)) break;
    for (std::size_t i = 0; i < J + 2; ++i) mvv[i] = mv[i] * v[i];
    for (std::size_t i = J + 2; i-- > 0;) v[i] = v[i] - mvv[i] + (i > 0 ? mvv[i - 1] : 0.0);
  }
  // P(stage >= j + 1) for j = 0..J: the cumulative sums of f from its end
  std::vector<double> g(J + 1);
  long double acc = 0;
  for (std::size_t s = J + 2; s-- > 1;) {
    acc += f[s];
    g[s - 1] = static_cast<double>(acc);
  }
  for (std::size_t j = 0; j <= J; ++j) g[j] = pre[j] * std::min(g[j], 1.0);
  return g;
}

// .erl1(): one period: Erlang B, P(wait), Wq, Lq, SL(t), P(abandon) and
// the truncation point; th = 0 for Erlang C.
inline std::array<double, 7> erl1(double lam, double mu, double c, double t, double th) {
  const double a = lam / mu;
  double b = 1;
  for (double k = 1; k <= c; k += 1) {
    // O(c): polled, so a large staffing stays interruptible
    if (std::fmod(k, 65536.0) == 0 && kutil::stop(65536)) {
      const double nan = std::numeric_limits<double>::quiet_NaN();
      return {nan, nan, nan, nan, nan, nan, nan};
    }
    b = a * b / (k + a * b);
  }
  if (lam == 0) return {b, 0, 0, 0, 1, 0, 0};
  if (th == 0) {
    const double pw = c * b / (c - a * (1 - b));
    const double g = c * mu - lam;
    const double wq = pw / g;
    return {b, pw, wq, lam * wq, 1 - pw * std::exp(-g * t), 0, 0};
  }
  const std::vector<double> p = erlpi(lam, mu, c, th);
  const std::size_t K = p.size() - 1, ci = static_cast<std::size_t>(c);
  const std::vector<double> g = erlsla(c, mu, th, t, K - ci);
  long double pw = 0, lq = 0, s0 = 0, s1 = 0;
  for (std::size_t k = 0; k <= K; ++k) {
    const double kk = static_cast<double>(k);
    if (kk >= c) {
      pw += p[k];
      s1 += static_cast<long double>(p[k]) * g[k - ci];
    }
    if (kk > c) lq += static_cast<long double>(kk - c) * p[k];
    if (kk < c) s0 += p[k];
  }
  const double lqd = static_cast<double>(lq);
  return {b, static_cast<double>(pw), lqd / lam, lqd, static_cast<double>(s0) + static_cast<double>(s1),
          th * lqd / lam, static_cast<double>(K)};
}

// The staffing search of erlstf() (the R package's erlsrch kernel and the
// command line's erlstf): the least number of servers c, from c0 (the
// first above the load lam / mu, or 1 when callers abandon, th > 0) up to
// cmax, at which measure ix of erl1() meets tgt (at least tgt when up,
// else at most), with v its erl1(); 0 when none up to cmax does, -1 when
// the host asked to stop. Each measure improves as servers are added, so
// the steps from c0 double until one meets the target (or passes cmax),
// then bisection between the last that did not and the first that did:
// some 2 log2(c) evaluations of erl1(), each O(c) and polled, not c - c0
// of them. The callers refuse a load past erk::cbig first: its staffing
// cannot be counted.
constexpr double cbig = 2147483647.0;

inline double srch(double lam, double mu, double t, double th, std::size_t ix, bool up, double tgt, double cmax,
                   std::array<double, 7> &v) {
  const double c0 = th == 0 ? std::floor(lam / mu) + 1 : 1;
  auto meets = [&](double cc, std::array<double, 7> &w) {
    w = erl1(lam, mu, cc, t, th);
    return up ? w[ix] >= tgt : w[ix] <= tgt;
  };
  double lo = c0 - 1, hi = c0, step = 1;
  for (;;) {
    if (kutil::stop(hi)) return -1;
    if (hi > cmax) hi = cmax;
    if (hi < c0) return 0;
    if (meets(hi, v)) break;
    if (hi >= cmax) return 0;
    lo = hi;
    step *= 2;
    hi = c0 - 1 + step;
  }
  while (hi - lo > 1) {
    if (kutil::stop(hi)) return -1;
    const double md = std::floor((lo + hi) / 2);
    std::array<double, 7> w{};
    if (meets(md, w)) {
      hi = md;
    } else {
      lo = md;
    }
  }
  meets(hi, v);
  return hi;
}

}  // namespace erk

#endif
