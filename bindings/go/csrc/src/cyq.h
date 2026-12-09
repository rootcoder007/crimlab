// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Cyclic staffing (Green, Kolesar and Soares 2001; Green, Kolesar and Whitt
// 2007): a periodic arrival rate, the staffing rules on it, the M_t/M/s_t
// (+M) queue by its Kolmogorov forward equations with the rate varying
// within each period, the infinite-server offered load. Header-only math
// shared by the kernels of src/erlcyc.cpp; no R, no exceptions.
#ifndef CLAB_CYQ_H
#define CLAB_CYQ_H

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace cyq {

constexpr double PI = 3.14159265358979323846;

// the host's poll of a long loop (kutil::stop in the package; none in a
// harness): true asks the evaluation to stop
inline bool (*halt)(double) = nullptr;

// A periodic rate on [0, T): kind 0 the sinusoid lbar (1 + ra sin(w (t -
// ph))), w = 2 pi / T; kind 1 a step function with g.size() equal cells;
// kind 3 the values g at the cell starts joined linearly (periodic); kinds
// 2 and 4 are mu times the infinite-server mean of a kind 1 or 3 rate (m0[j]
// the mean at the start of cell j; within a cell exponential, plus linear
// for kind 4).
struct Rate {
  int kind = 0;
  double lbar = 0, ra = 0, T = 24, ph = 0, mu = 1;
  std::vector<double> g, m0;
  double w() const { return 2 * PI / T; }
  double dt() const { return T / static_cast<double>(g.size()); }
  // cell of time t (periodic) and its start
  int cell(double t, double &s) const {
    const double d = dt();
    double u = t - T * std::floor(t / T);
    int j = static_cast<int>(std::floor(u / d + 1e-12));
    if (j >= static_cast<int>(g.size())) j = static_cast<int>(g.size()) - 1;
    if (j < 0) j = 0;
    s = t - (u - j * d);
    return j;
  }
  // the slope of a linear cell, and the coefficients of the mean in cell j:
  // m(u) = A + B u + (m0 - A) exp(-mu u)
  double slope(int j) const { return (g[(j + 1) % g.size()] - g[j]) / dt(); }
  void coef(int j, double &A, double &B) const {
    const double b = kind == 4 ? slope(j) : 0;
    B = b / mu;
    A = (g[j] - B) / mu;
  }
  // value in cell j at offset u (kinds 1 to 4)
  double inc(int j, double u) const {
    if (kind == 1) return g[j];
    if (kind == 3) return g[j] + slope(j) * u;
    double A, B;
    coef(j, A, B);
    return mu * (A + B * u + (m0[j] - A) * std::exp(-mu * u));
  }
  double dinc(int j, double u) const {  // derivative in u
    if (kind == 1) return 0;
    if (kind == 3) return slope(j);
    double A, B;
    coef(j, A, B);
    return mu * (B - mu * (m0[j] - A) * std::exp(-mu * u));
  }
  double at(double t) const {
    if (kind == 0) return lbar * (1 + ra * std::sin(w() * (t - ph)));
    double s;
    const int j = cell(t, s);
    return inc(j, t - s);
  }
  // the cells met by [a, b): f(j, u0, u1) with u0 < u1 offsets in cell j
  template <class F> void pieces(double a, double b, F f) const {
    const double d = dt();
    double t = a;
    int guard = 0;
    while (t < b - 1e-12 * d && guard++ < 10000000) {
      double s;
      const int j = cell(t, s);
      const double e = std::min(b, s + d);
      if (e - t > 1e-12 * d) f(j, t - s, e - s);
      t = e;
    }
  }
  double integ(double a, double b) const {
    if (kind == 0) {
      const double v = w();
      return lbar * ((b - a) - ra / v * (std::cos(v * (b - ph)) - std::cos(v * (a - ph))));
    }
    double r = 0;
    pieces(a, b, [&](int j, double u0, double u1) {
      if (kind == 1) {
        r += g[j] * (u1 - u0);
      } else if (kind == 3) {
        r += g[j] * (u1 - u0) + slope(j) * (u1 * u1 - u0 * u0) / 2;
      } else {
        double A, B;
        coef(j, A, B);
        r += mu * (A * (u1 - u0) + B * (u1 * u1 - u0 * u0) / 2) +
             (m0[j] - A) * (std::exp(-mu * u0) - std::exp(-mu * u1));
      }
    });
    return r;
  }
  double max(double a, double b) const {
    if (kind == 0) {
      const double pk = ph + T / 4;  // peaks at pk + k T
      const double k = std::ceil((a - pk) / T - 1e-12);
      if (pk + k * T <= b + 1e-12 * T) return lbar * (1 + std::fabs(ra));
      return std::max(at(a), at(b));
    }
    double m = -HUGE_VAL;
    pieces(a, b, [&](int j, double u0, double u1) {
      m = std::max({m, inc(j, u0), inc(j, u1)});
      if (kind == 2 || kind == 4) {  // an inner maximum where m' = 0
        double A, B;
        coef(j, A, B);
        const double z = mu * (m0[j] - A);
        if (B != 0 && z / B > 0) {
          const double u = std::log(z / B) / mu;
          if (u > u0 && u < u1) m = std::max(m, inc(j, u));
        }
      }
    });
    return m;
  }
  // strictly increasing over [a, b]
  bool rising(double a, double b) const {
    if (kind == 0) {
      if (ra == 0) return false;
      // critical points of sin(w (t - ph)): ph + T/4 + k T / 2
      const double c0 = ph + T / 4, h = T / 2;
      const double k = std::floor((a - c0) / h) + 1;
      if (c0 + k * h < b - 1e-12 * T) return false;
      return at(b) > at(a);
    }
    bool up = true;
    int n = 0;
    double last = -HUGE_VAL;
    pieces(a, b, [&](int j, double u0, double u1) {
      ++n;
      if (kind == 1) {
        up = up && g[j] > last;
        last = g[j];
      } else {
        // the derivative is monotone within a cell: positive at both ends
        up = up && dinc(j, u0) > 0 && dinc(j, u1) > 0 && inc(j, u0) >= last;
        last = inc(j, u1);
      }
    });
    return up && (kind != 1 || n > 1);
  }
  double mean() const { return kind == 0 ? lbar : integ(0, T) / T; }
  double top() const {
    if (kind == 0) return lbar * (1 + std::fabs(ra));
    double m = 0;
    for (double x : g) m = std::max(m, x);
    return m;
  }
};

// mu times the infinite-server mean m(t) in its periodic regime, m' = lam -
// mu m (Eick, Massey and Whitt 1993; Green, Kolesar and Whitt 2007, 4.12):
// for the sinusoid the sinusoid damped by d = mu / sqrt(mu^2 + w^2) and
// delayed by L = atan(w / mu) / w; for steps, exponential within cells.
inline Rate mol(const Rate &r, double mu) {
  Rate o = r;
  o.mu = mu;
  if (r.kind == 0) {
    const double w = r.w();
    o.ra = r.ra * mu / std::sqrt(mu * mu + w * w);
    o.ph = r.ph + std::atan(w / mu) / w;
    return o;
  }
  const std::size_t n = r.g.size();
  const double e = std::exp(-mu * r.dt()), d = r.dt();
  o.kind = r.kind == 3 ? 4 : 2;
  o.m0.assign(n, 0);
  // the mean at the end of cell j from m at its start
  auto step = [&](std::size_t j, double m) {
    double A, B;
    o.coef(static_cast<int>(j), A, B);
    return A + B * d + (m - A) * e;
  };
  double m = 0;
  for (std::size_t j = 0; j < n; ++j) m = step(j, m);
  m /= 1 - std::exp(-mu * r.T);
  for (std::size_t j = 0; j < n; ++j) {
    o.m0[j] = m;
    m = step(j, m);
  }
  return o;
}

// Erlang C probability of waiting, s servers, load a (B recursion).
inline double erlc(double a, int s) {
  if (a <= 0) return 0;
  if (s <= a) return 1;
  double b = 1;
  for (int k = 1; k <= s; ++k) b = a * b / (k + a * b);
  return s * b / (s - a * (1 - b));
}

// Erlang A probability that all s servers are busy (stationary law of the
// birth-death chain, death rate min(k, s) mu + (k - s)+ th, log space).
inline double erla(double lam, double mu, double th, int s) {
  if (lam <= 0) return 0;
  if (th <= 0) return erlc(lam / mu, s);
  // note: the terms fall only past k = s + (lam - s mu) / th; when that is
  // beyond 1e6 states (slow abandonment, s mu < lam) all servers are busy
  // with probability 1 to the precision of this search
  if (s * mu < lam && (lam - s * mu) / th > 1e6) return 1;
  double l = 0, mx = 0, tot = 0, hi = 0;
  std::vector<double> lt(1, 0.0);
  for (int k = 1;; ++k) {
    const double d = std::min(k, s) * mu + std::max(k - s, 0) * th;
    l += std::log(lam) - std::log(d);
    lt.push_back(l);
    mx = std::max(mx, l);
    if (k > s && d > lam && l < mx - 40) break;
  }
  for (std::size_t k = 0; k < lt.size(); ++k) {
    const double v = std::exp(lt[k] - mx);
    tot += v;
    if (static_cast<int>(k) >= s) hi += v;
  }
  return hi / tot;
}

// The least s from 1 with P(all busy) <= tgt at arrival rate lam; -1 when
// none up to smax.
inline int srch(double lam, double mu, double th, double tgt, int smax) {
  int s = 1;
  if (!(th > 0)) {
    // static_cast<int> of a rate ratio past INT_MAX is undefined, and the
    // fuzzer found it with lam/mu near 1.5e50. No state that large is
    // reachable, so this is the "no s" answer the function already has.
    const double r = lam / mu;
    if (!(r < 2147483647.0)) return -1;
    s = static_cast<int>(std::floor(r)) + 1;
  }
  for (; s <= smax; ++s) {
    if (erla(lam, mu, th, s) <= tgt) return s;
  }
  return -1;
}

// The M_t/M/s_t (+M) queue over one cycle in its periodic regime: the one
// engine of erlcyc(), erlinf(), erlisa(), erlrel() and, through op::erlrk
// (cli/jops.inc), of erlstf(tv = TRUE), erlcmp() and erltr(); .erlrk() is
// its R mirror. Staffing s[i] on the i-th of s.size() equal cells of the
// cycle r.T. Kolmogorov forward equations on states 0..N (no arrival at
// N; each waiting customer abandons at rate th), classical fourth-order
// Runge-Kutta between breakpoints (cell bounds, the record points t_j = j
// T / nrec and the bounds of the rate's cells), each gap split into m
// equal sub-steps: m = sub when sub > 0, else the least m with h times
// twice (max lam + max s mu + N th) at most 1 (h times the Gershgorin
// bound of the generator's spectrum at most 1). From p0 (empty: an empty
// system) the cycle is run cycles - 1 times, or with cycles <= 0 until
// the state at its start moves by less than 1e-10 in every state (at most
// 200 cycles); one more cycle is then run and recorded: at t_j with the
// staffing of the cell that starts there (pd = P(N >= s), lq, en, lam,
// with keep the law) and at the end of each cell with its staffing (pde,
// lqe). ptop is the largest P(N = N) seen, cyc the cycles run before the
// recorded one (-1: stopped by the host), chg the last change.
struct Ev {
  std::vector<double> pd, lq, en, lam, pde, lqe;
  std::vector<std::vector<double>> dist;  // with keep: p(t_j)
  double ptop = 0, chg = 0;
  int cyc = 0, N = 0;
};
inline int topn(const Rate &r, double mu, int smax) {
  const double a = r.top() / mu;
  return static_cast<int>(std::ceil(smax + a + 10 * std::sqrt(a + 1) + 20));
}
inline Ev fwd(const Rate &r, double mu, double th, const std::vector<double> &s, int nrec, int N,
              const std::vector<double> &p0, int cycles, int sub, bool keep) {
  Ev o;
  o.N = N;
  const double T = r.T;
  const int ns = static_cast<int>(s.size());
  std::vector<double> bk;
  for (int i = 0; i <= ns; ++i) bk.push_back(T * i / ns);
  for (int j = 0; j <= nrec; ++j) bk.push_back(T * j / nrec);
  if (r.kind != 0) {
    const int ng = static_cast<int>(r.g.size());
    for (int j = 0; j <= ng; ++j) bk.push_back(T * j / ng);
  }
  std::sort(bk.begin(), bk.end());
  std::vector<double> b;
  for (double x : bk) {
    if (b.empty() || x - b.back() > 1e-9 * T) b.push_back(x);
  }
  b.back() = T;
  double smx = 0;
  for (double x : s) smx = std::max(smx, x);
  const double rmax = r.top() + smx * mu + N * th;
  const int K = N + 1;
  std::vector<double> p(K, 0.0), k1(K), k2(K), k3(K), k4(K), q(K);
  if (static_cast<int>(p0.size()) == K) {
    p = p0;
  } else {
    p[0] = 1;
  }
  auto f = [&](const std::vector<double> &x, double l, double c, std::vector<double> &d) {
    for (int k = 0; k < K; ++k) {
      const double dk = std::min(static_cast<double>(k), c) * mu + std::max(k - c, 0.0) * th;
      double v = -((k < N ? l : 0) + dk) * x[k];
      if (k > 0) v += l * x[k - 1];
      if (k < N) v += (std::min(k + 1.0, c) * mu + std::max(k + 1 - c, 0.0) * th) * x[k + 1];
      d[k] = v;
    }
  };
  auto cellof = [&](double t, int n) {
    int i = static_cast<int>(std::floor(t / T * n + 1e-9));
    return std::min(std::max(i, 0), n - 1);
  };
  auto at = [&](double c, double &pdv, double &lqv, double &env) {
    pdv = lqv = env = 0;
    for (int k = 0; k < K; ++k) {
      if (k >= c) pdv += p[k];
      lqv += std::max(k - c, 0.0) * p[k];
      env += k * p[k];
    }
  };
  const int ng = static_cast<int>(b.size()) - 1;
  auto run = [&](bool rec) {
    int jr = 0;
    for (int g = 0; g < ng; ++g) {
      const double t0 = b[g], t1 = b[g + 1], md = 0.5 * (t0 + t1);
      const int ci = cellof(md, ns);
      const double c = s[ci];
      if (rec && jr < nrec && std::fabs(t0 - T * jr / nrec) <= 1e-9 * T) {
        double pdv, lqv, env;
        at(s[cellof(t0, ns)], pdv, lqv, env);
        o.pd[jr] = pdv;
        o.lq[jr] = lqv;
        o.en[jr] = env;
        o.lam[jr] = r.at(t0);
        if (keep) o.dist[jr] = p;
        ++jr;
      }
      // the steps as a double: a rate of 2^31 (mu) makes more than an int
      // holds; polled every 1024 steps, so such a run stays interruptible
      const double m = sub > 0 ? sub : std::max(1.0, std::ceil(2 * (t1 - t0) * rmax));
      const double h = (t1 - t0) / m;
      if (halt && halt(16.0 * std::min(m, 1024.0) * K)) return false;
      const bool cst = r.kind == 1;  // steps: constant between breakpoints
      for (double u = 0; u < m; u += 1) {
        if (std::fmod(u, 1024.0) == 1023.0 && halt && halt(16.0 * 1024 * K)) return false;
        const double t = t0 + u * h;
        const double la = cst ? r.at(md) : r.at(t), lb = cst ? la : r.at(t + h / 2), lc = cst ? la : r.at(t + h);
        f(p, la, c, k1);
        for (int k = 0; k < K; ++k) q[k] = p[k] + h / 2 * k1[k];
        f(q, lb, c, k2);
        for (int k = 0; k < K; ++k) q[k] = p[k] + h / 2 * k2[k];
        f(q, lb, c, k3);
        for (int k = 0; k < K; ++k) q[k] = p[k] + h * k3[k];
        f(q, lc, c, k4);
        for (int k = 0; k < K; ++k) p[k] += h / 6 * (k1[k] + 2 * k2[k] + 2 * k3[k] + k4[k]);
        o.ptop = std::max(o.ptop, p[N]);
      }
      if (rec && (g + 1 == ng || cellof(0.5 * (b[g + 1] + b[g + 2]), ns) != ci)) {
        double pdv, lqv, env;
        at(c, pdv, lqv, env);
        o.pde.push_back(pdv);
        o.lqe.push_back(lqv);
      }
    }
    return true;
  };
  if (cycles <= 0) {
    for (int cy = 1; cy <= 200; ++cy) {
      const std::vector<double> pa = p;
      if (!run(false)) {
        o.cyc = -1;
        return o;
      }
      double d = 0;
      for (int k = 0; k < K; ++k) d = std::max(d, std::fabs(p[k] - pa[k]));
      o.cyc = cy;
      o.chg = d;
      if (d < 1e-10) break;
    }
  } else {
    for (int cy = 1; cy < cycles; ++cy) {
      if (!run(false)) {
        o.cyc = -1;
        return o;
      }
    }
    o.cyc = cycles - 1;
  }
  o.pd.assign(nrec, 0);
  o.lq.assign(nrec, 0);
  o.en.assign(nrec, 0);
  o.lam.assign(nrec, 0);
  if (keep) o.dist.assign(nrec, std::vector<double>());
  if (!run(true)) o.cyc = -1;
  return o;
}
// the queue from an empty system to its periodic regime, staffing in whole
// servers (the cyclic-staffing kernels)
inline Ev eval(const Rate &r, double mu, double th, const std::vector<int> &s, int nrec, int N, bool keep) {
  return fwd(r, mu, th, std::vector<double>(s.begin(), s.end()), nrec, N, {}, 0, 0, keep);
}

// The paper's measures of a recorded cycle: mean and largest pD over the
// nrec points; the means over intervals of nrec / nint points (half-hours
// for 288 points and 48 intervals), their largest, and the number of them
// above tgt and above 1.1 tgt.
struct Ms {
  double avg = 0, mx = 0, mxi = 0;
  int nab = 0, n110 = 0;
  std::vector<double> iv;
};
inline Ms meas(const std::vector<double> &pd, int nint, double tgt) {
  Ms m;
  const int n = static_cast<int>(pd.size()), w = n / nint;
  for (double v : pd) {
    m.avg += v / n;
    m.mx = std::max(m.mx, v);
  }
  for (int i = 0; i < nint; ++i) {
    double a = 0;
    for (int j = 0; j < w; ++j) a += pd[i * w + j] / w;
    m.iv.push_back(a);
    m.mxi = std::max(m.mxi, a);
    m.nab += a > tgt;
    m.n110 += a > 1.1 * tgt;
  }
  return m;
}

// The rules: SIPP Avg, Max, Mix on the rate over each period; Lag Avg, Max,
// Mix on the rate over the period moved earlier by the lag L; SPHA and
// lagged SPHA (Green, Kolesar and Whitt 2007, 3.2: the peak rate of a long
// period, the same computation as SIPP Max and Lag Max); MOL Avg, MOL Max
// on mu times the infinite-server mean (2007, 4.3).
inline const std::vector<std::string> &rules() {
  static const std::vector<std::string> r = {"savg", "smax", "smix", "lavg", "lmax",
                                             "lmix", "spha", "lspha", "mavg", "mmax"};
  return r;
}
inline const std::vector<std::string> &rlabs() {
  static const std::vector<std::string> r = {"SIPP Avg", "SIPP Max", "SIPP Mix", "Lag Avg", "Lag Max",
                                             "Lag Mix",  "SPHA",     "Lag SPHA", "MOL Avg", "MOL Max"};
  return r;
}
// the effective rate of period i (start t0, length pp) under rule k
// stp > 0: the largest of the rates at a, a + stp, ... before b (the
// paper's 5-minute points) in place of the exact largest
inline double smax(const Rate &x, double a, double b, double stp) {
  if (stp <= 0) return x.max(a, b);
  double m = -HUGE_VAL;
  const int n = static_cast<int>(std::ceil((b - a) / stp - 1e-9));
  for (int j = 0; j < n; ++j) m = std::max(m, x.at(a + j * stp));
  return m;
}
inline double leff(int k, const Rate &r, const Rate &m, double t0, double pp, double L, double stp) {
  const Rate &x = k >= 8 ? m : r;
  const bool lg = k == 3 || k == 4 || k == 5 || k == 7;
  const double a = lg ? t0 - L : t0, b = a + pp;
  const int md = k == 6 || k == 7 ? 1 : k == 8 ? 0 : k == 9 ? 1 : k % 3;
  if (md == 0) return x.integ(a, b) / pp;
  if (md == 1) return smax(x, a, b, stp);
  return x.rising(a, b) ? x.integ(a, b) / pp : smax(x, a, b, stp);
}

// The iterative staffing algorithm (Feldman et al. 2008, as Green, Kolesar
// and Whitt 2007, 4.4 state it) with the exact evaluator in place of the
// simulation: s_0 = N (no waiting below the truncation level) on nrec equal
// cells; s_{n+1}(t_j) = min{s : P(Q_n(t_j) >= s) <= tgt}, Q_n the number in
// system under s_n in its periodic regime; stop when max_j |s_{n+1} - s_n|
// <= tol or after maxit iterations. On return s is the last staffing and e
// its evaluation.
struct Isa {
  std::vector<int> s;
  Ev e;
  int it = 0;
  bool conv = false;
};
inline Isa isa(const Rate &r, double mu, double th, double tgt, int nrec, int maxit, int tol) {
  Isa o;
  const int N = topn(r, mu, 0);
  o.s.assign(nrec, N);
  for (o.it = 1; o.it <= maxit; ++o.it) {
    Ev e = eval(r, mu, th, o.s, nrec, N, true);
    if (e.cyc < 0) {
      o.e = e;
      return o;
    }
    std::vector<int> ns(nrec);
    int d = 0;
    for (int j = 0; j < nrec; ++j) {
      double tail = 1;  // P(Q >= k)
      int k = 0;
      while (tail > tgt && k < N) tail -= e.dist[j][k++];
      ns[j] = std::max(k, 1);
      d = std::max(d, std::abs(ns[j] - o.s[j]));
    }
    if (d == 0) {
      o.e = e;
      o.conv = true;
      return o;
    }
    o.s = ns;
    if (d <= tol) {
      o.e = eval(r, mu, th, o.s, nrec, N, false);
      o.conv = true;
      return o;
    }
  }
  o.it = maxit;
  o.e = eval(r, mu, th, o.s, nrec, N, false);
  return o;
}

}  // namespace cyq

#endif
