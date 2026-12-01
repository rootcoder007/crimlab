// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The discrete-event simulator of the time-varying many-server queue
// G_t/GI/s_t + GI (qdes(), qdesv(), erlcyc(eval = "sim"), erlisa(eval =
// "sim"); R/qdes.R): non-homogeneous Poisson arrivals with a rate of
// src/cyq.h drawn by thinning (Lewis and Shedler 1979), general service
// and patience laws, staffing that changes on equal cells of the cycle,
// first come first served, a finite or unlimited waiting room. Pending
// departures and abandonments sit in a binary heap (std::priority_queue),
// so each event costs O(log n). Random numbers only through svk::rng.
#ifndef CRIMLAB_QDES_H
#define CRIMLAB_QDES_H

#include <algorithm>
#include <cmath>
#include <deque>
#include <queue>
#include <string>
#include <vector>

#include "crimlab.h"
#include "cyq.h"
#include "svk.h"

namespace qds {

// A law of durations by its mean m and squared coefficient of variation
// c2: k 0 exponential, 1 Erlang with 1 / c2 phases, 2 hyperexponential H2
// with balanced means, 3 lognormal, 4 gamma, 5 Weibull, 6 deterministic,
// 7 the empirical law of the durations x; -1 none (no one abandons).
struct Law {
  int k = -1;
  double m = 1, c2 = 1, a = 0, b = 0, p = 0;
  std::vector<double> x;
};
inline const std::vector<std::string> &laws() {
  static const std::vector<std::string> v = {
      "exp", "erlang", "h2", "lnorm", "gamma", "weibull", "det", "emp"};
  return v;
}
// The parameters of L from L.k, L.m and L.c2 (L.x for k 7); "" or the
// reason the law is impossible.
inline std::string setlaw(Law &L) {
  if (L.k == 7) {
    double s = 0, q = 0;
    for (double v : L.x) {
      if (!(std::isfinite(v) && v >= 0)) return "durations from 0";
      s += v;
    }
    if (L.x.empty() || s <= 0) return "durations with a positive sum";
    L.m = s / L.x.size();
    for (double v : L.x) q += (v - L.m) * (v - L.m);
    L.c2 = q / L.x.size() / (L.m * L.m);
    return "";
  }
  if (!(std::isfinite(L.m) && L.m > 0)) return "a mean above 0";
  if (L.k == 0) L.c2 = 1;
  if (L.k == 6) L.c2 = 0;
  if (L.k == 0 || L.k == 6) return "";
  if (!(L.c2 >= 1e-6 && L.c2 <= 1e8)) return "`cv2` from 1e-6 to 1e8";
  if (L.k == 1) {
    const double n = std::round(1 / L.c2);
    if (n < 1 || std::fabs(n * L.c2 - 1) > 1e-9) return "`cv2` = 1 / k";
    L.a = n;
    L.b = L.m / n;
  } else if (L.k == 2) {
    if (L.c2 < 1) return "`cv2` from 1 (H2)";
    L.p = (1 + std::sqrt((L.c2 - 1) / (L.c2 + 1))) / 2;
    L.a = L.m / (2 * L.p);  // phase means: p a = (1 - p) b = m / 2
    L.b = L.m / (2 * (1 - L.p));
  } else if (L.k == 3) {
    L.b = std::sqrt(std::log1p(L.c2));
    L.a = std::log(L.m) - L.b * L.b / 2;
  } else if (L.k == 4) {
    L.a = 1 / L.c2;
    L.b = L.m * L.c2;
  } else if (L.k == 5) {  // shape: G(1 + 2/k) / G(1 + 1/k)^2 = 1 + c2
    double lo = std::log(0.05), hi = std::log(1e4);
    for (int i = 0; i < 200; ++i) {
      const double h = (lo + hi) / 2, k = std::exp(h);
      const double f = std::lgamma(1 + 2 / k) - 2 * std::lgamma(1 + 1 / k);
      (f > std::log1p(L.c2) ? lo : hi) = h;
    }
    L.a = std::exp((lo + hi) / 2);
    L.b = L.m / std::exp(std::lgamma(1 + 1 / L.a));
  }
  return "";
}
// One duration of L, drawn as R draws it: rexp, rgamma (Erlang, gamma),
// a uniform choosing the H2 phase then rexp, rlnorm, rweibull, and
// sample(x, 1) for the empirical law.
inline double draw(svk::rng &g, const Law &L) {
  switch (L.k) {
    case 0:
      return g.expo() * L.m;
    case 1:
    case 4:
      return g.gamma(L.a, L.b);
    case 2:
      return g.unif() < L.p ? g.expo() * L.a : g.expo() * L.b;
    case 3:
      return std::exp(L.a + L.b * g.norm());
    case 5:
      return L.b * std::pow(-std::log(g.unif()), 1 / L.a);
    case 6:
      return L.m;
    case 7:
      return L.x[static_cast<std::size_t>(g.index(static_cast<double>(L.x.size())))];
    default:
      return HUGE_VAL;
  }
}

// The run: rate r on [0, T); staffing s on s.size() equal cells of the
// cycle (s.size() divides nrec); np periods of the summaries and nrec
// record points (np divides nrec); nrep replications of ncyc cycles each
// from an empty system, the first nwarm cycles discarded; waiting room
// cap (-1 unlimited); pre: a server removed while busy releases its call
// (pre-emptive), else it finishes it (exhaustive); tau the service-level
// threshold; dist keeps the counts of N(t_j); trace keeps the calls of
// replication 1.
struct Cfg {
  cyq::Rate r;
  Law svc, pat;
  std::vector<int> s;
  int np = 24, nrec = 288, nrep = 20, ncyc = 3, nwarm = 1, cap = -1;
  int seed = 42;
  bool pre = false, dist = false, trace = false;
  double tau = 0;
};

// The tallies of one replication over its measured cycles: per period
// the arrivals, the delayed (all servers busy at arrival), blocked,
// abandoned, the ended waits and their sum, those served within tau, the
// areas under N(t), the busy servers and the staffing, the time; per
// record point the cycles with N(t_j) >= s(t_j) and the sum of N(t_j).
struct Tal {
  std::vector<double> arr, dly, blk, aba, nw, ws, sl, aN, aB, aS, tm, ge, sn;
  void init(int np, int nrec) {
    for (auto *v : {&arr, &dly, &blk, &aba, &nw, &ws, &sl, &aN, &aB, &aS, &tm})
      v->assign(np, 0.0);
    ge.assign(nrec, 0.0);
    sn.assign(nrec, 0.0);
  }
};
// The calls of replication 1: arrival, service and patience drawn, first
// service start (NaN if none), end (departure or abandonment; NaN if
// none), outcome 2 served, 3 abandoned, 4 blocked, 0 or 1 unfinished.
struct Trc {
  std::vector<double> a, sv, pt, st, en, out;
};
// A call: state 0 waiting, 1 in service, 2 served, 3 abandoned, 4 blocked;
// ver changes when a pre-emption voids its pending events.
struct Cu {
  double a = 0, sv = 0, pt = 0, rem = 0, t0 = 0, st = NAN, en = NAN;
  int per = 0, ver = 0, pos = -1, state = 0;
  bool ans = false, meas = false;
};
struct Ev {
  double t;
  int id, ver;
  bool ab;
};
struct Later {
  bool operator()(const Ev &x, const Ev &y) const {
    return x.t > y.t || (x.t == y.t && x.id > y.id);
  }
};

// One replication of the queue.
struct Run {
  const Cfg &c;
  svk::rng &g;
  Tal &o;
  std::vector<std::vector<double>> *hs;
  std::vector<Cu> cu;
  std::priority_queue<Ev, std::vector<Ev>, Later> h;
  std::deque<int> q;
  std::vector<int> sv;
  int busy = 0, nq = 0, cur = 0;
  double T, dp, tl = 0, lmax, tend;
  Run(const Cfg &cf, svk::rng &gr, Tal &ta, std::vector<std::vector<double>> *hh)
      : c(cf), g(gr), o(ta), hs(hh), T(cf.r.T), dp(cf.r.T / cf.np),
        lmax(cf.r.top()), tend(cf.r.T * cf.ncyc) {}
  int per(double t) const {
    const int p = static_cast<int>(std::floor((t - T * std::floor(t / T)) / dp));
    return std::min(std::max(p, 0), c.np - 1);
  }
  bool meas(double t) const { return std::floor(t / T) >= c.nwarm; }
  void start(int id, double t) {
    Cu &u = cu[id];
    if (!u.ans) {
      u.ans = true;
      u.st = t;
      const double w = t - u.a;
      if (u.meas) {
        o.nw[u.per] += 1;
        o.ws[u.per] += w;
        if (w <= c.tau) o.sl[u.per] += 1;
      }
    }
    u.state = 1;
    u.t0 = t;
    u.pos = static_cast<int>(sv.size());
    sv.push_back(id);
    ++busy;
    h.push({t + u.rem, id, u.ver, false});
  }
  void drop(int id) {  // out of service
    Cu &u = cu[id];
    const int b = sv.back();
    sv[u.pos] = b;
    cu[b].pos = u.pos;
    sv.pop_back();
    u.pos = -1;
    --busy;
  }
  void fill(double t) {
    while (busy < cur && nq > 0) {
      const int id = q.front();
      q.pop_front();
      if (cu[id].state != 0) continue;
      --nq;
      start(id, t);
    }
  }
  void wait(int id, double t) {  // to the queue, with its patience clock
    Cu &u = cu[id];
    u.state = 0;
    ++nq;
    if (c.pat.k >= 0) h.push({t + u.pt, id, u.ver, true});
  }
  void arrive(double t) {
    Cu u;
    u.a = t;
    u.sv = u.rem = draw(g, c.svc);
    u.pt = c.pat.k >= 0 ? draw(g, c.pat) : HUGE_VAL;
    u.per = per(t);
    u.meas = meas(t);
    const int id = static_cast<int>(cu.size());
    cu.push_back(u);
    if (u.meas) o.arr[u.per] += 1;
    if (busy < cur) {
      start(id, t);
      return;
    }
    if (u.meas) o.dly[u.per] += 1;
    if (c.cap >= 0 && nq >= c.cap) {
      cu[id].state = 4;
      if (u.meas) o.blk[u.per] += 1;
      return;
    }
    q.push_back(id);
    wait(id, t);
  }
  void event(const Ev &e) {
    Cu &u = cu[e.id];
    if (u.ver != e.ver) return;
    if (e.ab) {
      if (u.state != 0) return;
      u.state = 3;
      u.en = e.t;
      --nq;
      if (u.meas) {
        o.aba[u.per] += 1;
        if (!u.ans) {
          o.nw[u.per] += 1;
          o.ws[u.per] += e.t - u.a;
        }
      }
      return;
    }
    if (u.state != 1) return;
    u.state = 2;
    u.en = e.t;
    drop(e.id);
    fill(e.t);
  }
  // a removed server releases the call it began last; the call returns to
  // the head of the queue with its remaining work and a new patience
  void preempt(double t) {
    int b = sv[0];
    for (int id : sv) {
      if (cu[id].t0 > cu[b].t0 || (cu[id].t0 == cu[b].t0 && id > b)) b = id;
    }
    Cu &u = cu[b];
    drop(b);
    u.rem -= t - u.t0;
    ++u.ver;
    if (c.pat.k >= 0) u.pt = draw(g, c.pat);
    q.push_front(b);
    wait(b, t);
  }
  void tick(long k, double t) {
    const int j = static_cast<int>(k % c.nrec);
    const long cy = k / c.nrec;
    const std::size_t ns = c.s.size();
    cur = c.s[static_cast<std::size_t>(j) * ns / c.nrec];
    while (c.pre && busy > cur) preempt(t);
    fill(t);
    if (cy < c.nwarm) return;
    const int n = busy + nq;
    o.ge[j] += n >= cur ? 1 : 0;
    o.sn[j] += n;
    if (hs) {
      std::vector<double> &v = (*hs)[j];
      if (static_cast<int>(v.size()) <= n) v.resize(n + 1, 0.0);
      v[n] += 1;
    }
  }
  void area(double t) {
    const double d = t - tl, m = (t + tl) / 2;
    if (d > 0 && meas(m)) {
      const int p = per(m);
      o.aN[p] += (busy + nq) * d;
      o.aB[p] += busy * d;
      o.aS[p] += cur * d;
      o.tm[p] += d;
    }
    tl = t;
  }
  double nexta(double t) {  // thinning (Lewis and Shedler 1979)
    if (!(lmax > 0)) return HUGE_VAL;
    for (;;) {
      t += g.expo() / lmax;
      if (t >= tend) return HUGE_VAL;
      if (g.unif() * lmax <= c.r.at(t)) return t;
    }
  }
  // false when the host asks to stop
  bool run(Trc *tr) {
    const long nk = static_cast<long>(c.nrec) * c.ncyc;
    long k = 0, ne = 0;
    double ta = nexta(0);
    for (;;) {
      const double tk = k < nk ? T * static_cast<double>(k) / c.nrec : HUGE_VAL;
      const double th = h.empty() ? HUGE_VAL : h.top().t;
      const double tn = std::min({tk, th, ta});
      if (!(tn < tend)) break;
      area(tn);
      if (tk <= th && tk <= ta) {
        tick(k++, tk);
      } else if (th <= ta) {
        const Ev e = h.top();
        h.pop();
        event(e);
      } else {
        arrive(ta);
        ta = nexta(ta);
      }
      if ((++ne & 4095) == 0 && cyq::halt && cyq::halt(4096.0 * 20)) return false;
    }
    area(tend);
    if (tr) {
      for (const Cu &u : cu) {
        tr->a.push_back(u.a);
        tr->sv.push_back(u.sv);
        tr->pt.push_back(u.pt);
        tr->st.push_back(u.st);
        tr->en.push_back(u.en);
        tr->out.push_back(u.state);
      }
    }
    return true;
  }
};

// The measures, each per period and over the cycle (columns m (np + 1) +
// p, p = np the cycle): pd the fraction of arrivals finding every server
// busy, wq the mean wait of the ended waits (served or abandoned), sl the
// fraction of arrivals served within tau, pab abandoned, pbl blocked, occ
// busy-server time over staffed time, en the time-average number in
// system; then pdt (N(t_j) >= s(t_j)) and ent (N(t_j)) at the record
// points.
inline const std::vector<std::string> &mnames() {
  static const std::vector<std::string> v = {"pd",  "wq",  "sl", "pab",
                                             "pbl", "occ", "en"};
  return v;
}
struct Out {
  int nr = 0, nc = 0;
  std::vector<double> x;  // nr by nc, by rows: the values of each replication
  std::vector<double> mn, lo, hi, se, nn;
  std::vector<std::vector<double>> hs;
  Trc tr;
  double narr = 0;
};
inline double rat(double a, double b) { return b > 0 ? a / b : NAN; }
// the row of one replication
inline void row(const Cfg &c, const Tal &t, double *x) {
  const int np = c.np, w = np + 1;
  const double ncm = c.ncyc - c.nwarm;
  double S[11] = {0};
  const std::vector<double> *v[11] = {&t.dly, &t.arr, &t.ws, &t.nw, &t.sl,
                                      &t.aba, &t.blk, &t.aB, &t.aS, &t.aN,
                                      &t.tm};
  for (int p = 0; p <= np; ++p) {
    double y[11];
    for (int i = 0; i < 11; ++i) {
      y[i] = p < np ? (*v[i])[p] : S[i];
      if (p < np) S[i] += y[i];
    }
    x[p] = rat(y[0], y[1]);
    x[w + p] = rat(y[2], y[3]);
    x[2 * w + p] = rat(y[4], y[1]);
    x[3 * w + p] = rat(y[5], y[1]);
    x[4 * w + p] = rat(y[6], y[1]);
    x[5 * w + p] = rat(y[7], y[8]);
    x[6 * w + p] = rat(y[9], y[10]);
  }
  for (int j = 0; j < c.nrec; ++j) {
    x[7 * w + j] = t.ge[j] / ncm;
    x[7 * w + c.nrec + j] = t.sn[j] / ncm;
  }
}
// nrep replications from one stream seeded by seed, then per column the
// mean over the replications with a value, its standard error and the t
// interval of level lev (n - 1 degrees of freedom); false when the host
// asks to stop.
inline bool sim(const Cfg &c, double lev, Out &o) {
  svk::rng g(c.seed);
  o.nr = c.nrep;
  o.nc = 7 * (c.np + 1) + 2 * c.nrec;
  o.x.assign(static_cast<std::size_t>(o.nr) * o.nc, NAN);
  if (c.dist) o.hs.assign(c.nrec, {});
  for (int r = 0; r < c.nrep; ++r) {
    Tal t;
    t.init(c.np, c.nrec);
    Run R(c, g, t, c.dist ? &o.hs : nullptr);
    if (!R.run(c.trace && r == 0 ? &o.tr : nullptr)) return false;
    row(c, t, &o.x[static_cast<std::size_t>(r) * o.nc]);
    for (double a : t.arr) o.narr += a;
  }
  for (int j = 0; j < o.nc; ++j) {
    double s = 0, q = 0, n = 0;
    for (int r = 0; r < o.nr; ++r) {
      const double v = o.x[static_cast<std::size_t>(r) * o.nc + j];
      if (std::isnan(v)) continue;
      n += 1;
      const double d = v - s;  // s: the mean so far
      s += d / n;
      q += d * (v - s);  // Welford
    }
    const double m = n > 0 ? s : NAN;
    const double se = n > 1 ? std::sqrt(q / (n - 1) / n) : NAN;
    const double h = n > 1 ? clab_qt((1 + lev) / 2, n - 1, 1) * se : NAN;
    o.mn.push_back(m);
    o.se.push_back(se);
    o.lo.push_back(m - h);
    o.hi.push_back(m + h);
    o.nn.push_back(n);
  }
  return true;
}

}  // namespace qds

#endif
