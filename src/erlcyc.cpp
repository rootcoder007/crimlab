// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Kernels erlcyc(), erlinf(), erlrel() and erlisa() (R/erlcyc.R): staffing
// for cyclic demand by the rules of Green, Kolesar and Soares (2001) and
// Green, Kolesar and Whitt (2007), evaluated on the M_t/M/s_t (+M) queue
// with the arrival rate varying within the periods (src/cyq.h).
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "crimlab.h"
#include "cyq.h"
#include "qdes.h"
#include "kutil.h"
#include "svk.h"

namespace svk {
// note: a named namespace, as the unity build puts sources side by side
namespace ecy {

Node svec(const std::vector<std::string> &x) {
  Node n;
  n.k = Node::STR;
  n.s = x;
  return n;
}
Node lvec(const std::vector<bool> &x) {
  Node n;
  n.k = Node::LGL;
  for (bool b : x) n.d.push_back(b ? 1 : 0);
  return n;
}
Node iv(const std::vector<int> &x) { return ivec(std::vector<double>(x.begin(), x.end())); }
bool str1(const Node &a, const char *nm, std::string &x, std::initializer_list<const char *> ok, std::string &err) {
  const Node *n = a.at(nm);
  if (!n || n->k == Node::NUL) return true;
  std::string all;
  for (const char *o : ok) {
    if (n->k == Node::STR && n->s.size() == 1 && n->s[0] == o) {
      x = o;
      return true;
    }
    all += std::string(all.empty() ? "" : ", ") + "\"" + o + "\"";
  }
  err = msg("`%s` must be one of %s.", nm, all.c_str());
  return false;
}

// The rate: `lam` (a step function with equal cells over the cycle `cyc`)
// or the sinusoid of `lbar`, `ra` and `ph`; the service rate `mu`, the
// abandonment rate 1 / `pat`.
struct In {
  cyq::Rate r;
  double mu = 1, th = 0, tgt = 0.2, plen = 1, L = 0, stp = 0;
  int nrec = 288, nint = 48, np = 24;
  std::string lag = "emw", mx = "grid";
};
bool rdrate(const Node &a, In &x, std::string &err) {
  x.r.T = 24;
  if (has(a, "cyc") && !getd(a, "cyc", x.r.T, err, 1e-12, HUGE_VAL)) return false;
  std::vector<double> g;
  if (!getv(a, "lam", g, err, false, true)) return false;
  if (!g.empty()) {
    for (double v : g) {
      if (v < 0) {
        err = "`lam` must hold rates from 0.";
        return false;
      }
    }
    std::string ip = "step";
    if (!str1(a, "interp", ip, {"step", "linear"}, err)) return false;
    x.r.kind = ip == "step" ? 1 : 3;
    x.r.g = g;
    if (has(a, "lbar") || has(a, "ra")) {
      err = "give either `lam` or `lbar` with `ra`, not both.";
      return false;
    }
  } else {
    if (!getd(a, "lbar", x.r.lbar, err, 1e-12, HUGE_VAL) || !getd(a, "ra", x.r.ra, err, 0, 1) ||
        (has(a, "ph") && !getd(a, "ph", x.r.ph, err, -HUGE_VAL, HUGE_VAL))) {
      if (!has(a, "lbar")) err = "give the rate: `lam`, or `lbar` and `ra`.";
      return false;
    }
  }
  if (!getd(a, "mu", x.mu, err, 1e-12, HUGE_VAL)) return false;
  if (has(a, "pat")) {
    double p = 0;
    if (!getd(a, "pat", p, err, 1e-12, HUGE_VAL)) return false;
    x.th = 1 / p;
  }
  return true;
}

// whole number of x in y (to 1e-9)
bool divs(double y, double x, int &n) {
  const double q = y / x;
  n = static_cast<int>(std::lround(q));
  return n >= 1 && std::fabs(q - n) <= 1e-9 * std::max(1.0, q);
}
bool rdstf(const Node &a, In &x, std::string &err) {
  if (has(a, "tgt") && !getd(a, "tgt", x.tgt, err, 1e-12, 1 - 1e-12)) return false;
  if (has(a, "plen") && !getd(a, "plen", x.plen, err, 1e-12, HUGE_VAL)) return false;
  if (!divs(x.r.T, x.plen, x.np)) {
    err = "`plen` must divide the cycle `cyc` into whole periods.";
    return false;
  }
  if (has(a, "nrec") && !geti(a, "nrec", x.nrec, err, 2)) return false;
  if (has(a, "nint") && !geti(a, "nint", x.nint, err, 1)) return false;
  if (x.nrec % x.np != 0 || x.nrec % x.nint != 0 || x.nrec > 100000) {
    err = "`nrec` must be a multiple of the periods and of `nint`, at most 1e5.";
    return false;
  }
  if (!str1(a, "mx", x.mx, {"grid", "exact"}, err)) return false;
  x.stp = x.mx == "grid" ? x.r.T / x.nrec : 0;
  const double w = x.r.w();
  x.L = std::atan(w / x.mu) / w;
  if (const Node *n = a.at("lag")) {
    if (n->k == Node::STR) {
      if (!str1(a, "lag", x.lag, {"emw", "mu"}, err)) return false;
      if (x.lag == "mu") x.L = 1 / x.mu;
    } else if (!getd(a, "lag", x.L, err, 0, x.r.T)) {
      err = "`lag` must be \"emw\", \"mu\" or one number from 0 to the cycle.";
      return false;
    } else {
      x.lag = "given";
    }
  }
  return true;
}
bool rdrules(const Node &a, std::vector<int> &k, std::string &err) {
  const std::vector<std::string> &all = cyq::rules();
  k.clear();
  const Node *n = a.at("rules");
  if (!n) {
    for (int i = 0; i < 6; ++i) k.push_back(i);
    return true;
  }
  for (const std::string &r : n->k == Node::STR ? n->s : std::vector<std::string>{"?"}) {
    const auto it = std::find(all.begin(), all.end(), r);
    if (it == all.end() || std::find(k.begin(), k.end(), it - all.begin()) != k.end()) {
      err = "`rules` must be distinct names among savg, smax, smix, lavg, lmax, lmix, spha, lspha, mavg, mmax.";
      return false;
    }
    k.push_back(static_cast<int>(it - all.begin()));
  }
  if (k.empty()) {
    err = "`rules` must name one rule at least.";
    return false;
  }
  return true;
}

// One rule on one scenario: the staffing, its evaluation, the measures.
struct Res {
  int k = 0;
  std::vector<double> le;
  std::vector<int> s;
  cyq::Ev e;
  cyq::Ms m;
  double wavg = 0, shrs = 0, pab = 0;
};
bool run1(const In &x, const cyq::Rate &mol, int k, Res &o, std::string &err) {
  o.k = k;
  int smx = 0;
  for (int i = 0; i < x.np; ++i) {
    const double l = cyq::leff(k, x.r, mol, i * x.plen, x.plen, x.L, x.stp);
    const int c = cyq::srch(l, x.mu, x.th, x.tgt, 1000000);
    if (c < 0) {
      err = msg("no number of servers up to 1e6 meets the target in period %d.", i + 1);
      return false;
    }
    o.le.push_back(l);
    o.s.push_back(c);
    o.shrs += c * x.plen;
    smx = std::max(smx, c);
  }
  const int N = cyq::topn(x.r, x.mu, smx);
  if (!cap(static_cast<double>(N), 2e5, "the states of the evaluation", err)) return false;
  o.e = cyq::eval(x.r, x.mu, x.th, o.s, x.nrec, N, false);
  if (o.e.cyc < 0) {
    err = "";
    return false;
  }
  o.m = cyq::meas(o.e.pd, x.nint, x.tgt);
  double wl = 0, ab = 0;
  for (int j = 0; j < x.nrec; ++j) {
    o.wavg += o.e.lam[j] * o.e.pd[j];
    wl += o.e.lam[j];
    ab += x.th * o.e.lq[j];
  }
  o.wavg = wl > 0 ? o.wavg / wl : 0;
  o.pab = wl > 0 ? ab / wl : 0;
  return true;
}
// Table 9 of Green, Kolesar and Soares (2001): with the six rules savg ..
// lmix, the code (4 SIPP Avg, 5 SIPP Max, 6 SIPP Mix, 7 Lag Avg, 8 Lag
// Max, 9 Lag Mix) of the rule with no interval above 1.1 tgt and the
// fewest staff-hours, ties in the order SIPP Avg, SIPP Max, Lag Avg, Lag
// Max, SIPP Mix, Lag Mix; 0 when every rule has such an interval; -1
// without the six.
int win(const std::vector<Res> &r) {
  const int ord[6] = {0, 1, 3, 4, 2, 5};
  const Res *b = nullptr;
  int have = 0;
  for (int i : ord) {
    for (const Res &x : r) {
      if (x.k != i) continue;
      ++have;
      if (x.m.n110 == 0 && (!b || x.shrs < b->shrs - 1e-9)) b = &x;
    }
  }
  if (have < 6) return -1;
  return b ? b->k + 4 : 0;
}

// The sinusoid nearest a rate given on a grid: its mean, and from the first
// Fourier coefficients b = (2/T) int lam sin(w t), a = (2/T) int lam cos(w
// t) (midpoint rule, 64 points a cell) the amplitude R = sqrt(a^2 + b^2)
// and the shift ph with lam ~ mean (1 + ra sin(w (t - ph))), ra = min(1,
// R / mean).
void fit1(const cyq::Rate &r, double &ra, double &ph) {
  const double w = r.w();
  const int n = 64 * static_cast<int>(r.g.size());
  double a = 0, b = 0;
  for (int i = 0; i < n; ++i) {
    const double t = r.T * (i + 0.5) / n, v = r.at(t);
    b += v * std::sin(w * t);
    a += v * std::cos(w * t);
  }
  a *= 2.0 / n;
  b *= 2.0 / n;
  const double m = r.mean();
  ra = m > 0 ? std::min(1.0, std::sqrt(a * a + b * b) / m) : 0;
  ph = -std::atan2(a, b) / w;
  ph -= r.T * std::floor(ph / r.T);
}

}  // namespace ecy

#include "erlsim.h"

bool k_erlcyc(const Node &a, Node &out, std::string &err) {
  using namespace ecy;
  In x;
  std::vector<int> ks;
  if (!rdrate(a, x, err) || !rdstf(a, x, err) || !rdrules(a, ks, err)) return false;
  cyq::halt = kutil::stop;
  const cyq::Rate mol = cyq::mol(x.r, x.mu);
  std::vector<Res> rs(ks.size());
  for (std::size_t i = 0; i < ks.size(); ++i) {
    if (!run1(x, mol, ks[i], rs[i], err)) return false;
  }
  std::vector<std::string> rl, lb, sr, cr;
  std::vector<double> av, wa, p5, pi, nab, n110, sh, pab, cy, ptop, per, t0, le, sv, ct, cpd, clq, cen;
  std::vector<bool> rel;
  for (const Res &r : rs) {
    const std::string nm = cyq::rules()[r.k];
    rl.push_back(nm);
    lb.push_back(cyq::rlabs()[r.k]);
    av.push_back(r.m.avg);
    wa.push_back(r.wavg);
    p5.push_back(r.m.mx);
    pi.push_back(r.m.mxi);
    nab.push_back(r.m.nab);
    n110.push_back(r.m.n110);
    rel.push_back(r.m.n110 == 0);
    sh.push_back(r.shrs);
    pab.push_back(r.pab);
    cy.push_back(r.e.cyc);
    ptop.push_back(r.e.ptop);
    for (int i = 0; i < x.np; ++i) {
      sr.push_back(nm);
      per.push_back(i + 1);
      t0.push_back(i * x.plen);
      le.push_back(r.le[i]);
      sv.push_back(r.s[i]);
    }
    for (int j = 0; j < x.nrec; ++j) {
      cr.push_back(nm);
      ct.push_back(x.r.T * j / x.nrec);
      cpd.push_back(r.e.pd[j]);
      clq.push_back(r.e.lq[j]);
      cen.push_back(r.e.en[j]);
    }
  }
  Node tab = list();
  tab.add("rule", svec(rl));
  tab.add("lab", svec(lb));
  tab.add("avg", vec(av));
  tab.add("wavg", vec(wa));
  tab.add("pmax", vec(p5));
  tab.add("pimax", vec(pi));
  tab.add("nab", ivec(nab));
  tab.add("n110", ivec(n110));
  tab.add("rel", lvec(rel));
  tab.add("shrs", vec(sh));
  tab.add("pab", vec(pab));
  tab.add("cycles", ivec(cy));
  tab.add("ptop", vec(ptop));
  tab.df = true;
  out.add("tab", tab);
  Node st = list();
  st.add("rule", svec(sr));
  st.add("per", ivec(per));
  st.add("t0", vec(t0));
  st.add("leff", vec(le));
  st.add("s", ivec(sv));
  st.df = true;
  out.add("stf", st);
  Node cv = list();
  cv.add("rule", svec(cr));
  cv.add("t", vec(ct));
  cv.add("pd", vec(cpd));
  cv.add("lq", vec(clq));
  cv.add("en", vec(cen));
  cv.df = true;
  out.add("curve", cv);
  // the rate at the record points and, for steps, the nearest sinusoid
  std::vector<double> rt, rv, rf;
  double fra = x.r.ra, fph = x.r.ph;
  if (x.r.kind != 0) fit1(x.r, fra, fph);
  cyq::Rate f = x.r;
  f.kind = 0;
  f.lbar = x.r.mean();
  f.ra = fra;
  f.ph = fph;
  const int nf = std::max(x.nrec, 4 * static_cast<int>(x.r.g.size()));
  for (int j = 0; j <= nf; ++j) {
    const double t = x.r.T * j / nf;
    rt.push_back(t);
    rv.push_back(x.r.at(j == nf ? t - 1e-9 * x.r.T : t));
    rf.push_back(f.at(t));
  }
  Node ra = list();
  ra.add("t", vec(rt));
  ra.add("lam", vec(rv));
  ra.add("fit", vec(rf));
  ra.df = true;
  out.add("rate", ra);
  out.add("win", ival(win(rs)));
  out.add("kind", str(x.r.kind == 0 ? "sin" : "grid"));
  out.add("interp", str(x.r.kind == 3 ? "linear" : "step"));
  out.add("ncell", ival(static_cast<double>(x.r.g.size())));
  out.add("lbar", num(x.r.mean()));
  out.add("ra", num(fra));
  out.add("ph", num(fph));
  out.add("cyc", num(x.r.T));
  out.add("mu", num(x.mu));
  out.add("th", num(x.th));
  out.add("tgt", num(x.tgt));
  out.add("plen", num(x.plen));
  out.add("lag", num(x.L));
  out.add("lagby", str(x.lag));
  out.add("mx", str(x.mx));
  out.add("nrec", ival(x.nrec));
  out.add("nint", ival(x.nint));
  if (qdk::qdwant(a)) {
    std::vector<std::vector<int>> st;
    for (const Res &r : rs) st.push_back(r.s);
    if (!qdk::cyc(a, x, rl, st, out, err)) return false;
  }
  return true;
}

// The infinite-server mean m(t) of the periodic regime (exact), beside the
// pointwise stationary load lam(t) / mu and the one lagged by 1 / mu.
bool k_erlinf(const Node &a, Node &out, std::string &err) {
  using namespace ecy;
  In x;
  if (!rdrate(a, x, err)) return false;
  int n = 288;
  if (has(a, "n") && !geti(a, "n", n, err, 2)) return false;
  if (!cap(n, 1e6, "`n`", err)) return false;
  const cyq::Rate m = cyq::mol(x.r, x.mu);
  std::vector<double> t, l, mm, ps, lp;
  double pk = -1, tp = 0;
  for (int j = 0; j < n; ++j) {
    const double u = x.r.T * j / n;
    t.push_back(u);
    l.push_back(x.r.at(u));
    mm.push_back(m.at(u) / x.mu);
    ps.push_back(x.r.at(u) / x.mu);
    lp.push_back(x.r.at(u - 1 / x.mu) / x.mu);
    if (mm.back() > pk) {
      pk = mm.back();
      tp = u;
    }
  }
  Node c = list();
  c.add("t", vec(t));
  c.add("lam", vec(l));
  c.add("m", vec(mm));
  c.add("psa", vec(ps));
  c.add("lpsa", vec(lp));
  out.add("curve", c);
  const double w = x.r.w(), nan = std::nan("");
  const bool s = x.r.kind == 0;
  out.add("kind", str(s ? "sin" : "grid"));
  out.add("lag", num(s ? std::atan(w / x.mu) / w : nan));
  out.add("damp", num(s ? x.mu / std::sqrt(x.mu * x.mu + w * w) : nan));
  out.add("mbar", num(x.r.mean() / x.mu));
  out.add("tpk", num(s ? m.ph + x.r.T / 4 - x.r.T * std::floor((m.ph + x.r.T / 4) / x.r.T) : tp));
  out.add("mpk", num(s ? m.lbar * (1 + m.ra) / x.mu : pk));
  out.add("mu", num(x.mu));
  out.add("cyc", num(x.r.T));
  return true;
}

// The iterative staffing algorithm with the exact evaluator (cyq::isa).
bool k_erlisa(const Node &a, Node &out, std::string &err) {
  using namespace ecy;
  In x;
  if (!rdrate(a, x, err) || !rdstf(a, x, err)) return false;
  int maxit = 50, tol = qdk::qdwant(a) ? 1 : 0;  // sim: GKW 2007 4.4
  if (has(a, "maxit") && !geti(a, "maxit", maxit, err, 1)) return false;
  if (has(a, "tol") && !geti(a, "tol", tol, err, 0)) return false;
  if (qdk::qdwant(a)) return qdk::isa(a, x, maxit, tol, out, err);
  cyq::halt = kutil::stop;
  const int N = cyq::topn(x.r, x.mu, 0);
  if (!cap(static_cast<double>(N), 2e5, "the states of the evaluation", err)) return false;
  const cyq::Isa r = cyq::isa(x.r, x.mu, x.th, x.tgt, x.nrec, maxit, tol);
  if (r.e.cyc < 0) {
    err = "";
    return false;
  }
  std::vector<double> t, s, l, cp(x.np, 0), t0;
  double sh = 0;
  for (int j = 0; j < x.nrec; ++j) {
    t.push_back(x.r.T * j / x.nrec);
    s.push_back(r.s[j]);
    l.push_back(r.e.lam[j]);
    sh += r.s[j] * x.r.T / x.nrec;
    const int i = j / (x.nrec / x.np);
    cp[i] = std::max(cp[i], static_cast<double>(r.s[j]));
  }
  for (int i = 0; i < x.np; ++i) t0.push_back(i * x.plen);
  const cyq::Ms m = cyq::meas(r.e.pd, x.nint, x.tgt);
  Node c = list();
  c.add("t", vec(t));
  c.add("lam", vec(l));
  c.add("s", ivec(s));
  c.add("pd", vec(r.e.pd));
  c.add("lq", vec(r.e.lq));
  out.add("curve", c);
  Node p = list();
  p.add("t0", vec(t0));
  p.add("cp", ivec(cp));
  out.add("per", p);
  out.add("it", ival(r.it));
  out.add("conv", lgl(r.conv));
  out.add("shrs", num(sh));
  out.add("avg", num(m.avg));
  out.add("pmax", num(m.mx));
  out.add("pimax", num(m.mxi));
  out.add("n110", ival(m.n110));
  out.add("tgt", num(x.tgt));
  out.add("mu", num(x.mu));
  out.add("th", num(x.th));
  out.add("cyc", num(x.r.T));
  out.add("plen", num(x.plen));
  out.add("ptop", num(r.e.ptop));
  return true;
}

// The reliability grid of Green, Kolesar and Soares (2001), Tables 2 to 7
// and 9: every rule on every sinusoidal scenario lbar = rho mu of the grid
// ra x plen x tgt x rho x mu; the main effects and two-way counts of
// unreliable scenarios (an interval above 1.1 tgt) by rule.
bool k_erlrel(const Node &a, Node &out, std::string &err) {
  using namespace ecy;
  std::vector<double> g[5];
  const char *pn[5] = {"ra", "plen", "tgt", "rho", "mu"};
  for (int i = 0; i < 5; ++i) {
    if (!getv(a, pn[i], g[i], err)) return false;
    for (double v : g[i]) {
      if (v <= 0 || (i == 0 && v > 1) || (i == 2 && v >= 1)) {
        err = msg("`%s` must hold numbers above 0%s.", pn[i], i == 0 ? " up to 1" : i == 2 ? " below 1" : "");
        return false;
      }
    }
  }
  std::vector<int> ks;
  if (!rdrules(a, ks, err)) return false;
  In x0;
  if (has(a, "cyc") && !getd(a, "cyc", x0.r.T, err, 1e-12, HUGE_VAL)) return false;
  const double ns = static_cast<double>(g[0].size()) * g[1].size() * g[2].size() * g[3].size() * g[4].size();
  if (!cap(ns * ks.size(), 1e5, "the scenarios times the rules", err)) return false;
  cyq::halt = kutil::stop;
  std::vector<double> col[5], n110, nab, av, wa, p5, pi, sh;
  std::vector<std::string> rl;
  std::vector<double> wc, wcol[5];
  for (double ra : g[0]) for (double pl : g[1]) for (double tg : g[2]) for (double rho : g[3]) for (double mu : g[4]) {
    In x = x0;
    x.r.kind = 0;
    x.r.lbar = rho * mu;
    x.r.ra = ra;
    x.mu = mu;
    Node b = a;
    b.l.clear();
    b.nm.clear();
    b.add("plen", num(pl));
    b.add("tgt", num(tg));
    for (const char *o : {"nrec", "nint", "lag", "mx"}) {
      if (const Node *v = a.at(o)) b.add(o, *v);
    }
    if (!rdstf(b, x, err)) return false;
    const cyq::Rate mol = cyq::mol(x.r, x.mu);
    std::vector<Res> rs(ks.size());
    const double v5[5] = {ra, pl, tg, rho, mu};
    for (std::size_t i = 0; i < ks.size(); ++i) {
      if (!run1(x, mol, ks[i], rs[i], err)) return false;
      for (int q = 0; q < 5; ++q) col[q].push_back(v5[q]);
      rl.push_back(cyq::rules()[ks[i]]);
      n110.push_back(rs[i].m.n110);
      nab.push_back(rs[i].m.nab);
      av.push_back(rs[i].m.avg);
      wa.push_back(rs[i].wavg);
      p5.push_back(rs[i].m.mx);
      pi.push_back(rs[i].m.mxi);
      sh.push_back(rs[i].shrs);
    }
    for (int q = 0; q < 5; ++q) wcol[q].push_back(v5[q]);
    wc.push_back(win(rs));
  }
  Node tab = list();
  for (int q = 0; q < 5; ++q) tab.add(pn[q], vec(col[q]));
  tab.add("rule", svec(rl));
  tab.add("n110", ivec(n110));
  tab.add("nab", ivec(nab));
  tab.add("avg", vec(av));
  tab.add("wavg", vec(wa));
  tab.add("pmax", vec(p5));
  tab.add("pimax", vec(pi));
  tab.add("shrs", vec(sh));
  tab.df = true;
  out.add("tab", tab);
  Node w = list();
  for (int q = 0; q < 5; ++q) w.add(pn[q], vec(wcol[q]));
  w.add("win", ivec(wc));
  out.add("win", w);
  // counts of unreliable scenarios by one parameter and by two
  std::vector<std::string> mr, mp, tr, t1, t2;
  std::vector<double> mv, mn, mu_, tv1, tv2, tn, tu;
  for (int k : ks) {
    const std::string r = cyq::rules()[k];
    for (int q = 0; q < 5; ++q) {
      for (double v : g[q]) {
        double n = 0, u = 0;
        for (std::size_t i = 0; i < rl.size(); ++i) {
          if (rl[i] != r || col[q][i] != v) continue;
          ++n;
          u += n110[i] > 0;
        }
        mr.push_back(r);
        mp.push_back(pn[q]);
        mv.push_back(v);
        mn.push_back(n);
        mu_.push_back(u);
      }
      for (int q2 = q + 1; q2 < 5; ++q2) {
        for (double v : g[q]) for (double v2 : g[q2]) {
          double n = 0, u = 0;
          for (std::size_t i = 0; i < rl.size(); ++i) {
            if (rl[i] != r || col[q][i] != v || col[q2][i] != v2) continue;
            ++n;
            u += n110[i] > 0;
          }
          tr.push_back(r);
          t1.push_back(pn[q]);
          t2.push_back(pn[q2]);
          tv1.push_back(v);
          tv2.push_back(v2);
          tn.push_back(n);
          tu.push_back(u);
        }
      }
    }
  }
  Node m = list();
  m.add("rule", svec(mr));
  m.add("par", svec(mp));
  m.add("val", vec(mv));
  m.add("n", ivec(mn));
  m.add("nun", ivec(mu_));
  out.add("main", m);
  Node t = list();
  t.add("rule", svec(tr));
  t.add("p1", svec(t1));
  t.add("v1", vec(tv1));
  t.add("p2", svec(t2));
  t.add("v2", vec(tv2));
  t.add("n", ivec(tn));
  t.add("nun", ivec(tu));
  out.add("two", t);
  out.add("cyc", num(x0.r.T));
  return true;
}

// qsamp(): the queue of the log (arrivals at, services st, c servers
// first come first served, each customer to the first server free), its
// sample path and its averages, with sums and means as R takes them.
Qs qsmp(const std::vector<double> &at, const std::vector<double> &st, double c) {
  const std::size_t m = at.size();
  Qs q;
  std::vector<double> fr(static_cast<std::size_t>(std::min(c, static_cast<double>(m) + 1)), -HUGE_VAL);
  q.u.resize(m);
  q.d.resize(m);
  q.sv.resize(m);
  q.wq.resize(m);
  q.w.resize(m);
  for (std::size_t i = 0; i < m; ++i) {
    const std::size_t k = static_cast<std::size_t>(std::min_element(fr.begin(), fr.end()) - fr.begin());
    q.u[i] = std::max(at[i], fr[k]);
    q.d[i] = q.u[i] + st[i];
    fr[k] = q.d[i];
    q.sv[i] = static_cast<double>(k + 1);
    q.wq[i] = q.u[i] - at[i];
    q.w[i] = q.wq[i] + st[i];
  }
  q.h = *std::max_element(q.d.begin(), q.d.end()) - at[0];
  // events: departures before arrivals at equal times, then by position,
  // as order(ev, type) of R
  std::vector<std::size_t> o(2 * m);
  for (std::size_t i = 0; i < 2 * m; ++i) o[i] = i;
  auto ev = [&](std::size_t i) { return i < m ? q.d[i] : at[i - m]; };
  std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t y) {
    const double ex = ev(x), ey = ev(y);
    if (ex != ey) return ex < ey;
    return (x >= m) < (y >= m);
  });
  q.pt.assign(1, at[0]);
  q.pn.assign(1, 0.0);
  long double run = 0;
  for (std::size_t i : o) {
    run += i < m ? -1 : 1;
    q.pt.push_back(ev(i));
    q.pn.push_back(static_cast<double>(run));
  }
  const long double n = static_cast<long double>(m);
  auto sum = [](const std::vector<double> &x) {
    long double s = 0;
    for (double v : x) s += v;
    return static_cast<double>(s);
  };
  auto mean = [&](const std::vector<double> &x) {
    long double s = 0;
    for (double v : x) s += v;
    s /= n;
    if (std::isfinite(static_cast<double>(s))) {
      long double t = 0;
      for (double v : x) t += v - s;
      s += t / n;
    }
    return static_cast<double>(s);
  };
  long double nw = 0;
  q.wqmax = -HUGE_VAL;
  for (double v : q.wq) {
    nw += v > 0;
    q.wqmax = std::max(q.wqmax, v);
  }
  q.mwq = mean(q.wq);
  q.mw = mean(q.w);
  const double h = q.h;
  q.lq = h > 0 ? sum(q.wq) / h : 0;
  q.l = h > 0 ? sum(q.w) / h : 0;
  q.lam = h > 0 ? static_cast<double>(m) / h : std::numeric_limits<double>::quiet_NaN();
  q.util = h > 0 ? sum(st) / (c * h) : 0;
  q.pwait = static_cast<double>(nw / n);
  return q;
}

bool k_qsamp(const Node &a, Node &out, std::string &err) {
  std::vector<double> at, st;
  double c = 1;
  if (!getv(a, "at", at, err) || !getv(a, "st", st, err) || !getd(a, "c", c, err, 1, HUGE_VAL)) return false;
  if (at.empty() || st.size() != at.size()) {
    err = "`st` must have one value per arrival.";
    return false;
  }
  const Qs q = qsmp(at, st, c);
  out.add("u", vec(q.u));
  out.add("d", vec(q.d));
  out.add("wq", vec(q.wq));
  out.add("w", vec(q.w));
  out.add("srv", ivec(q.sv));
  out.add("pt", vec(q.pt));
  out.add("pn", vec(q.pn));
  out.add("mwq", num(q.mwq));
  out.add("mw", num(q.mw));
  out.add("lq", num(q.lq));
  out.add("l", num(q.l));
  out.add("lam", num(q.lam));
  out.add("util", num(q.util));
  out.add("pwait", num(q.pwait));
  out.add("wqmax", num(q.wqmax));
  out.add("h", num(q.h));
  return true;
}

// rotcov(): the cover of a shift rotation, hour by hour over the cycle of
// the pattern and the week (hd days), from squads that start at start
// (hour), offset off days into the pattern, of size officers, each shift
// len hours; by hour of day, by hour of week, and, given the need per
// hour, the staff-hours a week short and in surplus. Sums as R's.
bool k_rotcov(const Node &a, Node &out, std::string &err) {
  std::vector<double> p, st, off, sz, nd;
  double len = 0;
  if (!getv(a, "pat", p, err) || !getd(a, "len", len, err, 1, 24) || !getv(a, "start", st, err) ||
      !getv(a, "off", off, err) || !getv(a, "size", sz, err) || !getv(a, "need", nd, err, false, true)) {
    return false;
  }
  const std::size_t cl = p.size(), n = st.size();
  if (!cl || off.size() != n || sz.size() != n) {
    err = "`start`, `off` and `size` must come recycled to one length.";
    return false;
  }
  std::size_t g = cl, b = 7;
  while (b) {
    const std::size_t r = g % b;
    g = b;
    b = r;
  }
  const std::size_t hd = cl * 7 / g, nh = 24 * hd;
  std::vector<double> cov(nh, 0);
  for (std::size_t q = 0; q < n; ++q) {
    for (std::size_t t = 0; t < hd; ++t) {
      if (p[static_cast<std::size_t>(std::fmod(static_cast<double>(t) + off[q], static_cast<double>(cl)))] != 1) {
        continue;
      }
      for (int k = 0; k < static_cast<int>(len); ++k) {
        const std::size_t h = static_cast<std::size_t>(
            std::fmod(24.0 * static_cast<double>(t) + st[q] + k, static_cast<double>(nh)));
        cov[h] = cov[h] + sz[q];
      }
    }
  }
  // min, rowMeans() and max over the rows of matrix(cov, r)
  auto rows = [&](std::size_t r, std::vector<double> &mn, std::vector<double> &me, std::vector<double> &mx) {
    const std::size_t c = nh / r;
    mn.assign(r, HUGE_VAL);
    me.assign(r, 0);
    mx.assign(r, -HUGE_VAL);
    for (std::size_t i = 0; i < r; ++i) {
      long double s = 0;
      for (std::size_t j = 0; j < c; ++j) {
        const double v = cov[j * r + i];
        s += v;
        mn[i] = std::fmin(mn[i], v);
        mx[i] = std::fmax(mx[i], v);
      }
      me[i] = static_cast<double>(s / static_cast<long double>(c));
    }
  };
  std::vector<double> hmn, hme, hmx, wmn, wme, wmx;
  rows(24, hmn, hme, hmx);
  rows(168, wmn, wme, wmx);
  long double sp = 0;
  for (double v : p) sp += v;
  const double dsp = static_cast<double>(sp), dcl = static_cast<double>(cl);
  out.add("cov", vec(cov));
  out.add("min", vec(hmn));
  out.add("mean", vec(hme));
  out.add("max", vec(hmx));
  out.add("how", vec(wme));
  out.add("days", num(static_cast<double>(hd)));
  out.add("wkh", num(len * dsp / dcl * 7));
  out.add("nsq", num(dcl / dsp * 24 / len));
  if (!nd.empty()) {
    long double sh = 0, su = 0;
    for (std::size_t h = 0; h < nh; ++h) {
      const double rq = nd[h % nd.size()];
      sh += std::fmax(rq - cov[h], 0);
      su += std::fmax(cov[h] - rq, 0);
    }
    const double wk = static_cast<double>(hd) / 7;
    out.add("short", num(static_cast<double>(sh) / wk));
    out.add("surp", num(static_cast<double>(su) / wk));
  }
  return true;
}

// qmlfit(): the M/M/1 rates lam = na / t, mu = nc / tb and rho = lam / mu
// with their chi-square and F intervals at level, as the R function had them.
bool k_qmlfit(const Node &a, Node &out, std::string &err) {
  double na = 0, nc = 0, t = 0, tb = 0, lv = 0;
  if (!getd(a, "na", na, err, 1, HUGE_VAL) || !getd(a, "nc", nc, err, 1, HUGE_VAL) ||
      !getd(a, "t", t, err, 0, HUGE_VAL) || !getd(a, "tb", tb, err, 0, HUGE_VAL) ||
      !getd(a, "level", lv, err, 0, 1)) {
    return false;
  }
  const double al = 1 - lv, lam = na / t, mu = nc / tb, rho = lam / mu;
  const double p[2] = {al / 2, 1 - al / 2};
  std::vector<double> est = {lam, mu, rho}, lo(3), hi(3);
  double *e[2] = {lo.data(), hi.data()};
  for (int k = 0; k < 2; ++k) {
    e[k][0] = clab_qchisq(p[k], 2 * na, 1) / (2 * t);
    e[k][1] = clab_qchisq(p[k], 2 * nc, 1) / (2 * tb);
    e[k][2] = nc * rho / (na * clab_qf(p[1 - k], 2 * nc, 2 * na, 1));
  }
  out.add("est", vec(est));
  out.add("lo", vec(lo));
  out.add("hi", vec(hi));
  return true;
}

}  // namespace svk

// srfac() (R/srfac.R): the shift-relief factor (svk.h); shared with the
// command-line program (cli/jops.inc).
namespace svk {

Srf srfk(double days, const std::vector<double> &len, const std::vector<double> &off, const std::vector<double> &aww,
         const std::vector<double> &cover, const std::vector<double> &posts, const std::vector<double> &wage,
         const std::vector<double> &otx, const std::vector<double> &sh) {
  const std::size_t n = len.size();
  const bool ha = !aww.empty(), hw = !wage.empty();
  Srf o;
  o.need.resize(n);
  o.av.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    o.need[i] = days * len[i];
    o.av[i] = ha ? days * aww[i] / 7 - off[i] : o.need[i] - off[i];
  }
  for (std::size_t i = 0; i < n; ++i) {
    if (o.av[i] <= 0) {
      o.bad = i + 1;
      return o;
    }
  }
  o.srf.resize(n);
  o.nper.resize(n);
  o.nall.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    o.srf[i] = o.need[i] / o.av[i];
    o.nper[i] = o.srf[i] * cover[i] / len[i];
    o.nall[i] = o.nper[i] * posts[i];
    if (hw) {
      o.ot.push_back(sh[i] * wage[i] * otx[i]);
      o.st.push_back(sh[i] * wage[i]);
      o.fte.push_back(sh[i] / o.av[i]);
    }
  }
  return o;
}

// The arguments of srfk() recycled to one length: the columns of the
// table, or bad (the scheme) with the available hours avail.
bool k_srfk(const Node &a, Node &out, std::string &err) {
  double days = 0;
  std::vector<double> len, off, aww, cover, posts, wage, otx, sh;
  if (!getd(a, "days", days, err, 1, 366) || !getv(a, "len", len, err) || !getv(a, "off", off, err) ||
      !getv(a, "aww", aww, err, false, true) || !getv(a, "cover", cover, err) || !getv(a, "posts", posts, err) ||
      !getv(a, "wage", wage, err, false, true) || !getv(a, "otx", otx, err) || !getv(a, "short", sh, err)) {
    return false;
  }
  const Srf o = srfk(days, len, off, aww, cover, posts, wage, otx, sh);
  out = list();
  out.add("bad", num(static_cast<double>(o.bad)));
  out.add("need", vec(o.need));
  out.add("avail", vec(o.av));
  if (o.bad) return true;
  out.add("srf", vec(o.srf));
  out.add("nper", vec(o.nper));
  out.add("nall", vec(o.nall));
  if (!wage.empty()) {
    out.add("ot", vec(o.ot));
    out.add("st", vec(o.st));
    out.add("fte", vec(o.fte));
  }
  return true;
}

}  // namespace svk
