// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The kernels of goprob(), acatlg(), lmspd() and bayord() (R/lan.R) for
// .Call(C_clab_r_svk): R checks the arguments and lays out the results;
// the numbers are those of src/lan.h, which clab_jrun() computes too. A
// failure the R function refuses in its own words comes back as ok FALSE.
#include <cmath>
#include <string>
#include <vector>

#include "lan.h"
#include "svk.h"

namespace svk {

namespace {

// The numbers of argument k as R gave them (R has checked them).
const std::vector<double> &dv(const Node &a, const char *k) {
  static const std::vector<double> none;
  const Node *n = a.at(k);
  return n ? n->d : none;
}
int iv(const Node &a, const char *k) { return static_cast<int>(dv(a, k)[0]); }
std::vector<int> ints(const Node &a, const char *k) {
  const std::vector<double> &d = dv(a, k);
  std::vector<int> r(d.size());
  for (std::size_t i = 0; i < d.size(); i++) r[i] = static_cast<int>(d[i]);
  return r;
}
Node mat(const std::vector<double> &v, std::size_t r, std::size_t c) {
  Node n = vec(v);
  n.dim = {static_cast<int>(r), static_cast<int>(c)};
  return n;
}
Node ivs(const std::vector<int> &v) { return ivec(std::vector<double>(v.begin(), v.end())); }
bool acat(const Node &a) {
  const Node *n = a.at("fam");
  return n && !n->s.empty() && n->s[0] == "acat";
}

}  // namespace

// The mode of an ordinal fit: x1 yc M pv fam psd maxit; with chains iter
// warm seed level also bayord()'s draws from the posterior.
bool k_lanml(const Node &a, Node &out, std::string &) {
  lan::Dat d;
  const Node *x = a.at("x1");
  d.n = x->dim[0];
  d.M = iv(a, "M");
  d.x1 = x->d;
  d.y = ints(a, "yc");
  d.pv = ints(a, "pv");
  const bool ac = acat(a);
  const double psd = dv(a, "psd")[0];
  lan::Ml k;
  const bool ok = lan::ml(d, ac, psd, iv(a, "maxit"), k);
  out.add("ok", lgl(ok));
  if (!ok) return true;
  const std::size_t P = k.th.size();
  lan::Vec st, df, pv, v = k.v;
  // v0: the Wald tests with another covariance (a test of a singular one)
  if (has(a, "v0")) k.v = dv(a, "v0");
  lan::wald(k, d, st, df, pv);
  k.v = v;
  out.add("th", vec(k.th));
  out.add("v", mat(k.v, P, P));
  out.add("ll", num(k.ll));
  out.add("iter", ival(k.iter));
  out.add("conv", ival(k.conv));
  out.add("col", ivs(k.mp.col));
  out.add("thr", ivs(k.mp.thr));
  out.add("stat", vec(st));
  out.add("df", vec(df));
  if (!has(a, "chains")) return true;
  lan::Bay b;
  const std::size_t S = static_cast<std::size_t>(iv(a, "iter"));
  // eps, nl and sc (a factor on the Cholesky factor of v): another step,
  // for a test of the sampler's divergences
  if (has(a, "eps")) {
    b.eps = dv(a, "eps")[0];
    b.nl = iv(a, "nl");
  }
  lan::bay(d, k, ac, psd, static_cast<std::size_t>(iv(a, "chains")), S, static_cast<std::size_t>(iv(a, "warm")),
           dv(a, "seed")[0], dv(a, "level")[0], b, has(a, "sc") ? dv(a, "sc")[0] : 1.0);
  lan::Vec s;
  for (const lan::Vec &c : b.st) s.insert(s.end(), c.begin(), c.end());
  out.add("st", mat(s, P, 7));
  out.add("vc", mat(b.vc, P, P));
  out.add("dr", mat(b.dr, b.dr.size() / P, P));
  out.add("acc", num(b.acc));
  out.add("div", num(b.div));
  out.add("eps", num(b.eps));
  out.add("nl", num(b.nl));
  return true;
}

// The covariance of a fit of lgtreg(): th x1.
bool k_lanvc(const Node &a, Node &out, std::string &) {
  const Node *x = a.at("x1");
  lan::Vec v;
  const lan::Vec &th = dv(a, "th");
  out.add("ok", lgl(lan::lgv(th, x->d, static_cast<std::size_t>(x->dim[0]), v)));
  if (!v.empty()) out.add("v", mat(v, th.size(), th.size()));
  return true;
}

// goprob(): th v pv J fam x1 (the profiles) ref; z for the delta method,
// or dr (draws, posterior), or nsim and seed (simulated), with level.
bool k_lanpg(const Node &a, Node &out, std::string &) {
  lan::Mod m;
  m.th = dv(a, "th");
  m.v = dv(a, "v");
  m.J = iv(a, "J");
  m.mp = lan::map(ints(a, "pv"), m.J);
  m.acat = acat(a);
  const Node *x = a.at("x1");
  const std::size_t np = static_cast<std::size_t>(x->dim[0]), ref = static_cast<std::size_t>(iv(a, "ref")) - 1;
  lan::Tab t;
  if (has(a, "z")) {
    t = lan::del(m, x->d, np, ref, dv(a, "z")[0]);
  } else if (has(a, "dr")) {
    const Node *r = a.at("dr");
    t = lan::sims(m, x->d, np, ref, r->d, static_cast<std::size_t>(r->dim[0]), dv(a, "level")[0], true);
  } else {
    const std::size_t ns = static_cast<std::size_t>(iv(a, "nsim"));
    lan::Vec dr;
    if (!lan::sim(m, ns, dv(a, "seed")[0], dr)) {
      out.add("ok", lgl(false));
      return true;
    }
    t = lan::sims(m, x->d, np, ref, dr, ns, dv(a, "level")[0], false);
  }
  out.add("ok", lgl(true));
  Node c = list();
  for (const lan::Vec &e : t.c) c.add("", vec(e));
  out.add("t", c);
  return true;
}

// The diagnostics of draws x (iter x chains): R-hat, the bulk effective
// sample size, the median and the quantile p of type 7 of all of them.
bool k_landg(const Node &a, Node &out, std::string &) {
  const Node *x = a.at("x");
  const std::size_t n = static_cast<std::size_t>(x->dim[0]), m = static_cast<std::size_t>(x->dim[1]);
  out.add("rhat", num(lan::rhat(x->d, n, m)));
  out.add("ess", num(lan::ess(x->d, n, m)));
  out.add("med", num(lan::med(x->d)));
  out.add("q", num(lan::qt7(x->d, dv(a, "p")[0])));
  return true;
}

// lmspd(): y x1 i j w (the pairs sorted by unit, then neighbour, from 1).
bool k_lanlm(const Node &a, Node &out, std::string &) {
  const Node *x = a.at("x1");
  const std::size_t n = static_cast<std::size_t>(x->dim[0]), k = static_cast<std::size_t>(x->dim[1]);
  lan::Wt w;
  w.w = dv(a, "w");
  const std::vector<int> i = ints(a, "i"), j = ints(a, "j");
  w.rp.assign(n + 1, 0);
  for (int u : i) ++w.rp[static_cast<std::size_t>(u)];
  for (std::size_t q = 0; q < n; ++q) w.rp[q + 1] += w.rp[q];
  for (int u : j) w.ci.push_back(u - 1);
  lan::Lm o;
  const int rc = lan::lmsp(dv(a, "y"), x->d, n, k, w, o);
  out.add("rc", num(rc));
  if (rc) return true;
  out.add("moran", vec({o.mi, o.ei, o.vi, o.z}));
  out.add("st", vec(o.st));
  out.add("s2", num(o.s2));
  out.add("s0", num(o.s0));
  return true;
}

}  // namespace svk
