// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Kernels qdes() and qdesv() and the simulation evaluation of erlcyc()
// and erlisa() (eval = "sim"), on the simulator of qdes.h. Included by
// erlcyc.cpp inside namespace svk, after namespace ecy, whose readers of
// the rate and the staffing grid it uses.

namespace qdk {

// A law: NULL (exponential), a name, a list (d, cv2, m, x) or a numeric
// vector of observed durations (the empirical law). m0 the mean when none
// is given; pat: the patience, where NULL means no abandonment.
bool rdlaw(const Node &a, const char *nm, double m0, qds::Law &L,
           std::string &err) {
  const Node *n = a.at(nm);
  L = qds::Law();
  L.m = m0;
  if (!n || n->k == Node::NUL) {
    L.k = m0 > 0 && std::isfinite(m0) ? 0 : -1;
    return true;
  }
  std::string d = "emp";
  if (n->k == Node::NUM || n->k == Node::INT) {
    L.x = n->d;
  } else if (n->k == Node::STR && n->s.size() == 1) {
    d = n->s[0];
  } else if (n->k == Node::LIST) {
    if (const Node *e = n->at("d")) {
      if (e->k != Node::STR || e->s.size() != 1) {
        err = msg("`%s$d` must be one law name.", nm);
        return false;
      }
      d = e->s[0];
    }
    if (has(*n, "m") && !getd(*n, "m", L.m, err, 1e-300, HUGE_VAL)) return false;
    if (has(*n, "cv2") && !getd(*n, "cv2", L.c2, err, 0, HUGE_VAL)) return false;
    if (has(*n, "x") && !getv(*n, "x", L.x, err)) return false;
  } else {
    err = msg("`%s` must be NULL, a law name, a list or durations.", nm);
    return false;
  }
  const std::vector<std::string> &ls = qds::laws();
  const auto it = std::find(ls.begin(), ls.end(), d);
  if (it == ls.end()) {
    err = msg("`%s`: law \"%s\" is not one of exp, erlang, h2, lnorm, gamma, "
              "weibull, det, emp.", nm, d.c_str());
    return false;
  }
  L.k = static_cast<int>(it - ls.begin());
  const bool cv = n->k == Node::LIST && has(*n, "cv2");
  if (!cv && L.k >= 1 && L.k <= 5) {
    err = msg("`%s`: law \"%s\" needs `cv2`.", nm, d.c_str());
    return false;
  }
  const std::string why = qds::setlaw(L);
  if (!why.empty()) {
    err = msg("`%s` must have %s.", nm, why.c_str());
    return false;
  }
  return true;
}

bool qdwant(const Node &a) {
  const Node *n = a.at("eval");
  return n && n->k == Node::STR && n->s.size() == 1 && n->s[0] == "sim";
}
// The simulation settings beside the rate and grid of x; lev the level.
bool rdsim(const Node &a, const ecy::In &x, qds::Cfg &c, double &lev,
           std::string &err) {
  std::string ev = "exact";
  if (!ecy::str1(a, "eval", ev, {"exact", "sim"}, err)) return false;
  c.r = x.r;
  c.np = x.np;
  c.nrec = x.nrec;
  if (!rdlaw(a, "svc", 1 / x.mu, c.svc, err) ||
      !rdlaw(a, "patd", x.th > 0 ? 1 / x.th : 0, c.pat, err))
    return false;
  if (c.svc.k < 0) c.svc.k = 0;
  std::string rl = "exh";
  if (!ecy::str1(a, "rel", rl, {"exh", "pre"}, err)) return false;
  c.pre = rl == "pre";
  if (has(a, "room") && !geti(a, "room", c.cap, err, 0)) return false;
  lev = 0.95;
  if ((has(a, "tau") && !getd(a, "tau", c.tau, err, 0, HUGE_VAL)) ||
      (has(a, "nrep") && !geti(a, "nrep", c.nrep, err, 2)) ||
      (has(a, "ncyc") && !geti(a, "ncyc", c.ncyc, err, 1)) ||
      (has(a, "nwarm") && !geti(a, "nwarm", c.nwarm, err, 0)) ||
      (has(a, "level") && !getd(a, "level", lev, err, 1e-6, 1 - 1e-6)) ||
      (has(a, "seed") && !geti(a, "seed", c.seed, err, -2147483647)) ||
      (has(a, "trace") && !getb(a, "trace", c.trace, err)))
    return false;
  if (c.nwarm >= c.ncyc) {
    err = "`nwarm` must be less than `ncyc`.";
    return false;
  }
  const double work = (x.r.mean() + 1) * x.r.T * c.ncyc * c.nrep;
  return cap(work, 5e8, "the expected arrivals of the simulation", err);
}

// the seven measures (mean, lower and upper limit) of the columns p of
// the summaries, appended to t
void meas(Node &t, const qds::Cfg &c, const qds::Out &o,
          const std::vector<int> &ps) {
  const int w = c.np + 1;
  const std::vector<std::string> &nm = qds::mnames();
  for (int m = 0; m < 7; ++m) {
    std::vector<double> v, l, h;
    for (int p : ps) {
      v.push_back(o.mn[m * w + p]);
      l.push_back(o.lo[m * w + p]);
      h.push_back(o.hi[m * w + p]);
    }
    t.add(nm[m].c_str(), vec(v));
    t.add((nm[m] + "lo").c_str(), vec(l));
    t.add((nm[m] + "hi").c_str(), vec(h));
  }
}
// the exact M_t/M/s_t (+M) evaluation applies: exponential service and
// patience (or none), unlimited room
bool markov(const qds::Cfg &c) {
  return c.svc.k == 0 && c.pat.k <= 0 && c.cap < 0;
}
// the curve at the record points: rate, staffing, the estimates of
// P(N(t_j) >= s(t_j)) and E N(t_j) with their intervals, and, when the
// model is Markov, the exact values of the periodic regime (px, ex)
bool curve(const qds::Cfg &c, const qds::Out &o, Node &cv, std::string &err) {
  const int b = 7 * (c.np + 1), n = c.nrec;
  std::vector<double> t, l, s, v[6];
  for (int j = 0; j < n; ++j) {
    t.push_back(c.r.T * j / n);
    l.push_back(c.r.at(t.back()));
    s.push_back(c.s[static_cast<std::size_t>(j) * c.s.size() / n]);
    const int i0 = b + j, i1 = b + n + j;
    for (int k = 0; k < 2; ++k) {
      const int i = k ? i1 : i0;
      v[3 * k].push_back(o.mn[i]);
      v[3 * k + 1].push_back(o.lo[i]);
      v[3 * k + 2].push_back(o.hi[i]);
    }
  }
  cv = list();
  cv.add("t", vec(t));
  cv.add("lam", vec(l));
  cv.add("s", ivec(s));
  const char *nm[6] = {"pd", "pdlo", "pdhi", "en", "enlo", "enhi"};
  for (int k = 0; k < 6; ++k) cv.add(nm[k], vec(v[k]));
  if (!markov(c)) return true;
  int smx = 0;
  for (int x : c.s) smx = std::max(smx, x);
  const double mu = 1 / c.svc.m, th = c.pat.k == 0 ? 1 / c.pat.m : 0;
  const int N = cyq::topn(c.r, mu, std::min(smx, 1000000));
  // note: no exact curve when the Runge-Kutta work (steps of the cycle
  // times states) passes 1e7 (some seconds), as for a large staff
  const double rmax = c.r.top() + smx * mu + N * th;
  if (N > 200000 || c.r.T * rmax * (N + 1.0) > 1e7) return true;
  const cyq::Ev e = cyq::eval(c.r, mu, th, c.s, n, N, false);
  if (e.cyc < 0) {
    err = "";
    return false;
  }
  cv.add("px", vec(e.pd));
  cv.add("ex", vec(e.en));
  return true;
}
Node lawn(const qds::Law &L) {
  Node n = list();
  n.add("d", str(L.k < 0 ? "none" : qds::laws()[L.k]));
  n.add("m", num(L.k < 0 ? NAN : L.m));
  n.add("cv2", num(L.k < 0 ? NAN : L.c2));
  return n;
}
void cfgout(const qds::Cfg &c, double lev, const qds::Out &o, Node &out) {
  out.add("svc", lawn(c.svc));
  out.add("pat", lawn(c.pat));
  out.add("rel", str(c.pre ? "pre" : "exh"));
  out.add("room", num(c.cap < 0 ? HUGE_VAL : c.cap));
  out.add("tau", num(c.tau));
  out.add("nrep", ival(c.nrep));
  out.add("ncyc", ival(c.ncyc));
  out.add("nwarm", ival(c.nwarm));
  out.add("level", num(lev));
  out.add("seed", ival(c.seed));
  out.add("narr", num(o.narr));
  out.add("markov", lgl(markov(c)));
  out.add("cyc", num(c.r.T));
  out.add("plen", num(c.r.T / c.np));
  out.add("nrec", ival(c.nrec));
}
// the staffing s: whole numbers from 0 to 1e7 on equal cells of the
// cycle, their count dividing nrec
bool rds(const Node &a, int nrec, std::vector<int> &s, std::string &err) {
  std::vector<double> v;
  if (!getv(a, "s", v, err)) return false;
  for (double x : v) {
    if (!(x >= 0 && x <= 1e7 && x == std::floor(x))) {
      err = "`s` must hold whole numbers from 0 to 1e7.";
      return false;
    }
    s.push_back(static_cast<int>(x));
  }
  if (s.empty() || nrec % static_cast<int>(s.size()) != 0) {
    err = "`s` must have a length dividing `nrec`.";
    return false;
  }
  return true;
}
// the grid of qdes() and qdesv(): plen dividing cyc, nrec a multiple of
// the periods
bool rdgrid(const Node &a, ecy::In &x, std::string &err) {
  if (has(a, "plen") && !getd(a, "plen", x.plen, err, 1e-12, HUGE_VAL)) return false;
  if (!ecy::divs(x.r.T, x.plen, x.np)) {
    err = "`plen` must divide the cycle `cyc` into whole periods.";
    return false;
  }
  if (has(a, "nrec") && !geti(a, "nrec", x.nrec, err, 1)) return false;
  if (x.nrec % x.np != 0 || x.nrec > 100000) {
    err = "`nrec` must be a multiple of the periods, at most 1e5.";
    return false;
  }
  return true;
}
void avgci(const qds::Cfg &c, const qds::Out &o, double lev, double *r);

// periods and cycle of one run into out (per, tot, curve, pdavg, trace):
// pdavg the mean of the curve pd over the record points, its interval
bool runout(const qds::Cfg &c, double lev, Node &out, std::string &err,
            qds::Out *keep = nullptr) {
  qds::Out o0;
  qds::Out &o = keep ? *keep : o0;
  cyq::halt = kutil::stop;
  if (!qds::sim(c, lev, o)) {
    err = "";
    return false;
  }
  std::vector<int> ps, pc(1, c.np);
  std::vector<double> pn, t0;
  for (int p = 0; p < c.np; ++p) {
    ps.push_back(p);
    pn.push_back(p + 1);
    t0.push_back(c.r.T * p / c.np);
  }
  Node per = list();
  per.add("per", ivec(pn));
  per.add("t0", vec(t0));
  meas(per, c, o, ps);
  Node tot = list();
  meas(tot, c, o, pc);
  Node cv;
  if (!curve(c, o, cv, err)) return false;
  // tables: arrays even at one row, as R writes a data frame
  per.df = tot.df = true;
  cv.df = cv.k == Node::LIST;
  out.add("per", per);
  out.add("tot", tot);
  out.add("curve", cv);
  double av[3];
  avgci(c, o, lev, av);
  out.add("pdavg", vec({av[0], av[1], av[2]}));
  if (c.trace) {
    Node tr = list();
    tr.add("a", vec(o.tr.a));
    tr.add("svc", vec(o.tr.sv));
    tr.add("pat", vec(o.tr.pt));
    tr.add("st", vec(o.tr.st));
    tr.add("end", vec(o.tr.en));
    tr.add("out", ivec(o.tr.out));
    out.add("trace", tr);
  }
  cfgout(c, lev, o, out);
  return true;
}

}  // namespace qdk

bool k_qdes(const Node &a, Node &out, std::string &err) {
  ecy::In x;
  qds::Cfg c;
  double lev = 0.95;
  if (!ecy::rdrate(a, x, err) || !qdk::rdgrid(a, x, err) ||
      !qdk::rdsim(a, x, c, lev, err) || !qdk::rds(a, x.nrec, c.s, err))
    return false;
  if (c.trace && !cap(c.r.mean() * c.r.T * c.ncyc, 1e6, "the calls traced", err))
    return false;
  return qdk::runout(c, lev, out, err);
}

// The same queue under service laws of one mean and several squared
// coefficients of variation cv2 (law: a family; cv2 = 0 deterministic).
bool k_qdesv(const Node &a, Node &out, std::string &err) {
  ecy::In x;
  qds::Cfg c;
  double lev = 0.95;
  std::vector<double> cv;
  std::string law = "gamma";
  if (!ecy::rdrate(a, x, err) || !qdk::rdgrid(a, x, err) ||
      !qdk::rdsim(a, x, c, lev, err) || !qdk::rds(a, x.nrec, c.s, err) ||
      !getv(a, "cv2", cv, err) ||
      !ecy::str1(a, "law", law, {"gamma", "lnorm", "weibull", "h2", "erlang"},
                 err))
    return false;
  const qds::Law l0 = c.svc;
  if (cv.empty() || cv.size() > 50) {
    err = "`cv2` must hold 1 to 50 values.";
    return false;
  }
  // Pollaczek-Khinchine: one server, a constant rate, no abandonment
  bool one = c.pat.k < 0 && c.cap < 0 && std::fabs(x.r.max(0, x.r.T) - x.r.mean()) <=
                                  1e-12 * x.r.mean();
  for (int v : c.s) one = one && v == 1;
  const double lam = x.r.mean(), m = 1 / x.mu, rho = lam * m;
  Node tab = list();
  std::vector<double> pk;
  double na = 0;
  std::vector<Node> cols;
  for (double v : cv) {
    c.svc = qds::Law();
    c.svc.k = v == 0 ? 6 : static_cast<int>(std::find(qds::laws().begin(),
        qds::laws().end(), law) - qds::laws().begin());
    c.svc.m = m;
    c.svc.c2 = v;
    const std::string why = qds::setlaw(c.svc);
    if (!why.empty()) {
      err = msg("`cv2` = %g: the %s law must have %s.", v, law.c_str(), why.c_str());
      return false;
    }
    Node o = list();
    if (!qdk::runout(c, lev, o, err)) return false;
    cols.push_back(*o.at("tot"));
    na += o.at("narr")->d[0];
    pk.push_back(one && rho < 1 ? lam * m * m * (1 + v) / (2 * (1 - rho)) : NAN);
  }
  tab.add("cv2", vec(cv));
  for (std::size_t k = 0; k < cols[0].nm.size(); ++k) {
    std::vector<double> col;
    for (const Node &n : cols) col.push_back(n.l[k].d[0]);
    tab.add(cols[0].nm[k].c_str(), vec(col));
  }
  tab.add("pk", vec(pk));
  tab.df = true;
  out.add("tab", tab);
  out.add("law", str(law));
  out.add("mu", num(x.mu));
  out.add("lbar", num(lam));
  out.add("s", ivec(std::vector<double>(c.s.begin(), c.s.end())));
  qds::Out e;
  e.narr = na;
  c.svc = l0;
  qdk::cfgout(c, lev, e, out);
  return true;
}

namespace qdk {

// the columns of n appended to those of acc, behind a column rule
void cat(Node &acc, const Node &n, const std::string &rule) {
  const std::size_t len = n.l.empty() ? 0 : n.l[0].d.size();
  if (acc.k != Node::LIST) {
    acc = list();
    acc.add("rule", ecy::svec({}));
    for (std::size_t k = 0; k < n.nm.size(); ++k) {
      Node e = n.l[k];
      e.d.clear();
      acc.add(n.nm[k].c_str(), e);
    }
  }
  for (std::size_t i = 0; i < len; ++i) acc.l[0].s.push_back(rule);
  for (std::size_t k = 0; k < n.nm.size(); ++k) {
    std::vector<double> &d = acc.l[k + 1].d;
    d.insert(d.end(), n.l[k].d.begin(), n.l[k].d.end());
  }
}
// erlcyc(eval = "sim"): the staffing of each rule simulated; sim (a row
// per rule), simper (rule by period), simcurve (rule by record point)
bool cyc(const Node &a, const ecy::In &x, const std::vector<std::string> &rl,
         const std::vector<std::vector<int>> &st, Node &out, std::string &err) {
  qds::Cfg c;
  double lev = 0.95;
  if (!rdsim(a, x, c, lev, err)) return false;
  Node s1, sp, sc;
  qds::Out e;
  for (std::size_t i = 0; i < rl.size(); ++i) {
    c.s = st[i];
    Node o = list();
    if (!runout(c, lev, o, err)) return false;
    e.narr += o.at("narr")->d[0];
    cat(s1, *o.at("tot"), rl[i]);
    cat(sp, *o.at("per"), rl[i]);
    cat(sc, *o.at("curve"), rl[i]);
  }
  s1.df = sp.df = sc.df = true;
  out.add("sim", s1);
  out.add("simper", sp);
  out.add("simcurve", sc);
  Node cf = list();
  cfgout(c, lev, e, cf);
  out.add("simcfg", cf);
  return true;
}

}  // namespace qdk

namespace qdk {

// the mean over the record points of P(N(t_j) >= s(t_j)), its t interval
// over the replications (each replication its own mean over j)
void avgci(const qds::Cfg &c, const qds::Out &o, double lev, double *r) {
  const int b = 7 * (c.np + 1);
  std::vector<double> v;
  for (int i = 0; i < o.nr; ++i) {
    double s = 0;
    for (int j = 0; j < c.nrec; ++j) s += o.x[static_cast<std::size_t>(i) * o.nc + b + j];
    v.push_back(s / c.nrec);
  }
  double m = 0, q = 0;
  for (double x : v) m += x / v.size();
  for (double x : v) q += (x - m) * (x - m);
  const double se = std::sqrt(q / (v.size() - 1) / v.size());
  const double h = clab_qt((1 + lev) / 2, v.size() - 1.0, 1) * se;
  r[0] = m;
  r[1] = m - h;
  r[2] = m + h;
}
// the next staffing from the counts of N(t_j) (eq. 4.15 of Green,
// Kolesar and Whitt 2007): the least s with P(N(t_j) >= s) <= tgt
int nexts(const std::vector<double> &h, double tgt) {
  double n = 0;
  for (double x : h) n += x;
  double tail = 1;
  int k = 0;
  while (tail > tgt && k < static_cast<int>(h.size())) tail -= h[k++] / n;
  return std::max(k, 1);
}
// erlisa(eval = "sim"): the iterative staffing algorithm with the law of
// N(t_j) estimated by simulation (Feldman et al. 2008; Green, Kolesar and
// Whitt 2007, section 4.4); each iteration replays the same seed
bool isa(const Node &a, const ecy::In &x, int maxit, int tol, Node &out,
         std::string &err) {
  qds::Cfg c;
  double lev = 0.95;
  if (!rdsim(a, x, c, lev, err)) return false;
  cyq::halt = kutil::stop;
  const int N = cyq::topn(x.r, 1 / c.svc.m, 0);
  std::vector<int> s(x.nrec, N);
  int it = 1, d = 0;
  for (; it <= maxit; ++it) {
    c.s = s;
    c.dist = true;
    qds::Out o;
    if (!qds::sim(c, lev, o)) {
      err = "";
      return false;
    }
    d = 0;
    for (int j = 0; j < x.nrec; ++j) {
      const int k = nexts(o.hs[j], x.tgt);
      d = std::max(d, std::abs(k - s[j]));
      s[j] = k;
    }
    if (d <= tol) break;
  }
  const bool conv = it <= maxit;
  c.s = s;
  c.dist = false;
  Node o = list();
  qds::Out q;
  if (!runout(c, lev, o, err, &q)) return false;
  double av[3];
  avgci(c, q, lev, av);
  Node cv = *o.at("curve");
  const std::vector<double> &pd = cv.at("pd")->d;
  double ax = NAN, sh = 0;
  if (const Node *px = cv.at("px")) {
    ax = 0;
    for (double v : px->d) ax += v / x.nrec;
  }
  std::vector<double> cp(x.np, 0), t0;
  for (int j = 0; j < x.nrec; ++j) {
    sh += s[j] * x.r.T / x.nrec;
    const int i = j / (x.nrec / x.np);
    cp[i] = std::max(cp[i], static_cast<double>(s[j]));
  }
  for (int i = 0; i < x.np; ++i) t0.push_back(i * x.plen);
  const cyq::Ms m = cyq::meas(pd, x.nint, x.tgt);
  out.add("curve", cv);
  Node p = list();
  p.add("t0", vec(t0));
  p.add("cp", ivec(cp));
  p.df = true;
  out.add("per", p);
  out.add("it", ival(conv ? it : maxit));
  out.add("conv", lgl(conv));
  out.add("shrs", num(sh));
  out.add("avg", num(av[0]));
  out.add("avglo", num(av[1]));
  out.add("avghi", num(av[2]));
  out.add("avgx", num(ax));
  out.add("pmax", num(m.mx));
  out.add("pimax", num(m.mxi));
  out.add("n110", ival(m.n110));
  out.add("tgt", num(x.tgt));
  out.add("mu", num(1 / c.svc.m));
  out.add("th", num(c.pat.k < 0 ? 0 : 1 / c.pat.m));
  out.add("cyc", num(x.r.T));
  out.add("plen", num(x.plen));
  out.add("ptop", num(NAN));
  out.add("eval", str("sim"));
  out.add("simper", *o.at("per"));
  out.add("simtot", *o.at("tot"));
  Node cf = list();
  qds::Out e;
  e.narr = q.narr;
  cfgout(c, lev, e, cf);
  out.add("simcfg", cf);
  return true;
}

}  // namespace qdk
