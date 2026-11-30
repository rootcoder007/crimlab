// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// Queues and forecasts from the operations books (R/mgq.R and the other
// R files of wp6a) for clab_jrun(): each entry mirrors the R function of
// its name, with the same checks in the same order and words and the
// same formulas in the same order of operations.

namespace w6a {

inline bool one(Ctx &c, const char *nm, double def, bool req, double &x, double mn = -HUGE_VAL,
                bool pos = false, bool whole = false) {
  Nv d;
  if (req) {
    CK(cknum(c, c[nm], nm, d, true, mn, HUGE_VAL, pos, whole));
  } else {
    CK(cknumd(c, nm, def, d, mn, HUGE_VAL, pos, whole));
  }
  x = d[0];
  return true;
}

// Erlang C probability of waiting from the Erlang B recursion (.w6erc).
inline double erc(double r, double cc) {
  double b = 1;
  for (double k = 1; k <= cc; ++k) b = r * b / (k + r * b);
  return b / (1 - r / cc * (1 - b));
}

bool mgq(Ctx &c, Val &out) {
  double lam, mu, cs2, cc, ca2;
  CK(one(c, "lam", 0, true, lam, -HUGE_VAL, true));
  CK(one(c, "mu", 0, true, mu, -HUGE_VAL, true));
  CK(one(c, "cs2", 1, false, cs2, 0));
  CK(one(c, "c", 1, false, cc, 1, false, true));
  CK(one(c, "ca2", 1, false, ca2, 0));
  const double r = lam / mu, rho = r / cc;
  if (rho >= 1) {
    return ckstop(c, "the utilisation `lam / (c mu)` = %.15g is not below 1: the queue grows without bound", rho);
  }
  const double pw = erc(r, cc);
  const bool pk = cc == 1 && ca2 == 1;
  const double wq = (ca2 + cs2) / 2 * pw / (cc * (1 - rho)) / mu, w = wq + 1 / mu;
  out = vobj();
  put(out, "lam", vnum(lam));
  put(out, "mu", vnum(mu));
  put(out, "c", vnum(cc));
  put(out, "cs2", vnum(cs2));
  put(out, "ca2", vnum(ca2));
  put(out, "rho", vnum(rho));
  put(out, "pw", vnum(pw));
  put(out, "wq", vnum(wq));
  put(out, "w", vnum(w));
  put(out, "lq", vnum(lam * wq));
  put(out, "l", vnum(lam * w));
  put(out, "method", vstr(pk ? "PK" : "AC"));
  return true;
}

// A whole number from mn, or Inf (left out, or "Inf"): the `k` and `src`
// of bdq().
inline bool wholeinf(Ctx &c, const char *nm, double mn, double &x) {
  x = HUGE_VAL;
  if (!c.has(nm)) return true;
  const Val &o = c[nm];
  if (o.t == Val::STR && o.s == "Inf") return true;
  return one(c, nm, 0, true, x, mn, false, true);
}

bool bdq(Ctx &c, Val &out) {
  double lam, mu, cc, k, src, mu0, ks;
  CK(one(c, "lam", 0, true, lam, -HUGE_VAL, true));
  CK(one(c, "mu", 0, true, mu, -HUGE_VAL, true));
  CK(one(c, "c", 1, false, cc, 1, false, true));
  CK(wholeinf(c, "k", cc, k));
  CK(wholeinf(c, "src", 1, src));
  CK(one(c, "mu0", mu, false, mu0, -HUGE_VAL, true));
  CK(one(c, "ks", 0, false, ks, 0, false, true));
  const double top = std::min(k, src), rho = lam / (cc * mu);
  const bool fin = std::isfinite(top);
  if (!fin && rho >= 1) {
    return ckstop(c, "the utilisation `lam / (c mu)` = %.15g is not below 1 with no limit: give `k` or `src`", rho);
  }
  const std::size_t nn = static_cast<std::size_t>(fin ? top : std::max(cc, ks));
  std::vector<double> bir(nn + 1), lp(nn + 1, 0.0), p(nn + 1);
  for (std::size_t n = 0; n <= nn; ++n) {
    const double dn = static_cast<double>(n);
    bir[n] = std::isfinite(src) ? (src - dn) * lam : lam;
    if (n > 0) {
      const double de = std::min(dn, cc) * (dn < ks ? mu0 : mu);
      lp[n] = lp[n - 1] + (std::log(bir[n - 1]) - std::log(de));
    }
  }
  const double mx = *std::max_element(lp.begin(), lp.end());
  for (std::size_t n = 0; n <= nn; ++n) p[n] = std::exp(lp[n] - mx);
  const double g = fin ? 0 : rho / (1 - rho), g2 = fin ? 0 : rho / ((1 - rho) * (1 - rho));
  long double tot = 0;
  for (double e : p) tot += e;
  tot += p[nn] * g;
  for (double &e : p) e = static_cast<double>(e / tot);
  const double pn = p[nn], tl = pn * g, dnn = static_cast<double>(nn);
  long double l = 0, lq = 0, bs = 0, le = 0;
  for (std::size_t n = 0; n <= nn; ++n) {
    const double dn = static_cast<double>(n);
    l += dn * p[n];
    lq += std::max(dn - cc, 0.0) * p[n];
    bs += std::min(dn, cc) * p[n];
    if (n < nn) le += bir[n] * p[n];
  }
  const double L = static_cast<double>(l) + pn * (dnn * g + g2);
  const double Lq = static_cast<double>(lq) + pn * ((dnn - cc) * g + g2);
  const double B = static_cast<double>(bs) + cc * tl;
  const double leff = fin ? static_cast<double>(le) : lam;
  out = vobj();
  put(out, "p", vnums(p));
  put(out, "ptail", vnum(tl));
  put(out, "l", vnum(L));
  put(out, "lq", vnum(Lq));
  put(out, "w", vnum(L / leff));
  put(out, "wq", vnum(Lq / leff));
  put(out, "leff", vnum(leff));
  put(out, "pk", vnum(fin ? pn : 0));
  put(out, "lost", vnum(fin ? bir[nn] * pn : 0));
  put(out, "idle", vnum(1 - B / cc));
  put(out, "rho", vnum(rho));
  put(out, "lam", vnum(lam));
  put(out, "mu", vnum(mu));
  put(out, "c", vnum(cc));
  put(out, "k", vnum(k));
  put(out, "src", vnum(src));
  put(out, "mu0", vnum(mu0));
  put(out, "ks", vnum(ks));
  return true;
}

// A numeric vector argument of numbers from mn (positive: above 0).
inline bool vec(Ctx &c, const char *nm, Nv &d, double mn, bool pos = false, bool whole = false) {
  return cknum(c, c[nm], nm, d, false, mn, HUGE_VAL, pos, whole);
}

// x solving a x = b, a column-major k by k, by Gaussian elimination with
// partial pivoting; false when a pivot is below tol (singular).
inline bool gsolve(std::vector<double> a, std::vector<double> b, std::size_t k, std::vector<double> &x) {
  for (std::size_t j = 0; j < k; ++j) {
    std::size_t p = j;
    for (std::size_t i = j + 1; i < k; ++i) {
      if (std::fabs(a[i + j * k]) > std::fabs(a[p + j * k])) p = i;
    }
    if (std::fabs(a[p + j * k]) < 1e-12) return false;
    for (std::size_t m = 0; m < k; ++m) std::swap(a[j + m * k], a[p + m * k]);
    std::swap(b[j], b[p]);
    for (std::size_t i = j + 1; i < k; ++i) {
      const double f = a[i + j * k] / a[j + j * k];
      for (std::size_t m = j; m < k; ++m) a[i + m * k] -= f * a[j + m * k];
      b[i] -= f * b[j];
    }
  }
  x.assign(k, 0.0);
  for (std::size_t j = k; j-- > 0;) {
    double s = b[j];
    for (std::size_t m = j + 1; m < k; ++m) s -= a[j + m * k] * x[m];
    x[j] = s / a[j + j * k];
  }
  return true;
}

bool jacknw(Ctx &c, Val &out) {
  Nv gam, mv, cv;
  CK(vec(c, "gam", gam, 0));
  const std::size_t k = gam.n();
  long double sg = 0;
  for (double e : gam.v) sg += e;
  if (sg <= 0) return ckstop(c, "`gam` must not be all 0");
  int nr = 0, nc = 0;
  std::vector<double> rt;
  if (!c.has("rt") || !nmat(c, c["rt"], "rt", nr, nc, rt) || nr != static_cast<int>(k) ||
      nc != static_cast<int>(k)) {
    return ckstop(c, "`rt` must be a %d by %d matrix", static_cast<int>(k), static_cast<int>(k));
  }
  for (double e : rt) {
    if (e < 0 || e > 1) return ckstop(c, "`rt` must be between 0 and 1");
  }
  for (std::size_t i = 0; i < k; ++i) {
    long double s = 0;
    for (std::size_t j = 0; j < k; ++j) s += rt[i + j * k];
    if (s > 1 + 1e-12) return ckstop(c, "the rows of `rt` must sum to at most 1");
  }
  CK(vec(c, "mu", mv, -HUGE_VAL, true));
  if (c.has("c")) {
    CK(vec(c, "c", cv, 1, false, true));
  } else {
    cv.v.assign(1, 1.0);
  }
  // t(I - rt), column-major
  std::vector<double> a(k * k), lam;
  for (std::size_t i = 0; i < k; ++i) {
    for (std::size_t j = 0; j < k; ++j) a[j + i * k] = (i == j ? 1.0 : 0.0) - rt[i + j * k];
  }
  if (!gsolve(a, gam.v, k, lam)) return ckstop(c, "`I - rt` is singular: some customers never leave");
  std::vector<double> mu(k), cc(k), r(k), rho(k), pw(k), lq(k), l(k), wq(k), w(k), nd(k);
  for (std::size_t i = 0; i < k; ++i) {
    mu[i] = mv[i % mv.n()];
    cc[i] = cv[i % cv.n()];
    r[i] = lam[i] / mu[i];
    rho[i] = r[i] / cc[i];
    if (rho[i] >= 1) {
      return ckstop(c, "node %d is not stable: `lam / (c mu)` = %.15g", static_cast<int>(i + 1), rho[i]);
    }
  }
  long double sl = 0;
  for (std::size_t i = 0; i < k; ++i) {
    pw[i] = erc(r[i], cc[i]);
    lq[i] = pw[i] * rho[i] / (1 - rho[i]);
    l[i] = lq[i] + r[i];
    wq[i] = lq[i] / lam[i];
    w[i] = l[i] / lam[i];
    nd[i] = static_cast<double>(i + 1);
    sl += l[i];
  }
  Frame fr;
  fr.num("node", nd);
  fr.num("gam", gam.v);
  fr.num("lam", lam);
  fr.num("c", cc);
  fr.num("mu", mu);
  fr.num("r", r);
  fr.num("rho", rho);
  fr.num("pw", pw);
  fr.num("lq", lq);
  fr.num("l", l);
  fr.num("wq", wq);
  fr.num("w", w);
  out = vobj();
  put(out, "tab", fr.o);
  put(out, "l", vnum(static_cast<double>(sl)));
  put(out, "w", vnum(static_cast<double>(sl / sg)));
  put(out, "rt", vmat(rt, static_cast<int>(k), static_cast<int>(k)));
  return true;
}

// NA for a missing number.
inline Val numna(double x) { return std::isnan(x) ? Val() : vnum(x); }

bool fluidq(Ctx &c, Val &out) {
  Nv tb, lv, mv;
  CK(vec(c, "tb", tb, -HUGE_VAL));
  const std::size_t m = tb.n() < 1 ? 0 : tb.n() - 1;
  bool inc = m >= 1;
  for (std::size_t j = 0; inc && j < m; ++j) inc = tb[j + 1] - tb[j] > 0;
  if (!inc) return ckstop(c, "`tb` must be at least two increasing numbers");
  CK(vec(c, "lam", lv, 0));
  CK(vec(c, "mu", mv, 0));
  std::vector<double> tt{tb[0]}, qq{0.0};
  double q = 0, tot = 0, clr = NAN;
  for (std::size_t j = 0; j < m; ++j) {
    const double d = tb[j + 1] - tb[j], s = lv[j % lv.n()] - mv[j % mv.n()];
    if (q > 0 && s < 0 && q / -s < d) {
      const double te = q / -s;
      tot += q * te / 2;
      tt.push_back(tb[j] + te);
      qq.push_back(0);
      clr = tb[j] + te;
      q = 0;
    } else if (q > 0 || s > 0) {
      const double q1 = std::max(q + s * d, 0.0);
      tot += (q + q1) / 2 * d;
      if (q1 == 0 && q > 0) clr = tb[j + 1];
      q = q1;
    }
    tt.push_back(tb[j + 1]);
    qq.push_back(q);
  }
  if (q > 0) clr = NAN;
  // A at the breakpoints (cumsum of R: plain double sums), then linear
  // interpolation at the vertices as approx() does
  std::vector<double> a(m + 1, 0.0);
  for (std::size_t j = 0; j < m; ++j) a[j + 1] = a[j] + lv[j % lv.n()] * (tb[j + 1] - tb[j]);
  std::vector<double> av(tt.size()), dv(tt.size());
  std::size_t j = 0;
  for (std::size_t i = 0; i < tt.size(); ++i) {
    while (j + 1 < m && tt[i] > tb[j + 1]) ++j;
    const double w = (tt[i] - tb[j]) / (tb[j + 1] - tb[j]);
    av[i] = tt[i] == tb[j + 1] ? a[j + 1] : a[j] + w * (a[j + 1] - a[j]);
    dv[i] = av[i] - qq[i];
  }
  const double n = a[m];
  std::size_t im = 0;
  for (std::size_t i = 1; i < qq.size(); ++i) {
    if (qq[i] > qq[im]) im = i;
  }
  Frame fr;
  fr.num("t", tt);
  fr.num("a", av);
  fr.num("d", dv);
  fr.num("q", qq);
  out = vobj();
  put(out, "path", fr.o);
  put(out, "tot", vnum(tot));
  put(out, "mean", vnum(n > 0 ? tot / n : 0));
  put(out, "qmax", vnum(qq[im]));
  put(out, "tmax", vnum(tt[im]));
  put(out, "clear", numna(clr));
  put(out, "qend", vnum(q));
  put(out, "n", vnum(n));
  return true;
}

bool qsamp(Ctx &c, Val &out) {
  Nv at, st;
  double cc;
  CK(vec(c, "at", at, -HUGE_VAL));
  CK(vec(c, "st", st, 0));
  CK(one(c, "c", 1, false, cc, 1, false, true));
  const std::size_t m = at.n();
  if (m < 1) return ckstop(c, "`at` must hold at least one arrival");
  if (st.n() != m) {
    return ckstop(c, "`st` must have one value per arrival (%d), not %d", static_cast<int>(m),
                  static_cast<int>(st.n()));
  }
  for (std::size_t i = 1; i < m; ++i) {
    if (at[i] - at[i - 1] < 0) return ckstop(c, "`at` must not decrease: sort the log by arrival time");
  }
  const std::size_t ns = static_cast<std::size_t>(std::min(cc, static_cast<double>(m)));
  std::vector<double> fr(std::max<std::size_t>(ns, 1), -HUGE_VAL);
  std::vector<double> u(m), d(m), wq(m), w(m), tv(m), sv(m), nn(m);
  for (std::size_t i = 0; i < m; ++i) {
    const std::size_t k = static_cast<std::size_t>(std::min_element(fr.begin(), fr.end()) - fr.begin());
    u[i] = std::max(at[i], fr[k]);
    d[i] = u[i] + st[i];
    fr[k] = d[i];
    sv[i] = static_cast<double>(k + 1);
    wq[i] = u[i] - at[i];
    w[i] = wq[i] + st[i];
    tv[i] = i + 1 < m ? at[i + 1] - at[i] : NAN;
    nn[i] = static_cast<double>(i + 1);
  }
  const double h = *std::max_element(d.begin(), d.end()) - at[0];
  // events: departures (type 0) before arrivals (type 1) at equal times,
  // then by position, as order(ev, type) of R
  std::vector<std::size_t> o(2 * m);
  for (std::size_t i = 0; i < 2 * m; ++i) o[i] = i;
  auto ev = [&](std::size_t i) { return i < m ? d[i] : at[i - m]; };
  std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t y) {
    const double ex = ev(x), ey = ev(y);
    if (ex != ey) return ex < ey;
    return (x >= m) < (y >= m);
  });
  std::vector<double> pt{at[0]}, pn{0.0};
  double run = 0;
  for (std::size_t i : o) {
    run += i < m ? -1 : 1;
    pt.push_back(ev(i));
    pn.push_back(run);
  }
  long double sq = 0, sw = 0, ss = 0;
  double wmax = 0, nw = 0;
  for (std::size_t i = 0; i < m; ++i) {
    sq += wq[i];
    sw += w[i];
    ss += st[i];
    wmax = std::max(wmax, wq[i]);
    nw += wq[i] > 0;
  }
  const double dm = static_cast<double>(m);
  Frame tb, ph;
  tb.num("n", nn);
  tb.num("a", at.v);
  tb.num("s", st.v);
  tb.num("t", tv);
  tb.num("u", u);
  tb.num("d", d);
  tb.num("wq", wq);
  tb.num("w", w);
  tb.num("srv", sv);
  ph.num("t", pt);
  ph.num("n", pn);
  out = vobj();
  put(out, "tab", tb.o);
  put(out, "path", ph.o);
  put(out, "wq", vnum(static_cast<double>(sq / dm)));
  put(out, "w", vnum(static_cast<double>(sw / dm)));
  put(out, "lq", vnum(h > 0 ? static_cast<double>(sq / h) : 0));
  put(out, "l", vnum(h > 0 ? static_cast<double>(sw / h) : 0));
  put(out, "lam", numna(h > 0 ? dm / h : NAN));
  put(out, "util", vnum(h > 0 ? static_cast<double>(ss / (cc * h)) : 0));
  put(out, "pwait", vnum(nw / dm));
  put(out, "wqmax", vnum(wmax));
  put(out, "h", vnum(h));
  put(out, "c", vnum(cc));
  return true;
}

bool erlcost(Ctx &c, Val &out) {
  double lam, mu, cs, cw;
  CK(one(c, "lam", 0, true, lam, -HUGE_VAL, true));
  CK(one(c, "mu", 0, true, mu, -HUGE_VAL, true));
  CK(one(c, "cs", 0, true, cs, 0));
  CK(one(c, "cw", 0, true, cw, 0));
  int on = 0;
  CK(ckarg(c, "on", {"l", "lq"}, on));
  const double r = lam / mu, c0 = std::floor(r) + 1;
  double cmax = c0 + 20;
  if (c.has("cmax")) CK(one(c, "cmax", 0, true, cmax, c0, false, true));
  std::vector<double> cc, l, lq, cost;
  for (double k = c0; k <= cmax; ++k) {
    const double q = erc(r, k) * (r / k) / (1 - r / k);
    cc.push_back(k);
    lq.push_back(q);
    l.push_back(q + r);
    cost.push_back(k * cs + cw * (on == 0 ? q + r : q));
  }
  std::size_t i = 0;
  for (std::size_t j = 1; j < cost.size(); ++j) {
    if (cost[j] < cost[i]) i = j;
  }
  if (i + 1 == cost.size() && cost.size() > 1) {
    char b[160];
    std::snprintf(b, sizeof b, "erlcost: the least cost is at `cmax` = %.15g: try a larger `cmax`", cmax);
    c.warn.push_back(b);
  }
  Frame fr;
  fr.num("c", cc);
  fr.num("l", l);
  fr.num("lq", lq);
  fr.num("cost", cost);
  out = vobj();
  put(out, "tab", fr.o);
  put(out, "cstar", vnum(cc[i]));
  put(out, "cost", vnum(cost[i]));
  put(out, "lam", vnum(lam));
  put(out, "mu", vnum(mu));
  put(out, "cs", vnum(cs));
  put(out, "cw", vnum(cw));
  put(out, "on", vstr(on == 0 ? "l" : "lq"));
  return true;
}

bool qmle(Ctx &c, Val &out) {
  double na, nc, t, tb, lv;
  CK(one(c, "na", 0, true, na, 1, false, true));
  CK(one(c, "nc", 0, true, nc, 1, false, true));
  CK(one(c, "t", 0, true, t, -HUGE_VAL, true));
  CK(one(c, "tb", 0, true, tb, -HUGE_VAL, true));
  {
    Nv d;
    CK(cknumd(c, "level", 0.95, d, -HUGE_VAL, 1, true));
    lv = d[0];
  }
  if (lv >= 1) return ckstop(c, "`level` must be below 1");
  if (tb > t) return ckstop(c, "`tb` must not exceed `t`");
  const double a = 1 - lv, lam = na / t, mu = nc / tb, rho = lam / mu;
  const double l0 = clab_qchisq(a / 2, 2 * na, 1) / (2 * t), l1 = clab_qchisq(1 - a / 2, 2 * na, 1) / (2 * t);
  const double m0 = clab_qchisq(a / 2, 2 * nc, 1) / (2 * tb), m1 = clab_qchisq(1 - a / 2, 2 * nc, 1) / (2 * tb);
  const double r0 = nc * rho / (na * clab_qf(1 - a / 2, 2 * nc, 2 * na, 1));
  const double r1 = nc * rho / (na * clab_qf(a / 2, 2 * nc, 2 * na, 1));
  Frame fr;
  fr.str("par", {"lam", "mu", "rho"});
  fr.num("est", std::vector<double>{lam, mu, rho});
  fr.num("lo", std::vector<double>{l0, m0, r0});
  fr.num("hi", std::vector<double>{l1, m1, r1});
  out = vobj();
  put(out, "tab", fr.o);
  put(out, "na", vnum(na));
  put(out, "nc", vnum(nc));
  put(out, "t", vnum(t));
  put(out, "tb", vnum(tb));
  put(out, "level", vnum(lv));
  return true;
}

bool crstn(Ctx &c, Val &out) {
  Nv y;
  double a, b, h;
  CK(vec(c, "y", y, 0));
  {
    Nv d;
    CK(cknumd(c, "a", 0.1, d, -HUGE_VAL, 1, true));
    a = d[0];
  }
  {
    Nv d;
    CK(cknumd(c, "b", a, d, -HUGE_VAL, 1, true));
    b = d[0];
  }
  int type = 0;
  CK(ckarg(c, "type", {"croston", "sba", "tsb"}, type));
  CK(one(c, "h", 1, false, h, 1, false, true));
  const std::size_t n = y.n();
  std::size_t k = 0;
  while (k < n && !(y[k] > 0)) ++k;
  if (k == n) return ckstop(c, "`y` must have at least one count above 0");
  double z = y[k], p = static_cast<double>(k + 1), d = 1 / p, q = 0;
  auto fq = [&]() { return type == 2 ? d * z : (type == 1 ? 1 - a / 2 : 1.0) * z / p; };
  std::vector<double> fit(n, NAN);
  long double se = 0;
  std::size_t ne = 0;
  for (std::size_t t = k + 1; t < n; ++t) {
    fit[t] = fq();
    se += (y[t] - fit[t]) * (y[t] - fit[t]);
    ++ne;
    q += 1;
    if (type == 2) d = d + b * ((y[t] > 0 ? 1.0 : 0.0) - d);
    if (y[t] > 0) {
      z = z + a * (y[t] - z);
      if (type != 2) p = p + a * (q - p);
      q = 0;
    }
  }
  static const char *tn[] = {"croston", "sba", "tsb"};
  out = vobj();
  put(out, "fc", vnums(std::vector<double>(static_cast<std::size_t>(h), fq())));
  put(out, "fit", vnums(fit));
  put(out, "z", vnum(z));
  put(out, "p", type != 2 ? vnum(p) : Val());
  put(out, "d", type == 2 ? vnum(d) : Val());
  put(out, "mse", numna(ne ? static_cast<double>(se / ne) : NAN));
  put(out, "type", vstr(tn[type]));
  put(out, "a", vnum(a));
  put(out, "b", vnum(b));
  return true;
}

// median() of R.
inline double rmed(std::vector<double> x) {
  std::sort(x.begin(), x.end());
  const std::size_t n = x.size(), h = n / 2;
  if (n % 2 == 1) return x[h];
  return static_cast<double>((static_cast<long double>(x[h - 1]) + x[h]) / 2);
}

bool pelt(Ctx &c, Val &out) {
  Nv y;
  CK(vec(c, "y", y, -HUGE_VAL));
  const std::size_t n = y.n();
  if (n < 2) return ckstop(c, "`y` must have at least two values");
  double pen = 2 * std::log(static_cast<double>(n)), s2, ms;
  if (c.has("pen")) CK(one(c, "pen", 0, true, pen, 0));
  long double sm = 0;
  for (double e : y.v) sm += e;
  const double mean = static_cast<double>(sm / n);
  if (c.has("s2")) {
    CK(one(c, "s2", 0, true, s2, -HUGE_VAL, true));
  } else {
    std::vector<double> d(n - 1), ad(n - 1);
    for (std::size_t i = 0; i + 1 < n; ++i) d[i] = y[i + 1] - y[i];
    const double md = rmed(d);
    for (std::size_t i = 0; i + 1 < n; ++i) ad[i] = std::fabs(d[i] - md);
    s2 = std::pow(1.4826 * rmed(ad) / std::sqrt(2.0), 2);
    if (!(s2 > 0)) {
      long double v = 0;
      for (double e : y.v) v += (e - mean) * (e - mean);
      s2 = static_cast<double>(v / (n - 1));
    }
    if (!(s2 > 0)) s2 = 1;
  }
  {
    Nv d;
    CK(cknumd(c, "minseg", 1, d, 1, static_cast<double>(n), false, true));
    ms = d[0];
  }
  std::vector<double> s1(n + 1, 0.0), sq(n + 1, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    const double v = y[i] - mean;
    s1[i + 1] = s1[i] + v;
    sq[i + 1] = sq[i] + v * v;
  }
  auto cst = [&](std::size_t s, std::size_t t) {
    const double a = s1[t] - s1[s];
    return (sq[t] - sq[s] - a * a / static_cast<double>(t - s)) / s2;
  };
  std::vector<double> f(n + 1, HUGE_VAL);
  std::vector<std::size_t> last(n + 1, 0), r{0};
  f[0] = -pen;
  for (std::size_t t = 1; t <= n; ++t) {
    bool any = false;
    for (std::size_t s : r) {
      if (static_cast<double>(t - s) < ms) continue;
      const double v = f[s] + cst(s, t) + pen;
      if (!any || v < f[t]) {
        f[t] = v;
        last[t] = s;
        any = true;
      }
    }
    if (!any) continue;
    std::vector<std::size_t> k;
    for (std::size_t s : r) {
      if (static_cast<double>(t - s) < ms || f[s] + cst(s, t) <= f[t]) k.push_back(s);
    }
    if (static_cast<double>(t) <= static_cast<double>(n) - ms) k.push_back(t);
    r.swap(k);
  }
  if (!std::isfinite(f[n])) return ckstop(c, "no segmentation with `minseg`");
  std::vector<double> cp;
  for (std::size_t t = n; t > 0;) {
    const std::size_t s = last[t];
    if (s > 0) cp.insert(cp.begin(), static_cast<double>(s));
    t = s;
  }
  std::vector<double> st{1}, en, nn, mn;
  for (double e : cp) st.push_back(e + 1);
  for (double e : cp) en.push_back(e);
  en.push_back(static_cast<double>(n));
  for (std::size_t i = 0; i < st.size(); ++i) {
    long double s = 0;
    for (std::size_t j = static_cast<std::size_t>(st[i]) - 1; j < static_cast<std::size_t>(en[i]); ++j) s += y[j];
    nn.push_back(en[i] - st[i] + 1);
    mn.push_back(static_cast<double>(s / nn.back()));
  }
  Frame fr;
  fr.num("start", st);
  fr.num("end", en);
  fr.num("n", nn);
  fr.num("mean", mn);
  out = vobj();
  put(out, "cpts", vnums(cp));
  put(out, "seg", fr.o);
  put(out, "cost", vnum(f[n]));
  put(out, "pen", vnum(pen));
  put(out, "s2", vnum(s2));
  put(out, "minseg", vnum(ms));
  put(out, "y", vnums(y.v));
  return true;
}

bool prepri(Ctx &c, Val &out) {
  Nv lv, mv, sv;
  CK(vec(c, "lam", lv, 0));
  const std::size_t r = lv.n();
  long double sl = 0;
  for (double e : lv.v) sl += e;
  if (sl <= 0) return ckstop(c, "`lam` must not be all 0");
  CK(vec(c, "mu", mv, -HUGE_VAL, true));
  if (c.has("cs2")) {
    CK(vec(c, "cs2", sv, 0));
  } else {
    sv.v.assign(1, 1.0);
  }
  std::vector<double> cl(r), mu(r), cs(r), rho(r), sig(r), l(r), w(r), wq(r);
  double s = 0;
  for (std::size_t i = 0; i < r; ++i) {
    cl[i] = static_cast<double>(i + 1);
    mu[i] = mv[i % mv.n()];
    cs[i] = sv[i % sv.n()];
    rho[i] = lv[i] / mu[i];
    s += rho[i];
    sig[i] = s;
  }
  if (sig[r - 1] >= 1) return ckstop(c, "the total load `sum(lam / mu)` = %.15g is not below 1", sig[r - 1]);
  double ce = 0;
  long double lt = 0;
  for (std::size_t i = 0; i < r; ++i) {
    const double s0 = i ? sig[i - 1] : 0;
    ce += lv[i] * ((1 + cs[i]) / (mu[i] * mu[i]));
    l[i] = rho[i] / (1 - s0) + lv[i] * ce / (2 * (1 - s0) * (1 - sig[i]));
    w[i] = lv[i] > 0 ? l[i] / lv[i] : NAN;
    wq[i] = w[i] - 1 / mu[i];
    lt += l[i];
  }
  Frame fr;
  fr.num("cls", cl);
  fr.num("lam", lv.v);
  fr.num("mu", mu);
  fr.num("cs2", cs);
  fr.num("rho", rho);
  fr.num("sig", sig);
  fr.num("l", l);
  fr.num("w", w);
  fr.num("wq", wq);
  out = vobj();
  put(out, "tab", fr.o);
  put(out, "l", vnum(static_cast<double>(lt)));
  put(out, "w", vnum(static_cast<double>(lt / sl)));
  return true;
}

bool jackcl(Ctx &c, Val &out) {
  int nr = 0, nc = 0;
  std::vector<double> rt;
  if (!c.has("rt") || !nmat(c, c["rt"], "rt", nr, nc, rt) || nr != nc || nr < 1) {
    return ckstop(c, "`rt` must be a square matrix");
  }
  const std::size_t k = static_cast<std::size_t>(nr);
  for (double e : rt) {
    if (e < 0 || e > 1) return ckstop(c, "`rt` must be between 0 and 1");
  }
  for (std::size_t i = 0; i < k; ++i) {
    long double s = 0;
    for (std::size_t j = 0; j < k; ++j) s += rt[i + j * k];
    if (std::fabs(static_cast<double>(s) - 1) > 1e-9) {
      return ckstop(c, "the rows of `rt` must sum to 1 (a closed network)");
    }
  }
  Nv mv, cv;
  CK(vec(c, "mu", mv, -HUGE_VAL, true));
  if (c.has("c")) {
    CK(vec(c, "c", cv, 1, false, true));
  } else {
    cv.v.assign(1, 1.0);
  }
  double nd;
  CK(one(c, "n", 0, true, nd, 1, false, true));
  const std::size_t n = static_cast<std::size_t>(nd);
  // t(I - rt) with its first row replaced by e1, column-major
  std::vector<double> a(k * k), b(k, 0.0), v;
  for (std::size_t i = 0; i < k; ++i) {
    for (std::size_t j = 0; j < k; ++j) a[j + i * k] = (i == j ? 1.0 : 0.0) - rt[i + j * k];
  }
  for (std::size_t j = 0; j < k; ++j) a[0 + j * k] = j == 0 ? 1.0 : 0.0;
  b[0] = 1;
  bool ok = gsolve(a, b, k, v);
  for (std::size_t i = 0; ok && i < k; ++i) ok = v[i] > 1e-12;
  if (!ok) return ckstop(c, "`rt` must let every node reach every other");
  std::vector<double> mu(k), cc(k), lr(k);
  double mx = -HUGE_VAL;
  for (std::size_t i = 0; i < k; ++i) {
    mu[i] = mv[i % mv.n()];
    cc[i] = cv[i % cv.n()];
    lr[i] = std::log(v[i] / mu[i]);
    mx = std::max(mx, lr[i]);
  }
  std::vector<std::vector<double>> f(k, std::vector<double>(n + 1));
  for (std::size_t i = 0; i < k; ++i) {
    std::vector<double> lf(n + 1);
    double m = -HUGE_VAL;
    for (std::size_t j = 0; j <= n; ++j) {
      const double dj = static_cast<double>(j);
      const double la = dj < cc[i] ? std::lgamma(dj + 1) : (dj - cc[i]) * std::log(cc[i]) + std::lgamma(cc[i] + 1);
      lf[j] = dj * (lr[i] - mx) - la;
      m = std::max(m, lf[j]);
    }
    for (std::size_t j = 0; j <= n; ++j) f[i][j] = std::exp(lf[j] - m);
  }
  std::vector<double> marg(k * (n + 1)), x(k), l(k), w(k), ut(k), nd2(k);
  for (std::size_t i = 0; i < k; ++i) {
    std::vector<double> g(n + 1, 0.0);
    g[0] = 1;
    for (std::size_t m = 0; m < k; ++m) {
      if (m == i) continue;
      std::vector<double> h(n + 1, 0.0);
      for (std::size_t t = 0; t <= n; ++t) {
        long double s = 0;
        for (std::size_t j = 0; j <= t; ++j) s += g[j] * f[m][t - j];
        h[t] = static_cast<double>(s);
      }
      g.swap(h);
    }
    long double tot = 0;
    std::vector<double> p(n + 1);
    for (std::size_t j = 0; j <= n; ++j) {
      p[j] = f[i][j] * g[n - j];
      tot += p[j];
    }
    long double sx = 0, sl = 0;
    for (std::size_t j = 0; j <= n; ++j) {
      p[j] = static_cast<double>(p[j] / tot);
      marg[i + j * k] = p[j];
      sx += std::min(static_cast<double>(j), cc[i]) * p[j];
      sl += static_cast<double>(j) * p[j];
    }
    x[i] = mu[i] * static_cast<double>(sx);
    l[i] = static_cast<double>(sl);
    w[i] = l[i] / x[i];
    ut[i] = x[i] / (mu[i] * cc[i]);
    nd2[i] = static_cast<double>(i + 1);
  }
  Frame fr;
  fr.num("node", nd2);
  fr.num("v", v);
  fr.num("c", cc);
  fr.num("mu", mu);
  fr.num("x", x);
  fr.num("l", l);
  fr.num("w", w);
  fr.num("util", ut);
  out = vobj();
  put(out, "tab", fr.o);
  put(out, "marg", vmat(marg, static_cast<int>(k), static_cast<int>(n + 1)));
  put(out, "n", vnum(nd));
  put(out, "rt", vmat(rt, static_cast<int>(k), static_cast<int>(k)));
  return true;
}

// The transient core of erltr(): period means of P(N >= s) and Lq on the
// last of `days` repeats, the path of that day, the largest P(N = nmax).
inline void trcore(const std::vector<double> &lam, double mu, const std::vector<double> &c, double plen,
                   std::size_t days, std::size_t nmax, std::vector<double> &pd, std::vector<double> &lq,
                   double &big, std::vector<double> &pt, std::vector<double> &pp, std::vector<double> &pl) {
  const std::size_t np = lam.size(), N = nmax + 1;
  const double ml = *std::max_element(lam.begin(), lam.end()), mc = *std::max_element(c.begin(), c.end());
  const std::size_t m = static_cast<std::size_t>(std::max(1.0, std::ceil(4 * plen * (ml + mc * mu))));
  const double h = plen / static_cast<double>(m);
  std::vector<double> p(N, 0.0), lp(N, 0.0);
  if (lam[0] > 0) {
    for (std::size_t n = 1; n < N; ++n) {
      lp[n] = lp[n - 1] + (std::log(lam[0]) - std::log(std::min(static_cast<double>(n), c[0]) * mu));
    }
    const double mx = *std::max_element(lp.begin(), lp.end());
    long double s = 0;
    for (std::size_t n = 0; n < N; ++n) s += p[n] = std::exp(lp[n] - mx);
    for (double &e : p) e = static_cast<double>(e / s);
  } else {
    p[0] = 1;
  }
  pd.assign(np, 0.0);
  lq.assign(np, 0.0);
  big = 0;
  pt.clear();
  pp.clear();
  pl.clear();
  std::vector<double> dr(N), k1(N), k2(N), k3(N), k4(N), q(N);
  for (std::size_t d = 1; d <= days; ++d) {
    for (std::size_t j = 0; j < np; ++j) {
      for (std::size_t n = 0; n < N; ++n) dr[n] = std::min(static_cast<double>(n), c[j]) * mu;
      const double br = lam[j];
      auto rhs = [&](const std::vector<double> &x, std::vector<double> &o) {
        for (std::size_t n = 0; n < N; ++n) {
          const double b = n < nmax ? br : 0;
          double v = -(b + dr[n]) * x[n];
          if (n > 0) v += br * x[n - 1];
          if (n + 1 < N) v += dr[n + 1] * x[n + 1];
          o[n] = v;
        }
      };
      auto fw = [&](const std::vector<double> &x, double &a, double &b) {
        long double s = 0, t = 0;
        for (std::size_t n = 0; n < N; ++n) {
          if (static_cast<double>(n) >= c[j]) s += x[n];
          t += std::max(static_cast<double>(n) - c[j], 0.0) * x[n];
        }
        a = static_cast<double>(s);
        b = static_cast<double>(t);
      };
      double a, b;
      fw(p, a, b);
      double aa = a / 2, ab = b / 2;
      for (std::size_t s = 1; s <= m; ++s) {
        rhs(p, k1);
        for (std::size_t n = 0; n < N; ++n) q[n] = p[n] + h / 2 * k1[n];
        rhs(q, k2);
        for (std::size_t n = 0; n < N; ++n) q[n] = p[n] + h / 2 * k2[n];
        rhs(q, k3);
        for (std::size_t n = 0; n < N; ++n) q[n] = p[n] + h * k3[n];
        rhs(q, k4);
        for (std::size_t n = 0; n < N; ++n) {
          p[n] = std::max(p[n] + h / 6 * (k1[n] + 2 * k2[n] + 2 * k3[n] + k4[n]), 0.0);
        }
        big = std::max(big, p[nmax]);
        fw(p, a, b);
        aa += s < m ? a : a / 2;
        ab += s < m ? b : b / 2;
        if (d == days) {
          pt.push_back(static_cast<double>(j * m + s) * h);
          pp.push_back(a);
          pl.push_back(b);
        }
      }
      pd[j] = aa / static_cast<double>(m);
      lq[j] = ab / static_cast<double>(m);
    }
  }
}

// The result of erltr() (.erltrout).
inline void trout(Ctx &c, const std::vector<double> &lam, double mu, const std::vector<double> &cc,
                  const std::vector<double> &pd, const std::vector<double> &lq, bool hast, double tgt, double big,
                  const std::vector<double> &pt, const std::vector<double> &pp, const std::vector<double> &pl,
                  Val &out) {
  if (big > 1e-8) {
    char b[160];
    std::snprintf(b, sizeof b, "erltr: the truncation `nmax` holds probability %.3g: give a larger `nmax`", big);
    c.warn.push_back(b);
  }
  const std::size_t np = lam.size();
  std::vector<double> per(np), pst(np);
  std::vector<int> ok(np);
  long double sl = 0, sw = 0;
  double pmx = -HUGE_VAL, nok = 0;
  for (std::size_t j = 0; j < np; ++j) {
    per[j] = static_cast<double>(j + 1);
    const double r = lam[j] / mu;
    pst[j] = r < cc[j] ? erc(r, cc[j]) : 1;
    ok[j] = hast ? (pd[j] <= tgt ? 1 : 0) : INT_MIN;
    nok += hast && pd[j] <= tgt;
    sl += lam[j];
    sw += lam[j] * pd[j];
    pmx = std::max(pmx, pd[j]);
  }
  Frame fr, ph;
  fr.num("per", per);
  fr.num("lam", lam);
  fr.num("c", cc);
  fr.num("pd", pd);
  fr.num("lq", lq);
  fr.num("pst", pst);
  fr.lgl("ok", ok.data(), np);
  ph.num("t", pt);
  ph.num("pd", pp);
  ph.num("lq", pl);
  out = vobj();
  put(out, "tab", fr.o);
  put(out, "rel", hast ? vnum(nok / static_cast<double>(np)) : Val());
  put(out, "pdmax", vnum(pmx));
  put(out, "pdavg", vnum(sl > 0 ? static_cast<double>(sw / sl) : 0));
  put(out, "path", ph.o);
  put(out, "tgt", hast ? vnum(tgt) : Val());
}

bool erltr(Ctx &c, Val &out) {
  Nv lv, cv;
  double mu, plen, tgt = NAN, days, nmax;
  CK(vec(c, "lam", lv, 0));
  CK(one(c, "mu", 0, true, mu, -HUGE_VAL, true));
  const std::size_t np = lv.n();
  CK(vec(c, "c", cv, 1, false, true));
  CK(one(c, "plen", 1, false, plen, -HUGE_VAL, true));
  const bool hast = c.has("tgt");
  if (hast) {
    Nv d;
    CK(cknum(c, c["tgt"], "tgt", d, true, -HUGE_VAL, 1, true));
    tgt = d[0];
  }
  CK(one(c, "days", 2, false, days, 1, false, true));
  std::vector<double> cc(np);
  for (std::size_t j = 0; j < np; ++j) cc[j] = cv[j % cv.n()];
  const double ml = *std::max_element(lv.v.begin(), lv.v.end()), mc = *std::max_element(cc.begin(), cc.end());
  if (c.has("nmax")) {
    CK(one(c, "nmax", 0, true, nmax, mc, false, true));
  } else {
    nmax = mc + std::ceil(10 * std::sqrt(ml / mu)) + 60;
  }
  std::vector<double> pd, lq, pt, pp, pl;
  double big;
  trcore(lv.v, mu, cc, plen, static_cast<std::size_t>(days), static_cast<std::size_t>(nmax), pd, lq, big, pt, pp, pl);
  trout(c, lv.v, mu, cc, pd, lq, hast, tgt, big, pt, pp, pl, out);
  return true;
}

bool erlmap(Ctx &c, Val &out) {
  Nv rv, mv;
  double lbar, tgt, np, plen, days;
  CK(one(c, "lbar", 0, true, lbar, -HUGE_VAL, true));
  CK(cknum(c, c["ra"], "ra", rv, false, 0, 1));
  CK(vec(c, "mu", mv, -HUGE_VAL, true));
  {
    Nv d;
    CK(cknum(c, c["tgt"], "tgt", d, true, -HUGE_VAL, 1, true));
    tgt = d[0];
  }
  if (tgt >= 1) return ckstop(c, "`tgt` must be below 1");
  CK(one(c, "np", 24, false, np, 2, false, true));
  CK(one(c, "plen", 1, false, plen, -HUGE_VAL, true));
  CK(one(c, "days", 2, false, days, 1, false, true));
  const std::size_t J = static_cast<std::size_t>(np);
  std::vector<double> sh(J);
  const double pi = 3.14159265358979323846;
  for (std::size_t j = 0; j < J; ++j) {
    const double dj = static_cast<double>(j + 1);
    sh[j] = np / (2 * pi) * (std::cos(2 * pi * (dj - 1) / np) - std::cos(2 * pi * dj / np));
  }
  std::vector<double> gra, gmu, rel, pmx, pav, need;
  for (double mu : mv.v) {
    for (double ra : rv.v) {
      std::vector<double> lam(J), s(J);
      long double ns = 0;
      for (std::size_t j = 0; j < J; ++j) {
        lam[j] = lbar * (1 + ra * sh[j]);
        const double r = lam[j] / mu;
        double k = std::max(1.0, std::floor(r) + 1);
        while (erc(r, k) > tgt) k += 1;
        s[j] = k;
        ns += k;
      }
      const double ml = *std::max_element(lam.begin(), lam.end()), mc = *std::max_element(s.begin(), s.end());
      const std::size_t nmax = static_cast<std::size_t>(mc + std::ceil(10 * std::sqrt(ml / mu)) + 60);
      std::vector<double> pd, lq, pt, pp, pl;
      double big;
      trcore(lam, mu, s, plen, static_cast<std::size_t>(days), nmax, pd, lq, big, pt, pp, pl);
      Val e;
      trout(c, lam, mu, s, pd, lq, true, tgt, big, pt, pp, pl, e);
      double nok = 0, mx = -HUGE_VAL;
      long double sl = 0, sw = 0;
      for (std::size_t j = 0; j < J; ++j) {
        nok += pd[j] <= tgt;
        mx = std::max(mx, pd[j]);
        sl += lam[j];
        sw += lam[j] * pd[j];
      }
      gra.push_back(ra);
      gmu.push_back(mu);
      rel.push_back(nok / np);
      pmx.push_back(mx);
      pav.push_back(sl > 0 ? static_cast<double>(sw / sl) : 0);
      need.push_back(static_cast<double>(ns));
    }
  }
  Frame fr;
  fr.num("ra", gra);
  fr.num("mu", gmu);
  fr.num("rel", rel);
  fr.num("pdmax", pmx);
  fr.num("pdavg", pav);
  fr.num("need", need);
  out = vobj();
  put(out, "tab", fr.o);
  put(out, "tgt", vnum(tgt));
  put(out, "lbar", vnum(lbar));
  return true;
}

// The best split over all segments (.edbest): {tau, Q}, tau NaN if none.
inline void edbest(const std::vector<double> &d, std::size_t T, const std::vector<std::size_t> &pm,
                   const std::vector<std::size_t> &sg, std::size_t ms, double &bt, double &bq) {
  // cs(i, j) = sum over rows r < i of d[pm r, pm j] (0-based rows, i = 0..T)
  std::vector<double> cs((T + 1) * T, 0.0);
  for (std::size_t j = 0; j < T; ++j) {
    double s = 0;
    for (std::size_t i = 0; i < T; ++i) {
      s += d[pm[i] + pm[j] * T];
      cs[(i + 1) + j * (T + 1)] = s;
    }
  }
  auto C = [&](std::size_t i, std::size_t j) { return cs[i + (j - 1) * (T + 1)]; };  // 1-based column j
  bt = NAN;
  bq = -HUGE_VAL;
  for (std::size_t g = 0; g + 1 < sg.size(); g += 2) {
    const std::size_t a = sg[g], b = sg[g + 1];
    if (b - a + 1 < 2 * ms) continue;
    double wx = 0;
    for (std::size_t tau = a; tau <= b - ms; ++tau) {
      if (tau > a) wx += C(tau - 1, tau) - C(a - 1, tau);
      const double n = static_cast<double>(tau - a + 1);
      if (n < static_cast<double>(ms)) continue;
      double bxy = 0, wy = 0;
      for (std::size_t kp = tau + 1; kp <= b; ++kp) {
        bxy += C(tau, kp) - C(a - 1, kp);
        wy += C(kp - 1, kp) - C(tau, kp);
        const double m = static_cast<double>(kp - tau);
        if (m < static_cast<double>(ms)) continue;
        const double q = n * m / (n + m) * (2 * bxy / (n * m) - wx / (n * (n - 1) / 2) - wy / (m * (m - 1) / 2));
        if (q > bq) {
          bq = q;
          bt = static_cast<double>(tau);
        }
      }
    }
  }
}

bool ediv(Ctx &c, Val &out) {
  const Val &o = c["x"];
  std::vector<double> z;
  int nr = 0, nc = 1;
  const bool ism = o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR;
  if (ism) {
    if (!nmat(c, o, "x", nr, nc, z)) return false;
  } else {
    Nv v;
    CK(vec(c, "x", v, -HUGE_VAL));
    z = v.v;
    nr = static_cast<int>(z.size());
  }
  const std::size_t T = static_cast<std::size_t>(nr), P = static_cast<std::size_t>(nc);
  double sig, nperm, ms, alpha;
  CK(one(c, "sig", 0.05, false, sig, -HUGE_VAL, true));
  if (sig > 1) return ckstop(c, "`sig` must be at most 1");
  CK(one(c, "nperm", 199, false, nperm, 1, false, true));
  CK(one(c, "minseg", 30, false, ms, 2, false, true));
  CK(one(c, "alpha", 1, false, alpha, -HUGE_VAL, true));
  if (alpha > 2) return ckstop(c, "`alpha` must be at most 2");
  if (static_cast<double>(T) < 2 * ms) {
    return ckstop(c, "`x` must have at least 2 * `minseg` = %d rows", static_cast<int>(2 * ms));
  }
  unsigned int seed;
  CK(ax::xseed(c, seed));
  std::vector<double> d(T * T, 0.0);
  for (std::size_t i = 0; i < T; ++i) {
    for (std::size_t j = 0; j < T; ++j) {
      double s = 0;
      for (std::size_t k = 0; k < P; ++k) {
        const double e = z[i + k * T] - z[j + k * T];
        s += e * e;
      }
      d[i + j * T] = std::pow(std::sqrt(s), alpha);
    }
  }
  std::vector<std::size_t> sg{1, T}, id(T);
  for (std::size_t i = 0; i < T; ++i) id[i] = i;
  std::vector<double> fc, fq, fp;
  const std::size_t R = static_cast<std::size_t>(nperm), M = static_cast<std::size_t>(ms);
  for (std::size_t tst = 0;; ++tst) {
    double bt, bq;
    edbest(d, T, id, sg, M, bt, bq);
    if (std::isnan(bt)) {
      fc.push_back(NAN);
      fq.push_back(NAN);
      fp.push_back(NAN);
      break;
    }
    const double sd = std::fmod(static_cast<double>(seed) + static_cast<double>(tst), 2147483647.0);
    std::vector<double> u(R * T);
    clab_unif(sd, sat<int>(R * T), u.data());
    double ge = 0;
    for (std::size_t r = 0; r < R; ++r) {
      std::vector<std::size_t> pm(T);
      for (std::size_t g = 0; g + 1 < sg.size(); g += 2) {
        std::vector<std::size_t> ix;
        for (std::size_t i = sg[g] - 1; i < sg[g + 1]; ++i) ix.push_back(i);
        std::vector<std::size_t> o2 = ix;
        std::stable_sort(o2.begin(), o2.end(), [&](std::size_t x, std::size_t y) { return u[r * T + x] < u[r * T + y]; });
        for (std::size_t q = 0; q < ix.size(); ++q) pm[ix[q]] = o2[q];
      }
      double pt, pq;
      edbest(d, T, pm, sg, M, pt, pq);
      ge += pq >= bq;
    }
    const double p = (1 + ge) / (nperm + 1);
    fc.push_back(bt);
    fq.push_back(bq);
    fp.push_back(p);
    if (p > sig) break;
    const std::size_t t0 = static_cast<std::size_t>(bt);
    sg.push_back(t0);
    sg.push_back(t0 + 1);
    std::sort(sg.begin(), sg.end());
  }
  std::vector<double> cp;
  for (std::size_t i = 0; i < fc.size(); ++i) {
    if (!std::isnan(fp[i]) && fp[i] <= sig) cp.push_back(fc[i]);
  }
  std::sort(cp.begin(), cp.end());
  std::vector<double> st{1}, en, nn;
  for (double e : cp) st.push_back(e + 1);
  en = cp;
  en.push_back(static_cast<double>(T));
  for (std::size_t i = 0; i < st.size(); ++i) nn.push_back(en[i] - st[i] + 1);
  Frame fs, ff;
  fs.num("start", st);
  fs.num("end", en);
  fs.num("n", nn);
  ff.num("cpt", fc);
  ff.num("q", fq);
  ff.num("p", fp);
  out = vobj();
  put(out, "cpts", vnums(cp));
  put(out, "seg", fs.o);
  put(out, "found", ff.o);
  put(out, "x", ism ? vmat(z, nr, nc) : vnums(z));
  put(out, "seed", vnum(seed));
  put(out, "sig", vnum(sig));
  put(out, "nperm", vnum(nperm));
  put(out, "minseg", vnum(ms));
  put(out, "alpha", vnum(alpha));
  return true;
}

// ------------------------------------------------------------- etsfit

inline double lmean(const std::vector<double> &x) {
  long double s = 0;
  for (double e : x) s += e;
  return static_cast<double>(s / static_cast<long double>(x.size()));
}

// Nelder-Mead of hwfc's .nmin(): unit steps from z0, deterministic.
template <class F> inline std::vector<double> nmin(F f, std::vector<double> z0, bool &conv, double tol = 1e-10,
                                                    std::size_t maxf = 2000) {
  const std::size_t k = z0.size();
  std::vector<std::vector<double>> sx(k + 1, z0);
  for (std::size_t i = 0; i < k; ++i) sx[i + 1][i] += 1;
  std::vector<double> fv(k + 1);
  for (std::size_t i = 0; i <= k; ++i) fv[i] = f(sx[i]);
  std::size_t ne = k + 1;
  for (;;) {
    std::vector<std::size_t> o(k + 1);
    for (std::size_t i = 0; i <= k; ++i) o[i] = i;
    std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return fv[a] < fv[b]; });
    std::vector<std::vector<double>> s2(k + 1);
    std::vector<double> f2(k + 1);
    for (std::size_t i = 0; i <= k; ++i) {
      s2[i] = sx[o[i]];
      f2[i] = fv[o[i]];
    }
    sx.swap(s2);
    fv.swap(f2);
    if (std::fabs(fv[k] - fv[0]) <= tol * (std::fabs(fv[0]) + tol)) {
      conv = true;
      return sx[0];
    }
    if (ne >= maxf) {
      conv = false;
      return sx[0];
    }
    std::vector<double> cen(k, 0.0), xr(k), xe(k), xc(k);
    for (std::size_t j = 0; j < k; ++j) {
      long double s = 0;
      for (std::size_t i = 0; i < k; ++i) s += sx[i][j];
      cen[j] = static_cast<double>(s / k);
    }
    for (std::size_t j = 0; j < k; ++j) xr[j] = cen[j] + (cen[j] - sx[k][j]);
    const double fr = f(xr);
    ++ne;
    if (fr < fv[0]) {
      for (std::size_t j = 0; j < k; ++j) xe[j] = cen[j] + 2 * (cen[j] - sx[k][j]);
      const double fe = f(xe);
      ++ne;
      if (fe < fr) {
        sx[k] = xe;
        fv[k] = fe;
      } else {
        sx[k] = xr;
        fv[k] = fr;
      }
    } else if (fr < fv[k - 1]) {
      sx[k] = xr;
      fv[k] = fr;
    } else {
      for (std::size_t j = 0; j < k; ++j) {
        xc[j] = fr < fv[k] ? cen[j] + 0.5 * (xr[j] - cen[j]) : cen[j] + 0.5 * (sx[k][j] - cen[j]);
      }
      const double fc = f(xc);
      ++ne;
      if (fc < std::min(fr, fv[k])) {
        sx[k] = xc;
        fv[k] = fc;
      } else {
        for (std::size_t i = 1; i <= k; ++i) {
          for (std::size_t j = 0; j < k; ++j) sx[i][j] = sx[0][j] + 0.5 * (sx[i][j] - sx[0][j]);
          fv[i] = f(sx[i]);
        }
        ne += k;
      }
    }
  }
}

// hwfc's .hwstart(): level, trend and seasonal starts from the first two
// seasons (centred moving average, mean seasonal deviations).
inline void hwstart(const std::vector<double> &y, std::size_t f, bool mult, double &l, double &b,
                    std::vector<double> &fig) {
  const std::vector<double> x(y.begin(), y.begin() + static_cast<std::ptrdiff_t>(2 * f));
  std::vector<double> w;
  if (f % 2 == 0) {
    w.push_back(0.5 / static_cast<double>(f));
    for (std::size_t i = 1; i < f; ++i) w.push_back(1.0 / static_cast<double>(f));
    w.push_back(0.5 / static_cast<double>(f));
  } else {
    w.assign(f, 1.0 / static_cast<double>(f));
  }
  const std::ptrdiff_t nf = static_cast<std::ptrdiff_t>(w.size()), o = nf / 2, L = static_cast<std::ptrdiff_t>(x.size());
  std::vector<double> tr(x.size(), NAN), se(x.size(), NAN);
  for (std::ptrdiff_t i = 0; i < L; ++i) {
    bool ok = true;
    long double s = 0;
    for (std::ptrdiff_t q = 0; q < nf; ++q) {
      const std::ptrdiff_t j = i + o - q;
      if (j < 0 || j >= L) {
        ok = false;
        break;
      }
      s += w[static_cast<std::size_t>(q)] * x[static_cast<std::size_t>(j)];
    }
    if (ok) tr[static_cast<std::size_t>(i)] = static_cast<double>(s);
  }
  for (std::size_t i = 0; i < x.size(); ++i) se[i] = mult ? x[i] / tr[i] : x[i] - tr[i];
  fig.assign(f, 0.0);
  for (std::size_t i = 0; i < f; ++i) {
    std::vector<double> v;
    if (!std::isnan(se[i])) v.push_back(se[i]);
    if (!std::isnan(se[i + f])) v.push_back(se[i + f]);
    fig[i] = v.empty() ? NAN : lmean(v);
  }
  const double mf = lmean(fig);
  for (double &e : fig) e = mult ? e / mf : e - mf;
  std::vector<double> d, k;
  for (double e : tr) {
    if (!std::isnan(e)) {
      d.push_back(e);
      k.push_back(static_cast<double>(d.size()));
    }
  }
  const double md = lmean(d), mk = lmean(k);
  long double sxy = 0, sxx = 0;
  for (std::size_t i = 0; i < d.size(); ++i) {
    sxy += (k[i] - mk) * (d[i] - md);
    sxx += (k[i] - mk) * (k[i] - mk);
  }
  b = static_cast<double>(sxy / sxx);
  l = md - b * mk;
}

struct Ets {
  char e, t, s;
  bool d;
  std::size_t m;
};

struct Run {
  double m2l = HUGE_VAL, s2 = NAN, l = NAN, b = 0;
  std::vector<double> fit, res, s;
};

// The recursion of .etsrun(); p = alpha, beta, gamma, phi.
inline Run etsrun(const std::vector<double> &y, const Ets &md, const double *p, double l0, double b0,
                  const std::vector<double> &s0) {
  Run r;
  const std::size_t n = y.size();
  const double a = p[0], bt = p[1], g = p[2], ph = md.t == 'N' ? 0 : p[3];
  double l = l0, b = md.t == 'N' ? 0 : b0;
  std::vector<double> sv = s0, fit(n), res(n);
  long double lr = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t j = i % md.m;
    const double bb = l + ph * b, sm = md.s == 'N' ? 0 : sv[j];
    const double mu = md.s == 'M' ? bb * sm : bb + sm;
    const bool mul = md.e == 'M' || md.s == 'M';
    if (!std::isfinite(mu) || (mul && (mu <= 0 || bb <= 0))) return Run();
    const double ep = md.e == 'A' ? y[i] - mu : (y[i] - mu) / mu;
    const double q = md.e == 'A' ? (md.s == 'M' ? 1 / sm : 1) : (md.s == 'A' ? bb + sm : bb);
    fit[i] = mu;
    res[i] = ep;
    if (md.e == 'M') lr += std::log(std::fabs(mu));
    l = bb + a * q * ep;
    if (md.t != 'N') b = ph * b + bt * q * ep;
    if (md.s == 'A') sv[j] = sm + g * (md.e == 'A' ? ep : (bb + sm) * ep);
    if (md.s == 'M') sv[j] = md.e == 'A' ? sm + g * ep / bb : sm * (1 + g * ep);
  }
  long double ss = 0;
  for (double e : res) ss += e * e;
  const double dn = static_cast<double>(n);
  r.s2 = std::max(static_cast<double>(ss / dn), 1e-300);
  r.m2l = dn * std::log(2 * 3.14159265358979323846 * r.s2) + dn + 2 * static_cast<double>(lr);
  r.fit = fit;
  r.res = res;
  r.l = l;
  r.b = b;
  r.s = sv;
  return r;
}

struct Fit1 {
  Ets md;
  std::string name;
  double par[4] = {NAN, NAN, NAN, NAN};
  double l0 = NAN, b0 = NAN, loglik = NAN, aic = HUGE_VAL, aicc = HUGE_VAL, bic = HUGE_VAL, k = 0;
  bool conv = false;
  std::vector<double> s0;
  Run r;
};

inline double lgs(double v) { return 1 / (1 + std::exp(-v)); }
inline double qlg(double p) { return std::log(p / (1 - p)); }

// .etsfit1(): one model by maximum likelihood.
inline Fit1 etsfit1(const std::vector<double> &y, std::size_t m, const Ets &in) {
  Fit1 o;
  o.md = in;
  o.md.m = in.s == 'N' ? 1 : m;
  const std::size_t n = y.size();
  const bool tr = in.t != 'N', se = in.s != 'N';
  double l0, b0;
  if (se) {
    hwstart(y, m, in.s == 'M', l0, b0, o.s0);
  } else {
    const std::size_t k = std::min<std::size_t>(10, n);
    std::vector<double> kk(k), yy(y.begin(), y.begin() + static_cast<std::ptrdiff_t>(k));
    for (std::size_t i = 0; i < k; ++i) kk[i] = static_cast<double>(i + 1);
    const double mk = lmean(kk), my = lmean(yy);
    long double sxy = 0, sxx = 0;
    for (std::size_t i = 0; i < k; ++i) {
      sxy += (kk[i] - mk) * (yy[i] - my);
      sxx += (kk[i] - mk) * (kk[i] - mk);
    }
    b0 = static_cast<double>(sxy / sxx);
    l0 = my - b0 * mk;
    if (!tr) l0 = my;
    o.s0.assign(1, 0.0);
  }
  double mx = 0;
  for (double e : y) mx = std::max(mx, std::fabs(e));
  const double sc = mx + 1;
  auto unp = [&](const std::vector<double> &z, double *p, double &l, double &b) {
    std::size_t i = 0;
    p[0] = lgs(z[i]);
    p[1] = tr ? p[0] * lgs(z[++i]) : NAN;
    p[2] = se ? (1 - p[0]) * lgs(z[++i]) : NAN;
    p[3] = in.d ? 0.8 + 0.18 * lgs(z[++i]) : (tr ? 1 : NAN);
    l = z[++i] * sc;
    b = tr ? z[i + 1] * sc : 0;
  };
  std::vector<double> z0{qlg(0.2)};
  if (tr) z0.push_back(qlg(0.25));
  if (se) z0.push_back(qlg(0.1));
  if (in.d) z0.push_back(0);
  z0.push_back(l0 / sc);
  if (tr) z0.push_back(b0 / sc);
  auto obj = [&](const std::vector<double> &z) {
    double p[4], l, b;
    unp(z, p, l, b);
    return etsrun(y, o.md, p, l, b, o.s0).m2l;
  };
  const std::vector<double> z = nmin(obj, z0, o.conv);
  double l, b;
  unp(z, o.par, l, b);
  o.l0 = l;
  o.b0 = tr ? b : NAN;
  o.r = etsrun(y, o.md, o.par, l, b, o.s0);
  const double nz = static_cast<double>(z.size()), dn = static_cast<double>(n);
  o.k = nz + (se ? static_cast<double>(m) - 1 : 0) + 1;
  o.name = std::string("ETS(") + in.e + "," + in.t + (in.d ? "d" : "") + "," + in.s + ")";
  const double m2l = o.r.m2l;
  o.loglik = -m2l / 2;
  o.aic = m2l + 2 * o.k;
  o.aicc = dn - o.k - 1 > 0 ? o.aic + 2 * o.k * (o.k + 1) / (dn - o.k - 1) : HUGE_VAL;
  o.bic = m2l + o.k * std::log(dn);
  return o;
}

// .etsstep(): one step from states (l, b, s) with innovation ep.
inline double etsstep(const Fit1 &f, double &l, double &b, std::vector<double> &s, std::size_t j, double ep) {
  const Ets &md = f.md;
  const double ph = md.t == 'N' ? 0 : f.par[3];
  const double bb = l + ph * b, sm = md.s == 'N' ? 0 : s[j];
  const double mu = md.s == 'M' ? bb * sm : bb + sm;
  const double yv = md.e == 'A' ? mu + ep : mu * (1 + ep);
  const double q = md.e == 'A' ? (md.s == 'M' ? 1 / sm : 1) : (md.s == 'A' ? bb + sm : bb);
  l = bb + f.par[0] * q * ep;
  if (md.t != 'N') b = ph * b + f.par[1] * q * ep;
  const double g = f.par[2];
  if (md.s == 'A') s[j] = sm + g * (md.e == 'A' ? ep : (bb + sm) * ep);
  if (md.s == 'M') s[j] = md.e == 'A' ? sm + g * ep / bb : sm * (1 + g * ep);
  return yv;
}

// quantile(type = 7) of the finite values of x at p.
inline double q7(std::vector<double> x, double p) {
  x.erase(std::remove_if(x.begin(), x.end(), [](double v) { return std::isnan(v); }), x.end());
  if (x.empty()) return NAN;
  std::sort(x.begin(), x.end());
  const double hh = (static_cast<double>(x.size()) - 1) * p;
  const std::size_t lo = static_cast<std::size_t>(std::floor(hh));
  const std::size_t hi = std::min(lo + 1, x.size() - 1);
  return x[lo] + (hh - static_cast<double>(lo)) * (x[hi] - x[lo]);
}

// The result of etsfit(): the chosen model, forecasts and simulated
// intervals (.etsfc), the table of candidates.
inline bool etsout(Ctx &c, const std::vector<double> &y, const std::vector<Fit1> &fits, std::size_t bi, int ic,
                   std::size_t h, double level, std::size_t nsim, unsigned int seed, double per, Val &out) {
  (void)c;
  const Fit1 &f = fits[bi];
  const std::size_t n = y.size();
  std::vector<double> mn(h), lo(h), hi(h), hh(h);
  {
    double l = f.r.l, b = f.r.b;
    std::vector<double> s = f.r.s;
    for (std::size_t i = 0; i < h; ++i) mn[i] = etsstep(f, l, b, s, (n + i) % f.md.m, 0);
  }
  std::vector<double> u(nsim * h);
  clab_unif(static_cast<double>(seed), sat<int>(nsim * h), u.data());
  const double sd = std::sqrt(f.r.s2);
  std::vector<std::vector<double>> sim(h, std::vector<double>(nsim));
  for (std::size_t k = 0; k < nsim; ++k) {
    double l = f.r.l, b = f.r.b;
    std::vector<double> s = f.r.s;
    for (std::size_t i = 0; i < h; ++i) sim[i][k] = etsstep(f, l, b, s, (n + i) % f.md.m, qnorm(u[k * h + i]) * sd);
  }
  const double a = (1 - level) / 2;
  for (std::size_t i = 0; i < h; ++i) {
    hh[i] = static_cast<double>(i + 1);
    lo[i] = q7(sim[i], a);
    hi[i] = q7(sim[i], 1 - a);
  }
  Frame ff, ft;
  ff.num("h", hh);
  ff.num("mean", mn);
  ff.num("lo", lo);
  ff.num("hi", hi);
  std::vector<std::string> nm;
  std::vector<double> ll, aic, aicc, bic;
  for (const Fit1 &g : fits) {
    nm.push_back(g.name);
    ll.push_back(g.loglik);
    aic.push_back(g.aic);
    aicc.push_back(g.aicc);
    bic.push_back(g.bic);
  }
  ft.str("model", nm);
  ft.num("loglik", ll);
  ft.num("aic", aic);
  ft.num("aicc", aicc);
  ft.num("bic", bic);
  Val par = vobj(), ini = vobj(), last = vobj();
  const char *pn[] = {"alpha", "beta", "gamma", "phi"};
  for (int i = 0; i < 4; ++i) put(par, pn[i], numna(f.par[i]));
  put(ini, "l", vnum(f.l0));
  put(ini, "b", numna(f.b0));
  if (f.md.s != 'N') {
    for (std::size_t i = 0; i < f.s0.size(); ++i) put(ini, ("s" + std::to_string(i + 1)).c_str(), vnum(f.s0[i]));
  }
  put(last, "l", vnum(f.r.l));
  put(last, "b", vnum(f.r.b));
  put(last, "s", vnums(f.r.s));
  static const char *icn[] = {"aicc", "aic", "bic"};
  out = vobj();
  put(out, "model", vstr(f.name));
  put(out, "e", vstr(std::string(1, f.md.e)));
  put(out, "t", vstr(std::string(1, f.md.t)));
  put(out, "d", vbool(f.md.d));
  put(out, "s", vstr(std::string(1, f.md.s)));
  put(out, "m", vnum(static_cast<double>(f.md.m)));
  put(out, "par", par);
  put(out, "init", ini);
  put(out, "fit", vnums(f.r.fit));
  put(out, "res", vnums(f.r.res));
  put(out, "sigma2", vnum(f.r.s2));
  put(out, "loglik", vnum(f.loglik));
  put(out, "aic", vnum(f.aic));
  put(out, "aicc", vnum(f.aicc));
  put(out, "bic", vnum(f.bic));
  put(out, "k", vnum(f.k));
  put(out, "conv", vbool(f.conv));
  put(out, "last", last);
  put(out, "fc", ff.o);
  put(out, "tab", ft.o);
  put(out, "y", vnums(y));
  put(out, "per", vnum(per));
  put(out, "level", vnum(level));
  put(out, "seed", vnum(seed));
  put(out, "ic", vstr(icn[ic]));
  return true;
}

bool etsfit(Ctx &c, Val &out) {
  Nv yv;
  CK(vec(c, "y", yv, -HUGE_VAL));
  const std::vector<double> &y = yv.v;
  const std::size_t n = y.size();
  if (n < 4) return ckstop(c, "`y` must have at least 4 values");
  double per, h, level, nsim;
  CK(one(c, "per", 1, false, per, 1, false, true));
  std::string mod = "ZZZ";
  if (c.has("model")) {
    const Val &o = c["model"];
    mod = o.t == Val::STR ? o.s : "";
  }
  for (char &ch : mod) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
  const bool okm = mod.size() == 3 && std::strchr("AMZ", mod[0]) && std::strchr("NAZ", mod[1]) &&
                   std::strchr("NAMZ", mod[2]);
  if (!okm) {
    return ckstop(c, "`model` must be three letters: error A, M or Z; trend N, A or Z; season N, A, M or Z");
  }
  int dmp = -1;
  if (c.has("damped")) {
    bool bd;
    CK(flag(c, c["damped"], "damped", bd));
    dmp = bd ? 1 : 0;
  }
  int ic = 0;
  CK(ckarg(c, "ic", {"aicc", "aic", "bic"}, ic));
  CK(one(c, "h", 10, false, h, 1, false, true));
  {
    Nv d;
    CK(cknumd(c, "level", 0.95, d, -HUGE_VAL, 1, true));
    level = d[0];
  }
  if (level >= 1) return ckstop(c, "`level` must be below 1");
  CK(one(c, "nsim", 1000, false, nsim, 10, false, true));
  unsigned int seed;
  CK(ax::xseed(c, seed));
  bool pos = true;
  for (double e : y) pos = pos && e > 0;
  const std::size_t m = static_cast<std::size_t>(per);
  const bool cs = m > 1 && n >= 2 * m;
  std::vector<char> es, ss;
  if (mod[0] == 'Z') es = {'A', 'M'}; else es = {mod[0]};
  if (mod[2] == 'Z') {
    ss = {'N'};
    if (cs) {
      ss.push_back('A');
      ss.push_back('M');
    }
  } else if (mod[2] == 'N' || cs) {
    ss = {mod[2]};
  }
  std::vector<std::pair<char, bool>> trs{{'N', false}, {'A', false}, {'A', true}}, tk;
  for (const auto &t : trs) {
    if (mod[1] != 'Z' && t.first != mod[1]) continue;
    if (dmp >= 0 && t.second != (dmp == 1)) continue;
    tk.push_back(t);
  }
  std::vector<Fit1> fits;
  for (char s : ss) {
    for (const auto &t : tk) {
      for (char e : es) {
        if (e == 'A' && s == 'M') continue;
        if (!pos && (e == 'M' || s == 'M')) continue;
        fits.push_back(etsfit1(y, m, Ets{e, t.first, s, t.second, 1}));
      }
    }
  }
  if (fits.empty()) {
    return ckstop(c, "no model fits: a multiplicative part needs `y` > 0 and a season needs `per` > 1 and 2 * `per` values");
  }
  std::size_t bi = 0;
  bool anyf = false;
  for (std::size_t i = 0; i < fits.size(); ++i) {
    const double v = ic == 0 ? fits[i].aicc : ic == 1 ? fits[i].aic : fits[i].bic;
    const double bv = ic == 0 ? fits[bi].aicc : ic == 1 ? fits[bi].aic : fits[bi].bic;
    if (std::isfinite(v)) anyf = true;
    if (v < bv) bi = i;
  }
  if (!anyf) return ckstop(c, "no candidate model could be fitted to `y`");
  return etsout(c, y, fits, bi, ic, static_cast<std::size_t>(h), level, static_cast<std::size_t>(nsim), seed, per,
                out);
}

// ------------------------------------------------------------- tfarim

struct Tsp {
  std::vector<std::array<std::size_t, 3>> tf;  // r, s, b per input
  std::size_t p = 0, d = 0, q = 0;
  bool mean = false;
};

struct Tpar {
  std::vector<std::vector<double>> w, dl;
  double mu = 0;
  std::vector<double> ar, ma;
};

inline Tpar tfunp(const std::vector<double> &z, const Tsp &sp) {
  Tpar o;
  std::size_t i = 0;
  auto take = [&](std::size_t m) {
    std::vector<double> v(z.begin() + static_cast<std::ptrdiff_t>(i), z.begin() + static_cast<std::ptrdiff_t>(i + m));
    i += m;
    return v;
  };
  for (const auto &t : sp.tf) {
    o.w.push_back(take(t[1] + 1));
    o.dl.push_back(take(t[0]));
  }
  if (sp.mean) o.mu = take(1)[0];
  o.ar = take(sp.p);
  o.ma = take(sp.q);
  return o;
}

// .tfeff1(): the effect path of one input (x column-major column k).
inline std::vector<double> tfeff1(const double *x, std::size_t n, const std::vector<double> &w,
                                  const std::vector<double> &dl, std::size_t b) {
  std::vector<double> u(n, 0.0);
  for (std::size_t t = 1; t <= n; ++t) {
    double v = 0;
    for (std::size_t j = 1; j <= w.size(); ++j) {
      if (t > b + (j - 1)) {
        const std::size_t s = t - b - (j - 1);
        v = v + (j == 1 ? w[j - 1] : -w[j - 1]) * x[s - 1];
      }
    }
    for (std::size_t i = 1; i <= dl.size(); ++i) {
      if (t > i) v = v + dl[i - 1] * u[t - i - 1];
    }
    u[t - 1] = v;
  }
  return u;
}

struct Tcss {
  std::vector<double> a, u, w, nt;  // u column-major n x K
  double sse = HUGE_VAL;
  Tpar pr;
};

inline std::vector<double> rdiff(const std::vector<double> &x, std::size_t d) {
  std::vector<double> v = x;
  for (std::size_t k = 0; k < d; ++k) {
    std::vector<double> e;
    for (std::size_t i = 1; i < v.size(); ++i) e.push_back(v[i] - v[i - 1]);
    v.swap(e);
  }
  return v;
}

// .tfcss(): conditional sum of squares.
inline Tcss tfcss(const std::vector<double> &z, const std::vector<double> &y, const std::vector<double> &xm,
                  const Tsp &sp) {
  Tcss r;
  r.pr = tfunp(z, sp);
  const std::size_t n = y.size(), K = sp.tf.size();
  r.u.assign(n * K, 0.0);
  for (std::size_t k = 0; k < K; ++k) {
    const std::vector<double> uk = tfeff1(xm.data() + k * n, n, r.pr.w[k], r.pr.dl[k], sp.tf[k][2]);
    std::copy(uk.begin(), uk.end(), r.u.begin() + static_cast<std::ptrdiff_t>(k * n));
  }
  r.nt.assign(n, 0.0);
  for (std::size_t t = 0; t < n; ++t) {
    long double s = 0;
    for (std::size_t k = 0; k < K; ++k) s += r.u[t + k * n];
    r.nt[t] = y[t] - static_cast<double>(s);
  }
  r.w = sp.d ? rdiff(r.nt, sp.d) : r.nt;
  const std::size_t m = r.w.size();
  std::vector<double> a(m, 0.0);
  for (std::size_t t = sp.p + 1; t <= m; ++t) {
    double v = r.w[t - 1] - r.pr.mu;
    for (std::size_t i = 1; i <= sp.p; ++i) v = v - r.pr.ar[i - 1] * (r.w[t - i - 1] - r.pr.mu);
    for (std::size_t j = 1; j <= sp.q; ++j) {
      if (t > j) v = v - r.pr.ma[j - 1] * a[t - j - 1];
    }
    a[t - 1] = v;
  }
  r.a.assign(a.begin() + static_cast<std::ptrdiff_t>(sp.p), a.end());
  long double s = 0;
  for (double e : r.a) s += e * e;
  r.sse = static_cast<double>(s);
  return r;
}

// .tfstart(): omega_k0 and mu by least squares (normal equations) on the
// differenced series and delayed inputs.
inline std::vector<double> tfstart(const std::vector<double> &y, const std::vector<double> &xm, const Tsp &sp,
                                   std::size_t np) {
  std::vector<double> z(np, 0.0);
  const std::size_t n = y.size(), K = sp.tf.size();
  if (K == 0 && !sp.mean) return z;
  std::vector<std::vector<double>> cols;
  if (sp.mean) cols.push_back(std::vector<double>(n - sp.d, 1.0));
  for (std::size_t k = 0; k < K; ++k) {
    std::vector<double> xl(n, 0.0);
    const std::size_t b = sp.tf[k][2];
    for (std::size_t t = b; t < n; ++t) xl[t] = xm[(t - b) + k * n];
    cols.push_back(sp.d ? rdiff(xl, sp.d) : xl);
  }
  const std::vector<double> yd = sp.d ? rdiff(y, sp.d) : y;
  const std::size_t P = cols.size(), m = yd.size();
  std::vector<double> A(P * P), bv(P), cf;
  for (std::size_t i = 0; i < P; ++i) {
    long double sb = 0;
    for (std::size_t t = 0; t < m; ++t) sb += cols[i][t] * yd[t];
    bv[i] = static_cast<double>(sb);
    for (std::size_t j = 0; j < P; ++j) {
      long double s = 0;
      for (std::size_t t = 0; t < m; ++t) s += cols[i][t] * cols[j][t];
      A[i + j * P] = static_cast<double>(s);
    }
  }
  if (!gsolve(A, bv, P, cf)) return z;
  std::size_t i = 0;
  for (std::size_t k = 0; k < K; ++k) {
    z[i] = cf[(sp.mean ? 1 : 0) + k];
    i += sp.tf[k][1] + 1 + sp.tf[k][0];
  }
  if (sp.mean) z[i] = cf[0];
  return z;
}

// .tfhess(): central-difference Hessian.
template <class F> inline std::vector<double> tfhess(F f, const std::vector<double> &z) {
  const std::size_t k = z.size();
  std::vector<double> hs(k * k, 0.0), h(k);
  for (std::size_t i = 0; i < k; ++i) h[i] = 1e-4 * std::max(1.0, std::fabs(z[i]));
  const double f0 = f(z);
  for (std::size_t i = 0; i < k; ++i) {
    for (std::size_t j = i; j < k; ++j) {
      auto at = [&](double si, double sj) {
        std::vector<double> v = z;
        v[i] += si * h[i];
        v[j] += sj * h[j];
        return f(v);
      };
      double v;
      if (i == j) {
        std::vector<double> a = z, b = z;
        a[i] += h[i];
        b[i] -= h[i];
        v = (f(a) - 2 * f0 + f(b)) / (h[i] * h[i]);
      } else {
        v = (at(1, 1) - at(1, -1) - at(-1, 1) + at(-1, -1)) / (4 * h[i] * h[j]);
      }
      hs[i + j * k] = v;
      hs[j + i * k] = v;
    }
  }
  return hs;
}

// .tfx(): inputs as a column-major matrix; rows n (0: any), cols nk (-1: any).
inline bool tfx(Ctx &c, const char *nm, std::size_t n, long nk, std::vector<double> &m, std::size_t &nr,
                std::size_t &nc) {
  m.clear();
  nr = n;
  nc = 0;
  if (!c.has(nm) || c[nm].t == Val::NUL) return true;
  const Val &o = c[nm];
  if (o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR) {
    int r = 0, k = 0;
    bool emp = true;
    for (const Val &e : o.a) emp = emp && e.a.empty();
    if (emp) {
      nr = o.a.size();
    } else {
      if (!nmat(c, o, nm, r, k, m)) return false;
      nr = static_cast<std::size_t>(r);
      nc = static_cast<std::size_t>(k);
    }
  } else {
    Nv v;
    CK(vec(c, nm, v, -HUGE_VAL));
    m = v.v;
    nr = m.size();
    nc = 1;
  }
  if (n && nr != n) return ckstop(c, "`%s` must have a row per value of `y` (%d)", nm, static_cast<int>(n));
  if (nk >= 0 && nc != static_cast<std::size_t>(nk)) {
    return ckstop(c, "`%s` must have %d columns, as `x`", nm, static_cast<int>(nk));
  }
  return true;
}

// .tffc(): forecasts given future inputs xn (h rows), psi-weight errors.
inline Val tffc(const std::vector<double> &y, const std::vector<double> &xm, const std::vector<double> &xn,
                std::size_t h, const Tsp &sp, const Tcss &r, double s2, double level) {
  const std::size_t n = y.size(), K = sp.tf.size(), N = n + h;
  const Tpar &pr = r.pr;
  std::vector<double> sumu(h, 0.0);
  for (std::size_t k = 0; k < K; ++k) {
    std::vector<double> xe(N);
    for (std::size_t t = 0; t < n; ++t) xe[t] = xm[t + k * n];
    for (std::size_t t = 0; t < h; ++t) xe[n + t] = xn[t + k * h];
    const std::vector<double> ue = tfeff1(xe.data(), N, pr.w[k], pr.dl[k], sp.tf[k][2]);
    for (std::size_t t = 0; t < h; ++t) sumu[t] += ue[n + t];
  }
  std::vector<double> w = r.w, a(sp.p, 0.0);
  a.insert(a.end(), r.a.begin(), r.a.end());
  a.resize(a.size() + h, 0.0);
  const std::size_t m = r.w.size();
  for (std::size_t t = m + 1; t <= m + h; ++t) {
    double v = pr.mu;
    for (std::size_t i = 1; i <= sp.p; ++i) v = v + pr.ar[i - 1] * (w[t - i - 1] - pr.mu);
    for (std::size_t j = 1; j <= sp.q; ++j) {
      if (t > j) v = v + pr.ma[j - 1] * a[t - j - 1];
    }
    w.push_back(v);
  }
  std::vector<double> nt = r.nt, cd(sp.d);
  for (std::size_t j = 1; j <= sp.d; ++j) {
    double ch = 1;
    for (std::size_t q = 1; q <= j; ++q) ch = ch * static_cast<double>(sp.d - j + q) / static_cast<double>(q);
    cd[j - 1] = (j % 2 == 1 ? 1.0 : -1.0) * ch;
  }
  for (std::size_t t = n + 1; t <= n + h; ++t) {
    long double s = 0;
    for (std::size_t j = 1; j <= sp.d; ++j) s += cd[j - 1] * nt[t - j - 1];
    nt.push_back(w[t - sp.d - 1] + static_cast<double>(s));
  }
  std::vector<double> pp{1};
  for (double e : pr.ar) pp.push_back(-e);
  for (std::size_t i = 0; i < sp.d; ++i) {
    std::vector<double> q2(pp.size() + 1, 0.0);
    for (std::size_t j = 0; j < pp.size(); ++j) {
      q2[j] += pp[j];
      q2[j + 1] -= pp[j];
    }
    pp.swap(q2);
  }
  std::vector<double> ph(pp.begin() + 1, pp.end()), ps(h, 0.0);
  for (double &e : ph) e = -e;
  ps[0] = 1;
  for (std::size_t j = 1; j < h; ++j) {
    double v = j <= sp.q ? pr.ma[j - 1] : 0;
    for (std::size_t i = 1; i <= std::min(j, ph.size()); ++i) v = v + ph[i - 1] * ps[j - i];
    ps[j] = v;
  }
  std::vector<double> hh(h), mn(h), se(h), lo(h), hi(h);
  const double zq = qnorm(0.5 + level / 2);
  double cs = 0;
  for (std::size_t i = 0; i < h; ++i) {
    cs += ps[i] * ps[i];
    hh[i] = static_cast<double>(i + 1);
    se[i] = std::sqrt(s2 * cs);
    mn[i] = nt[n + i] + sumu[i];
    lo[i] = mn[i] - zq * se[i];
    hi[i] = mn[i] + zq * se[i];
  }
  Frame f;
  f.num("h", hh);
  f.num("mean", mn);
  f.num("se", se);
  f.num("lo", lo);
  f.num("hi", hi);
  return f.o;
}

// The fit and result of tfarim() after its arguments are read.
inline bool tfout(Ctx &c, const std::vector<double> &y, const std::vector<double> &xm, const Tsp &sp,
                  const std::vector<std::string> &nm, double na, double level, Val &out) {
  const std::size_t n = y.size(), K = sp.tf.size(), np = nm.size();
  auto obj = [&](const std::vector<double> &z) {
    const double s = tfcss(z, y, xm, sp).sse;
    return (!std::isfinite(s) || s <= 0) ? HUGE_VAL : na / 2 * std::log(s / na);
  };
  bool conv = false;
  const std::vector<double> z = nmin(obj, tfstart(y, xm, sp, np), conv, 1e-10, 5000);
  const Tcss r = tfcss(z, y, xm, sp);
  const std::vector<double> hs = tfhess(obj, z);
  std::vector<double> vc(np * np, NAN), col;
  bool inv = true;
  for (std::size_t j = 0; inv && j < np; ++j) {
    std::vector<double> e(np, 0.0);
    e[j] = 1;
    inv = gsolve(hs, e, np, col);
    if (inv) std::copy(col.begin(), col.end(), vc.begin() + static_cast<std::ptrdiff_t>(j * np));
  }
  if (!inv) std::fill(vc.begin(), vc.end(), NAN);
  std::vector<double> se(np), zs(np), pv(np);
  for (std::size_t i = 0; i < np; ++i) {
    se[i] = std::sqrt(std::max(vc[i + i * np], 0.0));
    zs[i] = z[i] / se[i];
    pv[i] = 2 * clab_pnorm(-std::fabs(zs[i]));
  }
  const double s2 = r.sse / (na - static_cast<double>(np));
  std::vector<double> fit(n, NAN);
  for (std::size_t t = sp.d + sp.p; t < n; ++t) fit[t] = y[t] - r.a[t - sp.d - sp.p];
  Frame fc;
  fc.str("term", nm);
  fc.num("est", z);
  fc.num("se", se);
  fc.num("z", zs);
  fc.num("p", pv);
  out = vobj();
  put(out, "coef", fc.o);
  put(out, "vcov", vmat(vc, static_cast<int>(np), static_cast<int>(np)));
  put(out, "sigma2", vnum(s2));
  put(out, "sse", vnum(r.sse));
  put(out, "n", vnum(na));
  put(out, "res", vnums(r.a));
  put(out, "fit", vnums(fit));
  put(out, "eff", vmat(r.u, static_cast<int>(n), static_cast<int>(K)));
  put(out, "conv", vbool(conv));
  put(out, "y", vnums(y));
  std::vector<double> tfv;
  for (const auto &t : sp.tf) {
    for (int j = 0; j < 3; ++j) tfv.push_back(static_cast<double>(t[static_cast<std::size_t>(j)]));
  }
  std::vector<double> tfc(tfv.size());
  for (std::size_t k = 0; k < K; ++k) {
    for (std::size_t j = 0; j < 3; ++j) tfc[k + j * K] = tfv[3 * k + j];
  }
  put(out, "tf", vmat(tfc, static_cast<int>(K), 3));
  put(out, "order", vnums(std::vector<double>{double(sp.p), double(sp.d), double(sp.q)}));
  put(out, "mean", vbool(sp.mean));
  put(out, "level", vnum(level));
  std::vector<double> xn;
  std::size_t h, nk2;
  if (!tfx(c, "xnew", 0, static_cast<long>(K), xn, h, nk2)) return false;
  if (c.has("xnew") && c["xnew"].t != Val::NUL && h >= 1) put(out, "fc", tffc(y, xm, xn, h, sp, r, s2, level));
  return true;
}

bool tfarim(Ctx &c, Val &out) {
  Nv yv, ov;
  CK(vec(c, "y", yv, -HUGE_VAL));
  const std::vector<double> &y = yv.v;
  const std::size_t n = y.size();
  if (c.has("order")) {
    CK(vec(c, "order", ov, 0, false, true));
  } else {
    ov.v.assign(3, 0.0);
  }
  if (ov.n() != 3) return ckstop(c, "`order` must be c(p, d, q)");
  Tsp sp;
  sp.p = static_cast<std::size_t>(ov[0]);
  sp.d = static_cast<std::size_t>(ov[1]);
  sp.q = static_cast<std::size_t>(ov[2]);
  sp.mean = sp.d == 0;
  if (c.has("mean")) CK(flag(c, c["mean"], "mean", sp.mean));
  if (sp.mean && sp.d > 0) return ckstop(c, "`mean` needs `d` = 0");
  std::vector<double> xm;
  std::size_t nr, K;
  CK(tfx(c, "x", n, -1, xm, nr, K));
  if (K == 0) xm.clear();
  if (c.has("tf") && c["tf"].t != Val::NUL) {
    Nv tv;
    const Val &o = c["tf"];
    if (o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR) {
      int r, k;
      std::vector<double> t;
      if (!nmat(c, o, "tf", r, k, t)) return false;
      for (int i = 0; i < r; ++i) {
        for (int j = 0; j < k; ++j) tv.v.push_back(t[static_cast<std::size_t>(i + j * r)]);
      }
    } else {
      CK(vec(c, "tf", tv, 0, false, true));
    }
    for (double e : tv.v) {
      if (e < 0 || e != std::nearbyint(e)) return ckstop(c, "`tf` must hold whole numbers from 0");
    }
    if (tv.n() % 3 != 0 || tv.n() / 3 != K) return ckstop(c, "`tf` must have a row c(r, s, b) per input");
    for (std::size_t k = 0; k < K; ++k) {
      sp.tf.push_back({static_cast<std::size_t>(tv[3 * k]), static_cast<std::size_t>(tv[3 * k + 1]),
                       static_cast<std::size_t>(tv[3 * k + 2])});
    }
  } else {
    sp.tf.assign(K, {0, 0, 0});
  }
  double level;
  {
    Nv d;
    CK(cknumd(c, "level", 0.95, d, -HUGE_VAL, 1, true));
    level = d[0];
  }
  if (level >= 1) return ckstop(c, "`level` must be below 1");
  std::vector<std::string> nm;
  for (std::size_t k = 0; k < K; ++k) {
    const std::string b = "x" + std::to_string(k + 1);
    for (std::size_t j = 0; j <= sp.tf[k][1]; ++j) nm.push_back(b + ".w" + std::to_string(j));
    for (std::size_t j = 1; j <= sp.tf[k][0]; ++j) nm.push_back(b + ".d" + std::to_string(j));
  }
  if (sp.mean) nm.push_back("mu");
  for (std::size_t j = 1; j <= sp.p; ++j) nm.push_back("ar" + std::to_string(j));
  for (std::size_t j = 1; j <= sp.q; ++j) nm.push_back("ma" + std::to_string(j));
  const double na = static_cast<double>(n) - static_cast<double>(sp.d + sp.p);
  if (na <= static_cast<double>(nm.size()) + 1) return ckstop(c, "`y` is too short for the model");
  return tfout(c, y, xm, sp, nm, na, level, out);
}

}  // namespace w6a
