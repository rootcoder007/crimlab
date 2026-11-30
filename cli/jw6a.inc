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

}  // namespace w6a
