// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Road safety (R/pexcs.R and the files named at each entry): network
// screening by proportions and along routes, before-after evaluation with
// a comparison group and by shift of proportions, the predictive method,
// economic appraisal, cumulative residuals, surrogate measures and extreme
// values. Each entry mirrors the R function of its name: the same checks
// in the same order with the same words, and the same formulas in the same
// order of operations.

namespace rs {

// the likelihoods and fits with an optimiser are in the core (src/rsfk.h)
using rsk::Mxd;
using rsk::Nld;
using rsk::Nmd;
using rsk::Zcp;
using rsk::Zid;
using rsk::cmlin;
using rsk::cmz;
using rsk::nlll;
using rsk::nmll;
using rsk::mxll;
using rsk::zicp;

// ------------------------------------------------------------- shared

inline bool numv(Ctx &c, const char *nm, Nv &d, double mn = -HUGE_VAL, bool pos = false, bool whole = false) {
  return cknum(c, c[nm], nm, d, false, mn, HUGE_VAL, pos, whole);
}

// A numeric column; NaN (R's NA here) is written null, as R writes NA.
inline Val col(const std::vector<double> &x) {
  Val v = vnums(x);
  for (Val &e : v.a) {
    if (std::isnan(e.n)) e = Val();
  }
  return v;
}

inline double nan() { return std::numeric_limits<double>::quiet_NaN(); }

// Labels of an argument as .eblab() codes them.
inline bool labsof(Ctx &c, const char *nm, std::size_t n, std::vector<std::string> &g) {
  const Val &o = c[nm];
  const std::size_t m = o.t == Val::ARR ? o.a.size() : 1;
  if (m != n) return ckstop(c, "`%s` must have one label per value, %d", nm, static_cast<int>(n));
  g.assign(n, "");
  for (std::size_t i = 0; i < n; ++i) {
    const Val &e = o.t == Val::ARR ? o.a[i] : o;
    if (!lab(e, g[i])) return ckstop(c, "`%s` must be labels (numbers, text or a factor) with no missing values", nm);
  }
  return true;
}

inline std::vector<std::string> levs(std::vector<std::string> g) {
  std::sort(g.begin(), g.end(), [](const std::string &a, const std::string &b) { return std::strcmp(a.c_str(), b.c_str()) < 0; });
  g.erase(std::unique(g.begin(), g.end()), g.end());
  return g;
}

inline std::vector<std::string> seqlab(std::size_t n) {
  std::vector<std::string> s;
  for (std::size_t i = 0; i < n; ++i) s.push_back(std::to_string(i + 1));
  return s;
}

// A level in (0, 1) with a default.
inline bool lev01(Ctx &c, double &lv) {
  if (!c.has("level")) return true;
  const Val &o = c["level"];
  if (o.t != Val::NUM || !std::isfinite(o.n) || o.n <= 0 || o.n >= 1) {
    return ckstop(c, "`level` must be one number in (0, 1)");
  }
  lv = o.n;
  return true;
}

// -------------------------------------------------------------- pexcs

struct Pxpop {
  std::string g;
  double ps, m, s2, pb, a, b;
};

bool pexcs(Ctx &c, Val &out) {
  Nv x, n;
  CK(numv(c, "x", x, 0, false, true));
  const std::size_t m = x.n();
  CK(numv(c, "n", n, 0, false, true));
  if (n.n() != m) return ckstop(c, "`n` must have one value per value of `x`, %d", static_cast<int>(m));
  for (std::size_t i = 0; i < m; ++i) {
    if (n[i] < x[i]) return ckstop(c, "`n` must be at least `x` at every site");
  }
  double lim = 0.9;
  if (c.has("lim")) {
    Nv l;
    CK(cknum(c, c["lim"], "lim", l, true, 0, 1));
    lim = l[0];
  }
  std::vector<std::string> g(m, "all"), s = seqlab(m);
  if (c.has("grp")) CK(labsof(c, "grp", m, g));
  if (c.has("site")) CK(labsof(c, "site", m, s));
  const std::vector<std::string> lev = levs(g);
  std::vector<double> pst(lev.size(), nan());
  if (c.has("pstar")) {
    const Val &o = c["pstar"];
    Nv v;
    CK(cknum(c, o, "pstar", v, false, 0, 1));
    for (double z : v.v) {
      if (z <= 0 || z >= 1) return ckstop(c, "`pstar` must be in (0, 1)");
    }
    if (v.n() == 1 && o.t != Val::OBJ) {
      for (double &z : pst) z = v[0];
    } else {
      for (std::size_t j = 0; j < lev.size(); ++j) {
        bool f = false;
        for (std::size_t q = 0; o.t == Val::OBJ && q < o.k.size(); ++q) {
          if (!f && o.k[q] == lev[j]) {
            pst[j] = v[q];
            f = true;
          }
        }
        if (!f) return ckstop(c, "`pstar` must be one number or one per population, named");
      }
    }
  }
  std::vector<Pxpop> pop;
  for (std::size_t j = 0; j < lev.size(); ++j) {
    const std::string &u = lev[j];
    double sx = 0, sn = 0;
    for (std::size_t i = 0; i < m; ++i) {
      if (g[i] == u) {
        sx += x[i];
        sn += n[i];
      }
    }
    if (sn == 0) return ckstop(c, "population %s has no crashes", u.c_str());
    Pxpop P;
    P.g = u;
    P.ps = std::isnan(pst[j]) ? sx / sn : pst[j];
    double k = 0, sq = 0, sp = 0;
    for (std::size_t i = 0; i < m; ++i) {
      if (g[i] == u && x[i] >= 2) {
        k += 1;
        sq += (x[i] * x[i] - x[i]) / (n[i] * n[i] - n[i]);
        sp += x[i] / n[i];
      }
    }
    if (k < 2) return ckstop(c, "population %s needs two sites with 2 or more target crashes", u.c_str());
    P.m = k;
    P.s2 = (sq - sp * sp / k) / (k - 1);
    P.pb = sp / k;
    P.a = (P.pb * P.pb - P.pb * P.pb * P.pb - P.s2 * P.pb) / P.s2;
    P.b = P.a / P.pb - P.a;
    if (!(P.s2 > 0) || !(P.a > 0) || !(P.b > 0)) {
      return ckstop(c,
                    "population %s: the proportions vary less than binomial sampling allows; no beta prior (s2 = %s)",
                    u.c_str(), rfmt(P.s2).c_str());
    }
    pop.push_back(P);
  }
  std::vector<double> p(m), pt(m), a(m), b(m), pr(m), ex(m), rk(m, nan());
  for (std::size_t i = 0; i < m; ++i) {
    std::size_t j = 0;
    while (pop[j].g != g[i]) ++j;
    a[i] = pop[j].a;
    b[i] = pop[j].b;
    pt[i] = pop[j].ps;
    pr[i] = x[i] >= 2 ? clab_pbeta(pt[i], a[i] + x[i], b[i] + n[i] - x[i], 0) : nan();
    p[i] = n[i] > 0 ? x[i] / n[i] : nan();
    ex[i] = (x[i] >= 2 && pr[i] >= lim) ? p[i] - pt[i] : nan();
  }
  std::vector<std::size_t> o(m);
  for (std::size_t i = 0; i < m; ++i) o[i] = i;
  auto key = [](double v) { return std::isnan(v) ? -HUGE_VAL : v; };
  std::stable_sort(o.begin(), o.end(), [&](std::size_t u, std::size_t v) {
    if (key(pr[u]) != key(pr[v])) return key(pr[u]) > key(pr[v]);
    return key(ex[u]) > key(ex[v]);
  });
  for (std::size_t r = 0; r < m; ++r) {
    if (!std::isnan(pr[o[r]])) rk[o[r]] = static_cast<double>(r + 1);
  }
  Val tab;
  put(tab, "site", vstrs(s));
  put(tab, "grp", vstrs(g));
  put(tab, "x", col(x.v));
  put(tab, "n", col(n.v));
  put(tab, "p", col(p));
  put(tab, "pstar", col(pt));
  put(tab, "alpha", col(a));
  put(tab, "beta", col(b));
  put(tab, "prob", col(pr));
  put(tab, "excess", col(ex));
  put(tab, "rank", col(rk));
  Val pp;
  std::vector<std::string> pg;
  std::vector<double> c1, c2, c3, c4, c5, c6;
  for (const Pxpop &P : pop) {
    pg.push_back(P.g);
    c1.push_back(P.ps);
    c2.push_back(P.m);
    c3.push_back(P.s2);
    c4.push_back(P.pb);
    c5.push_back(P.a);
    c6.push_back(P.b);
  }
  put(pp, "grp", vstrs(pg));
  put(pp, "pstar", col(c1));
  put(pp, "m", col(c2));
  put(pp, "s2", col(c3));
  put(pp, "pbar", col(c4));
  put(pp, "alpha", col(c5));
  put(pp, "beta", col(c6));
  put(out, "tab", tab);
  put(out, "pop", pp);
  put(out, "lim", vnum(lim));
  return true;
}

// -------------------------------------------------------------- slwin

struct Slw {
  std::vector<double> len, lo, hi, n, sm, mn, p, eb, ex, cv;
  std::vector<char> ok;
};

// .slw(): windows of one length and their measures.
inline void slw(const std::vector<double> &x, const std::vector<double> &w, double a, double b, double l, double s,
                bool hs, double spf, double k, bool kper, Slw &t) {
  const double e = 1e-9 * (b - a);
  std::vector<double> lo;
  if (l >= b - a - e) {
    lo.push_back(a);
  } else {
    const double nf = std::floor((b - a) / s);
    for (double j = 0; j <= nf; j += 1) {
      const double z = a + s * j;
      if (z + l < b - e) lo.push_back(z);
    }
    lo.push_back(b - l);
  }
  for (double z : lo) {
    const double h = std::min(z + l, b), ln = h - z;
    double n = 0, sm = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
      if (x[i] >= z && x[i] <= h) {
        n += 1;
        sm += w[i];
      }
    }
    t.len.push_back(ln);
    t.lo.push_back(z);
    t.hi.push_back(h);
    t.n.push_back(n);
    t.sm.push_back(sm);
    t.mn.push_back(n > 0 ? sm / n : nan());
    if (!hs) {
      t.p.push_back(nan());
      t.eb.push_back(nan());
      t.ex.push_back(nan());
      t.cv.push_back(nan());
    } else {
      const double kk = kper ? k / ln : k, p = spf * ln, v = 1 / (1 + kk * p), eb = v * p + (1 - v) * n, ex = eb - p;
      t.p.push_back(p);
      t.eb.push_back(eb);
      t.ex.push_back(ex);
      t.cv.push_back(ex > 0 ? std::sqrt((1 - v) * eb) / ex : nan());
    }
  }
}

bool slwin(Ctx &c, Val &out) {
  int mk = 0;
  CK(ckarg(c, "meth", {"slide", "peak"}, mk));
  Nv f, t, wn, st, sp, kv, cvv;
  CK(cknum(c, c["from"], "from", f));
  CK(cknum(c, c["to"], "to", t));
  if (t[0] <= f[0]) return ckstop(c, "`to` must be after `from`");
  CK(cknum(c, c["win"].t == Val::NUL ? vnum(0.1) : c["win"], "win", wn, true, -HUGE_VAL, HUGE_VAL, true));
  if (c.has("step")) {
    CK(cknum(c, c["step"], "step", st, true, -HUGE_VAL, HUGE_VAL, true));
  } else {
    st = wn;
  }
  std::vector<double> x;
  const Val &po = c["pos"];
  if (!(po.t == Val::ARR && po.a.empty())) {
    Nv xv;
    CK(numv(c, "pos", xv));
    x = xv.v;
  }
  const double a = f[0], b = t[0];
  for (double z : x) {
    if (z < a || z > b) return ckstop(c, "`pos` must lie between `from` and `to`");
  }
  std::vector<double> w(x.size(), 1);
  const bool hw = c.has("w");
  if (hw) {
    Nv wv;
    CK(numv(c, "w", wv, 0));
    if (wv.n() != x.size()) return ckstop(c, "`w` must have one value per collision, %d", static_cast<int>(x.size()));
    w = wv.v;
  }
  const bool hs = c.has("spf");
  double spf = 0, k = 0;
  if (hs) {
    CK(cknum(c, c["spf"], "spf", sp, true, -HUGE_VAL, HUGE_VAL, true));
    if (!c.has("k")) return ckstop(c, "`k` is needed with `spf`");
    CK(cknum(c, c["k"], "k", kv, true, 0));
    spf = sp[0];
    k = kv[0];
  }
  CK(cknumd(c, "cv", 0.5, cvv, -HUGE_VAL, HUGE_VAL, true));
  if (mk == 1 && !hs) return ckstop(c, "peak searching needs `spf` and `k` (it tests the CV)");
  const bool kper = c["kper"].t == Val::BOOL && c["kper"].b;
  int sk = hs ? 3 : (hw ? 2 : 0);
  if (c.has("stat")) CK(ckarg(c, "stat", {"n", "sum", "mean", "excess"}, sk));
  const char *sn[] = {"n", "sum", "mean", "excess"};
  if (sk == 3 && !hs) return ckstop(c, "`stat` excess needs `spf`");
  if ((sk == 1 || sk == 2) && !hw) return ckstop(c, "`stat` %s needs `w`", sn[sk]);
  Slw T;
  auto stv = [&](std::size_t i) { return sk == 0 ? T.n[i] : sk == 1 ? T.sm[i] : sk == 2 ? T.mn[i] : T.ex[i]; };
  if (mk == 0) {
    slw(x, w, a, b, wn[0], st[0], hs, spf, k, kper, T);
    for (std::size_t i = 0; i < T.lo.size(); ++i) T.ok.push_back(!std::isnan(stv(i)));
  } else {
    const double rl = b - a;
    for (double j = 1;; j += 1) {
      const double l = std::min(j * wn[0], rl);
      const std::size_t s0 = T.lo.size();
      slw(x, w, a, b, l, wn[0], hs, spf, k, kper, T);
      bool any = false;
      for (std::size_t i = s0; i < T.lo.size(); ++i) {
        const bool o = !std::isnan(T.cv[i]) && T.cv[i] <= cvv[0];
        T.ok.push_back(o);
        any = any || o;
      }
      if (any || l >= rl) break;
    }
  }
  double best = nan(), val = nan(), bv = -HUGE_VAL;
  for (std::size_t i = 0; i < T.lo.size(); ++i) {
    if (T.ok[i] && stv(i) > bv) {
      bv = stv(i);
      best = static_cast<double>(i + 1);
      val = stv(i);
    }
  }
  Val tab, ok = varr();
  for (char o : T.ok) ok.a.push_back(vbool(o));
  put(tab, "len", col(T.len));
  put(tab, "lo", col(T.lo));
  put(tab, "hi", col(T.hi));
  put(tab, "n", col(T.n));
  put(tab, "sum", col(T.sm));
  put(tab, "mean", col(T.mn));
  put(tab, "pred", col(T.p));
  put(tab, "eb", col(T.eb));
  put(tab, "excess", col(T.ex));
  put(tab, "cv", col(T.cv));
  put(tab, "ok", ok);
  put(out, "tab", tab);
  put(out, "best", std::isnan(best) ? Val() : vnum(best));
  put(out, "value", std::isnan(val) ? Val() : vnum(val));
  put(out, "meth", vstr(mk == 0 ? "slide" : "peak"));
  put(out, "stat", vstr(sn[sk]));
  put(out, "from", vnum(a));
  put(out, "to", vnum(b));
  return true;
}

// --------------------------------------------------------------- cgba

// A column of a data frame given as an object of columns (nul if absent).
inline const Val &dcol(const Val &o, const char *k) {
  for (std::size_t i = 0; o.t == Val::OBJ && i < o.k.size(); ++i) {
    if (o.k[i] == k) return o.a[i];
  }
  return nul;
}

// .cgdf(): columns xb, xa, pb, pa.
inline bool cgdf(Ctx &c, const char *what, std::vector<std::vector<double>> &d) {
  const Val &o = c[what];
  const char *cn[] = {"xb", "xa", "pb", "pa"};
  bool ok = o.t == Val::OBJ;
  for (const char *k : cn) ok = ok && dcol(o, k).t != Val::NUL;
  if (!ok) return ckstop(c, "`%s` must be a data frame with columns xb, xa, pb, pa", what);
  d.assign(4, {});
  for (int j = 0; j < 4; ++j) {
    const Val &v = dcol(o, cn[j]);
    if (v.t == Val::ARR && v.a.empty()) return ckstop(c, "`%s` must have at least one site", what);
    const std::string nm = std::string(what) + "$" + cn[j];
    Nv x;
    CK(cknum(c, v, nm.c_str(), x, false, j < 2 ? 0 : -HUGE_VAL, HUGE_VAL, j >= 2));
    d[static_cast<std::size_t>(j)] = x.v;
  }
  const std::size_t n = d[0].size();
  for (const auto &v : d) {
    if (v.size() != n) return ckstop(c, "`%s` must be a data frame with columns xb, xa, pb, pa", what);
  }
  return true;
}

bool cgba(Ctx &c, Val &out) {
  std::vector<std::vector<double>> t, k;
  CK(cgdf(c, "trt", t));
  CK(cgdf(c, "cmp", k));
  Nv y;
  CK(cknum(c, c["yrs"], "yrs", y, false, -HUGE_VAL, HUGE_VAL, true));
  if (y.n() != 4) return ckstop(c, "`yrs` must be four numbers: tb, ta, cb, ca");
  double lv = 0.95;
  CK(lev01(c, lv));
  const std::size_t n = t[0].size(), m = k[0].size();
  std::vector<double> cb(n), ca(n), r(n), ex(n), orr(n), lr(n), s2(n), w(n);
  for (std::size_t i = 0; i < n; ++i) {
    double sb = 0, sa = 0;
    for (std::size_t j = 0; j < m; ++j) {
      sb += k[0][j] * (t[2][i] / k[2][j]) * (y[0] / y[2]);
      sa += k[1][j] * (t[3][i] / k[3][j]) * (y[1] / y[3]);
    }
    cb[i] = sb;
    ca[i] = sa;
  }
  for (std::size_t i = 0; i < n; ++i) {
    if (cb[i] <= 0 || ca[i] <= 0) return ckstop(c, "the comparison sites have no collisions in a period");
  }
  int nok = 0;
  double sw = 0, swr = 0;
  for (std::size_t i = 0; i < n; ++i) {
    r[i] = ca[i] / cb[i];
    ex[i] = t[0][i] * r[i];
    const bool ok = t[0][i] > 0 && t[1][i] > 0;
    orr[i] = ok ? t[1][i] / ex[i] : nan();
    lr[i] = std::log(orr[i]);
    s2[i] = ok ? 1 / t[0][i] + 1 / t[1][i] + 1 / cb[i] + 1 / ca[i] : nan();
    w[i] = 1 / s2[i];
    if (ok) {
      ++nok;
      sw += w[i];
    }
  }
  if (nok < static_cast<int>(n)) {
    char wb[160];
    std::snprintf(wb, sizeof wb, "cgba: %d treated site(s) with no collisions in a period left out (no log odds ratio)",
                  static_cast<int>(n) - nok);
    c.warn.push_back(wb);
  }
  if (nok == 0) return ckstop(c, "no treated site has collisions in both periods");
  for (std::size_t i = 0; i < n; ++i) {
    if (!std::isnan(orr[i])) swr += w[i] * lr[i];
  }
  const double rr = swr / sw, o = std::exp(rr), eff = 100 * (1 - o), se = 100 * o / std::sqrt(sw);
  const double z = clab_qnorm(1 - (1 - lv) / 2);
  Val tab;
  put(tab, "xb", col(t[0]));
  put(tab, "xa", col(t[1]));
  put(tab, "cb", col(cb));
  put(tab, "ca", col(ca));
  put(tab, "r", col(r));
  put(tab, "exa", col(ex));
  put(tab, "or", col(orr));
  put(tab, "lor", col(lr));
  put(tab, "s2", col(s2));
  put(tab, "w", col(w));
  put(out, "tab", tab);
  put(out, "or", vnum(o));
  put(out, "lor", vnum(rr));
  put(out, "eff", vnum(eff));
  put(out, "se", vnum(se));
  put(out, "z", vnum(eff / se));
  put(out, "lo", vnum(std::exp(rr - z / std::sqrt(sw))));
  put(out, "hi", vnum(std::exp(rr + z / std::sqrt(sw))));
  put(out, "sw", vnum(sw));
  put(out, "used", vnum(nok));
  put(out, "level", vnum(lv));
  return true;
}

// -------------------------------------------------------------- shfpr

// R's rank() of v: average ranks of ties.
inline std::vector<double> avrank(const std::vector<double> &v) {
  const std::size_t n = v.size();
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return v[a] < v[b]; });
  std::vector<double> r(n);
  for (std::size_t i = 0; i < n;) {
    std::size_t j = i;
    while (j + 1 < n && v[o[j + 1]] == v[o[i]]) ++j;
    for (std::size_t q = i; q <= j; ++q) r[o[q]] = (static_cast<double>(i + j) + 2) / 2;
    i = j + 1;
  }
  return r;
}

// .srexact()
inline double srexact(const std::vector<double> &r, double t) {
  std::vector<std::size_t> h;
  std::size_t s = 0;
  for (double x : r) {
    h.push_back(static_cast<std::size_t>(std::llround(2 * x)));
    s += h.back();
  }
  std::vector<double> f(s + 1, 0.0);
  f[0] = 1;
  for (std::size_t v : h) {
    std::vector<double> g = f;
    for (std::size_t q = v; q <= s; ++q) g[q] += f[q - v];
    for (std::size_t q = 0; q <= s; ++q) f[q] = g[q] / 2;
  }
  const std::size_t k = static_cast<std::size_t>(std::llround(2 * t));
  double up = 0, lo = 0;
  for (std::size_t q = k; q <= s; ++q) up += f[q];
  for (std::size_t q = 0; q <= k; ++q) lo += f[q];
  return std::min(1.0, 2 * std::min(up, lo));
}

bool shfpr(Ctx &c, Val &out) {
  Nv xb, v[3];
  CK(numv(c, "xb", xb, 0));
  const std::size_t n = xb.n();
  const char *nm[] = {"nb", "xa", "na"};
  for (int j = 0; j < 3; ++j) {
    CK(numv(c, nm[j], v[j], 0));
    if (v[j].n() != n) return ckstop(c, "`%s` must have one value per value of `xb`, %d", nm[j], static_cast<int>(n));
  }
  double lv = 0.9;
  CK(lev01(c, lv));
  for (std::size_t i = 0; i < n; ++i) {
    if (v[0][i] == 0 || v[2][i] == 0) return ckstop(c, "every site needs collisions in both periods");
  }
  for (std::size_t i = 0; i < n; ++i) {
    if (xb[i] > v[0][i] || v[1][i] > v[2][i]) return ckstop(c, "target collisions must not exceed all collisions");
  }
  std::vector<double> pb(n), pa(n), d(n), rk(n, nan()), ad, rz;
  double sd = 0;
  for (std::size_t i = 0; i < n; ++i) {
    pb[i] = xb[i] / v[0][i];
    pa[i] = v[1][i] / v[2][i];
    d[i] = pa[i] - pb[i];
    sd += d[i];
    if (d[i] != 0) ad.push_back(std::fabs(d[i]));
  }
  if (ad.empty()) return ckstop(c, "every difference is zero: no test");
  rz = avrank(ad);
  double tp = 0;
  for (std::size_t i = 0, q = 0; i < n; ++i) {
    if (d[i] != 0) {
      rk[i] = rz[q++];
      if (d[i] > 0) tp += rk[i];
    }
  }
  const double p = srexact(rz, tp);
  Val tab;
  put(tab, "pb", col(pb));
  put(tab, "pa", col(pa));
  put(tab, "d", col(d));
  put(tab, "rank", col(rk));
  put(out, "tab", tab);
  put(out, "dbar", vnum(sd / static_cast<double>(n)));
  put(out, "tplus", vnum(tp));
  put(out, "nstar", vnum(static_cast<double>(ad.size())));
  put(out, "p", vnum(p));
  put(out, "sig", vbool(p <= 1 - lv));
  put(out, "level", vnum(lv));
  return true;
}

// -------------------------------------------------------------- safbc

bool safbc(Ctx &c, Val &out) {
  Nv b, k;
  CK(numv(c, "ben", b, 0));
  const std::size_t m = b.n();
  CK(numv(c, "cost", k, -HUGE_VAL, true));
  if (k.n() != m) return ckstop(c, "`cost` must have one value per value of `ben`, %d", static_cast<int>(m));
  std::vector<double> pv = b.v;
  if (c.has("i")) {
    Nv i, y;
    CK(cknum(c, c["i"], "i", i, true, 0));
    if (!c.has("y")) return ckstop(c, "`y` is needed with `i`");
    CK(cknum(c, c["y"], "y", y, true, -HUGE_VAL, HUGE_VAL, true));
    for (double &z : pv) {
      z = i[0] == 0 ? z * y[0] : z * (std::pow(1 + i[0], y[0]) - 1) / (i[0] * std::pow(1 + i[0], y[0]));
    }
  }
  std::vector<double> ce(m, nan());
  if (c.has("red")) {
    Nv r;
    CK(numv(c, "red", r, -HUGE_VAL, true));
    if (r.n() != m) return ckstop(c, "`red` must have one value per project, %d", static_cast<int>(m));
    for (std::size_t j = 0; j < m; ++j) ce[j] = k[j] / r[j];
  }
  std::vector<std::string> p = seqlab(m);
  if (c.has("proj")) {
    const Val &o = c["proj"];
    const std::size_t q = o.t == Val::ARR ? o.a.size() : 1;
    if (q != m) return ckstop(c, "`proj` must name each project, %d", static_cast<int>(m));
    for (std::size_t j = 0; j < m; ++j) lab(o.t == Val::ARR ? o.a[j] : o, p[j]);
  }
  std::vector<double> npv(m), bcr(m), rn(m), ri(m, nan());
  for (std::size_t j = 0; j < m; ++j) {
    npv[j] = pv[j] - k[j];
    bcr[j] = pv[j] / k[j];
  }
  std::vector<std::size_t> o(m);
  for (std::size_t j = 0; j < m; ++j) o[j] = j;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t z) { return npv[a] > npv[z]; });
  for (std::size_t j = 0; j < m; ++j) rn[o[j]] = static_cast<double>(j + 1);
  std::vector<std::size_t> left;
  for (std::size_t j = 0; j < m; ++j) {
    if (bcr[j] > 1) left.push_back(j);
  }
  std::stable_sort(left.begin(), left.end(), [&](std::size_t a, std::size_t z) { return k[a] < k[z]; });
  double r = 1;
  while (!left.empty()) {
    std::size_t cur = left[0];
    for (std::size_t q = 1; q < left.size(); ++q) {
      const std::size_t h = left[q];
      const double dc = k[h] - k[cur];
      if (dc == 0) {
        if (pv[h] > pv[cur]) cur = h;
      } else if ((pv[h] - pv[cur]) / dc > 1) {
        cur = h;
      }
    }
    ri[cur] = r;
    r += 1;
    left.erase(std::find(left.begin(), left.end(), cur));
  }
  put(out, "proj", vstrs(p));
  put(out, "pvb", col(pv));
  put(out, "cost", col(k.v));
  put(out, "npv", col(npv));
  put(out, "bcr", col(bcr));
  put(out, "ceff", col(ce));
  put(out, "rnpv", col(rn));
  put(out, "rinc", col(ri));
  return true;
}

// ------------------------------------------------------------- spfprd

bool spfprd(Ctx &c, Val &out) {
  Nv n0;
  CK(numv(c, "nspf", n0, -HUGE_VAL, true));
  const std::size_t m = n0.n();
  std::vector<double> cf(m, 1);
  if (c.has("cmf")) {
    Nv v;
    CK(numv(c, "cmf", v, -HUGE_VAL, true));
    if (v.nr >= 0) {
      if (static_cast<std::size_t>(v.nr) != m) return ckstop(c, "`cmf` must have a row per site, %d", static_cast<int>(m));
      // fill() stores a matrix by column, as R does
      for (std::size_t i = 0; i < m; ++i) {
        for (int j = 0; j < v.nc; ++j) cf[i] *= v[i + static_cast<std::size_t>(j) * m];
      }
    } else if (m == 1) {
      for (double z : v.v) cf[0] *= z;
    } else {
      if (v.n() != m) return ckstop(c, "`cmf` must have one value per site, %d, or be a matrix", static_cast<int>(m));
      cf = v.v;
    }
  }
  Nv cl;
  CK(cknumd(c, "cal", 1, cl, -HUGE_VAL, HUGE_VAL, true));
  std::vector<double> np(m);
  for (std::size_t i = 0; i < m; ++i) np[i] = n0[i] * cf[i] * cl[0];
  Val tab;
  put(tab, "nspf", col(n0.v));
  put(tab, "cmf", col(cf));
  put(tab, "npred", col(np));
  bool proj = false;
  if (c.has("proj")) {
    if (c["proj"].t != Val::BOOL) return ckstop(c, "`proj` must be TRUE or FALSE");
    proj = c["proj"].b;
  }
  if (proj) {
    // project-level EB, HSM A.2.5 (.spproj())
    if (!c.has("obs") || !c.has("k")) return ckstop(c, "`proj` needs `obs` and `k`");
    Nv x, kk;
    CK(cknumd(c, "obs", 0, x, 0, HUGE_VAL));
    if (x.n() != 1) return ckstop(c, "`obs` must be one number with `proj`");
    CK(numv(c, "k", kk, 0));
    if (kk.n() != 1 && kk.n() != m) return ckstop(c, "`k` must be one number or one per site, %d", static_cast<int>(m));
    std::vector<double> kv(m), a0(m), a1(m);
    double s0 = 0, s1 = 0, sp = 0, sb = 0;
    for (std::size_t i = 0; i < m; ++i) {
      kv[i] = kk[i % kk.n()];
      a0[i] = kv[i] * np[i] * np[i];
      a1[i] = std::sqrt(kv[i] * np[i]);
      s0 += a0[i];
      s1 += a1[i];
      sp += np[i];
      sb += n0[i] * cf[i];
    }
    put(tab, "k", col(kv));
    put(tab, "nw0", col(a0));
    put(tab, "nw1", col(a1));
    const double w0 = 1 / (1 + s0 / sp), w1 = 1 / (1 + s1 / sp);
    const double e0 = w0 * sp + (1 - w0) * x[0], e1 = w1 * sp + (1 - w1) * x[0];
    Val pj;
    put(pj, "npred", col({sp}));
    put(pj, "obs", col({x[0]}));
    put(pj, "nw0", col({s0}));
    put(pj, "nw1", col({s1}));
    put(pj, "w0", col({w0}));
    put(pj, "n0", col({e0}));
    put(pj, "w1", col({w1}));
    put(pj, "n1", col({e1}));
    put(pj, "nexp", col({(e0 + e1) / 2}));
    put(out, "tab", tab);
    put(out, "cal", vnum(cl[0]));
    put(out, "chat", vnum(x[0] / sb));
    put(out, "proj", pj);
    return true;
  }
  double chat = nan();
  if (c.has("obs")) {
    Nv x;
    CK(numv(c, "obs", x, 0));
    if (x.n() != m) return ckstop(c, "`obs` must have one value per site, %d", static_cast<int>(m));
    put(tab, "obs", col(x.v));
    double sx = 0, sp = 0;
    for (std::size_t i = 0; i < m; ++i) {
      sx += x[i];
      sp += n0[i] * cf[i];
    }
    chat = sx / sp;
    if (c.has("k")) {
      Nv kk;
      CK(numv(c, "k", kk, 0));
      if (kk.n() != 1 && kk.n() != m) return ckstop(c, "`k` must be one number or one per site, %d", static_cast<int>(m));
      std::vector<double> w(m), e(m), vr(m);
      for (std::size_t i = 0; i < m; ++i) {
        w[i] = 1 / (1 + kk[i % kk.n()] * np[i]);
        e[i] = w[i] * np[i] + (1 - w[i]) * x[i];
        vr[i] = (1 - w[i]) * e[i];
      }
      put(tab, "w", col(w));
      put(tab, "nexp", col(e));
      put(tab, "var", col(vr));
    }
  } else if (c.has("k")) {
    return ckstop(c, "`k` needs `obs`");
  }
  put(out, "tab", tab);
  put(out, "cal", vnum(cl[0]));
  if (!std::isnan(chat)) put(out, "chat", vnum(chat));
  return true;
}

// ------------------------------------------------------------- curepl

bool curepl(Ctx &c, Val &out) {
  Nv y, mu, xv, zz;
  CK(numv(c, "y", y));
  const std::size_t n = y.n();
  CK(numv(c, "mu", mu));
  if (mu.n() != n) return ckstop(c, "`mu` must have one value per value of `y`, %d", static_cast<int>(n));
  std::vector<double> x = mu.v;
  if (c.has("x")) {
    CK(numv(c, "x", xv));
    x = xv.v;
  }
  if (x.size() != n) return ckstop(c, "`x` must have one value per value of `y`, %d", static_cast<int>(n));
  CK(cknumd(c, "z", 2, zz, -HUGE_VAL, HUGE_VAL, true));
  const bool adj = c["adj"].t == Val::BOOL && c["adj"].b;
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return x[a] < x[b]; });
  std::vector<double> xs(n), r(n), s(n), s2(n), sd(n), lo(n), hi(n);
  double cs = 0, cq = 0;
  for (std::size_t j = 0; j < n; ++j) {
    xs[j] = x[o[j]];
    r[j] = y[o[j]] - mu[o[j]];
    cs += r[j];
    cq += r[j] * r[j];
    s[j] = cs;
    s2[j] = cq;
  }
  if (s2[n - 1] == 0) return ckstop(c, "every residual is zero: no band");
  for (std::size_t j = 0; j < n; ++j) sd[j] = std::sqrt(std::max(s2[j] * (1 - s2[j] / s2[n - 1]), 0.0));
  if (adj) {
    const double s1 = s[0], sn = s[n - 1];
    for (std::size_t j = 0; j < n; ++j) {
      s[j] = xs[n - 1] > xs[0] ? s[j] - (s1 + (sn - s1) * (xs[j] - xs[0]) / (xs[n - 1] - xs[0])) : s[j] - s1;
    }
  }
  Val ou = varr();
  for (std::size_t j = 0; j < n; ++j) {
    lo[j] = -zz[0] * sd[j];
    hi[j] = zz[0] * sd[j];
    ou.a.push_back(vbool(s[j] < lo[j] || s[j] > hi[j]));
  }
  put(out, "x", col(xs));
  put(out, "res", col(r));
  put(out, "cum", col(s));
  put(out, "s2", col(s2));
  put(out, "sd", col(sd));
  put(out, "lo", col(lo));
  put(out, "hi", col(hi));
  put(out, "out", ou);
  return true;
}

// ------------------------------------------------------------- ttcpet

bool ttcpet(Ctx &c, Val &out) {
  if (!c.has("gap") && !c.has("tout")) return ckstop(c, "give `gap`, `vf` and `vl`, or `tout` and `tin`");
  if (c.has("gap")) {
    Nv d, f, l, dt, th;
    CK(numv(c, "gap", d, 0));
    const std::size_t n = d.n();
    CK(numv(c, "vf", f));
    CK(numv(c, "vl", l));
    if (f.n() != n || l.n() != n) {
      return ckstop(c, "`vf` and `vl` must have one value per value of `gap`, %d", static_cast<int>(n));
    }
    CK(cknumd(c, "dt", 0.1, dt, -HUGE_VAL, HUGE_VAL, true));
    CK(cknumd(c, "thr", 1.5, th, -HUGE_VAL, HUGE_VAL, true));
    std::vector<double> tt(n);
    double mn = HUGE_VAL, nb = 0, si = 0;
    for (std::size_t i = 0; i < n; ++i) {
      tt[i] = f[i] > l[i] ? d[i] / (f[i] - l[i]) : HUGE_VAL;
      mn = std::min(mn, tt[i]);
      if (tt[i] <= th[0]) {
        nb += 1;
        si += th[0] - tt[i];
      }
    }
    put(out, "ttc", col(tt));
    put(out, "min", vnum(mn));
    put(out, "tet", vnum(nb * dt[0]));
    put(out, "tit", vnum(si * dt[0]));
    put(out, "thr", vnum(th[0]));
    put(out, "dt", vnum(dt[0]));
  }
  if (c.has("tout") || c.has("tin")) {
    Nv a, e;
    CK(numv(c, "tout", a));
    CK(numv(c, "tin", e));
    if (a.n() != e.n()) return ckstop(c, "`tin` must have one value per value of `tout`, %d", static_cast<int>(a.n()));
    std::vector<double> p(a.n());
    for (std::size_t i = 0; i < a.n(); ++i) {
      if (e[i] < a[i]) return ckstop(c, "`tin` before `tout`: the road users overlap (no PET)");
      p[i] = e[i] - a[i];
    }
    put(out, "pet", col(p));
  }
  return true;
}

// ------------------------------------------------------------- gpdmle

bool gpdmle(Ctx &c, Val &out) {
  int ty = 0;
  CK(ckarg(c, "type", {"gpd", "gev"}, ty));
  Nv xv, rpv;
  CK(numv(c, "x", xv));
  if (c.has("rp")) {
    CK(numv(c, "rp", rpv, -HUGE_VAL, true));
  } else {
    rpv.v = {10, 100};
  }
  double lv = 0.95;
  CK(lev01(c, lv));
  const std::vector<double> &x = xv.v, &rp = rpv.v;
  const double n = static_cast<double>(x.size());
  std::vector<double> y;
  double u = nan();
  std::vector<std::string> pn;
  if (ty == 0) {
    if (!c.has("u")) return ckstop(c, "`u` is needed with type gpd");
    Nv uv;
    CK(cknum(c, c["u"], "u", uv));
    u = uv[0];
    for (double v : x) {
      if (v > u) y.push_back(v - u);
    }
    const double k = static_cast<double>(y.size());
    if (y.size() < 5) return ckstop(c, "fewer than 5 values above `u`");
    for (double r : rp) {
      if (r * k / n <= 1) return ckstop(c, "`rp` must exceed the mean spacing of excesses, %s", rfmt(n / k).c_str());
    }
    pn = {"sigma", "xi"};
  } else {
    y = x;
    if (y.size() < 5) return ckstop(c, "fewer than 5 maxima");
    for (double r : rp) {
      if (r <= 1) return ckstop(c, "`rp` must be above 1 block");
    }
    pn = {"mu", "sigma", "xi"};
  }
  rsk::Fit f;
  rsk::gpfit(y, ty, f);
  if (f.st == 4) return ckstop(c, "`x` is constant");
  if (f.st) return ckstop(c, "the information matrix is not positive definite at the fit");
  const std::vector<double> &est = f.t, &v = f.v;
  const double val = f.fv;
  const bool conv = f.rc == 1;
  const int it = f.it;
  const std::size_t q = est.size();
  const double z = clab_qnorm(1 - (1 - lv) / 2);
  std::vector<double> se(q), lo(q), hi(q);
  for (std::size_t i = 0; i < q; ++i) {
    se[i] = std::sqrt(v[i * q + i]);
    lo[i] = est[i] - z * se[i];
    hi[i] = est[i] + z * se[i];
  }
  const double k = static_cast<double>(y.size()), zeta = k / n;
  const double xi = est[q - 1], s = est[q - 2];
  const bool sm = std::fabs(xi) < 1e-6;
  std::vector<double> rl, rs, rlo, rhi;
  for (double r : rp) {
    double e, sv;
    if (ty == 1) {
      const double yp = -std::log(1 - 1 / r);
      e = sm ? est[0] - s * std::log(yp) : est[0] - s / xi * (1 - std::pow(yp, -xi));
      double gr[3] = {1, sm ? -std::log(yp) : -(1 - std::pow(yp, -xi)) / xi,
                      sm ? s * std::log(yp) * std::log(yp) / 2 : s / (xi * xi) * (1 - std::pow(yp, -xi)) - s / xi * std::pow(yp, -xi) * std::log(yp)};
      sv = 0;
      for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) sv += gr[i] * v[static_cast<std::size_t>(i * 3 + j)] * gr[j];
      }
    } else {
      const double m = r * zeta;
      e = sm ? u + s * std::log(m) : u + s / xi * (std::pow(m, xi) - 1);
      double gr[3] = {sm ? s / zeta : s * std::pow(r, xi) * std::pow(zeta, xi - 1),
                      sm ? std::log(m) : (std::pow(m, xi) - 1) / xi,
                      sm ? s * std::log(m) * std::log(m) / 2 : -s / (xi * xi) * (std::pow(m, xi) - 1) + s / xi * std::pow(m, xi) * std::log(m)};
      sv = gr[0] * gr[0] * zeta * (1 - zeta) / n;
      for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) sv += gr[i + 1] * v[static_cast<std::size_t>(i * 2 + j)] * gr[j + 1];
      }
    }
    rl.push_back(e);
    rs.push_back(std::sqrt(sv));
    rlo.push_back(e - z * std::sqrt(sv));
    rhi.push_back(e + z * std::sqrt(sv));
  }
  Val par, cv, rv;
  put(par, "est", col(est));
  put(par, "se", col(se));
  put(par, "lo", col(lo));
  put(par, "hi", col(hi));
  cv = varr();
  for (std::size_t i = 0; i < q; ++i) {
    cv.a.push_back(col(std::vector<double>(v.begin() + static_cast<long>(i * q), v.begin() + static_cast<long>((i + 1) * q))));
  }
  put(rv, "rp", col(rp));
  put(rv, "est", col(rl));
  put(rv, "se", col(rs));
  put(rv, "lo", col(rlo));
  put(rv, "hi", col(rhi));
  put(out, "par", par);
  put(out, "cov", cv);
  put(out, "loglik", vnum(-val));
  put(out, "rl", rv);
  put(out, "n", vnum(n));
  put(out, "k", vnum(k));
  put(out, "zeta", vnum(zeta));
  put(out, "u", ty == 0 ? vnum(u) : Val());
  put(out, "type", vstr(ty == 0 ? "gpd" : "gev"));
  put(out, "conv", vbool(conv));
  put(out, "iter", vnum(it));
  put(out, "y", col(y));
  put(out, "level", vnum(lv));
  return true;
}

// ------------------------------------------------------------- zicnt (R/zicnt.R)

// Covariates of argument nm as .esxm() / .zixm() read them: n rows,
// column-major into m with an intercept column first; p counts it; the
// column names of a data frame into cn (empty otherwise).
inline bool xmof(Ctx &c, const char *nm, std::size_t n, std::vector<double> &m, int &p,
                 std::vector<std::string> &cn) {
  m.assign(n, 1.0);
  cn.clear();
  p = 1;
  if (!c.has(nm) || c[nm].t == Val::NUL) return true;
  const Val &o = c[nm];
  char msg[96];
  std::snprintf(msg, sizeof msg, "`%s` must be numeric columns of finite values, one row per unit", nm);
  auto num1 = [&m](const Val &e) {
    if (e.t != Val::NUM || !std::isfinite(e.n)) return false;
    m.push_back(e.n);
    return true;
  };
  if (o.t == Val::OBJ) {
    for (std::size_t j = 0; j < o.a.size(); ++j) {
      const Val &cl = o.a[j];
      if (vlen(cl) != n) return ckstop(c, "%s", msg);
      for (std::size_t i = 0; i < n; ++i) {
        if (!num1(cl.t == Val::ARR ? cl.a[i] : cl)) return ckstop(c, "%s", msg);
      }
      cn.push_back(o.k[j]);
    }
    p += sat<int>(o.a.size());
    return true;
  }
  if (o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR) {
    int dim[2] = {-1, -1};
    if (!shape(o, 2, dim, 0) || sat<std::size_t>(dim[0]) != n) return ckstop(c, "%s", msg);
    std::vector<double> x(n * sat<std::size_t>(dim[1]), 0.0);
    bool bad = false;
    fill(o, 2, dim, 0, 0, 1, x, bad, true);
    for (double v : x) {
      if (!std::isfinite(v)) return ckstop(c, "%s", msg);
    }
    m.insert(m.end(), x.begin(), x.end());
    p += dim[1];
    return true;
  }
  if (vlen(o) != n) return ckstop(c, "%s", msg);
  for (std::size_t i = 0; i < n; ++i) {
    if (!num1(o.t == Val::ARR ? o.a[i] : o)) return ckstop(c, "%s", msg);
  }
  p = 2;
  return true;
}

// Term names as .zinm() gives them.
inline std::vector<std::string> zinm(const std::vector<std::string> &cn, int p, const char *pre) {
  std::vector<std::string> r{"(Intercept)"};
  bool ok = static_cast<int>(cn.size()) == p - 1;
  for (const std::string &s : cn) ok = ok && !s.empty();
  for (int j = 1; j < p; ++j) r.push_back(ok ? cn[static_cast<std::size_t>(j - 1)] : pre + std::to_string(j));
  return r;
}


// A Wald table of the first k of est with covariance v (q x q).
inline Val wtab(const std::vector<double> &est, const std::vector<double> &v, std::size_t k, std::size_t q, double zq,
                std::vector<double> *sep = nullptr) {
  std::vector<double> e(k), se(k), zs(k), p(k), lo(k), hi(k);
  for (std::size_t j = 0; j < k; ++j) {
    e[j] = est[j];
    se[j] = std::sqrt(v[j * q + j]);
    zs[j] = e[j] / se[j];
    p[j] = 2 * clab_pnorm(-std::fabs(zs[j]));
    lo[j] = e[j] - zq * se[j];
    hi[j] = e[j] + zq * se[j];
  }
  if (sep) *sep = se;
  Val t;
  put(t, "est", col(e));
  put(t, "se", col(se));
  put(t, "z", col(zs));
  put(t, "p", col(p));
  put(t, "lo", col(lo));
  put(t, "hi", col(hi));
  return t;
}

// A q x q covariance as rows.
inline Val rows(const std::vector<double> &v, std::size_t q) {
  Val cv = varr();
  for (std::size_t i = 0; i < q; ++i) {
    cv.a.push_back(col(std::vector<double>(v.begin() + static_cast<long>(i * q), v.begin() + static_cast<long>((i + 1) * q))));
  }
  return cv;
}

bool zicnt(Ctx &c, Val &out) {
  int di = 0, ty = 0;
  CK(ckarg(c, "dist", {"poisson", "negbin"}, di));
  CK(ckarg(c, "type", {"zi", "hurdle"}, ty));
  std::vector<double> y;
  CK(vr::esvec(c, "y", 0, y));
  bool z0 = false, z1 = false;
  for (double v : y) {
    if (v < 0 || v != std::floor(v)) return ckstop(c, "`y` must be whole numbers from 0");
  }
  for (double v : y) (v == 0 ? z0 : z1) = true;
  if (!z0 || !z1) return ckstop(c, "`y` needs zeros and positive counts");
  const std::size_t n = y.size();
  std::vector<double> xm, zm, off(n, 0.0);
  std::vector<std::string> xn, zn;
  int px = 1, pz = 1;
  CK(xmof(c, "x", n, xm, px, xn));
  CK(xmof(c, "z", n, zm, pz, zn));
  if (c.has("expo") && c["expo"].t != Val::NUL) {
    std::vector<double> e;
    CK(vr::esvec(c, "expo", n, e));
    for (double v : e) {
      if (v <= 0) return ckstop(c, "`expo` must be positive numbers");
    }
    for (std::size_t i = 0; i < n; ++i) off[i] = std::log(e[i]);
  }
  double lv = 0.95;
  CK(vr::eslev(c, lv));
  const double mx = c.has("maxit") ? vr::adone(c["maxit"]) : 500;
  if (!(mx >= 1 && mx == std::floor(mx) && mx <= INT_MAX)) return ckstop(c, "`maxit` must be one whole number from 1");
  const bool nb = di == 1;
  const std::size_t q = sat<std::size_t>(px + pz) + (nb ? 1 : 0);
  Zid d{&y, &xm, &zm, &off, px, pz, nb, ty == 1};
  rsk::Fit f;
  rsk::zifit(d, sat<int>(mx), f);
  if (f.st) return ckstop(c, "the information matrix is not positive definite at the fit");
  const std::vector<double> &t = f.t, &v = f.v;
  const double fv = f.fv;
  const int it = f.it, rc = f.rc;
  const double zq = clab_qnorm(1 - (1 - lv) / 2);
  const std::size_t k = sat<std::size_t>(px + pz);
  std::vector<double> se;
  Val cf;
  std::vector<std::string> part(sat<std::size_t>(px), "count"), term = zinm(xn, px, "x"), tz = zinm(zn, pz, "z");
  part.resize(k, "zero");
  term.insert(term.end(), tz.begin(), tz.end());
  put(cf, "part", vstrs(part));
  put(cf, "term", vstrs(term));
  const Val wt = wtab(t, v, k, q, zq, &se);
  for (std::size_t j = 0; j < wt.k.size(); ++j) put(cf, wt.k[j].c_str(), wt.a[j]);
  const double th = nb ? std::exp(t[q - 1]) : nan(), st = nb ? std::sqrt(v[q * q - 1]) : nan();
  std::vector<double> p0(n), mu(n);
  double ez = 0, oz = 0;
  for (std::size_t i = 0; i < n; ++i) {
    double eta = off[i], ze = 0;
    for (std::size_t j = 0; j < sat<std::size_t>(px); ++j) eta += xm[j * n + i] * t[j];
    for (std::size_t j = 0; j < sat<std::size_t>(pz); ++j) ze += zm[j * n + i] * t[sat<std::size_t>(px) + j];
    const Zcp cp = zicp(y[i], eta, nb ? th : 0);
    const double pi = 1 / (1 + std::exp(-ze)), f0 = std::exp(cp.lf0);
    p0[i] = ty == 0 ? pi + (1 - pi) * f0 : 1 - pi;
    mu[i] = ty == 0 ? (1 - pi) * cp.mu : pi * cp.mu / -std::expm1(cp.lf0);
    ez += p0[i];
    oz += y[i] == 0 ? 1 : 0;
  }
  const double ll = -fv;
  Val zs;
  put(zs, "obs", vnum(oz));
  put(zs, "exp", vnum(ez));
  put(out, "coef", cf);
  put(out, "theta", nb ? vnum(th) : Val());
  put(out, "setheta", nb ? vnum(th * st) : Val());
  put(out, "thlo", nb ? vnum(std::exp(t[q - 1] - zq * st)) : Val());
  put(out, "thhi", nb ? vnum(std::exp(t[q - 1] + zq * st)) : Val());
  put(out, "alpha", nb ? vnum(1 / th) : Val());
  put(out, "cov", rows(v, q));
  put(out, "loglik", vnum(ll));
  put(out, "aic", vnum(-2 * ll + 2 * static_cast<double>(q)));
  put(out, "npar", vnum(static_cast<double>(q)));
  put(out, "p0", col(p0));
  put(out, "mu", col(mu));
  put(out, "zeros", zs);
  put(out, "n", vnum(static_cast<double>(n)));
  put(out, "dist", vstr(nb ? "negbin" : "poisson"));
  put(out, "type", vstr(ty == 0 ? "zi" : "hurdle"));
  put(out, "conv", vbool(rc == 1));
  put(out, "iter", vnum(it));
  put(out, "level", vnum(lv));
  return true;
}

// ------------------------------------------------------------- cmpreg (R/cmpreg.R)


bool cmpreg(Ctx &c, Val &out) {
  std::vector<double> y;
  CK(vr::esvec(c, "y", 0, y));
  bool any = false;
  for (double v : y) {
    if (v < 0 || v != std::floor(v)) return ckstop(c, "`y` must be whole numbers from 0");
    any = any || v > 0;
  }
  if (!any) return ckstop(c, "`y` has no events: every count is 0");
  const std::size_t n = y.size();
  std::vector<double> xm, zm, off(n, 0.0);
  std::vector<std::string> xn, zn;
  int px = 1, pz = 1;
  CK(xmof(c, "x", n, xm, px, xn));
  CK(xmof(c, "z", n, zm, pz, zn));
  if (c.has("expo") && c["expo"].t != Val::NUL) {
    std::vector<double> e;
    CK(vr::esvec(c, "expo", n, e));
    for (double v : e) {
      if (v <= 0) return ckstop(c, "`expo` must be positive numbers");
    }
    for (std::size_t i = 0; i < n; ++i) off[i] = std::log(e[i]);
  }
  double lv = 0.95;
  CK(vr::eslev(c, lv));
  const double mx = c.has("maxit") ? vr::adone(c["maxit"]) : 500;
  if (!(mx >= 1 && mx == std::floor(mx) && mx <= INT_MAX)) return ckstop(c, "`maxit` must be one whole number from 1");
  // .mdlrk() of each design, as cmpreg() in R
  for (int w = 0; w < 2; ++w) {
    vr::md::Ix bad;
    vr::md::indep(w ? zm : xm, n, sat<std::size_t>(w ? pz : px), bad);
    if (bad.empty()) continue;
    const std::vector<std::string> tn = zinm(w ? zn : xn, w ? pz : px, w ? "z" : "x");
    std::string s;
    for (std::size_t j : bad) s += (s.empty() ? "" : ", ") + tn[j];
    return ckstop(c, "column(s) %s of the design: constant, or a combination of the others", s.c_str());
  }
  const std::size_t q = sat<std::size_t>(px + pz);
  Zid d{&y, &xm, &zm, &off, px, pz, false, false};
  rsk::Fit f;
  rsk::cmfit(d, sat<int>(mx), f);
  if (f.st == 2) return ckstop(c, "the normalising sum needs more than 131072 terms");
  if (f.st) return ckstop(c, "the information matrix is not positive definite at the fit");
  const std::vector<double> &t = f.t, &v = f.v;
  const double fv = f.fv;
  const int it = f.it, rc = f.rc;
  std::vector<double> eta, nu, lz, e1, et, vr;
  cmlin(d, t.data(), eta, nu);
  cmz(eta, nu, lz, e1, et, vr);
  const double zq = clab_qnorm(1 - (1 - lv) / 2);
  Val cf;
  std::vector<std::string> part(sat<std::size_t>(px), "mu"), term = zinm(xn, px, "x"), tz = zinm(zn, pz, "z");
  part.resize(q, "nu");
  term.insert(term.end(), tz.begin(), tz.end());
  put(cf, "part", vstrs(part));
  put(cf, "term", vstrs(term));
  const Val wt = wtab(t, v, q, q, zq);
  for (std::size_t j = 0; j < wt.k.size(); ++j) put(cf, wt.k[j].c_str(), wt.a[j]);
  const double ll = -fv;
  put(out, "coef", cf);
  put(out, "nu", col(nu));
  put(out, "mean", col(e1));
  put(out, "var", col(vr));
  put(out, "cov", rows(v, q));
  put(out, "loglik", vnum(ll));
  put(out, "aic", vnum(-2 * ll + 2 * static_cast<double>(q)));
  put(out, "npar", vnum(static_cast<double>(q)));
  put(out, "n", vnum(static_cast<double>(n)));
  put(out, "conv", vbool(rc == 1));
  put(out, "iter", vnum(it));
  put(out, "level", vnum(lv));
  return true;
}

// ------------------------------------------------------------- nbmix (R/nbmix.R)


bool nbmix(Ctx &c, Val &out) {
  std::vector<double> y;
  CK(vr::esvec(c, "y", 0, y));
  bool any = false;
  for (double v : y) {
    if (v < 0 || v != std::floor(v)) return ckstop(c, "`y` must be whole numbers from 0");
    any = any || v > 0;
  }
  if (!any) return ckstop(c, "`y` has no events: every count is 0");
  const std::size_t n = y.size();
  std::vector<double> xm;
  std::vector<std::string> xn;
  int pi = 1;
  CK(xmof(c, "x", n, xm, pi, xn));
  const double kd = c.has("k") ? vr::adone(c["k"]) : 2;
  if (!(kd >= 2 && kd <= static_cast<double>(n) / 5 && kd == std::floor(kd))) {
    return ckstop(c, "`k` must be one whole number from 2 to n / 5");
  }
  std::vector<double> ex(n, 1.0), off(n, 0.0);
  if (c.has("expo") && c["expo"].t != Val::NUL) {
    CK(vr::esvec(c, "expo", n, ex));
    for (double v : ex) {
      if (v <= 0) return ckstop(c, "`expo` must be positive numbers");
    }
  }
  for (std::size_t i = 0; i < n; ++i) off[i] = std::log(ex[i]);
  const double ns = c.has("nstart") ? vr::adone(c["nstart"]) : 10;
  if (!(ns >= 1 && ns <= 1000 && ns == std::floor(ns))) return ckstop(c, "`nstart` must be one whole number from 1 to 1000");
  const double sd = c.has("seed") ? vr::adone(c["seed"]) : 1;
  if (!(sd >= 0 && sd <= 2147483647.0 && sd == std::floor(sd))) {
    return ckstop(c, "`seed` must be one whole number from 0 to 2^31 - 1");
  }
  double lv = 0.95;
  CK(vr::eslev(c, lv));
  const double mx = c.has("maxit") ? vr::adone(c["maxit"]) : 1000;
  if (!(mx >= 1 && mx == std::floor(mx) && mx <= INT_MAX)) return ckstop(c, "`maxit` must be one whole number from 1");
  const std::size_t k = static_cast<std::size_t>(kd), p = sat<std::size_t>(pi), q = p * k + 2 * k - 1;
  Nmd d{&y, &xm, &off, pi, static_cast<int>(k)};
  rsk::Fit f;
  std::vector<double> ls;
  rsk::nmfit(d, ex, sat<int>(ns), sat<int>(sd), sat<int>(mx), f, ls);
  if (f.st == 3) return ckstop(c, "no start gives a finite likelihood");
  if (f.st == 4) {
    return ckstop(c,
                  "a component reaches the Poisson boundary (mu / theta < 1e-4): its counts show no "
                  "overdispersion; fit fewer components or a Poisson model for it");
  }
  if (f.st) return ckstop(c, "the information matrix is not positive definite at the fit");
  const std::vector<double> &tt = f.t, &vv = f.v;
  const int it = f.it, rc = f.rc;
  std::vector<double> tau, mu, w, th;
  const double ll = nmll(d, tt.data(), nullptr, tau, mu, w, th);
  const double zq = clab_qnorm(1 - (1 - lv) / 2);
  Val cf;
  std::vector<double> comp, cn1;
  std::vector<std::string> term;
  const std::vector<std::string> tn = zinm(xn, pi, "x");
  for (std::size_t j = 0; j < k; ++j) {
    for (std::size_t cc = 0; cc < p; ++cc) {
      comp.push_back(static_cast<double>(j + 1));
      term.push_back(tn[cc]);
    }
    cn1.push_back(static_cast<double>(j + 1));
  }
  put(cf, "comp", col(comp));
  put(cf, "term", vstrs(term));
  const Val wt = wtab(tt, vv, p * k, q, zq);
  for (std::size_t j = 0; j < wt.k.size(); ++j) put(cf, wt.k[j].c_str(), wt.a[j]);
  std::vector<double> ts(k), tl(k), thh(k), ws(k), wl(k), wh(k);
  for (std::size_t j = 0; j < k; ++j) {
    const std::size_t ii = p * k + j;
    const double s = std::sqrt(vv[ii * q + ii]);
    ts[j] = th[j] * s;
    tl[j] = std::exp(tt[ii] - zq * s);
    thh[j] = std::exp(tt[ii] + zq * s);
    // var(w_j) = g' V_a g with g_m = w_j (delta_jm - w_m), m = 2..k
    double sv = 0;
    for (std::size_t a = 1; a < k; ++a) {
      for (std::size_t b = 1; b < k; ++b) {
        const double ga = w[j] * ((j == a ? 1 : 0) - w[a]), gb = w[j] * ((j == b ? 1 : 0) - w[b]);
        sv += ga * vv[(p * k + k + a - 1) * q + p * k + k + b - 1] * gb;
      }
    }
    ws[j] = std::sqrt(sv);
    const double sl = ws[j] / (w[j] * (1 - w[j])), lg = std::log(w[j] / (1 - w[j]));
    wl[j] = 1 / (1 + std::exp(-(lg - zq * sl)));
    wh[j] = 1 / (1 + std::exp(-(lg + zq * sl)));
  }
  Val tv, wv, pv = varr();
  put(wv, "comp", col(cn1));
  put(wv, "est", col(w));
  put(wv, "se", col(ws));
  put(wv, "lo", col(wl));
  put(wv, "hi", col(wh));
  put(tv, "comp", col(cn1));
  put(tv, "est", col(th));
  put(tv, "se", col(ts));
  put(tv, "lo", col(tl));
  put(tv, "hi", col(thh));
  std::vector<double> m1(n, 0.0), vr(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    std::vector<double> rw(k);
    double s2 = 0;
    for (std::size_t j = 0; j < k; ++j) {
      rw[j] = tau[j * n + i];
      m1[i] += mu[j * n + i] * w[j];
      s2 += mu[j * n + i] * mu[j * n + i] * (w[j] * (1 + 1 / th[j]));
    }
    vr[i] = m1[i] + s2 - m1[i] * m1[i];
    pv.a.push_back(col(rw));
  }
  put(out, "coef", cf);
  put(out, "w", wv);
  put(out, "theta", tv);
  put(out, "post", pv);
  put(out, "mean", col(m1));
  put(out, "var", col(vr));
  put(out, "cov", rows(vv, q));
  put(out, "loglik", vnum(ll));
  put(out, "aic", vnum(-2 * ll + 2 * static_cast<double>(q)));
  put(out, "bic", vnum(-2 * ll + static_cast<double>(q) * std::log(static_cast<double>(n))));
  put(out, "npar", vnum(static_cast<double>(q)));
  put(out, "n", vnum(static_cast<double>(n)));
  put(out, "k", vnum(kd));
  put(out, "conv", vbool(rc == 1));
  put(out, "iter", vnum(it));
  put(out, "level", vnum(lv));
  put(out, "starts", col(ls));
  return true;
}

// ------------------------------------------------------------- nstlgt (R/nstlgt.R)


bool nstlgt(Ctx &c, Val &out) {
  const Val &yo = c["y"];
  const std::size_t n = vlen(yo);
  bool miss = n == 0;
  for (std::size_t i = 0; i < n && !miss; ++i) miss = (yo.t == Val::ARR ? yo.a[i] : yo).t == Val::NUL;
  if (miss) return ckstop(c, "`y` must have no missing values");
  std::vector<std::string> ys;
  CK(labsof(c, "y", n, ys));
  const std::vector<std::string> lv = levs(ys);
  const std::size_t jj = lv.size();
  if (jj < 3) return ckstop(c, "`y` needs 3 categories or more");
  std::vector<int> yi(n);
  for (std::size_t i = 0; i < n; ++i) yi[i] = static_cast<int>(std::lower_bound(lv.begin(), lv.end(), ys[i], [](const std::string &a, const std::string &b) { return std::strcmp(a.c_str(), b.c_str()) < 0; }) - lv.begin());
  std::vector<double> xm;
  std::vector<std::string> xn;
  int pi = 1;
  CK(xmof(c, "x", n, xm, pi, xn));
  int r = 0;
  if (c.has("ref") && c["ref"].t != Val::NUL) {
    const Val &ro = c["ref"];
    std::string rs1;
    if (ro.t == Val::NUM && ro.n == std::floor(ro.n) && ro.n >= 1 && ro.n <= static_cast<double>(jj)) {
      r = static_cast<int>(ro.n) - 1;
    } else if (vlen(ro) == 1 && lab(ro.t == Val::ARR ? ro.a[0] : ro, rs1) &&
               std::find(lv.begin(), lv.end(), rs1) != lv.end()) {
      r = static_cast<int>(std::find(lv.begin(), lv.end(), rs1) - lv.begin());
    } else {
      return ckstop(c, "`ref` must be a category");
    }
  }
  const Val &no = c["nest"];
  if (!(no.t == Val::ARR || no.t == Val::OBJ) || no.a.empty()) return ckstop(c, "`nest` must be a list of category labels");
  std::vector<int> id(jj, -1);
  std::vector<std::string> nn;
  for (std::size_t h = 0; h < no.a.size(); ++h) {
    const Val &e = no.a[h];
    const std::size_t ne = vlen(e);
    if (ne == 0) return ckstop(c, "`nest` must name categories of `y`, each at most once");
    for (std::size_t z = 0; z < ne; ++z) {
      std::string s1;
      if (!lab(e.t == Val::ARR ? e.a[z] : e, s1)) return ckstop(c, "`nest` must name categories of `y`, each at most once");
      const auto it = std::find(lv.begin(), lv.end(), s1);
      if (it == lv.end() || id[sat<std::size_t>(it - lv.begin())] >= 0) {
        return ckstop(c, "`nest` must name categories of `y`, each at most once");
      }
      id[sat<std::size_t>(it - lv.begin())] = static_cast<int>(h);
    }
    const std::string nm1 = no.t == Val::OBJ ? no.k[h] : std::string();
    nn.push_back(nm1.empty() ? "nest" + std::to_string(h + 1) : nm1);
  }
  int m = static_cast<int>(no.a.size());
  for (std::size_t j = 0; j < jj; ++j) {
    if (id[j] < 0) {
      id[j] = m++;
      nn.push_back(lv[j]);
    }
  }
  if (m == 1) return ckstop(c, "a nest of every category does not identify its lambda");
  bool common = false;
  if (c.has("common")) {
    if (c["common"].t != Val::BOOL) return ckstop(c, "`common` must be TRUE or FALSE");
    common = c["common"].b;
  }
  double lvl = 0.95;
  CK(vr::eslev(c, lvl));
  const double mx = c.has("maxit") ? vr::adone(c["maxit"]) : 1000;
  if (!(mx >= 1 && mx == std::floor(mx) && mx <= INT_MAX)) return ckstop(c, "`maxit` must be one whole number from 1");
  std::vector<int> sz(sat<std::size_t>(m), 0), fr, lid;
  for (int v : id) ++sz[sat<std::size_t>(v)];
  for (int h = 0; h < m; ++h) {
    if (sz[sat<std::size_t>(h)] > 1) {
      fr.push_back(h);
      lid.push_back(common ? 0 : static_cast<int>(lid.size()));
    }
  }
  const int nl = fr.empty() ? 0 : lid.back() + 1;
  const std::size_t p = sat<std::size_t>(pi), qb = p * (jj - 1), q = qb + sat<std::size_t>(nl);
  Nld d{&yi, &xm, pi, static_cast<int>(jj), r, m, nl, id, fr, lid};
  rsk::Fit f;
  rsk::nlfit(d, sat<int>(mx), f);
  if (f.st) return ckstop(c, "the information matrix is not positive definite at the fit");
  const std::vector<double> &t = f.t, &v = f.v;
  const double f0 = f.f0, fv = f.fv;
  const int it = f.it, rc = f.rc;
  std::vector<double> pr;
  nlll(d, t.data(), nullptr, &pr);
  const double zq = clab_qnorm(1 - (1 - lvl) / 2);
  Val cf;
  std::vector<std::string> cat, term;
  const std::vector<std::string> tn = zinm(xn, pi, "x");
  for (std::size_t j = 0; j < jj; ++j) {
    if (static_cast<int>(j) == r) continue;
    for (std::size_t cc = 0; cc < p; ++cc) {
      cat.push_back(lv[j]);
      term.push_back(tn[cc]);
    }
  }
  put(cf, "cat", vstrs(cat));
  put(cf, "term", vstrs(term));
  const Val wt = wtab(t, v, qb, q, zq);
  for (std::size_t j = 0; j < wt.k.size(); ++j) put(cf, wt.k[j].c_str(), wt.a[j]);
  std::vector<std::string> ln;
  std::vector<double> le, ls, llo, lhi, lt, lp;
  std::vector<bool> rum;
  for (int a = 0; a < nl; ++a) {
    const std::size_t ia = qb + sat<std::size_t>(a);
    const double e = std::exp(t[ia]), s = std::sqrt(v[ia * q + ia]);
    ln.push_back(nl < static_cast<int>(fr.size()) ? "common" : nn[sat<std::size_t>(fr[sat<std::size_t>(a)])]);
    le.push_back(e);
    ls.push_back(e * s);
    llo.push_back(std::exp(t[ia] - zq * s));
    lhi.push_back(std::exp(t[ia] + zq * s));
    lt.push_back((e - 1) / (e * s));
    lp.push_back(clab_pnorm(lt.back()));
    rum.push_back(e <= 1);
  }
  Val lt0, rv = varr(), pv = varr(), ns;
  put(lt0, "nest", vstrs(ln));
  put(lt0, "est", col(le));
  put(lt0, "se", col(ls));
  put(lt0, "lo", col(llo));
  put(lt0, "hi", col(lhi));
  put(lt0, "t", col(lt));
  put(lt0, "p", col(lp));
  for (bool b : rum) rv.a.push_back(vbool(b));
  put(lt0, "rum", rv);
  for (std::size_t i = 0; i < n; ++i) {
    pv.a.push_back(col(std::vector<double>(pr.begin() + static_cast<long>(i * jj), pr.begin() + static_cast<long>((i + 1) * jj))));
  }
  for (std::size_t j = 0; j < jj; ++j) put(ns, lv[j].c_str(), vstr(nn[sat<std::size_t>(id[j])]));
  const double ll = -fv, llm = -f0, lr = 2 * (ll - llm);
  put(out, "coef", cf);
  put(out, "lambda", lt0);
  put(out, "lr", nl ? vnum(lr) : Val());
  put(out, "df", vnum(nl));
  put(out, "plr", nl ? vnum(clab_pchisq(std::max(lr, 0.0), nl, 0)) : Val());
  put(out, "llmnl", vnum(llm));
  put(out, "loglik", vnum(ll));
  put(out, "aic", vnum(-2 * ll + 2 * static_cast<double>(q)));
  put(out, "npar", vnum(static_cast<double>(q)));
  put(out, "prob", pv);
  put(out, "nests", ns);
  put(out, "cov", rows(v, q));
  put(out, "n", vnum(static_cast<double>(n)));
  put(out, "conv", vbool(rc == 1));
  put(out, "iter", vnum(it));
  put(out, "level", vnum(lvl));
  return true;
}

// ------------------------------------------------------------- mxlgt (R/mxlgt.R)


bool mxlgt(Ctx &c, Val &out) {
  const Val &yo = c["y"];
  const std::size_t n = vlen(yo);
  bool miss = n == 0;
  for (std::size_t i = 0; i < n && !miss; ++i) miss = (yo.t == Val::ARR ? yo.a[i] : yo).t == Val::NUL;
  if (miss) return ckstop(c, "`y` must have no missing values");
  std::vector<std::string> ys;
  CK(labsof(c, "y", n, ys));
  const std::vector<std::string> lv = levs(ys);
  const std::size_t jj = lv.size();
  if (jj < 3) return ckstop(c, "`y` needs 3 categories or more");
  std::vector<int> yi(n);
  for (std::size_t i = 0; i < n; ++i) yi[i] = static_cast<int>(std::find(lv.begin(), lv.end(), ys[i]) - lv.begin());
  if (!c.has("x") || c["x"].t == Val::NUL) return ckstop(c, "`x` is needed to fit `x`");
  std::vector<double> xm;
  std::vector<std::string> xn;
  int pi = 1;
  CK(xmof(c, "x", n, xm, pi, xn));
  const std::size_t p = sat<std::size_t>(pi);
  const std::vector<std::string> tn = zinm(xn, pi, "x");
  const Val &ro = c["rand"];
  std::vector<std::size_t> rc;
  for (std::size_t z = 0; z < vlen(ro); ++z) {
    const Val &e = ro.t == Val::ARR ? ro.a[z] : ro;
    const auto it = e.t == Val::STR ? std::find(tn.begin(), tn.end(), e.s) : tn.end();
    if (it == tn.end() || std::find(rc.begin(), rc.end(), sat<std::size_t>(it - tn.begin())) != rc.end()) {
      return ckstop(c, "`rand` must name columns of `x`");
    }
    rc.push_back(sat<std::size_t>(it - tn.begin()));
  }
  if (rc.empty()) return ckstop(c, "`rand` must name columns of `x`");
  std::vector<std::string> dsv{"n"};
  if (c.has("dist")) {
    const Val &dv = c["dist"];
    dsv.clear();
    for (std::size_t z = 0; z < vlen(dv); ++z) {
      const Val &e = dv.t == Val::ARR ? dv.a[z] : dv;
      if (e.t != Val::STR || (e.s != "n" && e.s != "ln")) return ckstop(c, "`dist` must be \"n\" or \"ln\" for each `rand` term");
      dsv.push_back(e.s);
    }
    if (dsv.empty()) return ckstop(c, "`dist` must be \"n\" or \"ln\" for each `rand` term");
  }
  // recycle to rand, then sort both by column position
  std::vector<std::size_t> ord(rc.size());
  for (std::size_t h = 0; h < ord.size(); ++h) ord[h] = h;
  std::stable_sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return rc[a] < rc[b]; });
  std::vector<std::size_t> rcs;
  std::vector<std::string> ds;
  for (std::size_t h : ord) {
    rcs.push_back(rc[h]);
    ds.push_back(dsv[h % dsv.size()]);
  }
  int r = 0;
  if (c.has("ref") && c["ref"].t != Val::NUL) {
    const Val &rf = c["ref"];
    std::string s1;
    if (rf.t == Val::NUM && rf.n == std::floor(rf.n) && rf.n >= 1 && rf.n <= static_cast<double>(jj)) {
      r = static_cast<int>(rf.n) - 1;
    } else if (vlen(rf) == 1 && lab(rf.t == Val::ARR ? rf.a[0] : rf, s1) && std::find(lv.begin(), lv.end(), s1) != lv.end()) {
      r = static_cast<int>(std::find(lv.begin(), lv.end(), s1) - lv.begin());
    } else {
      return ckstop(c, "`ref` must be a category");
    }
  }
  const double nd0 = c.has("ndraw") ? vr::adone(c["ndraw"]) : 100;
  if (!(nd0 >= 10 && nd0 <= 10000 && nd0 == std::floor(nd0))) return ckstop(c, "`ndraw` must be one whole number from 10 to 10000");
  double lvl = 0.95;
  CK(vr::eslev(c, lvl));
  const double mx = c.has("maxit") ? vr::adone(c["maxit"]) : 1000;
  if (!(mx >= 1 && mx == std::floor(mx) && mx <= INT_MAX)) return ckstop(c, "`maxit` must be one whole number from 1");
  const std::size_t rr = static_cast<std::size_t>(nd0), nr = rcs.size(), nd = (jj - 1) * nr;
  Mxd d{&yi, &xm, n, p, jj, rr, r, rcs, {}, {}};
  for (const std::string &s1 : ds) d.ln.push_back(s1 == "ln");
  rsk::mxdraw(d);
  rsk::Fit f;
  rsk::mxfit(d, sat<int>(mx), f);
  if (f.st) return ckstop(c, "the information matrix is not positive definite at the fit");
  const std::size_t qb = (jj - 1) * p, q = qb + nd;
  const std::vector<double> &t = f.t, &v = f.v;
  const double f0 = f.f0, fv = f.fv;
  const int it = f.it, rc1 = f.rc;
  std::vector<double> pr;
  mxll(d, t.data(), nullptr, &pr);
  const double zq = clab_qnorm(1 - (1 - lvl) / 2);
  std::vector<std::string> cat, term, ty, dl;
  for (std::size_t j = 0; j < jj; ++j) {
    if (static_cast<int>(j) == r) continue;
    for (std::size_t cc = 0; cc < p; ++cc) {
      cat.push_back(lv[j]);
      term.push_back(tn[cc]);
      const auto h = std::find(rcs.begin(), rcs.end(), cc);
      ty.push_back(h == rcs.end() ? "fixed" : "mean");
      dl.push_back(h == rcs.end() ? "" : ds[sat<std::size_t>(h - rcs.begin())]);
    }
  }
  std::vector<std::string> dcat, dterm, ddist;
  std::vector<double> dmean, dsd, dpos;
  std::size_t a1 = 0;
  for (std::size_t j = 0; j < jj; ++j) {
    if (static_cast<int>(j) == r) continue;
    for (std::size_t h = 0; h < nr; ++h) {
      cat.push_back(lv[j]);
      term.push_back(tn[rcs[h]]);
      ty.push_back("sd");
      dl.push_back(ds[h]);
      const double mu = t[a1 * p + rcs[h]], sg = std::fabs(t[qb + a1 * nr + h]), em = std::exp(mu + sg * sg / 2);
      dcat.push_back(lv[j]);
      dterm.push_back(tn[rcs[h]]);
      ddist.push_back(ds[h]);
      dmean.push_back(d.ln[h] ? em : mu);
      dsd.push_back(d.ln[h] ? em * std::sqrt(std::expm1(sg * sg)) : sg);
      dpos.push_back(d.ln[h] ? 1.0 : clab_pnorm(mu / sg));
    }
    ++a1;
  }
  Val cf, dst, pv = varr();
  put(cf, "cat", vstrs(cat));
  put(cf, "term", vstrs(term));
  put(cf, "type", vstrs(ty));
  put(cf, "dist", vstrs(dl));
  const Val wt = wtab(t, v, q, q, zq);
  for (std::size_t j = 0; j < wt.k.size(); ++j) put(cf, wt.k[j].c_str(), wt.a[j]);
  put(dst, "cat", vstrs(dcat));
  put(dst, "term", vstrs(dterm));
  put(dst, "dist", vstrs(ddist));
  put(dst, "mean", col(dmean));
  put(dst, "sd", col(dsd));
  put(dst, "pos", col(dpos));
  for (std::size_t i = 0; i < n; ++i) {
    pv.a.push_back(col(std::vector<double>(pr.begin() + static_cast<long>(i * jj), pr.begin() + static_cast<long>((i + 1) * jj))));
  }
  const double ll = -fv;
  put(out, "coef", cf);
  put(out, "dstat", dst);
  put(out, "loglik", vnum(ll));
  put(out, "llmnl", vnum(-f0));
  put(out, "aic", vnum(-2 * ll + 2 * static_cast<double>(q)));
  put(out, "npar", vnum(static_cast<double>(q)));
  put(out, "prob", pv);
  put(out, "cov", rows(v, q));
  put(out, "ndraw", vnum(nd0));
  put(out, "n", vnum(static_cast<double>(n)));
  put(out, "conv", vbool(rc1 == 1));
  put(out, "iter", vnum(it));
  put(out, "level", vnum(lvl));
  return true;
}

// @@NEXT@@

}  // namespace rs
