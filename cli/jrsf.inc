// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// Road safety (R/pexcs.R and the files named at each entry): network
// screening by proportions and along routes, before-after evaluation with
// a comparison group and by shift of proportions, the predictive method,
// economic appraisal, cumulative residuals, surrogate measures and extreme
// values. Each entry mirrors the R function of its name: the same checks
// in the same order with the same words, and the same formulas in the same
// order of operations.

namespace rs {

// ------------------------------------------------------------- shared

inline bool numv(Ctx &c, const char *nm, Nv &d, double mn = -HUGE_VAL, bool pos = false, bool whole = false) {
  return cknum(c, c[nm], nm, d, false, mn, HUGE_VAL, pos, whole);
}

inline Val col(const std::vector<double> &x) { return vnums(x); }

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

// @@NEXT@@

}  // namespace rs
