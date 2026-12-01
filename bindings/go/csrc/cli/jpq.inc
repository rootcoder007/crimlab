// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Policy evaluation and heterogeneous effects (R/polval.R, R/blproj.R,
// R/cateq.R, R/catcal.R, R/ratetc.R, R/poltr.R, R/cstcrv.R, R/cfrst.R,
// R/ctrhon.R, R/mcnnm.R; the causal forest of src/cfr.cpp), with the
// checks of R in their words. R's own draws (sample.int(), rnorm() and
// sample() after set.seed()) are made by svk::rng, which draws as R does,
// so the half-sample errors, the step-down null, the random training rows
// and the folds agree with R for seeds of the int range (R also takes
// seeds up to 2^53, which are refused here).

namespace pq {

inline std::size_t sz(int i) { return static_cast<std::size_t>(i); }

// R's pol + 0: true and false as 1 and 0, at any depth.
inline Val b2n(const Val &o) {
  if (o.t == Val::BOOL) return vnum(o.b ? 1.0 : 0.0);
  Val r = o;
  for (Val &e : r.a) e = b2n(e);
  return r;
}

inline bool ismat(const Val &o) { return o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR; }

inline double mean(const std::vector<double> &x) { return nmean(x.data(), x.size()); }

// var() with divisor n - 1; NA for fewer than two values.
inline double var(const std::vector<double> &x) {
  if (x.size() < 2) return NA;
  const double m = mean(x);
  double s = 0;
  for (double v : x) s += (v - m) * (v - m);
  return s / static_cast<double>(x.size() - 1);
}
inline double sd(const std::vector<double> &x) {
  const double v = var(x);
  return std::isnan(v) ? NA : std::sqrt(v);
}

// .pqlv()
inline bool lvl(Ctx &c, double &lv) {
  Nv d;
  CK(cknumd(c, "level", 0.95, d));
  lv = d[0];
  if (lv <= 0 || lv >= 1) return ckstop(c, "`level` must be above 0 and below 1");
  return true;
}

// .pqvec(): one number per row, or one for every row (a matrix is read
// by column, as.vector()).
inline bool vec(Ctx &c, const Val &o, const char *w, int n, std::vector<double> &v) {
  Nv d;
  CK(cknum(c, o, w, d, false));
  v = d.v;
  if (v.size() == 1) v.assign(sz(n), d[0]);
  if (sat<int>(v.size()) != n) return ckstop(c, "`%s` must have one value or one per observation, %d", w, n);
  return true;
}

// The score matrix (column-major n x a) of .pqsc().
struct Sc {
  std::vector<double> g;
  int n = 0, a = 0;
  double at(int i, int k) const { return g[sz(k) * sz(n) + sz(i)]; }
};

// .pqdml(): the scores of a dmlx(arm = TRUE) result given as `score` (an
// object with psia and psib), else `score` itself; nul when it has none.
inline const Val &scin(Ctx &c) {
  const Val &o = c["score"];
  if (o.t != Val::OBJ) return o;
  bool ps = false, pb = false;
  for (std::size_t i = 0; i < o.k.size(); ++i) {
    ps = ps || o.k[i] == "psia";
    pb = pb || o.k[i] == "psib";
  }
  if (!ps || !pb) return o;
  for (std::size_t i = 0; i < o.k.size(); ++i) {
    if (o.k[i] == "score" && ismat(o.a[i])) return o.a[i];
  }
  return nul;
}

inline bool scok(Ctx &c) {
  if (!c.has("score") || scin(c).t != Val::NUL) return true;
  return ckstop(c, "`score` from dmlx() must come from `arm = TRUE` with the average effect (\"irm\" with \"ate\", "
                   "\"aipw\", \"tmle\")");
}

inline bool sc(Ctx &c, Sc &s, int mina = 2) {
  CK(scok(c));
  if (c.has("score")) {
    const Val &o = scin(c);
    int dim[2] = {-1, -1};
    if (!ismat(o) || !shape(o, 2, dim, 0) || dim[1] < mina) {
      return ckstop(c, "`score` must be a numeric matrix with one row per observation and one column per action, "
                       "at least two");
    }
    Nv d;
    CK(cknum(c, o, "score", d, false));
    s.g = d.v;
    s.n = d.nr;
    s.a = d.nc;
    return true;
  }
  Nv y, d;
  CK(cknum(c, c["y"], "y", y, false));
  const int n = sat<int>(y.n());
  CK(cknum(c, c["d"], "d", d, false));
  if (sat<int>(d.n()) != n) return ckstop(c, "`d` must have one value per value of `y`");
  for (double v : d.v) {
    if (v != 0 && v != 1) return ckstop(c, "`d` must be 0 or 1");
  }
  if (!c.has("m1") || !c.has("m0") || !c.has("ps")) {
    return ckstop(c, "`m1`, `m0` and `ps` must all be given, or `score`");
  }
  std::vector<double> m1, m0, ps;
  CK(vec(c, c["m1"], "m1", n, m1));
  CK(vec(c, c["m0"], "m0", n, m0));
  CK(vec(c, c["ps"], "ps", n, ps));
  for (double p : ps) {
    if (p <= 0 || p >= 1) return ckstop(c, "`ps` must be above 0 and below 1");
  }
  s.n = n;
  s.a = 2;
  s.g.assign(2 * sz(n), 0.0);
  for (int i = 0; i < n; ++i) {
    s.g[sz(i)] = m0[sz(i)] + (1 - d[sz(i)]) * (y[sz(i)] - m0[sz(i)]) / (1 - ps[sz(i)]);
    s.g[sz(n) + sz(i)] = m1[sz(i)] + d[sz(i)] * (y[sz(i)] - m1[sz(i)]) / ps[sz(i)];
  }
  return true;
}

// .pqdf(): the effect score of each row.
inline bool df(Ctx &c, std::vector<double> &g) {
  CK(scok(c));
  if (c.has("score") && !ismat(scin(c))) {
    Nv d;
    CK(cknum(c, scin(c), "score", d, false));
    g = d.v;
    return true;
  }
  Sc s;
  CK(sc(c, s));
  if (s.a != 2) return ckstop(c, "`score` must have two columns (untreated, treated) or be a vector of effect scores");
  g.resize(sz(s.n));
  for (int i = 0; i < s.n; ++i) g[sz(i)] = s.at(i, 1) - s.at(i, 0);
  return true;
}

// .pqx(): a numeric design, column-major, with names; n rows unless n < 0.
inline bool xmat(Ctx &c, const Val &o, const char *w, int n, std::vector<double> &x, int &nr, int &p,
                 std::vector<std::string> &nm) {
  nm.clear();
  Val m = b2n(o);
  if (m.t == Val::OBJ) {
    for (std::size_t j = 0; j < o.a.size(); ++j) {
      bool lg = false;
      const Val &cj = o.a[j];
      const bool num = isnum(cj);
      jcls(cj, lg);
      if (!num && !lg) return ckstop(c, "column `%s` of `%s` is not numeric: code it as numbers", o.k[j].c_str(), w);
    }
    nm = o.k;
    Val rows = varr();
    std::size_t nrow = m.a.empty() ? 0 : (m.a[0].t == Val::ARR ? m.a[0].a.size() : 1);
    for (std::size_t i = 0; i < nrow; ++i) {
      Val r = varr();
      for (const Val &cj : m.a) r.a.push_back(cj.t == Val::ARR ? (i < cj.a.size() ? cj.a[i] : Val()) : cj);
      rows.a.push_back(r);
    }
    m = rows;
  }
  Nv d;
  CK(cknum(c, m, w, d, false));
  x = d.v;
  if (d.nr >= 0) {
    nr = d.nr;
    p = d.nc;
  } else {
    nr = sat<int>(d.n());
    p = 1;
  }
  if (n >= 0 && nr != n) return ckstop(c, "`%s` must have one row per observation, %d", w, n);
  if (nm.empty()) {
    for (int j = 0; j < p; ++j) nm.push_back(std::string(w) + std::to_string(j + 1));
  }
  return true;
}

// .pqci() as a data frame; NA where not test.
inline Val ci(const Val &term, const std::vector<double> &e, const std::vector<double> &s, double lv,
              const std::vector<int> &test, bool zp = true) {
  const double q = clab_qnorm(1 - (1 - lv) / 2);
  std::vector<double> lo, hi, z, p;
  for (std::size_t i = 0; i < e.size(); ++i) {
    const bool na = std::isnan(e[i]) || std::isnan(s[i]);
    lo.push_back(na ? NA : e[i] - q * s[i]);
    hi.push_back(na ? NA : e[i] + q * s[i]);
    const double zz = test[i] && !na ? e[i] / s[i] : NA;
    z.push_back(zz);
    p.push_back(std::isnan(zz) ? NA : 2 * clab_pnorm(-std::fabs(zz)));
  }
  Frame f;
  f.add("term", term);
  f.num("est", e);
  f.num("se", s);
  f.num("lo", lo);
  f.num("hi", hi);
  if (zp) {
    f.num("z", z);
    f.num("p", p);
  }
  return f.o;
}

// .pqfold(): folds as 1..K by the sorted distinct values; labels by first
// appearance.
inline bool folds(Ctx &c, const Val &o, int n, std::vector<int> &f) {
  if (o.t == Val::NUL) {
    f.assign(sz(n), 1);
    return true;
  }
  std::vector<double> v;
  if (o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::STR) {
    std::vector<std::string> u;
    for (const Val &e : o.a) {
      const std::string s = e.t == Val::STR ? e.s : "";
      auto it = std::find(u.begin(), u.end(), s);
      if (it == u.end()) {
        u.push_back(s);
        v.push_back(static_cast<double>(u.size()));
      } else {
        v.push_back(static_cast<double>(it - u.begin() + 1));
      }
    }
  } else {
    Nv d;
    CK(cknum(c, o, "fold", d, false));
    v = d.v;
  }
  if (sat<int>(v.size()) != n) return ckstop(c, "`fold` must have one value per observation, %d", n);
  std::vector<double> u = v;
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  f.resize(v.size());
  for (std::size_t i = 0; i < v.size(); ++i) {
    f[i] = sat<int>(std::lower_bound(u.begin(), u.end(), v[i]) - u.begin()) + 1;
  }
  return true;
}

// .ckseed() over the int range.
inline bool rseed(Ctx &c, double def, int &s) {
  double v = def;
  if (c.has("seed")) {
    v = val1(c["seed"]);
    if (c["seed"].t == Val::BOOL || !std::isfinite(v) || v != std::nearbyint(v) || v < -2147483647.0 ||
        v >= 9007199254740992.0) {
      return ckstop(c, "`seed` must be a single whole number from -2147483647 to 2^53 - 1");
    }
  }
  if (v > 2147483647.0) return ckstop(c, "`seed` above 2147483647 is not supported outside R");
  s = sat<int>(v);
  return true;
}

// sample.int(n, k) without replacement, as R draws it.
inline std::vector<int> sample(svk::rng &g, int n, int k) {
  std::vector<int> x(sz(n)), y(sz(k));
  for (int i = 0; i < n; ++i) x[sz(i)] = i;
  int m = n;
  for (int i = 0; i < k; ++i) {
    const int j = static_cast<int>(g.index(m));
    y[sz(i)] = x[sz(j)];
    x[sz(j)] = x[sz(--m)];
  }
  return y;
}

// .pqols(): least squares with the HC3 covariance; x column-major n x p.
struct Ols {
  std::vector<double> b, v, se, u, h;
  int df = 0;
};
inline bool ols(Ctx &c, const std::vector<double> &x, int n, int p, const std::vector<std::string> &nm,
                const std::vector<double> &y, Ols &o) {
  if (n <= p) return ckstop(c, "%d rows cannot fit %d coefficients: more rows are needed", n, p);
  // Gram-Schmidt with the column rotation of LINPACK's dqrdc2 (tol 1e-10)
  std::vector<int> act(sz(p));
  for (int j = 0; j < p; ++j) act[sz(j)] = j;
  std::vector<double> q(sz(n) * sz(p)), r(sz(p) * sz(p), 0.0);
  int l = 0, lup = p;
  while (l < lup) {
    const int j = act[sz(l)];
    std::vector<double> v(x.begin() + static_cast<std::ptrdiff_t>(sz(j) * sz(n)),
                          x.begin() + static_cast<std::ptrdiff_t>(sz(j + 1) * sz(n)));
    double n0 = 0;
    for (double e : v) n0 += e * e;
    std::vector<double> rc(sz(l));
    for (int k = 0; k < l; ++k) {
      double s = 0;
      for (int i = 0; i < n; ++i) s += q[sz(k) * sz(n) + sz(i)] * v[sz(i)];
      rc[sz(k)] = s;
      for (int i = 0; i < n; ++i) v[sz(i)] -= s * q[sz(k) * sz(n) + sz(i)];
    }
    double n1 = 0;
    for (double e : v) n1 += e * e;
    if (!(std::sqrt(n1) > 1e-10 * std::sqrt(n0))) {
      act.erase(act.begin() + l);
      act.insert(act.begin() + (lup - 1), j);
      --lup;
      continue;
    }
    const double nn = std::sqrt(n1);
    for (int k = 0; k < l; ++k) r[sz(l) * sz(p) + sz(k)] = rc[sz(k)];
    r[sz(l) * sz(p) + sz(l)] = nn;
    for (int i = 0; i < n; ++i) q[sz(l) * sz(n) + sz(i)] = v[sz(i)] / nn;
    ++l;
  }
  if (lup < p) return ckstop(c, "column `%s` is constant or a combination of the others", nm[sz(act[sz(lup)])].c_str());
  // r (p x p, column-major, upper) in the order act: here act is 0..p-1
  // since every column was kept in place
  std::vector<double> qy(sz(p), 0.0);
  for (int k = 0; k < p; ++k) {
    for (int i = 0; i < n; ++i) qy[sz(k)] += q[sz(k) * sz(n) + sz(i)] * y[sz(i)];
  }
  // ri = r^-1 (upper)
  std::vector<double> ri(sz(p) * sz(p), 0.0);
  for (int j = 0; j < p; ++j) {
    ri[sz(j) * sz(p) + sz(j)] = 1 / r[sz(j) * sz(p) + sz(j)];
    for (int i = j - 1; i >= 0; --i) {
      double s = 0;
      for (int k = i + 1; k <= j; ++k) s += r[sz(k) * sz(p) + sz(i)] * ri[sz(j) * sz(p) + sz(k)];
      ri[sz(j) * sz(p) + sz(i)] = -s / r[sz(i) * sz(p) + sz(i)];
    }
  }
  o.b.assign(sz(p), 0.0);
  for (int i = 0; i < p; ++i) {
    for (int k = i; k < p; ++k) o.b[sz(i)] += ri[sz(k) * sz(p) + sz(i)] * qy[sz(k)];
  }
  o.u.assign(sz(n), 0.0);
  o.h.assign(sz(n), 0.0);
  for (int i = 0; i < n; ++i) {
    double f = 0;
    for (int j = 0; j < p; ++j) {
      f += x[sz(j) * sz(n) + sz(i)] * o.b[sz(j)];
      o.h[sz(i)] += q[sz(j) * sz(n) + sz(i)] * q[sz(j) * sz(n) + sz(i)];
    }
    o.u[sz(i)] = y[sz(i)] - f;
  }
  for (int i = 0; i < n; ++i) {
    if (o.h[sz(i)] > 1 - 1e-10) {
      int w = 0;
      for (int k = 1; k < n; ++k) {
        if (o.h[sz(k)] > o.h[sz(w)]) w = k;
      }
      return ckstop(c, "row %d alone determines a coefficient (leverage 1): HC3 is not defined", w + 1);
    }
  }
  // xi = ri ri'; meat = sum_i w_i^2 x_i x_i'
  std::vector<double> xi(sz(p) * sz(p), 0.0), mt(sz(p) * sz(p), 0.0);
  for (int a = 0; a < p; ++a) {
    for (int b = 0; b < p; ++b) {
      double s = 0;
      for (int k = std::max(a, b); k < p; ++k) s += ri[sz(k) * sz(p) + sz(a)] * ri[sz(k) * sz(p) + sz(b)];
      xi[sz(b) * sz(p) + sz(a)] = s;
    }
  }
  for (int i = 0; i < n; ++i) {
    const double w = o.u[sz(i)] / (1 - o.h[sz(i)]);
    for (int a = 0; a < p; ++a) {
      for (int b = 0; b < p; ++b) {
        mt[sz(b) * sz(p) + sz(a)] += w * w * x[sz(a) * sz(n) + sz(i)] * x[sz(b) * sz(n) + sz(i)];
      }
    }
  }
  std::vector<double> t1(sz(p) * sz(p), 0.0);
  o.v.assign(sz(p) * sz(p), 0.0);
  for (int a = 0; a < p; ++a) {
    for (int b = 0; b < p; ++b) {
      for (int k = 0; k < p; ++k) t1[sz(b) * sz(p) + sz(a)] += xi[sz(k) * sz(p) + sz(a)] * mt[sz(b) * sz(p) + sz(k)];
    }
  }
  for (int a = 0; a < p; ++a) {
    for (int b = 0; b < p; ++b) {
      for (int k = 0; k < p; ++k) o.v[sz(b) * sz(p) + sz(a)] += t1[sz(k) * sz(p) + sz(a)] * xi[sz(b) * sz(p) + sz(k)];
    }
  }
  o.se.resize(sz(p));
  for (int j = 0; j < p; ++j) o.se[sz(j)] = std::sqrt(o.v[sz(j) * sz(p) + sz(j)]);
  o.df = n - p;
  return true;
}

// The coefficient table of blproj() (two-sided p) and catcal() (one-sided).
inline Val coefs(const std::vector<std::string> &nm, const Ols &o, double lv, bool one) {
  const double q = clab_qt(1 - (1 - lv) / 2, o.df, 1);
  std::vector<double> t, p, lo, hi;
  for (std::size_t j = 0; j < nm.size(); ++j) {
    t.push_back(o.b[j] / o.se[j]);
    p.push_back(one ? clab_pt(t.back(), o.df, 0) : 2 * clab_pt(-std::fabs(t.back()), o.df, 1));
    lo.push_back(o.b[j] - q * o.se[j]);
    hi.push_back(o.b[j] + q * o.se[j]);
  }
  Frame f;
  f.str("term", nm);
  f.num("est", o.b);
  f.num("se", o.se);
  f.num("t", t);
  f.num("p", p);
  f.num("lo", lo);
  f.num("hi", hi);
  return f.o;
}

// .pqcs(): the cost of each action at each row, column-major n x a.
inline bool costs(Ctx &c, double def, int n, int a, std::vector<double> &cs) {
  Val dv = vnum(def);
  const Val &o = c.has("cost") ? c["cost"] : dv;
  Nv d;
  CK(cknum(c, o, "cost", d, false));
  if (d.nr >= 0) {
    if (d.nr != n || d.nc != a) return ckstop(c, "`cost` as a matrix must have %d rows and %d columns", n, a);
    cs = d.v;
    return true;
  }
  cs.assign(sz(n) * sz(a), 0.0);
  if (a == 2) {
    std::vector<double> v;
    CK(vec(c, o, "cost", n, v));
    std::copy(v.begin(), v.end(), cs.begin() + n);
    return true;
  }
  std::vector<double> v = d.v;
  if (v.size() == 1) v.assign(sz(a), d[0]);
  if (sat<int>(v.size()) != a) return ckstop(c, "`cost` must be one number, one per action (%d) or a matrix", a);
  for (int k = 0; k < a; ++k) std::fill(cs.begin() + static_cast<std::ptrdiff_t>(k) * n, cs.begin() + static_cast<std::ptrdiff_t>(k + 1) * n, v[sz(k)]);
  return true;
}

// .pqpm(): a policy as action probabilities, column-major n x a.
inline bool polm(Ctx &c, const Val &o0, const char *w, int n, int a, std::vector<double> &pm, bool flat = false) {
  Val o = b2n(o0);
  Nv d;
  CK(cknum(c, o, w, d, false));
  if (d.nr >= 0 && !flat) {
    if (d.nr != n || d.nc != a) return ckstop(c, "`%s` as a matrix must have %d rows and %d columns", w, n, a);
    for (int i = 0; i < n; ++i) {
      double s = 0;
      bool neg = false;
      for (int k = 0; k < a; ++k) {
        s += d.v[sz(k) * sz(n) + sz(i)];
        neg = neg || d.v[sz(k) * sz(n) + sz(i)] < 0;
      }
      if (neg || std::fabs(s - 1) > 1e-8) return ckstop(c, "the rows of `%s` must be probabilities summing to 1", w);
    }
    pm = d.v;
    return true;
  }
  Val f = o;
  if (d.nr >= 0) f = vnums(d.v);
  std::vector<double> p;
  CK(vec(c, f, w, n, p));
  pm.assign(sz(n) * sz(a), 0.0);
  if (a == 2) {
    for (double v : p) {
      if (v < 0 || v > 1) return ckstop(c, "`%s` must be between 0 and 1", w);
    }
    for (int i = 0; i < n; ++i) {
      pm[sz(i)] = 1 - p[sz(i)];
      pm[sz(n) + sz(i)] = p[sz(i)];
    }
    return true;
  }
  for (double v : p) {
    if (v != std::round(v) || v < 1 || v > a) return ckstop(c, "`%s` must be an action from 1 to %d, or a matrix", w, a);
  }
  for (int i = 0; i < n; ++i) pm[sz(sat<int>(p[sz(i)]) - 1) * sz(n) + sz(i)] = 1;
  return true;
}

inline Val strs(std::initializer_list<const char *> s) {
  std::vector<std::string> v;
  for (const char *e : s) v.push_back(e);
  return vstrs(v);
}

}  // namespace pq

// polval()
bool polval(Ctx &c, Val &out) {
  using namespace pq;
  double lv = 0;
  CK(lvl(c, lv));
  const bool two = c.has("pol2");
  const bool scm = c.has("m1") || c.has("m0") || c.has("ps") || c.has("score");
  std::vector<double> est, se;
  int n = 0;
  Val cells;
  if (scm) {
    Sc s;
    CK(sc(c, s));
    n = s.n;
    std::vector<double> cs;
    CK(costs(c, 0, n, s.a, cs));
    for (std::size_t i = 0; i < s.g.size(); ++i) s.g[i] -= cs[i];
    std::vector<std::vector<double>> pm(1);
    CK(polm(c, c["pol"], "pol", n, s.a, pm[0]));
    if (two) {
      pm.emplace_back();
      CK(polm(c, c["pol2"], "pol2", n, s.a, pm[1]));
    }
    std::vector<std::vector<double>> v;
    for (const auto &p : pm) {
      std::vector<double> u(sz(n), 0.0);
      for (int k = 0; k < s.a; ++k) {
        for (int i = 0; i < n; ++i) u[sz(i)] += p[sz(k) * sz(n) + sz(i)] * s.at(i, k);
      }
      v.push_back(u);
    }
    if (two) {
      std::vector<double> u(sz(n));
      for (int i = 0; i < n; ++i) u[sz(i)] = v[0][sz(i)] - v[1][sz(i)];
      v.push_back(u);
    }
    for (const auto &u : v) {
      est.push_back(mean(u));
      se.push_back(sd(u) / std::sqrt(static_cast<double>(n)));
    }
  } else {
    Nv y;
    CK(cknum(c, c["y"], "y", y, false));
    n = sat<int>(y.n());
    std::vector<double> d;
    CK(vec(c, c["d"], "d", n, d));
    for (double e : d) {
      if (e != 0 && e != 1) return ckstop(c, "`d` must be 0 or 1");
    }
    std::vector<std::vector<double>> pv(1);
    std::vector<double> pm;
    CK(polm(c, c["pol"], "pol", n, 2, pm, true));
    pv[0].assign(pm.begin() + n, pm.end());
    if (two) {
      CK(polm(c, c["pol2"], "pol2", n, 2, pm, true));
      pv.emplace_back(pm.begin() + n, pm.end());
    }
    std::vector<double> cs;
    CK(costs(c, 0, n, 2, cs));
    cs.erase(cs.begin(), cs.begin() + n);
    // cells of equal (pol, pol2), in order of first appearance
    std::vector<int> cl(sz(n));
    std::vector<int> first;
    for (int i = 0; i < n; ++i) {
      int f = -1;
      for (std::size_t g = 0; g < first.size() && f < 0; ++g) {
        bool eq = true;
        for (const auto &p : pv) eq = eq && p[sz(first[g])] == p[sz(i)];
        if (eq) f = sat<int>(g);
      }
      if (f < 0) {
        f = sat<int>(first.size());
        first.push_back(i);
      }
      cl[sz(i)] = f;
    }
    const int nc = sat<int>(first.size());
    std::vector<std::vector<double>> y1(sz(nc)), y0(sz(nc));
    std::vector<double> sh(sz(nc), 0.0);
    for (int i = 0; i < n; ++i) {
      (d[sz(i)] == 1 ? y1 : y0)[sz(cl[sz(i)])].push_back(y[sz(i)]);
      sh[sz(cl[sz(i)])] += 1.0 / n;
    }
    std::vector<double> n1, n0, m1, m0, v1, v0;
    for (int g = 0; g < nc; ++g) {
      n1.push_back(static_cast<double>(y1[sz(g)].size()));
      n0.push_back(static_cast<double>(y0[sz(g)].size()));
      m1.push_back(y1[sz(g)].empty() ? NA : mean(y1[sz(g)]));
      m0.push_back(y0[sz(g)].empty() ? NA : mean(y0[sz(g)]));
      v1.push_back(var(y1[sz(g)]) / n1.back());
      v0.push_back(var(y0[sz(g)]) / n0.back());
    }
    // the share of each cell recomputed as tabulate() / n
    for (int g = 0; g < nc; ++g) sh[sz(g)] = (n1[sz(g)] + n0[sz(g)]) / n;
    std::vector<std::vector<double>> pc;
    for (const auto &p : pv) {
      std::vector<double> e;
      for (int g = 0; g < nc; ++g) e.push_back(p[sz(first[sz(g)])]);
      pc.push_back(e);
    }
    auto lin = [&](const std::vector<double> &c1, const std::vector<double> &c0, double &e, double &s) {
      for (int g = 0; g < nc; ++g) {
        if ((c1[sz(g)] != 0 && n1[sz(g)] < 2) || (c0[sz(g)] != 0 && n0[sz(g)] < 2)) {
          return ckstop(c, "a group of rows with one value of the policy has fewer than two rows in an arm it needs");
        }
      }
      e = 0;
      s = 0;
      for (int g = 0; g < nc; ++g) {
        const double a1 = c1[sz(g)] == 0 ? 0 : c1[sz(g)] * m1[sz(g)];
        const double a0 = c0[sz(g)] == 0 ? 0 : c0[sz(g)] * m0[sz(g)];
        const double b1 = c1[sz(g)] == 0 ? 0 : c1[sz(g)] * c1[sz(g)] * v1[sz(g)];
        const double b0 = c0[sz(g)] == 0 ? 0 : c0[sz(g)] * c0[sz(g)] * v0[sz(g)];
        e += sh[sz(g)] * (a1 + a0);
        s += sh[sz(g)] * sh[sz(g)] * (b1 + b0);
      }
      s = std::sqrt(s);
      return true;
    };
    for (std::size_t k = 0; k < pv.size(); ++k) {
      std::vector<double> q0(sz(nc));
      for (int g = 0; g < nc; ++g) q0[sz(g)] = 1 - pc[k][sz(g)];
      double e = 0, s = 0;
      CK(lin(pc[k], q0, e, s));
      std::vector<double> pcs(sz(n));
      for (int i = 0; i < n; ++i) pcs[sz(i)] = pv[k][sz(i)] * cs[sz(i)];
      est.push_back(e - mean(pcs));
      se.push_back(s);
    }
    if (two) {
      std::vector<double> dp(sz(nc)), dm(sz(nc)), pcs(sz(n));
      for (int g = 0; g < nc; ++g) {
        dp[sz(g)] = pc[0][sz(g)] - pc[1][sz(g)];
        dm[sz(g)] = -dp[sz(g)];
      }
      double e = 0, s = 0;
      CK(lin(dp, dm, e, s));
      for (int i = 0; i < n; ++i) pcs[sz(i)] = (pv[0][sz(i)] - pv[1][sz(i)]) * cs[sz(i)];
      est.push_back(e - mean(pcs));
      se.push_back(s);
    }
    Frame f;
    f.num("share", sh);
    f.num("n1", n1);
    f.num("n0", n0);
    f.num("mean1", m1);
    f.num("mean0", m0);
    f.num("pol", pc[0]);
    if (two) f.num("pol2", pc[1]);
    cells = f.o;
  }
  if (n < 2) return ckstop(c, "at least two rows are needed, got %d", n);
  const char *const tn[] = {"value", "value2", "diff"};
  std::vector<std::string> tm;
  std::vector<int> ts;
  for (std::size_t k = 0; k < est.size(); ++k) {
    tm.push_back(tn[k]);
    ts.push_back(k == 2);
  }
  out = vobj();
  put(out, "est", pq::ci(vstrs(tm), est, se, lv, ts));
  put(out, "mthd", vstr(scm ? "scores" : "means"));
  put(out, "n", vnum(n));
  put(out, "level", vnum(lv));
  if (!scm) put(out, "cells", cells);
  return true;
}

// blproj()
bool blproj(Ctx &c, Val &out) {
  using namespace pq;
  double lv = 0;
  CK(lvl(c, lv));
  std::vector<double> g;
  CK(df(c, g));
  const int n = sat<int>(g.size());
  std::vector<double> a(sz(n), 1.0);
  std::vector<std::string> nm = {"(Intercept)"};
  int p = 1;
  if (c.has("x")) {
    std::vector<double> x;
    std::vector<std::string> xn;
    int nr = 0, px = 0;
    CK(xmat(c, c["x"], "x", n, x, nr, px, xn));
    a.insert(a.end(), x.begin(), x.end());
    nm.insert(nm.end(), xn.begin(), xn.end());
    p += px;
  }
  Ols o;
  CK(ols(c, a, n, p, nm, g, o));
  out = vobj();
  put(out, "coef", coefs(nm, o, lv, false));
  put(out, "vcov", vmat(o.v, p, p));
  put(out, "n", vnum(n));
  put(out, "df", vnum(o.df));
  put(out, "level", vnum(lv));
  return true;
}

// catcal()
bool catcal(Ctx &c, Val &out) {
  using namespace pq;
  double lv = 0;
  CK(lvl(c, lv));
  std::vector<double> z, r, tau;
  double tb = 0;
  int n = 0;
  if (c.has("score")) {
    CK(df(c, r));
    n = sat<int>(r.size());
    CK(vec(c, c["tau"], "tau", n, tau));
    tb = mean(tau);
    z.assign(sz(n), tb);
    for (double t : tau) z.push_back(t - tb);
  } else {
    if (!c.has("ps")) return ckstop(c, "`ps` must be given, or `score`");
    Nv y;
    CK(cknum(c, c["y"], "y", y, false));
    n = sat<int>(y.n());
    std::vector<double> d, ps, m;
    CK(vec(c, c["d"], "d", n, d));
    for (double e : d) {
      if (e != 0 && e != 1) return ckstop(c, "`d` must be 0 or 1");
    }
    CK(vec(c, c["tau"], "tau", n, tau));
    CK(vec(c, c["ps"], "ps", n, ps));
    for (double e : ps) {
      if (e <= 0 || e >= 1) return ckstop(c, "`ps` must be above 0 and below 1");
    }
    if (!c.has("m")) {
      if (!c.has("m1") || !c.has("m0")) return ckstop(c, "give `m`, or both `m1` and `m0`");
      std::vector<double> m1, m0;
      CK(vec(c, c["m1"], "m1", n, m1));
      CK(vec(c, c["m0"], "m0", n, m0));
      m.resize(sz(n));
      for (int i = 0; i < n; ++i) m[sz(i)] = ps[sz(i)] * m1[sz(i)] + (1 - ps[sz(i)]) * m0[sz(i)];
    } else {
      CK(vec(c, c["m"], "m", n, m));
    }
    tb = mean(tau);
    z.resize(2 * sz(n));
    r.resize(sz(n));
    for (int i = 0; i < n; ++i) {
      z[sz(i)] = tb * (d[sz(i)] - ps[sz(i)]);
      z[sz(n) + sz(i)] = (tau[sz(i)] - tb) * (d[sz(i)] - ps[sz(i)]);
      r[sz(i)] = y[sz(i)] - m[sz(i)];
    }
  }
  const std::vector<std::string> nm = {"mean", "dif"};
  Ols o;
  CK(ols(c, z, n, 2, nm, r, o));
  out = vobj();
  put(out, "coef", coefs(nm, o, lv, true));
  put(out, "vcov", vmat(o.v, 2, 2));
  put(out, "n", vnum(n));
  put(out, "df", vnum(o.df));
  put(out, "tbar", vnum(tb));
  put(out, "level", vnum(lv));
  return true;
}

namespace pq {

// The rows in decreasing order of s (stable), ties sharing the mean of
// each of the vectors vs.
inline void tied(const std::vector<double> &s, std::vector<std::vector<double> *> vs) {
  const std::size_t n = s.size();
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&s](std::size_t a, std::size_t b) { return s[a] > s[b]; });
  for (auto *v : vs) {
    std::vector<double> w(n);
    for (std::size_t i = 0; i < n; ++i) w[i] = (*v)[o[i]];
    for (std::size_t i = 0; i < n;) {
      std::size_t j = i;
      double t = 0;
      while (j < n && s[o[j]] == s[o[i]]) t += w[j++];
      if (j - i > 1) {
        for (std::size_t k = i; k < j; ++k) w[k] = t / static_cast<double>(j - i);
      }
      i = j;
    }
    *v = w;
  }
}

// .pqrate(): AUTOC, Qini, TOC at q.
inline std::vector<double> rate(std::vector<double> g, const std::vector<double> &s, const std::vector<double> &q) {
  const int n = sat<int>(g.size());
  tied(s, {&g});
  std::vector<double> cs(sz(n));
  double a = 0;
  for (int i = 0; i < n; ++i) cs[sz(i)] = (a += g[sz(i)]);
  const double ate = cs[sz(n - 1)] / n;
  double au = 0, qi = 0;
  for (int i = 0; i < n; ++i) {
    const double t = cs[sz(i)] / (i + 1) - ate;
    au += t;
    qi += static_cast<double>(i + 1) / n * t;
  }
  std::vector<double> r = {au / n, qi / n};
  for (double e : q) {
    const double nq = e * n;
    const int k = sat<int>(std::floor(nq + 1e-9));
    const double num = (k > 0 ? cs[sz(k - 1)] : 0.0) + (nq - k) * g[sz(std::min(k + 1, n) - 1)];
    r.push_back(num / nq - ate);
  }
  return r;
}

// .pqcst(): the area and the gain and cost at q.
inline std::vector<double> cst(std::vector<double> g, std::vector<double> cs, const std::vector<double> &s,
                               const std::vector<double> &q) {
  const int n = sat<int>(g.size());
  tied(s, {&g, &cs});
  std::vector<double> cg(sz(n) + 1, 0.0), cc(sz(n) + 1, 0.0);
  for (int i = 0; i < n; ++i) {
    cg[sz(i) + 1] = cg[sz(i)] + g[sz(i)];
    cc[sz(i) + 1] = cc[sz(i)] + cs[sz(i)];
  }
  double area = 0;
  for (int i = 0; i < n; ++i) {
    area += (cc[sz(i) + 1] / cc[sz(n)] - cc[sz(i)] / cc[sz(n)]) *
            (cg[sz(i) + 1] / cg[sz(n)] + cg[sz(i)] / cg[sz(n)]) / 2;
  }
  std::vector<double> r = {area - 0.5}, cr;
  for (double e : q) {
    const double nq = e * n;
    const int k = sat<int>(std::floor(nq + 1e-9));
    const int h = std::min(k + 1, n) - 1;
    r.push_back((cg[sz(k)] + (nq - k) * g[sz(h)]) / n);
    cr.push_back((cc[sz(k)] + (nq - k) * cs[sz(h)]) / n);
  }
  r.insert(r.end(), cr.begin(), cr.end());
  return r;
}

// The half-sample standard errors of f over nboot draws of R.
template <class F> std::vector<double> hboot(int seed, int nboot, int n, std::size_t ne, F f) {
  std::vector<double> se(ne, NA);
  if (nboot <= 1) return se;
  svk::rng g(seed);
  std::vector<std::vector<double>> b;
  for (int r = 0; r < nboot; ++r) b.push_back(f(sample(g, n, n / 2)));
  for (std::size_t k = 0; k < ne; ++k) {
    std::vector<double> v;
    for (const auto &e : b) v.push_back(e[k]);
    se[k] = sd(v);
  }
  return se;
}

inline bool qgrid(Ctx &c, std::vector<double> &q) {
  Val dq = varr();
  for (int k = 1; k <= 10; ++k) dq.a.push_back(vnum(k / 10.0));
  Nv d;
  CK(cknum(c, c.has("q") ? c["q"] : dq, "q", d, false, -HUGE_VAL, HUGE_VAL, true));
  q = d.v;
  for (double e : q) {
    if (e > 1) return ckstop(c, "`q` must be above 0 and at most 1");
  }
  return true;
}

}  // namespace pq

// ratetc()
bool ratetc(Ctx &c, Val &out) {
  using namespace pq;
  double lv = 0;
  CK(lvl(c, lv));
  Nv nb;
  CK(cknumd(c, "nboot", 200, nb, 0, HUGE_VAL, false, true));
  int sd0 = 0;
  CK(rseed(c, 1, sd0));
  std::vector<double> q, g, pri;
  CK(qgrid(c, q));
  CK(df(c, g));
  const int n = sat<int>(g.size());
  CK(vec(c, c["pri"], "pri", n, pri));
  if (n < 4) return ckstop(c, "at least four rows are needed, got %d", n);
  const std::vector<double> e = rate(g, pri, q);
  const std::vector<double> se = hboot(sd0, sat<int>(nb[0]), n, e.size(), [&](const std::vector<int> &i) {
    std::vector<double> gi, si;
    for (int k : i) {
      gi.push_back(g[sz(k)]);
      si.push_back(pri[sz(k)]);
    }
    return rate(gi, si, q);
  });
  const std::vector<double> e2(e.begin(), e.begin() + 2), s2(se.begin(), se.begin() + 2);
  out = vobj();
  put(out, "est", pq::ci(strs({"autoc", "qini"}), e2, s2, lv, {1, 1}));
  const std::vector<double> et(e.begin() + 2, e.end()), st(se.begin() + 2, se.end());
  Val t = pq::ci(varr(), et, st, lv, std::vector<int>(et.size(), 0), false);
  Frame f;
  f.num("q", q);
  for (std::size_t k = 1; k < t.k.size(); ++k) f.add(t.k[k].c_str(), t.a[k]);
  put(out, "toc", f.o);
  put(out, "ate", vnum(mean(g)));
  put(out, "n", vnum(n));
  put(out, "nboot", vnum(nb[0]));
  put(out, "level", vnum(lv));
  return true;
}

// cstcrv()
bool cstcrv(Ctx &c, Val &out) {
  using namespace pq;
  double lv = 0;
  CK(lvl(c, lv));
  Nv nb;
  CK(cknumd(c, "nboot", 200, nb, 0, HUGE_VAL, false, true));
  int sd0 = 0;
  CK(rseed(c, 1, sd0));
  std::vector<double> q, g, pri, cs;
  CK(qgrid(c, q));
  CK(df(c, g));
  const int n = sat<int>(g.size());
  CK(vec(c, c["pri"], "pri", n, pri));
  Val one = vnum(1);
  CK(vec(c, c.has("cost") ? c["cost"] : one, "cost", n, cs));
  double tot = 0;
  for (double e : cs) {
    if (e < 0) return ckstop(c, "`cost` must not be negative");
    tot += e;
  }
  if (tot <= 0) return ckstop(c, "`cost` must be positive for some row");
  if (n < 4) return ckstop(c, "at least four rows are needed, got %d", n);
  const std::vector<double> e = cst(g, cs, pri, q);
  const std::vector<double> se = hboot(sd0, sat<int>(nb[0]), n, e.size(), [&](const std::vector<int> &i) {
    std::vector<double> gi, ci, si;
    for (int k : i) {
      gi.push_back(g[sz(k)]);
      ci.push_back(cs[sz(k)]);
      si.push_back(pri[sz(k)]);
    }
    return cst(gi, ci, si, q);
  });
  const std::size_t nq = q.size();
  const std::vector<double> e1(e.begin(), e.begin() + static_cast<std::ptrdiff_t>(nq + 1));
  const std::vector<double> s1(se.begin(), se.begin() + static_cast<std::ptrdiff_t>(nq + 1));
  std::vector<int> ts(nq + 1, 0);
  ts[0] = 1;
  Val v = pq::ci(varr(), e1, s1, lv, ts);
  Frame f;
  f.num("q", q);
  f.num("cost", std::vector<double>(e.begin() + static_cast<std::ptrdiff_t>(nq + 1), e.end()));
  f.num("cse", std::vector<double>(se.begin() + static_cast<std::ptrdiff_t>(nq + 1), se.end()));
  const char *const cn[] = {"est", "se", "lo", "hi"};
  const char *const on[] = {"gain", "se", "lo", "hi"};
  for (int k = 0; k < 4; ++k) {
    for (std::size_t j = 0; j < v.k.size(); ++j) {
      if (v.k[j] != cn[k]) continue;
      Val col = varr();
      col.a.assign(v.a[j].a.begin() + 1, v.a[j].a.end());
      f.add(on[k], col);
    }
  }
  Frame r;
  r.add("term", strs({"area"}));
  for (std::size_t j = 1; j < v.k.size(); ++j) {
    Val col = varr();
    col.a.push_back(v.a[j].a[0]);
    r.add(v.k[j].c_str(), col);
  }
  out = vobj();
  put(out, "curve", f.o);
  put(out, "est", r.o);
  Val tt = vobj();
  put(tt, "gain", vnum(mean(g)));
  put(tt, "cost", vnum(mean(cs)));
  put(out, "tot", tt);
  put(out, "n", vnum(n));
  put(out, "nboot", vnum(nb[0]));
  put(out, "level", vnum(lv));
  return true;
}

// cateq()
bool cateq(Ctx &c, Val &out) {
  using namespace pq;
  double lv = 0;
  CK(lvl(c, lv));
  Nv qv, nr;
  CK(cknumd(c, "q", 5, qv, 2, HUGE_VAL, false, true));
  CK(cknumd(c, "nrep", 10000, nr, 0, HUGE_VAL, false, true));
  int sd0 = 0;
  CK(rseed(c, 1, sd0));
  std::vector<double> g, tau;
  CK(df(c, g));
  const int n = sat<int>(g.size());
  CK(vec(c, c["tau"], "tau", n, tau));
  std::vector<int> fo;
  CK(folds(c, c["fold"], n, fo));
  const int q = sat<int>(qv[0]);
  // groups within each fold by average ranks
  std::vector<int> grp(sz(n), 0);
  std::vector<int> seen;
  for (int i0 = 0; i0 < n; ++i0) {
    const int k = fo[sz(i0)];
    if (std::find(seen.begin(), seen.end(), k) != seen.end()) continue;
    seen.push_back(k);
    std::vector<int> ix;
    for (int i = 0; i < n; ++i) {
      if (fo[sz(i)] == k) ix.push_back(i);
    }
    const double len = static_cast<double>(ix.size());
    for (int i : ix) {
      double lt = 0, eq = 0;
      for (int j : ix) {
        lt += tau[sz(j)] < tau[sz(i)];
        eq += tau[sz(j)] == tau[sz(i)];
      }
      const double r = lt + (eq + 1) / 2;
      grp[sz(i)] = std::min(q, sat<int>(std::ceil(q * r / len - 1e-9)));
    }
  }
  std::vector<std::vector<double>> gg(sz(q)), tg(sz(q));
  for (int i = 0; i < n; ++i) {
    if (grp[sz(i)] >= 1) {
      gg[sz(grp[sz(i)] - 1)].push_back(g[sz(i)]);
      tg[sz(grp[sz(i)] - 1)].push_back(tau[sz(i)]);
    }
  }
  for (int k = 0; k < q; ++k) {
    if (gg[sz(k)].size() < 2) {
      return ckstop(c, "group %d has fewer than two rows: `tau` has too few distinct values or rows for `q` groups",
                    k + 1);
    }
  }
  std::vector<double> gn, tm, est, se;
  for (int k = 0; k < q; ++k) {
    gn.push_back(static_cast<double>(gg[sz(k)].size()));
    tm.push_back(mean(tg[sz(k)]));
    est.push_back(mean(gg[sz(k)]));
    se.push_back(std::sqrt(var(gg[sz(k)]) / gn.back()));
  }
  Val cv = pq::ci(varr(), est, se, lv, std::vector<int>(sz(q), 0), false);
  Frame f;
  std::vector<double> gi;
  for (int k = 1; k <= q; ++k) gi.push_back(k);
  f.num("group", gi);
  f.num("n", gn);
  f.num("tau", tm);
  for (std::size_t j = 1; j < cv.k.size(); ++j) f.add(cv.k[j].c_str(), cv.a[j]);
  std::vector<double> de, ds, z, p, pa(sz(q - 1), NA);
  bool fin = true;
  for (int k = 1; k < q; ++k) {
    de.push_back(est[sz(k)] - est[0]);
    ds.push_back(std::sqrt(se[sz(k)] * se[sz(k)] + se[0] * se[0]));
    z.push_back(de.back() / ds.back());
    p.push_back(2 * clab_pnorm(-std::fabs(z.back())));
    fin = fin && std::isfinite(z.back());
  }
  const int nrep = sat<int>(nr[0]);
  if (nrep > 0 && fin) {
    // rnorm(nrep * (q - 1)) by column, times chol(diag(se^2) + se_1^2)
    const int k = q - 1;
    std::vector<double> s(sz(k) * sz(k)), r(sz(k) * sz(k), 0.0);
    for (int a = 0; a < k; ++a) {
      for (int b = 0; b < k; ++b) s[sz(b) * sz(k) + sz(a)] = se[0] * se[0] + (a == b ? se[sz(a + 1)] * se[sz(a + 1)] : 0);
    }
    for (int j = 0; j < k; ++j) {
      for (int i = 0; i <= j; ++i) {
        double t = s[sz(j) * sz(k) + sz(i)];
        for (int m = 0; m < i; ++m) t -= r[sz(i) * sz(k) + sz(m)] * r[sz(j) * sz(k) + sz(m)];
        r[sz(j) * sz(k) + sz(i)] = i == j ? std::sqrt(t) : t / r[sz(i) * sz(k) + sz(i)];
      }
    }
    svk::rng rg(sd0);
    std::vector<double> zr(sz(nrep) * sz(k)), nulz(sz(nrep) * sz(k), 0.0);
    for (double &e : zr) e = rg.norm();
    for (int j = 0; j < k; ++j) {
      for (int i = 0; i < nrep; ++i) {
        double t = 0;
        for (int m = 0; m <= j; ++m) t += zr[sz(m) * sz(nrep) + sz(i)] * r[sz(j) * sz(k) + sz(m)];
        nulz[sz(j) * sz(nrep) + sz(i)] = t / ds[sz(j)];
      }
    }
    std::vector<double> cp(sz(k));
    pev::wystep(z.data(), nulz.data(), nrep, k, cp.data(), pa.data());
  }
  Frame d;
  d.num("group", std::vector<double>(gi.begin() + 1, gi.end()));
  d.num("est", de);
  d.num("se", ds);
  d.num("z", z);
  d.num("p", p);
  d.num("padj", pa);
  std::vector<int> gv(grp.begin(), grp.end());
  out = vobj();
  put(out, "grp", f.o);
  put(out, "dif", d.o);
  put(out, "group", vints(gv));
  put(out, "q", vnum(q));
  put(out, "nrep", vnum(nrep));
  put(out, "level", vnum(lv));
  return true;
}

namespace pq {

// .pqbin(): bins of each column (1-based) and the largest value of each.
struct Bin {
  std::vector<int> b;
  std::vector<double> cut;
  bool exact = true;
};
inline std::vector<Bin> bins(const std::vector<double> &x, int n, int p, double nb) {
  std::vector<Bin> out(sz(p));
  for (int j = 0; j < p; ++j) {
    std::vector<double> v(x.begin() + static_cast<std::ptrdiff_t>(sz(j) * sz(n)),
                          x.begin() + static_cast<std::ptrdiff_t>(sz(j + 1) * sz(n)));
    std::vector<double> s = v;
    std::sort(s.begin(), s.end());
    std::vector<double> u = s;
    u.erase(std::unique(u.begin(), u.end()), u.end());
    Bin &b = out[sz(j)];
    b.exact = static_cast<double>(u.size()) <= nb;
    if (!b.exact) {
      const int k = sat<int>(nb);
      u.clear();
      const double fz = 4 * 2.220446049250313e-16;
      for (int i = 1; i <= k; ++i) {
        const double pr = static_cast<double>(i) / k;
        const double npp = n * pr;
        double jj = std::floor(npp + fz);
        if (npp > jj) jj += 1;
        const int at = std::min(std::max(sat<int>(jj), 1), n);
        if (u.empty() || s[sz(at - 1)] != u.back()) u.push_back(s[sz(at - 1)]);
      }
    }
    b.cut = u;
    b.b.resize(sz(n));
    for (int i = 0; i < n; ++i) {
      b.b[sz(i)] = sat<int>(std::lower_bound(u.begin(), u.end(), v[sz(i)]) - u.begin()) + 1;
    }
  }
  return out;
}

struct Node {
  double v = 0;
  bool leaf = true;
  int a = 0, j = 0, k = 0, n = 0;
  double cut = 0;
  std::vector<Node> ch;
};

// The value of the best split of rows on column h (bins 1..nh), or
// -inf: max over actions of the left sums plus of the right sums.
inline double best1(const Sc &g, const std::vector<int> &rows, const Bin &bh, int mn, int &kk) {
  const int nh = sat<int>(bh.cut.size());
  std::vector<double> t(sz(nh) * sz(g.a), 0.0);
  std::vector<int> cn(sz(nh), 0);
  for (int i : rows) {
    const int b = bh.b[sz(i)] - 1;
    ++cn[sz(b)];
    for (int a = 0; a < g.a; ++a) t[sz(a) * sz(nh) + sz(b)] += g.at(i, a);
  }
  std::vector<double> tot(sz(g.a), 0.0), cum(sz(g.a), 0.0);
  for (int a = 0; a < g.a; ++a) {
    for (int b = 0; b < nh; ++b) tot[sz(a)] += t[sz(a) * sz(nh) + sz(b)];
  }
  const int nt = sat<int>(rows.size());
  int cc = 0;
  double best = -HUGE_VAL;
  kk = 0;
  for (int b = 0; b < nh - 1; ++b) {
    cc += cn[sz(b)];
    double l = -HUGE_VAL, r = -HUGE_VAL;
    for (int a = 0; a < g.a; ++a) {
      cum[sz(a)] += t[sz(a) * sz(nh) + sz(b)];
      l = std::max(l, cum[sz(a)]);
      r = std::max(r, tot[sz(a)] - cum[sz(a)]);
    }
    if (cc < mn || nt - cc < mn) continue;
    if (l + r > best) {
      best = l + r;
      kk = b + 1;
    }
  }
  return best;
}

inline double leafv(const Sc &g, const std::vector<int> &rows, int &act) {
  double best = -HUGE_VAL;
  act = 1;
  for (int a = 0; a < g.a; ++a) {
    double s = 0;
    for (int i : rows) s += g.at(i, a);
    if (s > best) {
      best = s;
      act = a + 1;
    }
  }
  return best;
}

// .pqgrow()
inline Node grow(const Sc &g, const std::vector<Bin> &bn, const std::vector<int> &rows, int dep, int mn) {
  Node best;
  best.v = leafv(g, rows, best.a);
  best.n = sat<int>(rows.size());
  if (dep < 1 || sat<int>(rows.size()) < 2 * mn) return best;
  const int p = sat<int>(bn.size());
  double tv = -HUGE_VAL;
  int tj = -1, tk = 0;
  for (int j = 0; j < p; ++j) {
    if (dep == 1) {
      int k = 0;
      const double v = best1(g, rows, bn[sz(j)], mn, k);
      if (v > tv) {
        tv = v;
        tj = j;
        tk = k;
      }
      continue;
    }
    const int nj = sat<int>(bn[sz(j)].cut.size());
    if (nj < 2) continue;
    double bv = -HUGE_VAL;
    int bk = 0;
    for (int k = 1; k < nj; ++k) {
      std::vector<int> lo, hi;
      for (int i : rows) (bn[sz(j)].b[sz(i)] <= k ? lo : hi).push_back(i);
      if (sat<int>(lo.size()) < mn || sat<int>(hi.size()) < mn) continue;
      double side[2];
      for (int s = 0; s < 2; ++s) {
        const std::vector<int> &r = s ? hi : lo;
        int a = 0;
        double v = leafv(g, r, a);
        for (int h = 0; h < p; ++h) {
          int kk = 0;
          v = std::max(v, best1(g, r, bn[sz(h)], mn, kk));
        }
        side[s] = v;
      }
      if (side[0] + side[1] > bv) {
        bv = side[0] + side[1];
        bk = k;
      }
    }
    if (bv > tv) {
      tv = bv;
      tj = j;
      tk = bk;
    }
  }
  if (!std::isfinite(tv) || tv <= best.v) return best;
  std::vector<int> lo, hi;
  for (int i : rows) (bn[sz(tj)].b[sz(i)] <= tk ? lo : hi).push_back(i);
  Node a = grow(g, bn, lo, dep - 1, mn), b = grow(g, bn, hi, dep - 1, mn);
  if (a.leaf && b.leaf && a.a == b.a) return best;
  Node t;
  t.v = a.v + b.v;
  t.leaf = false;
  t.j = tj;
  t.k = tk;
  t.cut = bn[sz(tj)].cut[sz(tk - 1)];
  t.n = sat<int>(rows.size());
  t.ch = {a, b};
  return t;
}

// The model lrprd() forecasts from (R/lrprd.R): the tree of nodes from 1
// (NA at a leaf) with indices from 0, -1 and 0 at the leaves; v the
// action (an integer) or the estimate (NA null) of each leaf.
inline Val pqmdl(const char *kind, const std::vector<std::string> &nm, const std::vector<double> &col,
                 const std::vector<double> &cut, const std::vector<double> &lft, const std::vector<double> &rgt,
                 const std::vector<double> &v, bool act) {
  std::vector<int> vr, l, r;
  std::vector<double> ct, e;
  for (std::size_t k = 0; k < col.size(); ++k) {
    const bool sp = !std::isnan(col[k]);
    vr.push_back(sp ? sat<int>(col[k]) - 1 : -1);
    l.push_back(sp ? sat<int>(lft[k]) - 1 : -1);
    r.push_back(sp ? sat<int>(rgt[k]) - 1 : -1);
    ct.push_back(sp ? cut[k] : 0.0);
    e.push_back(sp ? 0.0 : v[k]);
  }
  Val m = jlrn::mhead(kind, nm);
  put(m, "var", jlrn::ivs(vr));
  put(m, "cut", vauto(ct));
  put(m, "lft", jlrn::ivs(l));
  put(m, "rgt", jlrn::ivs(r));
  put(m, act ? "act" : "est", unbox(jlrn::nulls(e)));
  return m;
}

struct Flat {
  std::vector<double> node, col, cut, left, right, action, n, total;
  std::vector<int> var;
};
inline int flat(const Node &t, Flat &f) {
  const int id = sat<int>(f.node.size()) + 1;
  f.node.push_back(id);
  f.var.push_back(t.leaf ? -1 : t.j);
  f.col.push_back(t.leaf ? NA : t.j + 1);
  f.cut.push_back(t.leaf ? NA : t.cut);
  f.left.push_back(NA);
  f.right.push_back(NA);
  f.action.push_back(t.leaf ? t.a : NA);
  f.n.push_back(t.n);
  f.total.push_back(t.v);
  if (!t.leaf) {
    const int l = flat(t.ch[0], f);
    f.left[sz(id - 1)] = l;
    const int r = flat(t.ch[1], f);
    f.right[sz(id - 1)] = r;
  }
  return id;
}

}  // namespace pq

// poltr()
bool poltr(Ctx &c, Val &out) {
  using namespace pq;
  Nv dp, mn, bv;
  CK(cknumd(c, "depth", 2, dp, 1, 2, false, true));
  CK(cknumd(c, "minnode", 1, mn, 1, HUGE_VAL, false, true));
  double nb = 256;
  const bool inf = c.has("bins") && c["bins"].t == Val::STR && c["bins"].s == "Inf";
  if (inf) {
    nb = HUGE_VAL;
  } else {
    CK(cknumd(c, "bins", 256, bv, 2, HUGE_VAL, false, true));
    nb = bv[0];
  }
  Sc g;
  CK(sc(c, g));
  const int n = g.n;
  std::vector<double> x;
  std::vector<std::string> nm;
  int nr = 0, p = 0;
  CK(xmat(c, c["x"], "x", n, x, nr, p, nm));
  std::vector<double> cs;
  CK(costs(c, 0, n, g.a, cs));
  for (std::size_t i = 0; i < g.g.size(); ++i) g.g[i] -= cs[i];
  const std::vector<Bin> bn = bins(x, n, p, nb);
  std::vector<int> rows(sz(n));
  for (int i = 0; i < n; ++i) rows[sz(i)] = i;
  const Node t = grow(g, bn, rows, sat<int>(dp[0]), sat<int>(mn[0]));
  Flat f;
  flat(t, f);
  std::vector<std::string> vn;
  std::vector<int> vc;
  for (int j : f.var) {
    vc.push_back(j);
    if (j >= 0) vn.resize(std::max(vn.size(), nm.size()));
  }
  // predictions: the leaf action of each row
  std::vector<double> pr;
  for (int i = 0; i < n; ++i) {
    int at = 0;
    while (!std::isnan(f.col[sz(at)])) {
      const int j = sat<int>(f.col[sz(at)]) - 1;
      at = sat<int>(x[sz(j) * sz(n) + sz(i)] <= f.cut[sz(at)] ? f.left[sz(at)] : f.right[sz(at)]) - 1;
    }
    pr.push_back(f.action[sz(at)]);
  }
  double base = -HUGE_VAL;
  for (int a = 0; a < g.a; ++a) {
    double s = 0;
    for (int i = 0; i < n; ++i) s += g.at(i, a);
    base = std::max(base, s);
  }
  bool ex = true;
  for (const Bin &b : bn) ex = ex && b.exact;
  Frame tr;
  tr.num("node", f.node);
  tr.add("var", vstrs(nm, vc));
  tr.num("col", f.col);
  tr.num("cut", f.cut);
  tr.num("left", f.left);
  tr.num("right", f.right);
  tr.num("action", f.action);
  tr.num("n", f.n);
  tr.num("total", f.total);
  out = vobj();
  put(out, "tree", tr.o);
  put(out, "pred", unbox(vnums(pr)));
  put(out, "total", vnum(t.v));
  put(out, "value", vnum(t.v / n));
  put(out, "base", vnum(base));
  put(out, "depth", vnum(dp[0]));
  put(out, "exact", vbool(ex));
  put(out, "names", unbox(vstrs(nm)));
  put(out, "mdl", pqmdl("poltr", nm, f.col, f.cut, f.left, f.right, f.action, true));
  return true;
}

namespace pq {

struct Cfa {
  int ntree, mtry, minnode, hon, seed;
  double frac, imb, trim;
};

inline bool cfa(Ctx &c, int p, Cfa &a) {
  Nv d;
  CK(cknumd(c, "ntree", 500, d, 2, HUGE_VAL, false, true));
  a.ntree = sat<int>(d[0]) + sat<int>(d[0]) % 2;
  if (c.has("mtry")) {
    CK(cknum(c, c["mtry"], "mtry", d, true, 1, HUGE_VAL, false, true));
    a.mtry = std::min(sat<int>(d[0]), p);
  } else {
    a.mtry = std::min(sat<int>(std::ceil(std::sqrt(p) + 20)), p);
  }
  CK(cknumd(c, "minnode", 5, d, 1, HUGE_VAL, false, true));
  a.minnode = sat<int>(d[0]);
  CK(cknumd(c, "frac", 0.5, d, -HUGE_VAL, HUGE_VAL, true));
  a.frac = d[0];
  if (a.frac > 0.5) return ckstop(c, "`frac` must be above 0 and at most 0.5");
  CK(cknumd(c, "imb", 0.05, d, 0));
  a.imb = d[0];
  if (a.imb >= 0.5) return ckstop(c, "`imb` must be at least 0 and below 0.5");
  CK(cknumd(c, "trim", 0.01, d, 0));
  a.trim = d[0];
  if (a.trim >= 0.5) return ckstop(c, "`trim` must be at least 0 and below 0.5");
  CK(cknumd(c, "seed", 1, d, 0, 2147481648.0, false, true));
  a.seed = sat<int>(d[0]);
  bool h = true;
  if (c.has("hon")) {
    const Val &o = c["hon"];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    if (e->t != Val::BOOL) return ckstop(c, "`hon` must be TRUE or FALSE");
    h = e->b;
  }
  a.hon = h;
  return true;
}

// rows idx of a column-major n x p matrix
inline std::vector<double> rows(const std::vector<double> &x, int n, int p, const std::vector<int> &idx) {
  std::vector<double> r(idx.size() * sz(p));
  for (int j = 0; j < p; ++j) {
    for (std::size_t i = 0; i < idx.size(); ++i) r[sz(j) * idx.size() + i] = x[sz(j) * sz(n) + sz(idx[i])];
  }
  return r;
}

}  // namespace pq

// cfrst()
bool cfrst(Ctx &c, Val &out) {
  using namespace pq;
  double lv = 0;
  CK(lvl(c, lv));
  std::vector<double> g, y, d;
  int n = 0;
  const bool sm = c.has("score");
  if (sm) {
    if (c.has("m") || c.has("ps")) return ckstop(c, "give `score`, or `m` and `ps`, not both");
    CK(df(c, g));
    n = sat<int>(g.size());
  } else {
    Nv yv;
    CK(cknum(c, c["y"], "y", yv, false));
    y = yv.v;
    n = sat<int>(y.size());
    CK(vec(c, c["d"], "d", n, d));
    bool b0 = false, b1 = false, ok = true;
    for (double e : d) {
      ok = ok && (e == 0 || e == 1);
      b0 = b0 || e == 0;
      b1 = b1 || e == 1;
    }
    if (!ok || !b0 || !b1) return ckstop(c, "`d` must be 0 or 1, with both present");
  }
  std::vector<double> x;
  std::vector<std::string> nm;
  int nr = 0, p = 0;
  CK(xmat(c, c["x"], "x", n, x, nr, p, nm));
  Cfa a;
  CK(cfa(c, p, a));
  std::vector<int> fo;
  if (!c.has("fold")) return ckstop(c, "`fold` must be given");
  CK(folds(c, c["fold"], n, fo));
  int nk = 0;
  for (int f : fo) nk = std::max(nk, f);
  if (nk < 2) return ckstop(c, "`fold` must have at least two folds");
  std::vector<int> tab(sz(nk) + 1, 0);
  for (int f : fo) ++tab[sz(f)];
  if (n - *std::max_element(tab.begin(), tab.end()) < 4 * a.minnode) {
    return ckstop(c, "too few rows outside the largest fold to grow a forest");
  }
  if (c.has("m") != c.has("ps")) return ckstop(c, "give both `m` and `ps`, or neither");
  std::vector<double> m, ps;
  const bool given = c.has("m");
  if (given) {
    CK(vec(c, c["m"], "m", n, m));
    CK(vec(c, c["ps"], "ps", n, ps));
    for (double e : ps) {
      if (e <= 0 || e >= 1) return ckstop(c, "`ps` must be above 0 and below 1");
    }
  }
  std::vector<double> nx;
  int nn = 0;
  if (c.has("newx")) {
    std::vector<std::string> nnm;
    int pn = 0;
    CK(xmat(c, c["newx"], "newx", -1, nx, nn, pn, nnm));
    if (pn != p) return ckstop(c, "`newx` must have the %d columns of `x`", p);
  }
  std::vector<double> tau(sz(n), NA), vr(sz(n), NA), pm(sz(n), NA), pe(sz(n), NA);
  std::vector<double> nw(sz(nn) * 2, 0.0), cnt(4 * sz(p), 0.0);
  if (!sm) {
    m.resize(sz(n));
    ps.resize(sz(n));
  }
  std::vector<double> mfull = m, psfull = ps;
  for (int k = 1; k <= nk; ++k) {
    std::vector<int> tr, te;
    for (int i = 0; i < n; ++i) (fo[sz(i)] == k ? te : tr).push_back(i);
    const int ntr = sat<int>(tr.size()), nte = sat<int>(te.size());
    const std::vector<double> xt = rows(x, n, p, tr), xe = rows(x, n, p, te);
    std::vector<double> mk(sz(n)), pk(sz(n));
    if (!sm && !given) {
      for (int w = 0; w < 2; ++w) {
        const std::vector<double> &v = w == 0 ? y : d;
        std::vector<double> vt;
        for (int i : tr) vt.push_back(v[sz(i)]);
        std::vector<double> pr(sz(nte)), ob(sz(ntr));
        std::vector<double> wk(sat<std::size_t>(lrn::fwork(ntr, p, nte)) + 1);
        std::vector<int> iw(sat<std::size_t>(lrn::fiwork(ntr, p, nte)) + sz(ntr + nte) + 1);
        CK(kchk(c, clab_rfor(xt.data(), ntr, p, vt.data(), xe.data(), nte, a.ntree, a.mtry, 5, 1.0, 1, 0, 0.0,
                             static_cast<unsigned int>(a.seed + k), pr.data(), ob.data(), wk.data(), iw.data())));
        const double mv = mean(vt);
        for (double &e : ob) {
          if (!std::isfinite(e)) e = mv;
        }
        std::vector<double> &dst = w == 0 ? mk : pk;
        for (int i = 0; i < ntr; ++i) dst[sz(tr[sz(i)])] = ob[sz(i)];
        for (int i = 0; i < nte; ++i) dst[sz(te[sz(i)])] = pr[sz(i)];
      }
      for (double &e : pk) e = std::min(std::max(e, a.trim), 1 - a.trim);
    } else if (!sm) {
      mk = m;
      pk = ps;
    }
    std::vector<double> yr, wr;
    for (int i : tr) {
      if (sm) {
        yr.push_back(g[sz(i)]);
      } else {
        yr.push_back(y[sz(i)] - mk[sz(i)]);
        wr.push_back(d[sz(i)] - pk[sz(i)]);
      }
    }
    cfr::forest f;
    if (cfr::fit(xt.data(), ntr, p, yr.data(), sm ? nullptr : wr.data(), a.ntree, a.mtry, a.minnode, a.frac,
                 a.hon != 0, a.imb, static_cast<std::uint64_t>(a.seed + 1000 + k), sm, f) != 0) {
      return ckstop(c, "the forest could not be grown on %d rows", ntr);
    }
    std::vector<double> t(sz(nte)), v(sz(nte));
    cfr::predict(f, xe.data(), nte, t.data(), v.data());
    for (int i = 0; i < nte; ++i) {
      tau[sz(te[sz(i)])] = t[sz(i)];
      vr[sz(te[sz(i)])] = v[sz(i)];
      if (!sm) {
        pm[sz(te[sz(i)])] = mk[sz(te[sz(i)])];
        pe[sz(te[sz(i)])] = pk[sz(te[sz(i)])];
      }
    }
    for (std::size_t e = 0; e < cnt.size(); ++e) cnt[e] += f.imp[e];
    if (nn > 0) {
      std::vector<double> t2(sz(nn)), v2(sz(nn));
      cfr::predict(f, nx.data(), nn, t2.data(), v2.data());
      for (int i = 0; i < nn; ++i) {
        nw[sz(i)] += t2[sz(i)] / nk;
        nw[sz(nn) + sz(i)] += v2[sz(i)] / nk;
      }
    }
  }
  // scores and the average effect
  Val scv;
  std::vector<double> ge(sz(n));
  if (sm) {
    if (ismat(scin(c))) {
      Sc s;
      CK(sc(c, s));
      scv = vmat(s.g, n, 2);
    } else {
      scv = vmat(g, n, 1);
    }
    ge = g;
  } else {
    std::vector<double> sg(2 * sz(n));
    for (int i = 0; i < n; ++i) {
      const double e = pe[sz(i)], m0 = pm[sz(i)] - e * tau[sz(i)], m1 = pm[sz(i)] + (1 - e) * tau[sz(i)];
      sg[sz(i)] = m0 + (1 - d[sz(i)]) * (y[sz(i)] - m0) / (1 - e);
      sg[sz(n) + sz(i)] = m1 + d[sz(i)] * (y[sz(i)] - m1) / e;
      ge[sz(i)] = sg[sz(n) + sz(i)] - sg[sz(i)];
    }
    scv = vmat(sg, n, 2);
  }
  const double q = clab_qnorm(1 - (1 - lv) / 2);
  Val tv = varr(), vv = varr(), lo = varr(), hi = varr();
  for (int i = 0; i < n; ++i) {
    const double s = std::sqrt(vr[sz(i)]);
    tv.a.push_back(vnum(tau[sz(i)]));
    vv.a.push_back(vnum(vr[sz(i)]));
    lo.a.push_back(vnum(tau[sz(i)] - q * s));
    hi.a.push_back(vnum(tau[sz(i)] + q * s));
  }
  // importance: depth shares weighted by depth^-2
  std::vector<double> imp(sz(p), 0.0);
  double ws = 0;
  for (int k = 0; k < 4; ++k) {
    double rs = 0;
    for (int j = 0; j < p; ++j) rs += cnt[sz(k) * sz(p) + sz(j)];
    const double w = 1.0 / ((k + 1.0) * (k + 1.0));
    ws += w;
    for (int j = 0; j < p; ++j) imp[sz(j)] += cnt[sz(k) * sz(p) + sz(j)] / std::max(1.0, rs) * w;
  }
  Val iv = vobj();
  for (int j = 0; j < p; ++j) put(iv, nm[sz(j)].c_str(), vnum(imp[sz(j)] / ws));
  out = vobj();
  put(out, "tau", unbox(tv));
  put(out, "var", unbox(vv));
  put(out, "lo", unbox(lo));
  put(out, "hi", unbox(hi));
  put(out, "ate", pq::ci(strs({"ate"}), {mean(ge)}, {sd(ge) / std::sqrt(static_cast<double>(n))}, lv, {0}, false));
  put(out, "score", scv);
  if (sm) {
    put(out, "pred", Val());
  } else {
    std::vector<double> pv = pm;
    pv.insert(pv.end(), pe.begin(), pe.end());
    put(out, "pred", vmat(pv, n, 2));
  }
  put(out, "imp", iv);
  put(out, "fold", vints(fo));
  put(out, "mthd", vstr(sm ? "drlearner" : "rlearner"));
  put(out, "level", vnum(lv));
  if (nn > 0) {
    Frame f;
    f.add("tau", vnums(std::vector<double>(nw.begin(), nw.begin() + nn)));
    f.add("var", vnums(std::vector<double>(nw.begin() + nn, nw.end())));
    put(out, "new", f.o);
  }
  return true;
}

namespace pq {

struct Ht {
  std::vector<double> col, cut, left, right, n, gain;
};

// .pqhsp()
inline void hsp(const std::vector<double> &g, const std::vector<double> &x, int nx, int p, const std::vector<int> &ix,
                int mn, double cc, double nt, double &bv, int &bj, double &bc) {
  const int n = sat<int>(ix.size());
  std::vector<double> gi;
  for (int i : ix) gi.push_back(g[sz(i)]);
  const double m = mean(gi);
  for (double &e : gi) e -= m;
  double s0 = 0, ss = 0;
  for (double e : gi) {
    s0 += e;
    ss += e * e;
  }
  const double par = s0 * s0 / n / nt - cc * (ss / (n - 1));
  bv = -HUGE_VAL;
  bj = -1;
  bc = NA;
  if (n < 2 * mn) return;
  for (int j = 0; j < p; ++j) {
    std::vector<int> o(sz(n));
    for (int i = 0; i < n; ++i) o[sz(i)] = i;
    std::stable_sort(o.begin(), o.end(), [&](int a, int b) {
      return x[sz(j) * sz(nx) + sz(ix[sz(a)])] < x[sz(j) * sz(nx) + sz(ix[sz(b)])];
    });
    double tg = 0, tg2 = 0;
    for (int i = 0; i < n; ++i) {
      tg += gi[sz(o[sz(i)])];
      tg2 += gi[sz(o[sz(i)])] * gi[sz(o[sz(i)])];
    }
    double s1 = 0, s2 = 0, vb = -HUGE_VAL;
    int kb = -1;
    for (int k = 1; k < n; ++k) {
      const double e = gi[sz(o[sz(k - 1)])];
      s1 += e;
      s2 += e * e;
      const double xl = x[sz(j) * sz(nx) + sz(ix[sz(o[sz(k - 1)])])], xr = x[sz(j) * sz(nx) + sz(ix[sz(o[sz(k)])])];
      const int nr = n - k;
      if (k < mn || nr < mn || !(xl < xr)) continue;
      const double t1 = tg - s1, t2 = tg2 - s2;
      const double v = (s1 * s1 / k + t1 * t1 / nr) / nt -
                       cc * ((s2 - s1 * s1 / k) / (k - 1) + (t2 - t1 * t1 / nr) / (nr - 1));
      if (v > vb) {
        vb = v;
        kb = k;
      }
    }
    if (kb > 0 && vb - par > bv) {
      bv = vb - par;
      bj = j;
      bc = x[sz(j) * sz(nx) + sz(ix[sz(o[sz(kb - 1)])])];
    }
  }
}

inline int hgrow(const std::vector<double> &g, const std::vector<double> &x, int nx, int p,
                 const std::vector<int> &ix, int dep, int mn, double cc, double nt, Ht &t) {
  const int id = sat<int>(t.col.size());
  double v = -HUGE_VAL, cut = NA;
  int j = -1;
  if (dep > 0) hsp(g, x, nx, p, ix, mn, cc, nt, v, j, cut);
  t.col.push_back(NA);
  t.cut.push_back(NA);
  t.left.push_back(NA);
  t.right.push_back(NA);
  t.n.push_back(static_cast<double>(ix.size()));
  t.gain.push_back(NA);
  if (v > 0) {
    std::vector<int> lo, hi;
    for (int i : ix) (x[sz(j) * sz(nx) + sz(i)] <= cut ? lo : hi).push_back(i);
    t.col[sz(id)] = j + 1;
    t.cut[sz(id)] = cut;
    t.gain[sz(id)] = v;
    const int l = hgrow(g, x, nx, p, lo, dep - 1, mn, cc, nt, t);
    t.left[sz(id)] = l + 1;
    const int r = hgrow(g, x, nx, p, hi, dep - 1, mn, cc, nt, t);
    t.right[sz(id)] = r + 1;
  }
  return id;
}

}  // namespace pq

// ctrhon()
bool ctrhon(Ctx &c, Val &out) {
  using namespace pq;
  double lv = 0;
  CK(lvl(c, lv));
  Nv dp, mn;
  CK(cknumd(c, "depth", 3, dp, 0, HUGE_VAL, false, true));
  CK(cknumd(c, "minnode", 10, mn, 2, HUGE_VAL, false, true));
  std::vector<double> g;
  CK(df(c, g));
  const int n = sat<int>(g.size());
  std::vector<double> x;
  std::vector<std::string> nm;
  int nr = 0, p = 0;
  CK(xmat(c, c["x"], "x", n, x, nr, p, nm));
  std::vector<int> tr(sz(n), 0);
  if (c.has("split")) {
    const Val &o = c["split"];
    bool ok = o.t == Val::ARR && sat<int>(o.a.size()) == n;
    for (std::size_t i = 0; ok && i < o.a.size(); ++i) {
      ok = o.a[i].t == Val::BOOL;
      if (ok) tr[i] = o.a[i].b;
    }
    if (!ok && o.t == Val::BOOL && n == 1) {
      ok = true;
      tr[0] = o.b;
    }
    if (!ok) return ckstop(c, "`split` must be TRUE or FALSE for each of the %d rows", n);
  } else {
    Nv fr;
    CK(cknumd(c, "frac", 0.5, fr, -HUGE_VAL, HUGE_VAL, true));
    if (fr[0] >= 1) return ckstop(c, "`frac` must be above 0 and below 1");
    int s = 0;
    CK(rseed(c, 1, s));
    const int k = sat<int>(std::nearbyint(fr[0] * n));
    svk::rng rg(s);
    for (int i : sample(rg, n, k)) tr[sz(i)] = 1;
  }
  int nt = 0;
  for (int e : tr) nt += e;
  const int ne = n - nt;
  const int mi = sat<int>(mn[0]);
  if (nt < 2 * mi || ne < 1) {
    return ckstop(c, "%d training and %d estimation rows: at least %d training rows and one estimation row needed", nt,
                  ne, 2 * mi);
  }
  std::vector<int> ix;
  for (int i = 0; i < n; ++i) {
    if (tr[sz(i)]) ix.push_back(i);
  }
  const double cc = 1.0 / nt + 1.0 / ne;
  Ht t;
  hgrow(g, x, n, p, ix, sat<int>(dp[0]), mi, cc, nt, t);
  const int nn = sat<int>(t.col.size());
  std::vector<int> lf(sz(n));
  for (int i = 0; i < n; ++i) {
    int at = 0;
    while (!std::isnan(t.col[sz(at)])) {
      const int j = sat<int>(t.col[sz(at)]) - 1;
      at = sat<int>(x[sz(j) * sz(n) + sz(i)] <= t.cut[sz(at)] ? t.left[sz(at)] : t.right[sz(at)]) - 1;
    }
    lf[sz(i)] = at + 1;
  }
  std::vector<std::vector<double>> ge(sz(nn)), gt(sz(nn));
  for (int i = 0; i < n; ++i) (tr[sz(i)] ? gt : ge)[sz(lf[sz(i)] - 1)].push_back(g[sz(i)]);
  std::vector<double> nest, est, se, node;
  for (int k = 0; k < nn; ++k) {
    node.push_back(k + 1);
    nest.push_back(static_cast<double>(ge[sz(k)].size()));
    est.push_back(ge[sz(k)].empty() ? NA : mean(ge[sz(k)]));
    se.push_back(ge[sz(k)].empty() ? NA : std::sqrt(var(ge[sz(k)]) / nest.back()));
  }
  const double q = clab_qnorm(1 - (1 - lv) / 2);
  std::vector<double> e2(sz(nn), NA), s2(sz(nn), NA), lo(sz(nn), NA), hi(sz(nn), NA);
  double crit = 0;
  for (int k = 0; k < nn; ++k) {
    if (!std::isnan(t.col[sz(k)])) continue;
    e2[sz(k)] = est[sz(k)];
    s2[sz(k)] = se[sz(k)];
    lo[sz(k)] = nap(est[sz(k)] - q * se[sz(k)], est[sz(k)], se[sz(k)]);
    hi[sz(k)] = nap(est[sz(k)] + q * se[sz(k)], est[sz(k)], se[sz(k)]);
    if (!gt[sz(k)].empty()) {
      const double mt = mean(gt[sz(k)]);
      crit += static_cast<double>(gt[sz(k)].size()) * mt * mt / nt - cc * var(gt[sz(k)]);
    }
  }
  std::vector<int> vc;
  for (double e : t.col) vc.push_back(std::isnan(e) ? -1 : sat<int>(e) - 1);
  Frame f;
  f.num("node", node);
  f.add("var", vstrs(nm, vc));
  f.num("col", t.col);
  f.num("cut", t.cut);
  f.num("left", t.left);
  f.num("right", t.right);
  f.num("n", t.n);
  f.num("gain", t.gain);
  f.num("nest", nest);
  f.num("est", e2);
  f.num("se", s2);
  f.num("lo", lo);
  f.num("hi", hi);
  std::vector<double> tau;
  for (int i = 0; i < n; ++i) tau.push_back(e2[sz(lf[sz(i)] - 1)]);
  out = vobj();
  put(out, "tree", f.o);
  put(out, "tau", unbox(vnums(tau)));
  put(out, "leaf", unbox(vints(lf)));
  put(out, "split", unbox(vlgls(tr.data(), tr.size())));
  put(out, "crit", vnum(crit));
  put(out, "names", unbox(vstrs(nm)));
  put(out, "level", vnum(lv));
  put(out, "mdl", pqmdl("ctrhon", nm, t.col, t.cut, t.left, t.right, e2, false));
  return true;
}

namespace pq {

// One fit of mcnnm() (.pqmc1): y, o and l column-major N x T.
struct Mc {
  std::vector<double> l, u, t, fit;
  int rank = 0, iter = 0;
  bool conv = false;
};

inline void fe(const std::vector<double> &r, const std::vector<int> &o, int nu, int nt, std::vector<double> &u,
               std::vector<double> &t) {
  auto fill = [](std::vector<double> &v, const std::vector<int> &k) {
    double s = 0;
    int m = 0;
    for (std::size_t i = 0; i < v.size(); ++i) {
      if (k[i]) {
        s += v[i];
        ++m;
      }
    }
    for (std::size_t i = 0; i < v.size(); ++i) {
      if (!k[i]) v[i] = s / m;
    }
  };
  std::vector<double> nu2(sz(nu), 0.0);
  std::vector<int> ku(sz(nu), 0), kt(sz(nt), 0);
  u.assign(sz(nu), 0.0);
  for (int j = 0; j < nt; ++j) {
    for (int i = 0; i < nu; ++i) {
      if (!o[sz(j) * sz(nu) + sz(i)]) continue;
      u[sz(i)] += r[sz(j) * sz(nu) + sz(i)] - t[sz(j)];
      nu2[sz(i)] += 1;
    }
  }
  for (int i = 0; i < nu; ++i) {
    ku[sz(i)] = nu2[sz(i)] > 0;
    if (ku[sz(i)]) u[sz(i)] /= nu2[sz(i)];
  }
  fill(u, ku);
  std::vector<double> tn(sz(nt), 0.0), cn(sz(nt), 0.0);
  for (int j = 0; j < nt; ++j) {
    for (int i = 0; i < nu; ++i) {
      if (!o[sz(j) * sz(nu) + sz(i)]) continue;
      tn[sz(j)] += r[sz(j) * sz(nu) + sz(i)] - u[sz(i)];
      cn[sz(j)] += 1;
    }
    kt[sz(j)] = cn[sz(j)] > 0;
    if (kt[sz(j)]) tn[sz(j)] /= cn[sz(j)];
  }
  fill(tn, kt);
  t = tn;
}

inline void svt(const std::vector<double> &a, int nu, int nt, double s, std::vector<double> &l, int &rank) {
  svk::Mat m(nu, nt);
  m.v = a;
  svk::Mat u, v;
  std::vector<double> d;
  svk::svd(m, u, d, v);
  l.assign(a.size(), 0.0);
  rank = 0;
  for (std::size_t k = 0; k < d.size(); ++k) {
    const double e = std::max(d[k] - s, 0.0);
    if (!(e > 0)) continue;
    ++rank;
    for (int j = 0; j < nt; ++j) {
      for (int i = 0; i < nu; ++i) l[sz(j) * sz(nu) + sz(i)] += u(i, sat<int>(k)) * e * v(j, sat<int>(k));
    }
  }
}

inline Mc mc1(const std::vector<double> &y, const std::vector<int> &o, int nu, int nt, double lam, const Mc &st,
              double tol, int maxit) {
  Mc f = st;
  int no = 0;
  for (int e : o) no += e;
  const double s = lam * no / 2;
  f.fit.assign(y.size(), 0.0);
  for (int j = 0; j < nt; ++j) {
    for (int i = 0; i < nu; ++i) f.fit[sz(j) * sz(nu) + sz(i)] = f.l[sz(j) * sz(nu) + sz(i)] + f.u[sz(i)] + f.t[sz(j)];
  }
  f.iter = 0;
  f.conv = false;
  std::vector<double> r(y.size()), a(y.size()), nf(y.size());
  while (f.iter < maxit) {
    ++f.iter;
    for (std::size_t e = 0; e < y.size(); ++e) r[e] = y[e] - f.l[e];
    fe(r, o, nu, nt, f.u, f.t);
    for (int j = 0; j < nt; ++j) {
      for (int i = 0; i < nu; ++i) {
        const std::size_t e = sz(j) * sz(nu) + sz(i);
        a[e] = o[e] ? y[e] - f.u[sz(i)] - f.t[sz(j)] : f.l[e];
      }
    }
    svt(a, nu, nt, s, f.l, f.rank);
    double dn = 0, fn = 0;
    for (int j = 0; j < nt; ++j) {
      for (int i = 0; i < nu; ++i) {
        const std::size_t e = sz(j) * sz(nu) + sz(i);
        nf[e] = f.l[e] + f.u[sz(i)] + f.t[sz(j)];
        dn += (nf[e] - f.fit[e]) * (nf[e] - f.fit[e]);
        fn += nf[e] * nf[e];
      }
    }
    f.fit = nf;
    if (std::sqrt(dn) / std::max(1.0, std::sqrt(fn)) < tol) {
      f.conv = true;
      break;
    }
  }
  return f;
}

// Labels of unit or time: numbers or strings, sorted (strings byte-wise,
// as sort(method = "radix") in R).
struct Lv {
  bool str = false;
  std::vector<double> d;
  std::vector<std::string> s;
  std::vector<int> code;
  std::size_t size() const { return str ? s.size() : d.size(); }
  std::string name(std::size_t k) const { return str ? s[k] : rfmt(d[k]); }
  Val val(std::size_t k) const { return str ? vstr(s[k]) : vnum(d[k]); }
};

inline bool labs(Ctx &c, const Val &o, const char *w, std::size_t n, Lv &l) {
  (void)w;
  std::vector<Val> e;
  if (o.t == Val::ARR) e = o.a;
  else e.push_back(o);
  if (e.size() != n) return ckstop(c, "`unit` and `time` must have one value per value of `y`");
  l.str = false;
  for (const Val &v : e) {
    if (v.t == Val::NUL) return ckstop(c, "`unit` and `time` must not be missing");
    if (v.t == Val::STR) l.str = true;
  }
  if (l.str) {
    std::vector<std::string> a;
    for (const Val &v : e) a.push_back(v.t == Val::STR ? v.s : rfmt(v.n));
    l.s = a;
    std::sort(l.s.begin(), l.s.end());
    l.s.erase(std::unique(l.s.begin(), l.s.end()), l.s.end());
    for (const std::string &v : a) l.code.push_back(sat<int>(std::lower_bound(l.s.begin(), l.s.end(), v) - l.s.begin()));
  } else {
    std::vector<double> a;
    for (const Val &v : e) a.push_back(v.n);
    l.d = a;
    std::sort(l.d.begin(), l.d.end());
    l.d.erase(std::unique(l.d.begin(), l.d.end()), l.d.end());
    for (double v : a) l.code.push_back(sat<int>(std::lower_bound(l.d.begin(), l.d.end(), v) - l.d.begin()));
  }
  return true;
}

}  // namespace pq

// mcnnm()
bool mcnnm(Ctx &c, Val &out) {
  using namespace pq;
  Nv yv;
  CK(cknum(c, c["y"], "y", yv, false));
  const std::size_t n = yv.n();
  Lv un, tm;
  CK(labs(c, c["unit"], "unit", n, un));
  CK(labs(c, c["time"], "time", n, tm));
  std::vector<double> tr;
  CK(vec(c, b2n(c["trt"]), "trt", sat<int>(n), tr));
  for (double e : tr) {
    if (e != 0 && e != 1) return ckstop(c, "`trt` must be 0 or 1");
  }
  const int nu = sat<int>(un.size()), nt = sat<int>(tm.size());
  std::vector<double> y(sz(nu) * sz(nt), NA), dm(sz(nu) * sz(nt), NA);
  std::vector<char> seen(y.size(), 0);
  for (std::size_t r = 0; r < n; ++r) {
    const std::size_t e = sz(tm.code[r]) * sz(nu) + sz(un.code[r]);
    if (seen[e]) {
      return ckstop(c, "unit `%s` appears twice at time `%s`", un.name(sz(un.code[r])).c_str(),
                    tm.name(sz(tm.code[r])).c_str());
    }
    seen[e] = 1;
    y[e] = yv[r];
    dm[e] = tr[r];
  }
  std::vector<int> o(y.size());
  bool any = false;
  for (std::size_t e = 0; e < y.size(); ++e) {
    o[e] = seen[e] && dm[e] == 0;
    any = any || (seen[e] && dm[e] == 1);
  }
  for (int i = 0; i < nu; ++i) {
    int k = 0;
    for (int j = 0; j < nt; ++j) k += o[sz(j) * sz(nu) + sz(i)];
    if (!k) return ckstop(c, "unit `%s` has no untreated period", un.name(sz(i)).c_str());
  }
  for (int j = 0; j < nt; ++j) {
    int k = 0;
    for (int i = 0; i < nu; ++i) k += o[sz(j) * sz(nu) + sz(i)];
    if (!k) return ckstop(c, "time `%s` has no untreated unit", tm.name(sz(j)).c_str());
  }
  if (!any) return ckstop(c, "no row is treated");
  Nv tl, mx;
  CK(cknumd(c, "tol", 1e-6, tl, -HUGE_VAL, HUGE_VAL, true));
  CK(cknumd(c, "maxit", 5000, mx, 1, HUGE_VAL, false, true));
  const double tol = tl[0];
  const int maxit = sat<int>(mx[0]);
  int no = 0;
  for (int e : o) no += e;
  Mc st0;
  st0.l.assign(y.size(), 0.0);
  st0.u.assign(sz(nu), 0.0);
  st0.t.assign(sz(nt), 0.0);
  for (std::size_t e = 0; e < y.size(); ++e) {
    if (!o[e]) y[e] = std::isnan(y[e]) ? 0.0 : y[e];
  }
  // note: unobserved cells of y never enter: a and the effects use o
  double lam = 0;
  Val cv;
  if (!c.has("lam")) {
    Nv nl, nf;
    CK(cknumd(c, "nlam", 10, nl, 2, HUGE_VAL, false, true));
    CK(cknumd(c, "nfold", 5, nf, 2, HUGE_VAL, false, true));
    int sd0 = 0;
    CK(rseed(c, 1, sd0));
    const int nfold = sat<int>(nf[0]), nlam = sat<int>(nl[0]);
    if (no < 2 * nfold) return ckstop(c, "%d untreated cells cannot make %d folds", no, nfold);
    const Mc f0 = mc1(y, o, nu, nt, HUGE_VAL, st0, tol, maxit);
    std::vector<double> a(y.size(), 0.0);
    for (std::size_t e = 0; e < y.size(); ++e) a[e] = o[e] ? y[e] - f0.fit[e] : 0.0;
    svk::Mat m(nu, nt), u, v;
    m.v = a;
    std::vector<double> dd;
    svk::svd(m, u, dd, v);
    const double lmx = 2 * dd[0] / no;
    if (!(lmx > 0)) return ckstop(c, "the untreated cells leave nothing to fit");
    std::vector<double> lams;
    for (int k = 0; k < nlam; ++k) lams.push_back(lmx * std::pow(10.0, -2.0 * k / (nlam - 1)));
    // sample(rep_len(1:nfold, m)) as R draws it
    std::vector<std::size_t> oc;
    for (std::size_t e = 0; e < o.size(); ++e) {
      if (o[e]) oc.push_back(e);
    }
    svk::rng rg(sd0);
    const std::vector<int> pi = sample(rg, sat<int>(oc.size()), sat<int>(oc.size()));
    std::vector<int> fo(oc.size());
    for (std::size_t i = 0; i < oc.size(); ++i) fo[i] = pi[i] % nfold + 1;
    std::vector<double> mse(sz(nlam), 0.0);
    for (int k = 1; k <= nfold; ++k) {
      std::vector<int> ok = o;
      for (std::size_t i = 0; i < oc.size(); ++i) {
        if (fo[i] == k) ok[oc[i]] = 0;
      }
      Mc st = st0;
      for (int j = 0; j < nlam; ++j) {
        st = mc1(y, ok, nu, nt, lams[sz(j)], st, tol, maxit);
        double s = 0;
        int m2 = 0;
        for (std::size_t i = 0; i < oc.size(); ++i) {
          if (fo[i] != k) continue;
          s += (y[oc[i]] - st.fit[oc[i]]) * (y[oc[i]] - st.fit[oc[i]]);
          ++m2;
        }
        mse[sz(j)] += s / m2 / nfold;
      }
    }
    int b = 0;
    std::vector<double> rm;
    for (int j = 0; j < nlam; ++j) {
      rm.push_back(std::sqrt(mse[sz(j)]));
      if (rm.back() < rm[sz(b)]) b = j;
    }
    lam = lams[sz(b)];
    Frame f;
    f.num("lam", lams);
    f.num("rmse", rm);
    cv = f.o;
  }
  if (c.has("lam")) {
    Nv l;
    CK(cknum(c, c["lam"], "lam", l, true, -HUGE_VAL, HUGE_VAL, true));
    lam = l[0];
  }
  const Mc f = mc1(y, o, nu, nt, lam, st0, tol, maxit);
  if (!f.conv) c.warn.push_back("mcnnm: no convergence within " + rfmt(maxit) + " iterations");
  double mt = 0;
  for (double e : f.t) mt += e;
  mt /= nt;
  // treated cells by unit, then time
  Val eu = varr(), et = varr();
  std::vector<double> ey, e0, ee;
  for (int i = 0; i < nu; ++i) {
    for (int j = 0; j < nt; ++j) {
      const std::size_t e = sz(j) * sz(nu) + sz(i);
      if (!(seen[e] && dm[e] == 1)) continue;
      eu.a.push_back(un.val(sz(i)));
      et.a.push_back(tm.val(sz(j)));
      ey.push_back(y[e]);
      e0.push_back(f.fit[e]);
      ee.push_back(y[e] - f.fit[e]);
    }
  }
  double att = 0;
  for (double e : ee) att += e;
  att /= static_cast<double>(ee.size());
  Frame ef;
  ef.add("unit", eu);
  ef.add("time", et);
  ef.num("y", ey);
  ef.num("y0", e0);
  ef.num("eff", ee);
  Val uv = vobj(), tv = vobj();
  for (int i = 0; i < nu; ++i) put(uv, un.name(sz(i)).c_str(), vnum(f.u[sz(i)] + mt));
  for (int j = 0; j < nt; ++j) put(tv, tm.name(sz(j)).c_str(), vnum(f.t[sz(j)] - mt));
  out = vobj();
  put(out, "att", vnum(att));
  put(out, "eff", ef.o);
  put(out, "y0", vmat(f.fit, nu, nt));
  put(out, "l", vmat(f.l, nu, nt));
  put(out, "unit", uv);
  put(out, "time", tv);
  put(out, "lam", vnum(lam));
  put(out, "cv", cv);
  put(out, "rank", vnum(f.rank));
  put(out, "iter", vnum(f.iter));
  put(out, "conv", vbool(f.conv));
  put(out, "nobs", vnum(no));
  return true;
}
