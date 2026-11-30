// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// Tests of randomness, sampling, survey estimators, causal g-methods,
// balancing weights and evidence factors (R/runtst.R, R/evfac.R,
// R/svyrat.R, R/ppssmp.R, R/gform.R, R/ebal.R) for clab_jrun(): each
// entry mirrors the R function of its name, with the same checks in the
// same order and words and the same formulas in the same order of
// operations. A sum() of R adds in long double, as lsum() does here; the
// draws come from clab_unif(), the generator of cunif(). In R a seed left
// out is drawn from R's generator; outside R there is none, so a function
// that draws needs `seed`.

namespace w6 {

// ------------------------------------------------------------- shared

inline double lsum(const std::vector<double> &x) {
  long double s = 0;
  for (double e : x) s += e;
  return static_cast<double>(s);
}

inline double lmean(const std::vector<double> &x) { return lsum(x) / static_cast<double>(x.size()); }

// median() of R: the middle value, or the mean of the middle two.
inline double rmed(std::vector<double> x) {
  std::sort(x.begin(), x.end());
  const std::size_t n = x.size(), h = n / 2;
  if (n % 2 == 1) return x[h];
  long double s = static_cast<long double>(x[h - 1]) + x[h];
  return static_cast<double>(s / 2);
}

// var() of R (n - 1 denominator) about the mean.
inline double rvar(const std::vector<double> &x) {
  const double m = lmean(x);
  std::vector<double> d(x.size());
  for (std::size_t i = 0; i < x.size(); ++i) d[i] = (x[i] - m) * (x[i] - m);
  return lsum(d) / static_cast<double>(x.size() - 1);
}

inline Val numna(double x) { return std::isnan(x) ? Val() : vnum(x); }

// A choice argument by .ckmarg().
inline bool choice(Ctx &c, const char *nm, std::initializer_list<const char *> ch, int &k) {
  std::vector<std::string> v;
  for (const char *s : ch) v.push_back(s);
  return ckarg(c, nm, v, k);
}

// .ckflag() with a default.
inline bool flg(Ctx &c, const char *nm, bool def, bool &b) {
  if (!c.has(nm)) {
    b = def;
    return true;
  }
  return flag(c, c[nm], nm, b);
}

// A seed as .xpseed() reads it (outside R it is needed).
inline bool seed(Ctx &c, unsigned int &s) { return ax::xseed(c, s); }

// n uniforms of cunif(n, seed).
inline std::vector<double> unif(unsigned int s, std::size_t n) {
  std::vector<double> u(n);
  if (n) clab_unif(static_cast<double>(s), sat<int>(n), u.data());
  return u;
}

// A numeric matrix argument as .w6mat() reads it: a matrix (rows), or a
// vector as one column; column-major, with its column names (x1.. when
// it has none, as R's "x1", "x2", ...). An object of columns (a data
// frame) is read by its columns.
struct Mat {
  std::vector<double> v;
  std::size_t nr = 0, nc = 0;
  std::vector<std::string> nm;
  double operator()(std::size_t i, std::size_t j) const { return v[i + nr * j]; }
};

inline bool mat(Ctx &c, const char *nm, Mat &m) {
  const Val &o = c[nm];
  m = Mat();
  if (o.t == Val::OBJ) {
    for (std::size_t j = 0; j < o.a.size(); ++j) {
      Nv d;
      CK(cknum(c, o.a[j], nm, d, false));
      if (j == 0) m.nr = d.n();
      if (d.n() != m.nr) return ckstop(c, "the columns of `%s` must have one length", nm);
      m.v.insert(m.v.end(), d.v.begin(), d.v.end());
      m.nm.push_back(o.k[j]);
    }
    m.nc = o.a.size();
    if (m.nc == 0) return ckstop(c, "`%s` must have at least one value", nm);
    return true;
  }
  Nv d;
  CK(cknum(c, o, nm, d, false));
  m.v = d.v;
  if (d.nr >= 0) {
    m.nr = sat<std::size_t>(d.nr);
    m.nc = sat<std::size_t>(d.nc);
  } else {
    m.nr = d.n();
    m.nc = 1;
  }
  for (std::size_t j = 0; j < m.nc; ++j) m.nm.push_back(std::string(nm) + std::to_string(j + 1));
  return true;
}

// ------------------------------------------------------------- runtst

inline double lch(double a, double b) {
  if (b < 0 || b > a) return -HUGE_VAL;
  return std::lgamma(a + 1) - std::lgamma(b + 1) - std::lgamma(a - b + 1);
}

inline void rtab(double n1, double n2, std::vector<double> &r, std::vector<double> &p) {
  const double n = n1 + n2, lt = lch(n, n1);
  const double top = 2 * std::fmin(n1, n2) + (n1 != n2 ? 1 : 0);
  r.clear();
  p.clear();
  for (double x = 2; x <= top; x += 1) {
    const double k = std::floor(x / 2);
    double q;
    if (std::fmod(x, 2) == 0) {
      q = 2 * std::exp(lch(n1 - 1, k - 1) + lch(n2 - 1, k - 1) - lt);
    } else {
      q = std::exp(lch(n1 - 1, k) + lch(n2 - 1, k - 1) - lt) + std::exp(lch(n1 - 1, k - 1) + lch(n2 - 1, k) - lt);
    }
    r.push_back(x);
    p.push_back(q);
  }
}

inline void rtud(std::size_t m, std::vector<double> &r, std::vector<double> &p) {
  p.assign(1, 1.0);
  for (std::size_t j = 3; j <= m; ++j) {
    std::vector<double> q(j - 1);
    const double dj = static_cast<double>(j);
    for (std::size_t i = 0; i + 1 < j; ++i) {
      const double rr = static_cast<double>(i + 1);
      const double a = i < p.size() ? p[i] : 0.0;
      const double b = i >= 1 && i - 1 < p.size() ? p[i - 1] : 0.0;
      const double cc = i >= 2 && i - 2 < p.size() ? p[i - 2] : 0.0;
      q[i] = (rr * a + 2 * b + (dj - rr) * cc) / dj;
    }
    p = q;
  }
  r.clear();
  for (std::size_t i = 0; i < p.size(); ++i) r.push_back(static_cast<double>(i + 1));
}

bool runtst(Ctx &c, Val &out) {
  int type = 0, alt = 0;
  CK(choice(c, "type", {"ab", "ud"}, type));
  CK(choice(c, "alt", {"two", "less", "greater"}, alt));
  bool narm = false;
  CK(flg(c, "narm", false, narm));
  const Val &o = c["x"];
  if (o.t == Val::NUL || vlen(o) == 0 || o.t == Val::OBJ) {
    return ckstop(c, "`x` must be numbers, text, a factor or TRUE and FALSE");
  }
  for (const Val &e : o.a) {
    if (e.t == Val::ARR || e.t == Val::OBJ) return ckstop(c, "`x` must be numbers, text, a factor or TRUE and FALSE");
  }
  const bool num = isnum(o);
  std::vector<double> xv;
  std::vector<std::string> xs;
  const Val a = asarr(o);
  bool anyna = false;
  for (const Val &e : a.a) anyna = anyna || e.t == Val::NUL;
  if (anyna && !narm) return ckstop(c, "`x` has missing values: give `narm = TRUE` to drop them");
  if (num) {
    for (double v : dbl(o)) {
      if (!std::isnan(v)) xv.push_back(v);
    }
  } else {
    for (const Val &e : a.a) {
      if (e.t == Val::NUL) continue;
      std::vector<std::string> one;
      if (!alabs(e, one)) return ckstop(c, "`x` must be numbers, text, a factor or TRUE and FALSE");
      xs.push_back(one[0]);
    }
  }
  const bool hasthr = c.has("thr");
  double thr = NAN;
  if (hasthr) {
    if (!num || type == 1) return ckstop(c, "`thr` is only for numbers and `type = \"ud\"`");
    Nv q;
    CK(cknum(c, c["thr"], "thr", q));
    thr = q[0];
  }
  std::vector<char> s;
  std::vector<std::string> lab;
  double n1 = NAN, n2 = NAN;
  if (type == 1) {
    if (!num) return ckstop(c, "`type = \"ud\"` needs numbers");
    for (double v : xv) {
      if (!std::isfinite(v)) return ckstop(c, "`x` must be finite");
    }
    for (std::size_t i = 1; i < xv.size(); ++i) {
      const double d = xv[i] - xv[i - 1];
      if (d != 0) s.push_back(d > 0);
    }
    if (s.size() < 2) return ckstop(c, "`type = \"ud\"` needs at least three values with non-zero differences");
    lab = {"down", "up"};
  } else {
    if (num) {
      for (double v : xv) {
        if (!std::isfinite(v)) return ckstop(c, "`x` must be finite");
      }
      std::vector<double> u(xv);
      std::sort(u.begin(), u.end());
      u.erase(std::unique(u.begin(), u.end()), u.end());
      if (!hasthr && u.size() > 2) thr = rmed(xv);
      if (!std::isnan(thr)) {
        for (double v : xv) {
          if (v != thr) s.push_back(v > thr);
        }
        lab = {"below", "above"};
      } else {
        if (u.size() != 2) return ckstop(c, "`x` must hold labels of two kinds, not %d", sat<int>(u.size()));
        for (double v : xv) s.push_back(v == u[1]);
        lab = {rfmt(u[0]), rfmt(u[1])};
      }
    } else {
      std::vector<std::string> u(xs);
      std::sort(u.begin(), u.end(), [](const std::string &p, const std::string &q) { return std::strcmp(p.c_str(), q.c_str()) < 0; });
      u.erase(std::unique(u.begin(), u.end()), u.end());
      if (u.size() != 2) return ckstop(c, "`x` must hold labels of two kinds, not %d", sat<int>(u.size()));
      for (const std::string &v : xs) s.push_back(v == u[1]);
      lab = u;
    }
    double k2 = 0;
    for (char b : s) k2 += b ? 1 : 0;
    n2 = k2;
    n1 = static_cast<double>(s.size()) - k2;
    if (n1 == 0 || n2 == 0) {
      return ckstop(c, "`x` must hold both kinds of value (after dropping those equal to `thr`)");
    }
  }
  double r = 1;
  for (std::size_t i = 1; i < s.size(); ++i) r += s[i] != s[i - 1] ? 1 : 0;
  std::vector<double> dr, dp;
  double n, mu, v;
  if (type == 0) {
    n = n1 + n2;
    rtab(n1, n2, dr, dp);
    mu = 1 + 2 * n1 * n2 / n;
    v = 2 * n1 * n2 * (2 * n1 * n2 - n) / (n * n * (n - 1));
  } else {
    n = static_cast<double>(s.size()) + 1;
    rtud(s.size() + 1, dr, dp);
    mu = (2 * n - 1) / 3;
    v = (16 * n - 29) / 90;
  }
  const double sd = std::sqrt(v);
  std::vector<double> tl, tg;
  for (std::size_t i = 0; i < dr.size(); ++i) {
    if (dr[i] <= r) tl.push_back(dp[i]);
    if (dr[i] >= r) tg.push_back(dp[i]);
  }
  const double pl = lsum(tl), pg = lsum(tg);
  const double zl = (r + 0.5 - mu) / sd, zg = (r - 0.5 - mu) / sd;
  double p, z, pz;
  if (alt == 1) {
    p = pl;
    z = zl;
    pz = clab_pnorm(zl);
  } else if (alt == 2) {
    p = pg;
    z = zg;
    pz = clab_pnorm(-zg);
  } else {
    p = std::fmin(1, 2 * std::fmin(pl, pg));
    z = r < mu ? zl : zg;
    pz = std::fmin(1, 2 * std::fmin(clab_pnorm(zl), clab_pnorm(-zg)));
  }
  static const char *const an[] = {"two", "less", "greater"};
  Frame d;
  d.num("r", dr);
  d.num("prob", dp);
  out = vobj();
  put(out, "stat", vnum(r));
  put(out, "n1", numna(n1));
  put(out, "n2", numna(n2));
  put(out, "n", vnum(n));
  put(out, "lab", vstrs(lab));
  put(out, "thr", numna(thr));
  put(out, "mean", vnum(mu));
  put(out, "sd", vnum(sd));
  put(out, "z", vnum(z));
  put(out, "pz", vnum(pz));
  put(out, "p", vnum(std::fmin(p, 1)));
  put(out, "dist", d.o);
  put(out, "type", vstr(type == 0 ? "ab" : "ud"));
  put(out, "alt", vstr(an[alt]));
  return true;
}

}  // namespace w6
