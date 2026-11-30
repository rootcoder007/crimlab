// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// Tests of randomness, sampling, survey estimators, causal g-methods,
// balancing weights and evidence factors (R/runtst.R, R/evfac.R,
// R/svyrat.R, R/ppssmp.R, R/gform.R, R/ebwt.R) for clab_jrun(): each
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
inline bool getseed(Ctx &c, unsigned int &s) { return ax::xseed(c, s); }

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
  const Val a = ax::asarr(o);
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
    if (!num || type == 1) return ckstop(c, "`thr` is only for numbers and `type = \"ab\"`");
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
    v = n == 3 ? 2.0 / 9 : (16 * n - 29) / 90;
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


// -------------------------------------------------------------- evfac

// .eftpm(): the truncated product P-value of p at tau.
inline double eftpm(const std::vector<double> &p, double tau) {
  std::vector<double> lg;
  bool zero = false;
  for (double v : p) {
    if (v <= tau) {
      if (v == 0) zero = true;
      lg.push_back(std::log(v));
    }
  }
  if (lg.empty()) return 1;
  if (zero) return 0;
  const std::size_t k = p.size();
  const double lw = lsum(lg);
  long double tot = 0;
  for (std::size_t j = 1; j <= k; ++j) {
    const double dj = static_cast<double>(j);
    const double cf = std::exp(lch(static_cast<double>(k), dj)) * std::pow(1 - tau, static_cast<double>(k - j));
    if (lw <= dj * std::log(tau)) {
      const double q = dj * std::log(tau) - lw;
      std::vector<double> tm(j);
      for (std::size_t s = 0; s < j; ++s) {
        const double ds = static_cast<double>(s);
        tm[s] = std::exp(lw + (s == 0 ? 0.0 : ds * std::log(q)) - std::lgamma(ds + 1));
      }
      tot = tot + cf * lsum(tm);
    } else {
      tot = tot + cf * std::pow(tau, dj);
    }
  }
  return std::fmin(1.0, static_cast<double>(tot));
}

// A numeric matrix that may hold missing values (NaN): an array of rows
// or an object of columns; names "g1".. when it has none.
inline bool matna(Ctx &c, const char *nm, const char *pre, Mat &m, const char *msg) {
  const Val &o = c[nm];
  m = Mat();
  auto cell = [](const Val &e, double &x) {
    if (e.t == Val::NUL) {
      x = NAN;
      return true;
    }
    if (e.t != Val::NUM) return false;
    x = e.n;
    return true;
  };
  if (o.t == Val::OBJ) {
    m.nc = o.a.size();
    for (std::size_t j = 0; j < m.nc; ++j) {
      const Val col = ax::asarr(o.a[j]);
      if (j == 0) m.nr = col.a.size();
      if (col.a.size() != m.nr) return ckstop(c, "%s", msg);
      for (const Val &e : col.a) {
        double x = 0;
        if (!cell(e, x)) return ckstop(c, "%s", msg);
        m.v.push_back(x);
      }
      m.nm.push_back(o.k[j]);
    }
    return true;
  }
  if (o.t != Val::ARR || o.a.empty() || o.a[0].t != Val::ARR) return ckstop(c, "%s", msg);
  m.nr = o.a.size();
  m.nc = o.a[0].a.size();
  std::vector<double> rm;
  for (const Val &r : o.a) {
    if (r.t != Val::ARR || r.a.size() != m.nc) return ckstop(c, "%s", msg);
    for (const Val &e : r.a) {
      double x = 0;
      if (!cell(e, x)) return ckstop(c, "%s", msg);
      rm.push_back(x);
    }
  }
  m.v.assign(m.nr * m.nc, 0.0);
  for (std::size_t i = 0; i < m.nr; ++i)
    for (std::size_t j = 0; j < m.nc; ++j) m.v[i + m.nr * j] = rm[i * m.nc + j];
  for (std::size_t j = 0; j < m.nc; ++j) m.nm.push_back(std::string(pre) + std::to_string(j + 1));
  return true;
}

// rank() of R with mid-ranks on ties.
inline std::vector<double> rrank(const std::vector<double> &x) {
  const std::size_t n = x.size();
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&x](std::size_t a, std::size_t b) { return x[a] < x[b]; });
  std::vector<double> r(n);
  for (std::size_t i = 0; i < n;) {
    std::size_t j = i;
    while (j + 1 < n && x[o[j + 1]] == x[o[i]]) ++j;
    const double v = (static_cast<double>(i) + static_cast<double>(j)) / 2 + 1;
    for (std::size_t k = i; k <= j; ++k) r[o[k]] = v;
    i = j + 1;
  }
  return r;
}

bool evfac(Ctx &c, Val &out) {
  int alt = 0;
  CK(choice(c, "alt", {"less", "greater"}, alt));
  bool narm = false;
  CK(flg(c, "narm", false, narm));
  if (c.has("p") == c.has("y")) return ckstop(c, "give one of `p` and `y`");
  Nv q;
  CK(cknumd(c, "trunc", 1, q, 0, 1));
  const double tau = q[0];
  if (tau == 0) return ckstop(c, "`trunc` must be above 0");
  CK(cknumd(c, "alpha", 0.05, q, 0, 1));
  const double alpha = q[0];
  std::vector<std::vector<double>> p;
  std::vector<std::vector<std::string>> g;
  Val fac;
  if (c.has("y")) {
    Mat m;
    CK(matna(c, "y", "g", m, "`y` must be a numeric matrix of blocks by three or more groups"));
    if (m.nc < 3 || m.nr < 1) return ckstop(c, "`y` must be a numeric matrix of blocks by three or more groups");
    std::vector<std::size_t> keep;
    for (std::size_t i = 0; i < m.nr; ++i) {
      bool ok = true;
      for (std::size_t j = 0; j < m.nc; ++j) ok = ok && !std::isnan(m(i, j));
      if (ok) keep.push_back(i);
    }
    if (keep.size() < m.nr) {
      if (!narm) return ckstop(c, "`y` has missing values: give `narm = TRUE` to drop blocks");
      if (keep.empty()) return ckstop(c, "`y` has no complete block");
    }
    for (std::size_t i : keep)
      for (std::size_t j = 0; j < m.nc; ++j) {
        if (!std::isfinite(m(i, j))) return ckstop(c, "`y` must be finite");
      }
    std::vector<std::string> fn;
    std::vector<double> st, mn, vr, zz, pp;
    for (std::size_t j = m.nc; j >= 2; --j) {
      std::vector<double> sa, sm, sv;
      for (std::size_t i : keep) {
        std::vector<double> row(j);
        for (std::size_t k = 0; k < j; ++k) row[k] = m(i, k);
        const std::vector<double> a = rrank(row);
        const double am = lmean(a);
        std::vector<double> d(j);
        for (std::size_t k = 0; k < j; ++k) d[k] = (a[k] - am) * (a[k] - am);
        sa.push_back(a[j - 1]);
        sm.push_back(am);
        sv.push_back(lsum(d) / static_cast<double>(j));
      }
      const double t = lsum(sa), e = lsum(sm), v = lsum(sv), z = (t - e) / std::sqrt(v);
      fn.push_back(m.nm[j - 1] + " vs " + m.nm[0] + ".." + m.nm[j - 1]);
      st.push_back(t);
      mn.push_back(e);
      vr.push_back(v);
      zz.push_back(z);
      pp.push_back(alt == 0 ? clab_pnorm(z) : clab_pnorm(-z));
    }
    for (double v : vr) {
      if (v == 0) return ckstop(c, "a factor has no variance: every block is tied");
    }
    Frame f;
    f.str("fac", fn);
    f.num("stat", st);
    f.num("mean", mn);
    f.num("var", vr);
    f.num("z", zz);
    f.num("p", pp);
    fac = f.o;
    for (double v : pp) p.push_back({v});
  } else {
    const Val &o = c["p"];
    bool lst = o.t == Val::ARR && !o.a.empty();
    for (const Val &e : o.a) lst = lst && (e.t == Val::ARR || e.t == Val::OBJ);
    auto okv = [](const std::vector<double> &v) {
      if (v.empty()) return false;
      for (double x : v) {
        if (std::isnan(x) || x < 0 || x > 1) return false;
      }
      return true;
    };
    if (lst) {
      if (o.a.size() < 2) return ckstop(c, "`p` must be a list of two or more vectors of P-values from 0 to 1");
      for (const Val &e : o.a) {
        if (!isnum(e)) return ckstop(c, "`p` must be a list of two or more vectors of P-values from 0 to 1");
        std::vector<double> v = dbl(e);
        if (!okv(v)) return ckstop(c, "`p` must be a list of two or more vectors of P-values from 0 to 1");
        p.push_back(v);
      }
    } else {
      if (!isnum(o) || o.t == Val::OBJ) return ckstop(c, "`p` must be two or more P-values from 0 to 1");
      std::vector<double> v = dbl(o);
      if (!okv(v) || v.size() < 2) return ckstop(c, "`p` must be two or more P-values from 0 to 1");
      for (double x : v) p.push_back({x});
    }
  }
  for (std::size_t j = 0; j < p.size(); ++j) {
    const Val *e = c.has("p") && c["p"].t == Val::ARR && j < c["p"].a.size() ? &c["p"].a[j] : nullptr;
    std::vector<std::string> l;
    if (e != nullptr && e->t == Val::OBJ) {
      l = e->k;
    } else {
      for (std::size_t i = 0; i < p[j].size(); ++i) l.push_back(std::to_string(i + 1));
    }
    g.push_back(l);
  }
  const std::size_t k = p.size();
  std::size_t nrow = 1;
  for (const auto &v : p) nrow *= v.size();
  std::vector<std::vector<std::string>> gl(k);
  std::vector<std::vector<double>> pl(k);
  std::vector<double> comb(nrow);
  std::vector<char> rej(nrow);
  std::vector<std::string> corr(nrow);
  for (std::size_t r = 0; r < nrow; ++r) {
    std::size_t rest = r;
    std::vector<double> pv(k);
    std::string cs;
    for (std::size_t j = 0; j < k; ++j) {
      const std::size_t i = rest % p[j].size();
      rest /= p[j].size();
      pv[j] = p[j][i];
      gl[j].push_back(g[j][i]);
      pl[j].push_back(pv[j]);
      if (pv[j] <= alpha) cs += (cs.empty() ? "" : ",") + std::to_string(j + 1);
    }
    comb[r] = eftpm(pv, tau);
    rej[r] = comb[r] <= alpha;
    corr[r] = cs;
  }
  Frame gr;
  for (std::size_t j = 0; j < k; ++j) gr.str(("g" + std::to_string(j + 1)).c_str(), gl[j]);
  for (std::size_t j = 0; j < k; ++j) gr.num(("p" + std::to_string(j + 1)).c_str(), pl[j]);
  gr.num("comb", comb);
  gr.add("rej", fb::vbools(rej));
  gr.str("corr", corr);
  Val tab;
  if (k == 2) tab = vmat(comb, sat<int>(p[0].size()), sat<int>(p[1].size()));
  out = vobj();
  put(out, "fac", fac);
  put(out, "grid", gr.o);
  put(out, "tab", tab);
  put(out, "trunc", vnum(tau));
  put(out, "alpha", vnum(alpha));
  return true;
}


// ------------------------------------------------------------- svyrat

struct Sd {
  std::vector<double> y, x, w, fpc;
  std::vector<int> h, j;  // stratum and first-stage codes
  bool hasf = false;
};

// numbers of an argument with nulls as NaN; false when not numbers.
inline bool nums(Ctx &c, const char *nm, std::vector<double> &v) {
  const Val &o = c[nm];
  if (!isnum(o) || o.t == Val::OBJ || vlen(o) == 0) return ckstop(c, "`%s` must be numbers", nm);
  v = dbl(o);
  return true;
}

// .srdat()
inline bool srdat(Ctx &c, bool narm, Sd &d) {
  CK(nums(c, "y", d.y));
  CK(nums(c, "x", d.x));
  const std::size_t n = d.y.size();
  if (d.x.size() != n) return ckstop(c, "`x` must have one value per `y`, %d", sat<int>(n));
  if (c.has("w")) {
    CK(nums(c, "w", d.w));
  } else {
    d.w.assign(n, 1.0);
  }
  const char *ln[] = {"w", "strata", "psu", "fpc"};
  for (const char *nm : ln) {
    if (c.has(nm) && vlen(c[nm]) != n) return ckstop(c, "`%s` must have one value per `y`, %d", nm, sat<int>(n));
  }
  std::vector<char> na(n, 0);
  for (std::size_t i = 0; i < n; ++i) na[i] = std::isnan(d.y[i]) || std::isnan(d.x[i]) || std::isnan(d.w[i]);
  const Val hs = c.has("strata") ? ax::asarr(c["strata"]) : Val(), ps = c.has("psu") ? ax::asarr(c["psu"]) : Val();
  if (c.has("strata"))
    for (std::size_t i = 0; i < n; ++i) na[i] = na[i] || hs.a[i].t == Val::NUL;
  if (c.has("psu"))
    for (std::size_t i = 0; i < n; ++i) na[i] = na[i] || ps.a[i].t == Val::NUL;
  std::vector<double> f;
  if (c.has("fpc")) {
    CK(nums(c, "fpc", f));
    for (std::size_t i = 0; i < n; ++i) na[i] = na[i] || std::isnan(f[i]);
  }
  bool any = false;
  for (char e : na) any = any || e;
  if (any && !narm) return ckstop(c, "missing values in the data: give `narm = TRUE` to drop them");
  Val hk = varr(), pk = varr();
  std::vector<double> y, x, w, ff;
  for (std::size_t i = 0; i < n; ++i) {
    if (na[i]) continue;
    y.push_back(d.y[i]);
    x.push_back(d.x[i]);
    w.push_back(d.w[i]);
    if (c.has("strata")) hk.a.push_back(hs.a[i]);
    if (c.has("psu")) pk.a.push_back(ps.a[i]);
    if (c.has("fpc")) ff.push_back(f[i]);
  }
  d.y = y;
  d.x = x;
  d.w = w;
  const std::size_t m = y.size();
  if (m < 2) return ckstop(c, "`y` must have at least two values");
  for (std::size_t i = 0; i < m; ++i) {
    if (!std::isfinite(y[i]) || !std::isfinite(x[i])) return ckstop(c, "`y` and `x` must be finite");
  }
  for (double e : w) {
    if (!std::isfinite(e) || e <= 0) return ckstop(c, "`w` must be positive");
  }
  if (c.has("strata")) {
    Lab L;
    if (!codes(c, hk, "strata", m, L)) return false;
    d.h = L.code;
  } else {
    d.h.assign(m, 0);
  }
  if (c.has("psu")) {
    Lab L;
    if (!codes(c, pk, "psu", m, L)) return false;
    d.j = L.code;
  } else {
    for (std::size_t i = 0; i < m; ++i) d.j.push_back(sat<int>(i));
  }
  if (c.has("fpc")) {
    for (double e : ff) {
      if (!std::isfinite(e)) return ckstop(c, "`fpc` must be finite");
    }
    d.fpc = ff;
    d.hasf = true;
  }
  return true;
}

// .srvar(): the design variance of the total of u, and df.
inline bool srvar(Ctx &c, const std::vector<double> &u, const Sd &d, int lonely, double &v, double &df) {
  std::map<std::pair<int, int>, long double> tot;
  for (std::size_t i = 0; i < u.size(); ++i) tot[{d.h[i], d.j[i]}] += u[i];
  std::map<int, double> fh;
  if (d.hasf) {
    for (std::size_t i = 0; i < u.size(); ++i) {
      auto it = fh.find(d.h[i]);
      if (it == fh.end()) {
        fh[d.h[i]] = d.fpc[i];
      } else if (it->second != d.fpc[i]) {
        return ckstop(c, "`fpc` must be constant within a stratum");
      }
    }
  }
  std::map<int, std::vector<double>> by;
  std::vector<double> all;
  for (const auto &e : tot) {
    by[e.first.first].push_back(static_cast<double>(e.second));
    all.push_back(static_cast<double>(e.second));
  }
  const double ubar = lmean(all);
  long double s = 0;
  for (const auto &e : by) {
    const std::vector<double> &us = e.second;
    const double nh = static_cast<double>(us.size());
    double f = 0;
    if (d.hasf) {
      const double big = fh[e.first];
      if (big < nh) return ckstop(c, "`fpc` must be at least the first-stage units sampled in each stratum");
      f = nh / big;
    }
    if (us.size() == 1) {
      if (lonely == 0) {
        return ckstop(c, "a stratum has one first-stage unit: give `lonely = \"certainty\"` or `\"adjust\"`");
      }
      if (lonely == 2) s += (1 - f) * (us[0] - ubar) * (us[0] - ubar);
    } else {
      const double m = lmean(us);
      std::vector<double> q(us.size());
      for (std::size_t i = 0; i < us.size(); ++i) q[i] = (us[i] - m) * (us[i] - m);
      s += (1 - f) * nh / (nh - 1) * lsum(q);
    }
  }
  v = static_cast<double>(s);
  df = static_cast<double>(all.size()) - static_cast<double>(by.size());
  return true;
}

inline Val srout(const double *est, const double *se, double df, double level, int type, int phase, double b0,
                 double b1, double xb, double yb, double xu, const Sd &d) {
  const double q = clab_qt(1 - (1 - level) / 2, df, 1);
  std::vector<double> e(est, est + 3), s(se, se + 3), lo(3), hi(3);
  for (int i = 0; i < 3; ++i) {
    lo[i] = e[i] - q * s[i];
    hi[i] = e[i] + q * s[i];
  }
  auto col = [](const std::vector<double> &v) {
    Val a = varr();
    for (double x : v) a.a.push_back(numna(x));
    return a;
  };
  Frame f;
  f.str("par", {type == 0 ? "ratio" : "slope", "total", "mean"});
  f.add("est", col(e));
  f.add("se", col(s));
  f.add("lo", col(lo));
  f.add("hi", col(hi));
  Val cf = vobj();
  put(cf, "b0", vnum(b0));
  put(cf, "b1", vnum(b1));
  Frame dd;
  dd.num("x", d.x);
  dd.num("y", d.y);
  Val out = vobj();
  put(out, "est", f.o);
  put(out, "coef", cf);
  put(out, "xbar", vnum(xb));
  put(out, "ybar", vnum(yb));
  put(out, "xu", numna(xu));
  put(out, "df", vnum(df));
  put(out, "n", vnum(static_cast<double>(d.y.size())));
  put(out, "type", vstr(type == 0 ? "ratio" : "reg"));
  put(out, "phase", vnum(phase));
  put(out, "level", vnum(level));
  put(out, "data", dd.o);
  return out;
}

bool svyrat(Ctx &c, Val &out) {
  int type = 0, lonely = 0;
  CK(choice(c, "type", {"ratio", "reg"}, type));
  CK(choice(c, "lonely", {"fail", "certainty", "adjust"}, lonely));
  bool narm = false;
  CK(flg(c, "narm", false, narm));
  Nv q;
  CK(cknumd(c, "level", 0.95, q, 0, 1));
  const double level = q[0];
  if (level == 0 || level == 1) return ckstop(c, "`level` must be between 0 and 1");
  Sd d;
  CK(srdat(c, narm, d));
  const double n = static_cast<double>(d.y.size());
  const bool hasN = c.has("N");
  double N = NAN;
  if (hasN) {
    CK(cknum(c, c["N"], "N", q));
    N = q[0];
    if (N < n) return ckstop(c, "`N` must be at least %d, the sample", sat<int>(n));
  }
  if (c.has("x1")) {
    if (c.has("tx") || c.has("w") || c.has("strata") || c.has("psu") || c.has("fpc") || type != 0) {
      return ckstop(c, "`x1` (two phases) is for simple random samples and the ratio form: no `tx`, `w`, `strata`, "
                       "`psu`, `fpc` or `type = \"reg\"`");
    }
    if (!hasN) return ckstop(c, "`N` is needed with `x1`");
    Nv x1;
    CK(cknum(c, c["x1"], "x1", x1, false));
    const double n1 = static_cast<double>(x1.n()), n2 = n;
    if (n1 < n2) return ckstop(c, "`x1` must hold the whole first phase, at least %d values", sat<int>(n2));
    if (N < n1) return ckstop(c, "`N` must be at least %d, the first phase", sat<int>(n1));
    const double xb = lmean(d.x);
    if (xb == 0) return ckstop(c, "`x` sums to 0: no ratio");
    const double yb = lmean(d.y), b = yb / xb;
    std::vector<double> e2(d.y.size());
    for (std::size_t i = 0; i < d.y.size(); ++i) {
      const double e = d.y[i] - b * d.x[i];
      e2[i] = e * e;
    }
    const double x1b = lmean(x1.v), tot = N * x1b * b;
    const double v = N * N * (1 - n1 / N) * rvar(d.y) / n1 + N * N * (1 - n2 / n1) * (lsum(e2) / (n2 - 1)) / n2;
    const double est[] = {b, tot, tot / N}, se[] = {NAN, std::sqrt(v), std::sqrt(v) / N};
    out = srout(est, se, n2 - 1, level, 0, 2, 0, b, xb, yb, x1b, d);
    return true;
  }
  if (!c.has("tx")) return ckstop(c, "`tx`, the population total of `x`, is needed");
  CK(cknum(c, c["tx"], "tx", q));
  const double tx = q[0];
  const std::size_t m = d.y.size();
  std::vector<double> t(m);
  for (std::size_t i = 0; i < m; ++i) t[i] = d.w[i] * d.y[i];
  const double wy = lsum(t);
  for (std::size_t i = 0; i < m; ++i) t[i] = d.w[i] * d.x[i];
  const double wx = lsum(t), nh = lsum(d.w), nk = hasN ? N : nh;
  std::vector<double> u1(m), u2(m);
  double tot, b0, b1;
  if (type == 0) {
    if (wx == 0) return ckstop(c, "`x` sums to 0: no ratio");
    b0 = 0;
    b1 = wy / wx;
    tot = b1 * tx;
    for (std::size_t i = 0; i < m; ++i) {
      const double e = d.y[i] - b1 * d.x[i];
      u1[i] = d.w[i] * e / wx;
      u2[i] = d.w[i] * e * tx / wx;
    }
  } else {
    const double xw = wx / nh, yw = wy / nh;
    for (std::size_t i = 0; i < m; ++i) t[i] = d.w[i] * (d.x[i] - xw) * (d.x[i] - xw);
    const double sxx = lsum(t);
    if (sxx == 0) return ckstop(c, "`x` is constant: no regression");
    for (std::size_t i = 0; i < m; ++i) t[i] = d.w[i] * (d.x[i] - xw) * (d.y[i] - yw);
    b1 = lsum(t) / sxx;
    b0 = yw - b1 * xw;
    tot = wy + b0 * (nk - nh) + b1 * (tx - wx);
    for (std::size_t i = 0; i < m; ++i) {
      const double e = d.y[i] - b0 - b1 * d.x[i];
      u1[i] = d.w[i] * (d.x[i] - xw) * e / sxx;
      u2[i] = d.w[i] * e;
    }
  }
  double v1, v2, df;
  CK(srvar(c, u1, d, lonely, v1, df));
  CK(srvar(c, u2, d, lonely, v2, df));
  const double est[] = {b1, tot, hasN ? tot / N : NAN};
  const double se[] = {std::sqrt(v1), std::sqrt(v2), hasN ? std::sqrt(v2 / (N * N)) : NAN};
  out = srout(est, se, df, level, type, 1, b0, b1, wx / nh, wy / nh, hasN ? tx / N : NAN, d);
  return true;
}


// ------------------------------------------------------------- ppssmp

// .pppik()
inline std::vector<double> pppik(const std::vector<double> &a, double n) {
  const std::size_t N = a.size();
  std::vector<char> ct(N, 0);
  std::vector<double> pik(N, 0.0);
  std::vector<std::size_t> r;
  std::vector<double> p;
  for (;;) {
    r.clear();
    std::vector<double> ar;
    double nc = 0;
    for (std::size_t i = 0; i < N; ++i) {
      if (ct[i]) nc += 1;
      if (!ct[i] && a[i] > 0) {
        r.push_back(i);
        ar.push_back(a[i]);
      }
    }
    const double sa = lsum(ar);
    p.assign(r.size(), 0.0);
    bool any = false;
    for (std::size_t k = 0; k < r.size(); ++k) {
      p[k] = (n - nc) * ar[k] / sa;
      any = any || p[k] >= 1;
    }
    if (!any) break;
    for (std::size_t k = 0; k < r.size(); ++k) {
      if (p[k] >= 1) ct[r[k]] = 1;
    }
  }
  for (std::size_t i = 0; i < N; ++i) {
    if (ct[i]) pik[i] = 1;
  }
  for (std::size_t k = 0; k < r.size(); ++k) pik[r[k]] = p[k];
  return pik;
}

inline double snap(double p) {
  if (p < 1e-9) return 0;
  if (p > 1 - 1e-9) return 1;
  return p;
}

inline void duel(double &a, double &b, double u) {
  const double s = a + b;
  if (s < 1) {
    if (u < a / s) {
      a = s;
      b = 0;
    } else {
      a = 0;
      b = s;
    }
  } else if (u < (1 - b) / (2 - s)) {
    a = 1;
    b = s - 1;
  } else {
    a = s - 1;
    b = 1;
  }
  a = snap(a);
  b = snap(b);
}

inline bool frac(double p) { return p > 0 && p < 1; }

inline std::vector<char> ppend(std::vector<double> p, const std::vector<double> &u, std::size_t k) {
  std::vector<char> s(p.size());
  for (std::size_t i = 0; i < p.size(); ++i) {
    if (frac(p[i])) p[i] = u[k++] < p[i] ? 1 : 0;
    s[i] = p[i] == 1;
  }
  return s;
}

// .ppnull(): b is q x m, column-major.
inline std::vector<double> ppnull(std::vector<double> b, std::size_t q, std::size_t m) {
  std::vector<double> v(m, 0.0);
  if (q == 0) {
    v[0] = 1;
    return v;
  }
  double mx = 0;
  for (double e : b) mx = std::fmax(mx, std::fabs(e));
  const double tol = 1e-12 * std::fmax(1.0, mx);
  auto B = [&b, q](std::size_t i, std::size_t j) -> double & { return b[i + q * j]; };
  std::vector<std::size_t> piv;
  std::size_t r = 0;
  for (std::size_t j = 0; j < m; ++j) {
    if (r >= q) break;
    std::size_t i = r;
    for (std::size_t l = r + 1; l < q; ++l) {
      if (std::fabs(B(l, j)) > std::fabs(B(i, j))) i = l;
    }
    if (std::fabs(B(i, j)) <= tol) continue;
    if (i != r)
      for (std::size_t c2 = 0; c2 < m; ++c2) std::swap(B(i, c2), B(r, c2));
    const double d = B(r, j);
    for (std::size_t c2 = 0; c2 < m; ++c2) B(r, c2) = B(r, c2) / d;
    for (std::size_t l = 0; l < q; ++l) {
      if (l != r && B(l, j) != 0) {
        const double f = B(l, j);
        for (std::size_t c2 = 0; c2 < m; ++c2) B(l, c2) = B(l, c2) - f * B(r, c2);
      }
    }
    piv.push_back(j);
    ++r;
  }
  std::size_t fr = 0;
  for (std::size_t j = 0; j < m; ++j) {
    if (std::find(piv.begin(), piv.end(), j) == piv.end()) {
      fr = j;
      break;
    }
  }
  v[fr] = 1;
  for (std::size_t t = 0; t < piv.size(); ++t) v[piv[t]] = -B(t, fr);
  return v;
}

bool ppssmp(Ctx &c, Val &out) {
  int method = 0;
  CK(choice(c, "method", {"sys", "pivot", "lpm", "cube"}, method));
  Nv sz, q;
  CK(cknum(c, c["size"], "size", sz, false, 0));
  CK(cknum(c, c["n"], "n", q, true, 1, HUGE_VAL, false, true));
  const double n = q[0];
  const std::size_t N = sz.n();
  double npos = 0;
  for (double a : sz.v) npos += a > 0 ? 1 : 0;
  if (npos < n) return ckstop(c, "`size` must have at least %s positive values, `n`", rfmt(n).c_str());
  static const char *const mn[] = {"sys", "pivot", "lpm", "cube"};
  const bool sp = method >= 2;
  if (sp && !c.has("x")) return ckstop(c, "`x` is needed for method \"%s\"", mn[method]);
  if (!sp && c.has("x")) return ckstop(c, "`x` is only for \"lpm\" and \"cube\"");
  Mat x;
  if (sp) {
    bool ok = true;
    const Val &o = c["x"];
    if (o.t == Val::OBJ) {
      for (const Val &e : o.a) ok = ok && isnum(e);
    } else {
      ok = isnum(o) || (o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR);
    }
    Ctx c2 = c;
    if (ok) ok = mat(c2, "x", x);
    if (ok) {
      for (double e : x.v) ok = ok && std::isfinite(e);
      ok = ok && x.nr == N && x.nc > 0;
    }
    if (!ok) return ckstop(c, "`x` must be a finite numeric matrix with one row per unit, %d", sat<int>(N));
  }
  unsigned int sd = 0;
  CK(getseed(c, sd));
  const std::vector<double> pik = pppik(sz.v, n);
  const std::vector<double> u = unif(sd, 2 * N + 1);
  std::vector<char> s(N, 0);
  std::vector<double> p(pik);
  std::size_t k = 0;
  if (method == 0) {
    long double cs = 0;
    double prev = std::ceil(0 - u[0]);
    for (std::size_t i = 0; i < N; ++i) {
      cs += pik[i];
      const double cur = std::ceil(static_cast<double>(cs) - u[0]);
      s[i] = cur - prev == 1;
      prev = cur;
    }
  } else if (method == 1) {
    std::size_t a = N;
    for (std::size_t b = 0; b < N; ++b) {
      if (!frac(p[b])) continue;
      if (a == N) {
        a = b;
        continue;
      }
      duel(p[a], p[b], u[k++]);
      a = frac(p[a]) ? a : frac(p[b]) ? b : N;
    }
    s = ppend(p, u, k);
  } else if (method == 2) {
    for (;;) {
      std::vector<std::size_t> d;
      for (std::size_t i = 0; i < N; ++i) {
        if (frac(p[i])) d.push_back(i);
      }
      const std::size_t m = d.size();
      if (m < 2) break;
      const std::size_t a = d[static_cast<std::size_t>(std::floor(u[k++] * static_cast<double>(m)))];
      std::size_t b = N;
      double best = HUGE_VAL;
      for (std::size_t o : d) {
        if (o == a) continue;
        long double dd = 0;
        for (std::size_t j = 0; j < x.nc; ++j) {
          const double e = x(o, j) - x(a, j);
          dd += e * e;
        }
        if (static_cast<double>(dd) < best) {
          best = static_cast<double>(dd);
          b = o;
        }
      }
      duel(p[a], p[b], u[k++]);
    }
    s = ppend(p, u, k);
  } else {
    const std::size_t nc = x.nc + 1;
    std::vector<double> z(N * nc, 0.0);
    for (std::size_t i = 0; i < N; ++i) {
      if (pik[i] == 0) continue;
      z[i] = 1;
      for (std::size_t j = 0; j < x.nc; ++j) z[i + N * (j + 1)] = x(i, j) / pik[i];
    }
    for (;;) {
      std::vector<std::size_t> d;
      for (std::size_t i = 0; i < N; ++i) {
        if (frac(p[i])) d.push_back(i);
      }
      if (d.empty()) break;
      const std::size_t qq = std::min(nc, d.size() - 1), m = qq + 1;
      std::vector<double> b(qq * m);
      for (std::size_t l = 0; l < qq; ++l)
        for (std::size_t t = 0; t < m; ++t) b[l + qq * t] = z[d[t] + N * l];
      const std::vector<double> v = ppnull(b, qq, m);
      double l1 = HUGE_VAL, l2 = HUGE_VAL;
      for (std::size_t t = 0; t < m; ++t) {
        const double ps = p[d[t]];
        if (v[t] > 0) {
          l1 = std::fmin(l1, (1 - ps) / v[t]);
          l2 = std::fmin(l2, ps / v[t]);
        } else if (v[t] < 0) {
          l1 = std::fmin(l1, ps / -v[t]);
          l2 = std::fmin(l2, (1 - ps) / -v[t]);
        }
      }
      const bool up = u[k++] < l2 / (l1 + l2);
      for (std::size_t t = 0; t < m; ++t) {
        const double ps = p[d[t]];
        p[d[t]] = snap(up ? ps + l1 * v[t] : ps - l2 * v[t]);
      }
    }
    for (std::size_t i = 0; i < N; ++i) s[i] = p[i] == 1;
  }
  std::vector<double> row, rp, rw, all(N);
  for (std::size_t i = 0; i < N; ++i) {
    all[i] = static_cast<double>(i + 1);
    if (s[i]) {
      row.push_back(static_cast<double>(i + 1));
      rp.push_back(pik[i]);
      rw.push_back(1 / pik[i]);
    }
  }
  Frame fp, fd;
  fp.num("row", all);
  fp.num("size", sz.v);
  fp.num("pik", pik);
  fd.num("row", row);
  fd.num("pik", rp);
  fd.num("w", rw);
  Val bal, xo;
  if (sp) {
    std::vector<std::string> var{"pik"};
    for (const std::string &e : x.nm) var.push_back(e);
    std::vector<double> tot, ht, rel;
    for (std::size_t j = 0; j <= x.nc; ++j) {
      std::vector<double> a(N), h;
      for (std::size_t i = 0; i < N; ++i) {
        a[i] = j == 0 ? pik[i] : x(i, j - 1);
        if (s[i]) h.push_back(a[i] / pik[i]);
      }
      tot.push_back(lsum(a));
      ht.push_back(lsum(h));
      rel.push_back(ht.back() / tot.back() - 1);
    }
    Frame fb2;
    fb2.str("var", var);
    fb2.num("tot", tot);
    fb2.num("ht", ht);
    fb2.num("rel", rel);
    bal = fb2.o;
    xo = vmat(x.v, sat<int>(x.nr), sat<int>(x.nc));
  }
  out = vobj();
  put(out, "pik", fp.o);
  put(out, "draw", fd.o);
  put(out, "bal", bal);
  put(out, "x", xo);
  put(out, "n", vnum(n));
  put(out, "method", vstr(mn[method]));
  put(out, "seed", vnum(sd));
  return true;
}


// -------------------------------------------------------------- gform

// A dense column-major matrix for the small fits.
struct Dm {
  std::size_t r = 0, c = 0;
  std::vector<double> v;
  Dm() = default;
  Dm(std::size_t nr, std::size_t nc) : r(nr), c(nc), v(nr * nc, 0.0) {}
  double &operator()(std::size_t i, std::size_t j) { return v[i + r * j]; }
  double operator()(std::size_t i, std::size_t j) const { return v[i + r * j]; }
};

// crossprod(m * w, m) and crossprod(m, w * z) (w empty: 1).
inline Dm xtwx(const Dm &m, const std::vector<double> &w) {
  Dm a(m.c, m.c);
  for (std::size_t i = 0; i < m.c; ++i)
    for (std::size_t j = 0; j < m.c; ++j) {
      long double s = 0;
      for (std::size_t k = 0; k < m.r; ++k) s += m(k, i) * (w.empty() ? 1.0 : w[k]) * m(k, j);
      a(i, j) = static_cast<double>(s);
    }
  return a;
}
inline std::vector<double> xtz(const Dm &m, const std::vector<double> &z) {
  std::vector<double> b(m.c);
  for (std::size_t i = 0; i < m.c; ++i) {
    long double s = 0;
    for (std::size_t k = 0; k < m.r; ++k) s += m(k, i) * z[k];
    b[i] = static_cast<double>(s);
  }
  return b;
}
inline std::vector<double> mv(const Dm &m, const std::vector<double> &b) {
  std::vector<double> e(m.r);
  for (std::size_t k = 0; k < m.r; ++k) {
    long double s = 0;
    for (std::size_t j = 0; j < m.c; ++j) s += m(k, j) * b[j];
    e[k] = static_cast<double>(s);
  }
  return e;
}

// .gfsol(): a b = r by the Cholesky factor; c null: refused silently.
inline bool gfsol(Ctx *c, const Dm &a, const std::vector<double> &r, const std::vector<std::string> &nm,
                  std::vector<double> &b) {
  const std::size_t k = a.r;
  Dm l(k, k);
  double mx = 0;
  for (std::size_t j = 0; j < k; ++j) mx = std::fmax(mx, std::fabs(a(j, j)));
  const double tol = 1e-10 * mx;
  for (std::size_t j = 0; j < k; ++j) {
    long double s0 = 0;
    for (std::size_t t = 0; t < j; ++t) s0 += l(j, t) * l(j, t);
    const double s = a(j, j) - static_cast<double>(s0);
    if (s <= tol) {
      if (c != nullptr) ckstop(*c, "the column `%s` is collinear with those before it", nm[j].c_str());
      return false;
    }
    l(j, j) = std::sqrt(s);
    for (std::size_t i = j + 1; i < k; ++i) {
      long double t2 = 0;
      for (std::size_t t = 0; t < j; ++t) t2 += l(i, t) * l(j, t);
      l(i, j) = (a(i, j) - static_cast<double>(t2)) / l(j, j);
    }
  }
  std::vector<double> z(k);
  for (std::size_t i = 0; i < k; ++i) {
    double s = r[i];
    for (std::size_t t = 0; t < i; ++t) s -= l(i, t) * z[t];
    z[i] = s / l(i, i);
  }
  b.assign(k, 0.0);
  for (std::size_t i = k; i-- > 0;) {
    double s = z[i];
    for (std::size_t t = i + 1; t < k; ++t) s -= l(t, i) * b[t];
    b[i] = s / l(i, i);
  }
  return true;
}

// .gflg(): logistic regression by Newton-Raphson from 0.
inline bool gflg(Ctx *c, const Dm &m, const std::vector<double> &y, const std::vector<std::string> &nm,
                 std::vector<double> &b) {
  b.assign(m.c, 0.0);
  double dev = HUGE_VAL;
  const std::size_t n = m.r;
  for (int it = 0; it < 50; ++it) {
    std::vector<double> e = mv(m, b), w(n), z(n);
    for (std::size_t i = 0; i < n; ++i) {
      const double p = 1 / (1 + std::exp(-e[i]));
      w[i] = p * (1 - p);
      z[i] = e[i] + (y[i] - p) / w[i];
    }
    std::vector<double> wz(n);
    for (std::size_t i = 0; i < n; ++i) wz[i] = w[i] * z[i];
    if (!gfsol(c, xtwx(m, w), xtz(m, wz), nm, b)) return false;
    e = mv(m, b);
    std::vector<double> dv(n);
    double mx = 0;
    for (std::size_t i = 0; i < n; ++i) {
      dv[i] = y[i] == 1 ? std::log1p(std::exp(-e[i])) : std::log1p(std::exp(e[i]));
      mx = std::fmax(mx, std::fabs(e[i]));
    }
    const double nd = 2 * lsum(dv);
    if (!std::isfinite(nd)) break;
    if (std::fabs(nd - dev) < 1e-10 * (std::fabs(nd) + 0.1)) {
      if (mx > 30) break;
      return true;
    }
    dev = nd;
  }
  if (c != nullptr) {
    ckstop(*c, "the logistic model did not converge: perfect separation of the outcome by the columns");
  }
  return false;
}

struct Gf {
  std::vector<double> est, coef;
  std::vector<std::string> enm, cnm;
};

// .gfone(): rows k of the data.
inline bool gfone(Ctx *c, const std::vector<std::size_t> &k, const std::vector<double> &y0,
                  const std::vector<double> &d0, const Mat &x0, int est, int fam, bool in, Gf &f) {
  const std::size_t n = k.size(), p = x0.nc;
  std::vector<double> y(n), d(n);
  for (std::size_t i = 0; i < n; ++i) {
    y[i] = y0[k[i]];
    d[i] = d0[k[i]];
  }
  const std::vector<std::string> &nm = x0.nm;
  if (est == 0) {
    const std::size_t nc = 2 + p + (in ? p : 0);
    auto h = [&](double a, const std::vector<double> *dd) {
      Dm m(n, nc);
      for (std::size_t i = 0; i < n; ++i) {
        const double ai = dd ? (*dd)[i] : a;
        m(i, 0) = 1;
        m(i, 1) = ai;
        for (std::size_t j = 0; j < p; ++j) {
          m(i, 2 + j) = x0(k[i], j);
          if (in) m(i, 2 + p + j) = ai * x0(k[i], j);
        }
      }
      return m;
    };
    std::vector<std::string> cn{"(int)", "d"};
    for (const std::string &s2 : nm) cn.push_back(s2);
    if (in)
      for (const std::string &s2 : nm) cn.push_back("d:" + s2);
    const Dm m = h(0, &d);
    std::vector<double> b;
    if (fam == 0) {
      if (!gfsol(c, xtwx(m, {}), xtz(m, y), cn, b)) return false;
    } else if (!gflg(c, m, y, cn, b)) {
      return false;
    }
    auto lk = [fam](double e) { return fam == 0 ? e : 1 / (1 + std::exp(-e)); };
    std::vector<double> e1 = mv(h(1, nullptr), b), e0 = mv(h(0, nullptr), b);
    for (double &e : e1) e = lk(e);
    for (double &e : e0) e = lk(e);
    const double m1 = lmean(e1), m0 = lmean(e0);
    f.est = {m1, m0, m1 - m0};
    f.enm = {"mu1", "mu0", "diff"};
    if (fam == 1) {
      f.est.push_back(m1 / m0);
      f.enm.push_back("ratio");
    }
    f.coef = b;
    f.cnm = cn;
    return true;
  }
  Dm m(n, p + 1);
  std::vector<std::string> cn{"(int)"};
  for (const std::string &s2 : nm) cn.push_back(s2);
  for (std::size_t i = 0; i < n; ++i) {
    m(i, 0) = 1;
    for (std::size_t j = 0; j < p; ++j) m(i, j + 1) = x0(k[i], j);
  }
  std::vector<double> g;
  if (!gflg(c, m, d, cn, g)) return false;
  const std::vector<double> eta = mv(m, g);
  const std::size_t nq = in ? p + 1 : 1;
  Dm q(n, nq);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < nq; ++j) q(i, j) = m(i, j);
  std::vector<double> dr(n), yr(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double r = d[i] - 1 / (1 + std::exp(-eta[i]));
    dr[i] = d[i] * r;
    yr[i] = y[i] * r;
  }
  std::vector<std::string> qn(cn.begin(), cn.begin() + static_cast<std::ptrdiff_t>(nq));
  std::vector<double> ps;
  if (!gfsol(c, xtwx(q, dr), xtz(q, yr), qn, ps)) return false;
  f.est = ps;
  f.enm = {"psi"};
  if (in)
    for (const std::string &s2 : nm) f.enm.push_back("psi:" + s2);
  f.est.push_back(lmean(mv(q, ps)));
  f.enm.push_back("ate");
  f.coef = g;
  f.cnm = cn;
  return true;
}

// .gfdat()
inline bool gfdat(Ctx &c, int fam, int est, std::vector<double> &y, std::vector<double> &d, Mat &x,
                  bool opty = false) {
  Val zy;
  if (opty && !c.has("y")) {
    zy = varr();
    for (std::size_t i = 0; i < vlen(c["d"]); ++i) zy.a.push_back(vnum(0));
  }
  const Val &oy = opty && !c.has("y") ? zy : c["y"];
  if (!isnum(oy) || oy.t == Val::OBJ || vlen(oy) == 0 || (oy.t == Val::ARR && !oy.a.empty() && oy.a[0].t == Val::ARR)) {
    return ckstop(c, "`y` must be numbers");
  }
  y = dbl(oy);
  const std::size_t n = y.size();
  const Val &od = c["d"];
  bool lg = true;
  for (const Val &e : ax::asarr(od).a) lg = lg && (e.t == Val::BOOL || e.t == Val::NUL);
  if (lg && vlen(od) > 0) {
    d.clear();
    for (const Val &e : ax::asarr(od).a) d.push_back(e.t == Val::NUL ? NAN : (e.b ? 1.0 : 0.0));
  } else {
    if (!isnum(od) || od.t == Val::OBJ) return ckstop(c, "`d` must be 0 and 1, one per `y`, %d", sat<int>(n));
    d = dbl(od);
  }
  if (d.size() != n) return ckstop(c, "`d` must be 0 and 1, one per `y`, %d", sat<int>(n));
  Mat m;
  if (!matna(c, "x", "x", m, "`x` must be a numeric matrix with one row per unit")) {
    // a plain vector is one column
    const Val &ox = c["x"];
    if (!isnum(ox) || ox.t == Val::OBJ || vlen(ox) == 0) {
      c.err.clear();
      return ckstop(c, "`x` must be a numeric matrix with one row per unit, %d", sat<int>(n));
    }
    c.err.clear();
    m = Mat();
    m.v = dbl(ox);
    m.nr = m.v.size();
    m.nc = 1;
    m.nm = {"x1"};
  }
  if (m.nr != n || m.nc == 0) return ckstop(c, "`x` must be a numeric matrix with one row per unit, %d", sat<int>(n));
  bool na = false;
  for (double e : y) na = na || std::isnan(e);
  for (double e : d) na = na || std::isnan(e);
  for (double e : m.v) na = na || std::isnan(e);
  if (na) return ckstop(c, "missing values in `y`, `d` or `x`: drop them first");
  for (double e : y) {
    if (!std::isfinite(e)) return ckstop(c, "`y` and `x` must be finite");
  }
  for (double e : m.v) {
    if (!std::isfinite(e)) return ckstop(c, "`y` and `x` must be finite");
  }
  bool ok = true, a0 = true, a1 = true;
  for (double e : d) {
    ok = ok && (e == 0 || e == 1);
    a0 = a0 && e == 0;
    a1 = a1 && e == 1;
  }
  if (!ok || a0 || a1) return ckstop(c, "`d` must be 0 and 1, with both arms present");
  if (est == 0 && fam == 1) {
    for (double e : y) {
      if (e != 0 && e != 1) return ckstop(c, "`y` must be 0 and 1 for `fam = \"binom\"`");
    }
  }
  x = m;
  return true;
}

bool gform(Ctx &c, Val &out) {
  int est = 0, fam = 0;
  CK(choice(c, "est", {"gform", "gest"}, est));
  CK(choice(c, "fam", {"gauss", "binom"}, fam));
  bool in = false;
  CK(flg(c, "int", false, in));
  Nv q;
  CK(cknumd(c, "reps", 199, q, 0, HUGE_VAL, false, true));
  const double reps = q[0];
  CK(cknumd(c, "level", 0.95, q, 0, 1));
  const double level = q[0];
  if (level == 0 || level == 1) return ckstop(c, "`level` must be between 0 and 1");
  std::vector<double> y, d;
  Mat x;
  CK(gfdat(c, fam, est, y, d, x));
  unsigned int sd = 0;
  CK(getseed(c, sd));
  const std::size_t n = y.size();
  std::vector<std::size_t> all(n);
  for (std::size_t i = 0; i < n; ++i) all[i] = i;
  Gf f;
  CK(gfone(&c, all, y, d, x, est, fam, in, f));
  const std::size_t ne = f.est.size(), R = static_cast<std::size_t>(reps);
  std::vector<std::vector<double>> bt(ne);
  double fail = 0;
  if (R > 0) {
    const std::vector<double> u = unif(sd, R * n);
    for (std::size_t b = 0; b < R; ++b) {
      std::vector<std::size_t> k(n);
      for (std::size_t i = 0; i < n; ++i) {
        k[i] = static_cast<std::size_t>(std::floor(u[b * n + i] * static_cast<double>(n)));
      }
      Gf g;
      if (!gfone(nullptr, k, y, d, x, est, fam, in, g)) {
        fail += 1;
        continue;
      }
      for (std::size_t j = 0; j < ne; ++j) bt[j].push_back(g.est[j]);
    }
  }
  std::vector<double> se(ne, NAN);
  if (R > 0 && reps - fail >= 2) {
    for (std::size_t j = 0; j < ne; ++j) se[j] = std::sqrt(rvar(bt[j]));
  }
  const double z = clab_qnorm(1 - (1 - level) / 2);
  Val es = varr(), ss = varr(), lo = varr(), hi = varr();
  for (std::size_t j = 0; j < ne; ++j) {
    es.a.push_back(vnum(f.est[j]));
    ss.a.push_back(numna(se[j]));
    lo.a.push_back(numna(f.est[j] - z * se[j]));
    hi.a.push_back(numna(f.est[j] + z * se[j]));
  }
  Frame r;
  r.str("par", f.enm);
  r.add("est", es);
  r.add("se", ss);
  r.add("lo", lo);
  r.add("hi", hi);
  Val cf = varr();
  for (std::size_t j = 0; j < f.coef.size(); ++j) put(cf, f.cnm[j].c_str(), vnum(f.coef[j]));
  out = vobj();
  put(out, "res", r.o);
  put(out, "coef", cf);
  put(out, "fail", vnum(fail));
  put(out, "est", vstr(est == 0 ? "gform" : "gest"));
  put(out, "fam", vstr(fam == 0 ? "gauss" : "binom"));
  put(out, "int", vbool(in));
  put(out, "reps", vnum(reps));
  put(out, "seed", vnum(sd));
  put(out, "level", vnum(level));
  return true;
}


// --------------------------------------------------------------- ebwt

struct Ed {
  double L = 0;
  std::vector<double> w, g;
};

// .ebdual()
inline Ed ebdual(const Dm &g, const std::vector<double> &qc, const std::vector<double> &l) {
  Ed r;
  const std::vector<double> e = mv(g, l);
  double mx = -HUGE_VAL;
  for (double v : e) mx = std::fmax(mx, v);
  std::vector<double> a(e.size());
  for (std::size_t i = 0; i < e.size(); ++i) a[i] = qc[i] * std::exp(e[i] - mx);
  const double sa = lsum(a);
  r.w.resize(a.size());
  for (std::size_t i = 0; i < a.size(); ++i) r.w[i] = a[i] / sa;
  r.L = mx + std::log(sa);
  r.g = xtz(g, r.w);
  return r;
}

bool ebwt(Ctx &c, Val &out) {
  Nv q;
  CK(cknumd(c, "mom", 1, q, 1, 3, false, true));
  const int mom = static_cast<int>(q[0]);
  CK(cknumd(c, "tol", 1e-8, q, -HUGE_VAL, HUGE_VAL, true));
  const double tol = q[0];
  CK(cknumd(c, "maxit", 200, q, 1, HUGE_VAL, false, true));
  const int maxit = static_cast<int>(std::fmin(q[0], 1e9));
  std::vector<double> y, d;
  Mat x;
  CK(gfdat(c, 0, 1, y, d, x, true));
  const std::size_t n = d.size();
  std::vector<double> qq(n, 1.0);
  if (c.has("q")) {
    Nv b;
    CK(cknum(c, c["q"], "q", b, false, -HUGE_VAL, HUGE_VAL, true));
    if (b.n() != n) return ckstop(c, "`q` must have one value per unit, %d", sat<int>(n));
    qq = b.v;
  }
  const std::size_t p = x.nc, K = p * static_cast<std::size_t>(mom);
  std::vector<std::string> nm;
  for (int k = 1; k <= mom; ++k)
    for (std::size_t j = 0; j < p; ++j) nm.push_back(k == 1 ? x.nm[j] : x.nm[j] + "^" + std::to_string(k));
  auto cx = [&](std::size_t i, std::size_t k) {
    const double v = x(i, k % p);
    const std::size_t e = k / p;
    return e == 0 ? v : e == 1 ? v * v : v * v * v;
  };
  std::vector<std::size_t> T, C;
  for (std::size_t i = 0; i < n; ++i) (d[i] == 1 ? T : C).push_back(i);
  std::vector<double> m(K), s(K);
  for (std::size_t k = 0; k < K; ++k) {
    std::vector<double> a, b;
    for (std::size_t i : T) a.push_back(cx(i, k));
    for (std::size_t i = 0; i < n; ++i) b.push_back(cx(i, k));
    m[k] = lmean(a);
    s[k] = std::sqrt(rvar(b));
  }
  for (std::size_t k = 0; k < K; ++k) {
    if (s[k] == 0) return ckstop(c, "the balance function `%s` is constant", nm[k].c_str());
  }
  Dm g(C.size(), K);
  for (std::size_t r = 0; r < C.size(); ++r)
    for (std::size_t k = 0; k < K; ++k) g(r, k) = (cx(C[r], k) - m[k]) / s[k];
  std::vector<double> qc;
  for (std::size_t i : C) qc.push_back(qq[i]);
  const double sq = lsum(qc);
  for (double &v : qc) v /= sq;
  std::vector<double> l(K, 0.0);
  Ed cur = ebdual(g, qc, l);
  int iter = -1;
  double maxg = 0;
  for (int it = 0; it <= maxit; ++it) {
    double mg = 0;
    for (double v : cur.g) mg = std::fmax(mg, std::fabs(v));
    if (mg < tol) {
      iter = it;
      maxg = mg;
      break;
    }
    if (it == maxit) break;
    Dm h = xtwx(g, cur.w);
    for (std::size_t i = 0; i < K; ++i)
      for (std::size_t j = 0; j < K; ++j) h(i, j) = h(i, j) - cur.g[i] * cur.g[j];
    std::vector<double> st;
    if (!gfsol(it == 0 ? &c : nullptr, h, cur.g, nm, st)) {
      if (it == 0) return false;
      break;
    }
    for (double &v : st) v = -v;
    double sl = 0;
    for (std::size_t k = 0; k < K; ++k) sl += cur.g[k] * st[k];
    double t = 1;
    Ed nx;
    for (int k = 0; k < 61; ++k) {
      std::vector<double> lt(K);
      for (std::size_t j = 0; j < K; ++j) lt[j] = l[j] + t * st[j];
      nx = ebdual(g, qc, lt);
      if (std::isfinite(nx.L) && nx.L <= cur.L + 1e-4 * t * sl) break;
      t = t / 2;
    }
    for (std::size_t j = 0; j < K; ++j) l[j] = l[j] + t * st[j];
    cur = nx;
  }
  if (iter < 0) {
    return ckstop(c, "the treated moments cannot be met by weights on the controls (no convergence in `maxit` steps)");
  }
  const double n1 = static_cast<double>(T.size());
  std::vector<double> w(n, 1.0);
  for (std::size_t r = 0; r < C.size(); ++r) w[C[r]] = n1 * cur.w[r];
  std::vector<double> m0(K), m0w(K);
  for (std::size_t k = 0; k < K; ++k) {
    std::vector<double> a, b;
    for (std::size_t r = 0; r < C.size(); ++r) {
      a.push_back(cx(C[r], k));
      b.push_back(cx(C[r], k) * cur.w[r]);
    }
    m0[k] = lmean(a);
    m0w[k] = lsum(b);
  }
  double att = NAN;
  if (c.has("y")) {
    std::vector<double> a, b;
    for (std::size_t i : T) a.push_back(y[i]);
    for (std::size_t r = 0; r < C.size(); ++r) b.push_back(cur.w[r] * y[C[r]]);
    att = lmean(a) - lsum(b);
  }
  Val lam = varr();
  for (std::size_t k = 0; k < K; ++k) put(lam, nm[k].c_str(), vnum(l[k] / s[k]));
  Frame bal;
  bal.str("var", nm);
  bal.num("m1", m);
  bal.num("m0", m0);
  bal.num("m0w", m0w);
  out = vobj();
  put(out, "w", vnums(w));
  put(out, "lam", lam);
  put(out, "bal", bal.o);
  put(out, "att", numna(att));
  put(out, "iter", vnum(iter));
  put(out, "maxg", vnum(maxg));
  return true;
}

}  // namespace w6
