// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Decisions against rules (R/jdg2.R, R/flgcmp.R, R/lckbox.R, R/jdgbal.R,
// R/cntrct.R, R/rernkr.R, R/jdgdm.R, R/prxaud.R) for clab_jrun(): the R
// code in C++, with its checks in its words. Labels are sorted byte by
// byte (JSON has no factor levels); a missing value is null. Every draw
// is the stream of cunif() (clab_unif), so a seed gives R's result.
// Included after jlearn.inc (lmat, lrn::fwork, lrn::fiwork) and jx.inc.

namespace jd2 {

using Dvec = std::vector<double>;
using Svec = std::vector<std::string>;

inline bool stop(Ctx &c, const char *f, ...) {
  std::va_list ap;
  va_start(ap, f);
  std::vector<char> b(1024);
  std::vsnprintf(b.data(), b.size(), f, ap);
  va_end(ap);
  return c.fail("%s.", b.data());
}

inline double nan_() { return std::numeric_limits<double>::quiet_NaN(); }

// .j2v(): numbers, one per case (null is missing), none infinite.
inline bool rnum(Ctx &c, const Val &o, const char *nm, std::size_t n, Dvec &v) {
  Dv d;
  bool allnull = o.t == Val::ARR;
  for (const Val &e : o.a) allnull = allnull && (e.t == Val::NUL || e.t == Val::BOOL);
  if (o.t == Val::ARR && allnull && !o.a.empty()) {
    bool anyb = false;
    for (const Val &e : o.a) anyb = anyb || e.t == Val::BOOL;
    if (!anyb) {
      v.assign(o.a.size(), nan_());
      if (v.size() != n) return stop(c, "`%s` must be numbers, one per case, %d", nm, sat<int>(n));
      return true;
    }
  }
  if (readd(o, d) != NUM || o.t == Val::OBJ || d.n() != n) {
    return stop(c, "`%s` must be numbers, one per case, %d", nm, sat<int>(n));
  }
  for (double x : d.v) {
    if (std::isinf(x)) return stop(c, "`%s` must be finite", nm);
  }
  v = d.v;
  return true;
}

// .j2b(): 0 or 1 (TRUE or FALSE) per case, null missing (NaN).
inline bool vbin(Ctx &c, const Val &o, const char *nm, std::size_t n, Dvec &v) {
  v.clear();
  bool ok = (o.t == Val::ARR || (n == 1 && o.t != Val::OBJ)) && vlen(o) == n;
  for (std::size_t i = 0; ok && i < n; ++i) {
    const Val &e = o.t == Val::ARR ? o.a[i] : o;
    if (e.t == Val::NUL) v.push_back(nan_());
    else if (e.t == Val::BOOL) v.push_back(e.b ? 1.0 : 0.0);
    else if (e.t == Val::NUM && (e.n == 0 || e.n == 1)) v.push_back(e.n);
    else ok = false;
  }
  if (!ok) return stop(c, "`%s` must be 0 or 1 (or TRUE or FALSE), one per case, %d", nm, sat<int>(n));
  return true;
}

// .j2l(): labels per case; na[i] for a missing one.
struct Lv {
  Svec s;
  std::vector<char> na;
  bool has = false;
};
inline bool vlab(Ctx &c, const Val &o, const char *nm, std::size_t n, Lv &L) {
  L = Lv();
  if (o.t == Val::NUL) return true;
  L.has = true;
  bool ok = (o.t == Val::ARR || (n == 1 && o.t != Val::OBJ)) && vlen(o) == n;
  for (std::size_t i = 0; ok && i < n; ++i) {
    const Val &e = o.t == Val::ARR ? o.a[i] : o;
    std::string t;
    if (e.t == Val::NUL) {
      L.s.push_back("");
      L.na.push_back(1);
    } else if (lab(e, t)) {
      L.s.push_back(t);
      L.na.push_back(0);
    } else {
      ok = false;
    }
  }
  if (!ok) return stop(c, "`%s` must be labels (numbers, text or a factor), one per case, %d", nm, sat<int>(n));
  return true;
}

// .j2code(): codes from 1 by the sorted distinct labels of the rows idx;
// 0 for a missing one.
inline void code(const Lv &L, const std::vector<std::size_t> &idx, std::vector<int> &cd, Svec &lev) {
  lev.clear();
  for (std::size_t i : idx) {
    if (!L.na[i]) lev.push_back(L.s[i]);
  }
  std::sort(lev.begin(), lev.end());
  lev.erase(std::unique(lev.begin(), lev.end()), lev.end());
  cd.assign(idx.size(), 0);
  for (std::size_t k = 0; k < idx.size(); ++k) {
    const std::size_t i = idx[k];
    if (!L.na[i]) cd[k] = sat<int>(std::lower_bound(lev.begin(), lev.end(), L.s[i]) - lev.begin()) + 1;
  }
}

// .j2ym(): outcomes as n by K (column-major) with names.
struct Ym {
  Dvec v;
  std::size_t k = 0;
  Svec nm;
  double at(std::size_t i, std::size_t j, std::size_t n) const { return v[i + j * n]; }
};
inline bool v01(const Val &e, double &x) {
  if (e.t == Val::NUL) x = nan_();
  else if (e.t == Val::BOOL) x = e.b ? 1 : 0;
  else if (e.t == Val::NUM && (e.n == 0 || e.n == 1)) x = e.n;
  else return false;
  return true;
}
inline bool ymat(Ctx &c, const Val &o, const char *nm, std::size_t n, Ym &Y) {
  Y = Ym();
  bool ok = true;
  auto bad = [&]() { return stop(c, "`%s` must be 0 or 1, one row per case, %d", nm, sat<int>(n)); };
  if (o.t == Val::OBJ) {
    Y.k = o.a.size();
    for (std::size_t j = 0; ok && j < Y.k; ++j) {
      const Val &cl = o.a[j];
      if (cl.t != Val::ARR || cl.a.size() != n) return bad();
      for (const Val &e : cl.a) {
        double x = 0;
        ok = ok && v01(e, x);
        Y.v.push_back(x);
      }
      Y.nm.push_back(o.k[j]);
    }
  } else if (o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR) {
    if (o.a.size() != n) return bad();
    Y.k = o.a[0].a.size();
    Y.v.assign(n * Y.k, 0);
    for (std::size_t i = 0; ok && i < n; ++i) {
      if (o.a[i].t != Val::ARR || o.a[i].a.size() != Y.k) return bad();
      for (std::size_t j = 0; ok && j < Y.k; ++j) ok = v01(o.a[i].a[j], Y.v[i + j * n]);
    }
    for (std::size_t j = 0; j < Y.k; ++j) Y.nm.push_back(std::string(nm) + std::to_string(j + 1));
  } else {
    Y.k = 1;
    if (vlen(o) != n || o.t == Val::OBJ) return bad();
    for (std::size_t i = 0; ok && i < n; ++i) {
      double x = 0;
      ok = v01(o.t == Val::ARR ? o.a[i] : o, x);
      Y.v.push_back(x);
    }
    Y.nm.push_back(nm);
  }
  if (!ok || Y.k < 1) return bad();
  return true;
}

// .cknum() of one number with its R default.
inline bool cknum1(Ctx &c, const char *nm, double def, double mn, double mx, bool whole, double &x) {
  if (!c.has(nm)) {
    x = def;
    return true;
  }
  Dv d;
  const Val &o = c[nm];
  if (o.t == Val::BOOL) return stop(c, "`%s` must be numeric, not logical", nm);
  if (readd(o, d) != NUM) return stop(c, "`%s` must be numeric, got character", nm);
  if (d.n() != 1) return stop(c, "`%s` must be a single number", nm);
  x = d[0];
  if (!std::isfinite(x)) return stop(c, "`%s` must be finite, with no missing values", nm);
  if (x < mn || x > mx) {
    if (std::isfinite(mx)) return stop(c, "`%s` must be between %s and %s", nm, rfmt(mn).c_str(), rfmt(mx).c_str());
    return stop(c, "`%s` must be at least %s", nm, rfmt(mn).c_str());
  }
  if (whole && x != std::round(x)) return stop(c, "`%s` must be a whole number", nm);
  return true;
}
inline bool flag1(Ctx &c, const char *nm, bool def, bool &b) {
  if (!c.has(nm)) {
    b = def;
    return true;
  }
  const Val &o = c[nm];
  const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
  if (e->t != Val::BOOL) return stop(c, "`%s` must be TRUE or FALSE", nm);
  b = e->b;
  return true;
}
inline bool level1(Ctx &c, double &lv) {
  lv = 0.95;
  if (!c.has("level")) return true;
  lv = val1(c["level"]);
  if (!std::isfinite(lv) || lv <= 0 || lv >= 1) return stop(c, "`level` must be one number in (0, 1)");
  return true;
}
// .j2seed(): one whole number from 0 to 2147483647; outside R it is needed.
inline bool seed1(Ctx &c, double &s) {
  if (!c.has("seed")) return stop(c, "`seed` is needed outside R: one whole number from 0");
  return cknum1(c, "seed", 0, 0, 2147483647.0, true, s);
}

// cunif(n, seed).
inline Dvec unif(std::size_t n, double seed) {
  Dvec u(n);
  if (n) clab_unif(seed, sat<int>(n), u.data());
  return u;
}
inline Dvec each(std::size_t n, double seed) {
  Dvec u = unif(n, seed);
  for (double &x : u) x = std::floor(x * 4503599627370496.0);
  return u;
}

// .j2keep(): missing values in the named arguments, in order.
struct Miss {
  const char *nm;
  std::vector<char> m;
};
inline bool keep(Ctx &c, const std::vector<Miss> &a, bool narm, std::size_t n, std::vector<char> &k) {
  k.assign(n, 1);
  for (const Miss &x : a) {
    if (x.m.empty()) continue;
    bool any = false;
    for (std::size_t i = 0; i < n; ++i) {
      if (x.m[i]) {
        any = true;
        k[i] = 0;
      }
    }
    if (any && !narm) return stop(c, "`%s` has missing values (`narm = TRUE` drops those cases)", x.nm);
  }
  return true;
}
inline std::vector<char> isna(const Dvec &v) {
  std::vector<char> m(v.size());
  for (std::size_t i = 0; i < v.size(); ++i) m[i] = std::isnan(v[i]);
  return m;
}

// .j2bins(): bins 1..nb of x, ceiling(nb F(x)), equal values together.
inline std::vector<int> bins(const Dvec &x, const Dvec &w, int nb) {
  const std::size_t n = x.size();
  Dvec u(x);
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  Dvec cw(u.size(), 0.0);
  std::vector<std::size_t> k(n);
  for (std::size_t i = 0; i < n; ++i) {
    k[i] = sat<std::size_t>(std::lower_bound(u.begin(), u.end(), x[i]) - u.begin());
    cw[k[i]] += w[i];
  }
  for (std::size_t j = 1; j < cw.size(); ++j) cw[j] += cw[j - 1];
  std::vector<int> b(n);
  const double tot = cw.empty() ? 0 : cw.back();
  for (std::size_t i = 0; i < n; ++i) {
    const double v = std::ceil(nb * cw[k[i]] / tot - 1e-9);
    b[i] = sat<int>(std::fmin(nb, std::fmax(1.0, v)));
  }
  return b;
}

// .j2len(): leniency groups of decision-makers within cells (codes from
// 1); 0 for none. bad: cells without groups.
inline void len(const std::vector<int> &dm, const Dvec &rel, const std::vector<int> &cell, const Dvec &w, int q,
                int minj, std::vector<int> &g, int &nbad) {
  const std::size_t n = dm.size();
  long long nd = 0;
  for (int d : dm) nd = std::max<long long>(nd, d);
  std::vector<long long> u(n);
  for (std::size_t i = 0; i < n; ++i) u[i] = (cell[i] - 1) * nd + dm[i];
  std::vector<long long> uc(u);
  std::sort(uc.begin(), uc.end());
  uc.erase(std::unique(uc.begin(), uc.end()), uc.end());
  Dvec ws(uc.size(), 0), rs(uc.size(), 0);
  std::vector<std::size_t> k(n);
  for (std::size_t i = 0; i < n; ++i) {
    k[i] = sat<std::size_t>(std::lower_bound(uc.begin(), uc.end(), u[i]) - uc.begin());
    ws[k[i]] += w[i];
    rs[k[i]] += w[i] * rel[i];
  }
  std::vector<int> gu(uc.size(), 0);
  nbad = 0;
  std::size_t a = 0;
  while (a < uc.size()) {
    const long long cc = (uc[a] - 1) / nd;
    std::size_t b = a;
    std::vector<std::size_t> ii;
    while (b < uc.size() && (uc[b] - 1) / nd == cc) {
      if (ws[b] > 0) ii.push_back(b);
      ++b;
    }
    if (sat<int>(ii.size()) < minj) {
      ++nbad;
    } else {
      std::stable_sort(ii.begin(), ii.end(), [&](std::size_t x, std::size_t y) {
        const double rx = rs[x] / ws[x], ry = rs[y] / ws[y];
        if (rx != ry) return rx > ry;
        return (uc[x] - 1) % nd < (uc[y] - 1) % nd;
      });
      const double J = static_cast<double>(ii.size());
      for (std::size_t p = 0; p < ii.size(); ++p) gu[ii[p]] = sat<int>(std::ceil(q * (p + 1.0) / J - 1e-9));
    }
    a = b;
  }
  g.assign(n, 0);
  for (std::size_t i = 0; i < n; ++i) g[i] = gu[k[i]];
}

// .j2at(), .j2inv(), .j2last() on knots (xs, ys).
inline double at(const Dvec &xs, const Dvec &ys, double x) {
  const std::size_t n = xs.size();
  if (std::isnan(x) || x < xs[0] - 1e-12 || x > xs[n - 1] + 1e-12) return NA;
  x = std::fmin(std::fmax(x, xs[0]), xs[n - 1]);
  // findInterval(x, xs, rightmost.closed = TRUE)
  std::size_t j = sat<std::size_t>(std::upper_bound(xs.begin(), xs.end(), x) - xs.begin());
  if (j == n && x == xs[n - 1]) {
    j = n - 1;
    while (j > 1 && xs[j - 1] == x) --j;
  }
  if (j >= n) return ys[n - 1];
  return ys[j - 1] + (ys[j] - ys[j - 1]) * (x - xs[j - 1]) / (xs[j] - xs[j - 1]);
}
inline double inv(const Dvec &xs, const Dvec &ys, double v, bool down) {
  std::size_t j = 0;
  for (; j < ys.size(); ++j) {
    if (down ? ys[j] <= v + 1e-12 : ys[j] >= v - 1e-12) break;
  }
  if (j == ys.size()) return NA;
  if (j == 0) return xs[0];
  const double d = ys[j] - ys[j - 1];
  const double f = d == 0 ? 1.0 : std::fmin(1.0, std::fmax(0.0, (v - ys[j - 1]) / d));
  return xs[j - 1] + f * (xs[j] - xs[j - 1]);
}
inline double last(const Dvec &xs, const Dvec &ys, double v) {
  if (ys.empty() || !(ys[0] <= v + 1e-12)) return NA;
  std::size_t k = 0;
  for (std::size_t j = 0; j < ys.size(); ++j) {
    if (ys[j] <= v + 1e-12) k = j;
  }
  if (k == xs.size() - 1) return xs[k];
  return xs[k] + (xs[k + 1] - xs[k]) * (v - ys[k]) / (ys[k + 1] - ys[k]);
}

// .j2ci(): type-7 percentile limits of the finite values.
inline void ci(Dvec v, double level, double &lo, double &hi) {
  Dvec f;
  for (double x : v) {
    if (std::isfinite(x)) f.push_back(x);
  }
  if (f.size() < 2) {
    lo = hi = NA;
    return;
  }
  std::sort(f.begin(), f.end());
  auto q = [&f](double p) {
    const double idx = 1 + (f.size() - 1) * p;
    const double l = std::floor(idx);
    const double h = idx - l;
    const double a = f[sat<std::size_t>(l) - 1];
    const double b = f[sat<std::size_t>(std::ceil(idx)) - 1];
    return h > 0 && b != a ? (1 - h) * a + h * b : a;
  };
  const double al = (1 - level) / 2;
  lo = q(al);
  hi = q(1 - al);
}

// A data frame column of labels; a vector of text (one: the text itself).
inline Val strs(const Svec &s) {
  if (s.size() == 1) return vstr(s[0]);
  return vstrs(s);
}

// ------------------------------------------------------------------
// flgcmp()

bool flgcmp(Ctx &c, Val &out) {
  const std::size_t n = vlen(c["a"]);
  Dvec a, b, ob, w;
  CK(rnum(c, c["a"], "a", n, a));
  CK(rnum(c, c["b"], "b", n, b));
  Ym Y;
  CK(ymat(c, c["y"], "y", n, Y));
  if (Y.k != 1) return stop(c, "`y` must be one outcome");
  std::vector<char> o(n);
  if (c.has("obs")) {
    CK(vbin(c, c["obs"], "obs", n, ob));
    for (std::size_t i = 0; i < n; ++i) {
      if (std::isnan(ob[i]) || (ob[i] == 1 && std::isnan(Y.v[i]))) {
        return stop(c, "`obs` must be TRUE or FALSE, and `y` known where it is TRUE");
      }
      o[i] = ob[i] == 1;
    }
  } else {
    for (std::size_t i = 0; i < n; ++i) o[i] = !std::isnan(Y.v[i]);
  }
  if (c.has("w")) {
    CK(rnum(c, c["w"], "w", n, w));
    for (double x : w) {
      if (x < 0) return stop(c, "`w` must be at least 0");
    }
  } else {
    w.assign(n, 1.0);
  }
  Dv tp;
  if (c.has("top")) {
    const Val &t = c["top"];
    if (t.t == Val::BOOL) return stop(c, "`top` must be numeric, not logical");
    if (readd(t, tp) != NUM) return stop(c, "`top` must be numeric, got character");
    if (!tp.n()) return stop(c, "`top` must have at least one value");
    for (double x : tp.v) {
      if (!std::isfinite(x)) return stop(c, "`top` must be finite, with no missing values");
    }
    for (double x : tp.v) {
      if (x <= 0) return stop(c, "`top` must be positive");
    }
    for (double x : tp.v) {
      if (x > 1) return stop(c, "`top` must be between -Inf and 1");
    }
  } else {
    tp.v = {0.01, 0.05, 0.1, 0.25};
  }
  std::vector<Dvec> more;
  std::vector<char> mna(n, 0);
  if (c.has("more")) {
    const Val &mo = c["more"];
    auto bad = [&]() { return stop(c, "`more` must be numbers, one column per score, one row per case, %d", sat<int>(n)); };
    if (mo.t == Val::OBJ) {
      for (const Val &cl : mo.a) {
        Dv d;
        if (readd(cl, d) != NUM || d.n() != n) return bad();
        more.push_back(d.v);
      }
    } else if (mo.t == Val::ARR && !mo.a.empty() && mo.a[0].t == Val::ARR) {
      if (mo.a.size() != n) return bad();
      more.assign(mo.a[0].a.size(), Dvec(n));
      for (std::size_t i = 0; i < n; ++i) {
        Dv d;
        if (readd(mo.a[i], d) != NUM || d.n() != more.size()) return bad();
        for (std::size_t j = 0; j < more.size(); ++j) more[j][i] = d[j];
      }
    } else {
      Dv d;
      if (readd(mo, d) != NUM || d.n() != n || mo.t == Val::OBJ) return bad();
      more.push_back(d.v);
    }
    for (const Dvec &v : more) {
      for (std::size_t i = 0; i < n; ++i) {
        if (std::isinf(v[i])) return stop(c, "`more` must be finite");
        mna[i] = mna[i] || std::isnan(v[i]);
      }
    }
  }
  Lv gl, sl;
  CK(vlab(c, c["grp"], "grp", n, gl));
  CK(vlab(c, c["strata"], "strata", n, sl));
  double np = 0, sd = 0;
  CK(cknum1(c, "nperm", 0, 0, 1e6, true, np));
  if (np > 0) CK(seed1(c, sd));
  bool narm = false;
  CK(flag1(c, "narm", false, narm));
  std::vector<char> k;
  CK(keep(c, {{"a", isna(a)}, {"b", isna(b)}, {"w", isna(w)}, {"more", more.empty() ? std::vector<char>() : mna},
              {"grp", gl.na}, {"strata", sl.na}},
          narm, n, k));
  std::vector<std::size_t> ix;
  for (std::size_t i = 0; i < n; ++i) {
    if (k[i]) ix.push_back(i);
  }
  double tw = 0;
  for (std::size_t i : ix) tw += w[i];
  if (!(tw > 0)) return stop(c, "`w` must have a positive total");
  auto flag = [&](const Dvec &s, double q) {
    Dvec u;
    for (std::size_t i : ix) u.push_back(s[i]);
    std::sort(u.begin(), u.end(), std::greater<double>());
    u.erase(std::unique(u.begin(), u.end()), u.end());
    Dvec cw(u.size(), 0.0);
    for (std::size_t i : ix) {
      cw[sat<std::size_t>(std::lower_bound(u.begin(), u.end(), s[i], std::greater<double>()) - u.begin())] += w[i];
    }
    for (std::size_t j = 1; j < cw.size(); ++j) cw[j] += cw[j - 1];
    const double tot = cw.back();
    std::size_t j = 0;
    while (j < cw.size() && !(cw[j] >= q * tot - 1e-9 * tot)) ++j;
    std::vector<char> f(n, 0);
    for (std::size_t i : ix) f[i] = s[i] >= u[std::min(j, u.size() - 1)];
    return f;
  };
  Frame F;
  Dvec cols[13];
  for (double q : tp.v) {
    const std::vector<char> fa = flag(a, q), fb = flag(b, q);
    auto rate = [&](int m) {
      double s = 0, sw = 0;
      for (std::size_t i : ix) {
        const bool in = m == 0 ? fa[i] && fb[i] : m == 1 ? fa[i] && !fb[i] : m == 2 ? fb[i] && !fa[i] : m == 3 ? fa[i] : fb[i];
        if (in && o[i]) {
          s += w[i] * Y.v[i];
          sw += w[i];
        }
      }
      return s / sw;
    };
    auto cnt = [&](int m) {
      double s = 0;
      for (std::size_t i : ix) {
        const bool in = m == 0 ? fa[i] && fb[i] : m == 1 ? fa[i] && !fb[i] : fb[i] && !fa[i];
        if (in && o[i] && w[i] > 0) s += 1;
      }
      return s;
    };
    double na_ = 0, nb_ = 0, nab = 0;
    for (std::size_t i : ix) {
      if (fa[i]) na_ += w[i];
      if (fb[i]) nb_ += w[i];
      if (fa[i] && fb[i]) nab += w[i];
    }
    const double r[13] = {q, na_, nb_, nab, nab / na_, rate(0), rate(1), rate(2), rate(3), rate(4), cnt(0), cnt(1), cnt(2)};
    for (int j = 0; j < 13; ++j) cols[j].push_back(r[j]);
  }
  static const char *const cn[] = {"top", "na", "nb", "nab", "ovl", "both", "aonly", "bonly", "a", "b", "oboth", "oaonly", "obonly"};
  for (int j = 0; j < 13; ++j) F.num(cn[j], cols[j]);
  // sys: flagged by all K systems against independence
  std::vector<const Dvec *> sys = {&a, &b};
  for (const Dvec &v : more) sys.push_back(&v);
  const std::size_t K = sys.size(), m = ix.size();
  Svec gs = {"all"}, glev;
  std::vector<int> gcd, scd;
  if (gl.has) {
    code(gl, ix, gcd, glev);
    gs.insert(gs.end(), glev.begin(), glev.end());
  }
  Svec slev;
  if (sl.has) code(sl, ix, scd, slev);
  else scd.assign(m, 1);
  std::vector<std::size_t> o0(m);
  for (std::size_t t = 0; t < m; ++t) o0[t] = t;
  std::stable_sort(o0.begin(), o0.end(), [&](std::size_t x, std::size_t z) { return scd[x] < scd[z]; });
  const Dvec ea = np > 0 ? each(sat<std::size_t>(np), sd) : Dvec();
  auto shares = [&](const std::vector<std::vector<char>> &f) {
    Dvec al(gs.size(), 0), tws(gs.size(), 0);
    for (std::size_t t = 0; t < m; ++t) {
      bool all = true;
      for (std::size_t j = 0; j < K; ++j) all = all && f[j][t];
      for (std::size_t h = 0; h < gs.size(); ++h) {
        if (h > 0 && gcd[t] != sat<int>(h)) continue;
        tws[h] += w[ix[t]];
        if (all) al[h] += w[ix[t]];
      }
    }
    for (std::size_t h = 0; h < gs.size(); ++h) al[h] /= tws[h];
    return al;
  };
  Dvec st_, sg_, sn_, sk_, sa_, si_, sr_, sp_;
  Svec sgn;
  for (double q : tp.v) {
    std::vector<std::vector<char>> f(K, std::vector<char>(m));
    for (std::size_t j = 0; j < K; ++j) {
      const std::vector<char> fl = flag(*sys[j], q);
      for (std::size_t t = 0; t < m; ++t) f[j][t] = fl[ix[t]];
    }
    const Dvec al = shares(f);
    Dvec hit(gs.size(), 0);
    for (double e : ea) {
      const Dvec u = unif(K * m, e);
      std::vector<std::vector<char>> fp(f);
      for (std::size_t j = 0; j < K; ++j) {
        std::vector<std::size_t> oo(o0);
        std::stable_sort(oo.begin(), oo.end(), [&](std::size_t x, std::size_t z) {
          if (scd[x] != scd[z]) return scd[x] < scd[z];
          return u[j * m + x] < u[j * m + z];
        });
        for (std::size_t t = 0; t < m; ++t) fp[j][oo[t]] = f[j][o0[t]];
      }
      const Dvec ab = shares(fp);
      for (std::size_t h = 0; h < gs.size(); ++h) hit[h] += ab[h] >= al[h] - 1e-9;
    }
    for (std::size_t h = 0; h < gs.size(); ++h) {
      double twh = 0;
      Dvec fw(K, 0);
      for (std::size_t t = 0; t < m; ++t) {
        if (h > 0 && gcd[t] != sat<int>(h)) continue;
        twh += w[ix[t]];
        for (std::size_t j = 0; j < K; ++j) fw[j] += w[ix[t]] * f[j][t];
      }
      double ind = 1;
      for (std::size_t j = 0; j < K; ++j) ind *= fw[j] / twh;
      st_.push_back(q);
      sgn.push_back(gs[h]);
      sn_.push_back(twh);
      sk_.push_back(static_cast<double>(K));
      sa_.push_back(al[h]);
      si_.push_back(ind);
      sr_.push_back(al[h] / ind);
      sp_.push_back(np > 0 ? (1 + hit[h]) / (1 + np) : NA);
    }
  }
  Frame S;
  S.num("top", st_);
  S.add("grp", vstrs(sgn));
  S.num("n", sn_);
  S.num("k", sk_);
  S.num("all", sa_);
  S.num("indep", si_);
  S.num("ratio", sr_);
  S.num("p", sp_);
  out = vobj();
  put(out, "tab", F.o);
  put(out, "sys", S.o);
  put(out, "n", vnum(static_cast<double>(ix.size())));
  put(out, "ndrop", vnum(static_cast<double>(n - ix.size())));
  put(out, "seed", np > 0 ? vnum(sd) : Val());
  return true;
}

// ------------------------------------------------------------------
// lckbox()

bool lckbox(Ctx &c, Val &out) {
  const bool hc = c.has("clus"), ht = c.has("time");
  double n = 0;
  if (!c.has("n")) {
    if (!hc && !ht) return stop(c, "`n`, `clus` or `time` must be given");
    n = static_cast<double>(vlen(hc ? c["clus"] : c["time"]));
  }
  CK(cknum1(c, "n", n, 1, 2147483647.0, true, n));
  const std::size_t nn = sat<std::size_t>(n);
  if ((hc && vlen(c["clus"]) != nn) || (ht && vlen(c["time"]) != nn)) {
    return stop(c, "`clus` and `time` must have one value per case, %d", sat<int>(n));
  }
  Lv cl;
  if (hc) CK(vlab(c, c["clus"], "clus", nn, cl));
  std::vector<char> lock(nn, 0);
  const bool ha = c.has("after");
  if (ht != ha) return stop(c, "`time` and `after` must be given together");
  if (ht) {
    Dv tv;
    const double af = val1(c["after"]);
    if (readd(c["time"], tv) != NUM || c["time"].t == Val::OBJ || tv.n() != nn || std::isnan(af)) {
      return stop(c, "`time` must be numbers or dates and `after` one of the same");
    }
    for (std::size_t i = 0; i < nn; ++i) lock[i] = !std::isnan(tv[i]) && tv[i] > af;
  }
  double hcl = 0, hca = 0;
  if (c.has("hold")) {
    const Val &h = c["hold"];
    bool ok = h.t == Val::OBJ && !h.a.empty();
    bool sc = false, sk = false;
    for (std::size_t j = 0; ok && j < h.a.size(); ++j) {
      const double v = h.a[j].t == Val::NUM ? h.a[j].n : nan_();
      ok = !std::isnan(v) && v >= 0 && v <= 1;
      if (h.k[j] == "clus" && !sc) {
        hcl = v;
        sc = true;
      } else if (h.k[j] == "case" && !sk) {
        hca = v;
        sk = true;
      } else {
        ok = false;
      }
    }
    if (!ok) return stop(c, "`hold` must be shares from 0 to 1 named `clus` and `case`");
  } else {
    hcl = hca = 0.1;
  }
  Svec pn = {"train", "imp", "test"};
  Dvec ps = {0.4, 0.4, 0.2};
  if (c.has("parts")) {
    const Val &p = c["parts"];
    bool ok = p.t == Val::OBJ && !p.a.empty();
    pn.clear();
    ps.clear();
    for (std::size_t j = 0; ok && j < p.a.size(); ++j) {
      const double v = p.a[j].t == Val::NUM ? p.a[j].n : nan_();
      ok = std::isfinite(v) && v > 0 && !p.k[j].empty() && p.k[j] != "lock" &&
           std::find(pn.begin(), pn.end(), p.k[j]) == pn.end();
      pn.push_back(p.k[j]);
      ps.push_back(v);
    }
    if (!ok) return stop(c, "`parts` must be positive shares with distinct names other than \"lock\"");
  }
  double tot = 0;
  for (double v : ps) tot += v;
  for (double &v : ps) v /= tot;
  double sd = 1;
  CK(cknum1(c, "seed", 1, 0, 2147483647.0, true, sd));
  Svec lev;
  if (hc) {
    for (std::size_t i = 0; i < nn; ++i) {
      if (!cl.na[i]) lev.push_back(cl.s[i]);
    }
    std::sort(lev.begin(), lev.end());
    lev.erase(std::unique(lev.begin(), lev.end()), lev.end());
  }
  const std::size_t ng = lev.size();
  const Dvec u = unif(ng + 2 * nn, sd);
  std::vector<std::size_t> og(ng);
  for (std::size_t j = 0; j < ng; ++j) og[j] = j;
  std::stable_sort(og.begin(), og.end(), [&u](std::size_t x, std::size_t y) { return u[x] < u[y]; });
  const std::size_t kh = sat<std::size_t>(std::floor(hcl * static_cast<double>(ng) + 0.5));
  Svec held;
  for (std::size_t j = 0; j < kh; ++j) held.push_back(lev[og[j]]);
  std::sort(held.begin(), held.end());
  for (std::size_t i = 0; i < nn; ++i) {
    if (hc && !cl.na[i] && std::binary_search(held.begin(), held.end(), cl.s[i])) lock[i] = 1;
  }
  auto order = [&](std::size_t off) {
    std::vector<std::size_t> v;
    for (std::size_t i = 0; i < nn; ++i) {
      if (!lock[i]) v.push_back(i);
    }
    std::stable_sort(v.begin(), v.end(), [&](std::size_t x, std::size_t y) { return u[off + x] < u[off + y]; });
    return v;
  };
  std::vector<std::size_t> left = order(ng);
  const std::size_t kc = sat<std::size_t>(std::floor(hca * static_cast<double>(left.size()) + 0.5));
  for (std::size_t j = 0; j < kc && j < left.size(); ++j) lock[left[j]] = 1;
  std::vector<std::size_t> rest = order(ng + nn);
  const double r = static_cast<double>(rest.size());
  Dvec sz(ps.size());
  double ss = 0;
  for (std::size_t j = 0; j < ps.size(); ++j) {
    sz[j] = std::floor(ps[j] * r + 1e-9);
    ss += sz[j];
  }
  std::vector<std::size_t> op(ps.size());
  for (std::size_t j = 0; j < op.size(); ++j) op[j] = j;
  std::stable_sort(op.begin(), op.end(), [&](std::size_t x, std::size_t y) {
    return (ps[x] * r - sz[x]) > (ps[y] * r - sz[y]);
  });
  for (std::size_t j = 0; j < sat<std::size_t>(r - ss); ++j) sz[op[j]] += 1;
  Svec part(nn, "lock");
  std::size_t pos = 0;
  for (std::size_t j = 0; j < ps.size(); ++j) {
    for (double m = 0; m < sz[j]; ++m) part[rest[pos++]] = pn[j];
  }
  double nl = 0;
  for (char x : lock) nl += x;
  Frame T;
  Svec tn = {"lock"};
  tn.insert(tn.end(), pn.begin(), pn.end());
  Dvec tc = {nl};
  tc.insert(tc.end(), sz.begin(), sz.end());
  T.add("part", vstrs(tn));
  T.num("n", tc);
  out = vobj();
  put(out, "part", strs(part));
  put(out, "tab", T.o);
  put(out, "held", strs(held));
  put(out, "seed", vnum(sd));
  return true;
}

// ------------------------------------------------------------------
// jdgbal()

inline double fstat(const Dvec &x, const std::vector<int> &g) {
  const std::size_t n = x.size();
  std::vector<int> u(g);
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  const std::size_t ng = u.size();
  Dvec s(ng, 0), m(ng, 0);
  double tot = 0;
  std::vector<std::size_t> k(n);
  for (std::size_t i = 0; i < n; ++i) {
    k[i] = sat<std::size_t>(std::lower_bound(u.begin(), u.end(), g[i]) - u.begin());
    s[k[i]] += x[i];
    m[k[i]] += 1;
    tot += x[i];
  }
  const double mean = tot / n;
  double ssb = 0, ssw = 0;
  for (std::size_t j = 0; j < ng; ++j) ssb += m[j] * (s[j] / m[j] - mean) * (s[j] / m[j] - mean);
  for (std::size_t i = 0; i < n; ++i) {
    const double d = x[i] - s[k[i]] / m[k[i]];
    ssw += d * d;
  }
  return (ssb / (ng - 1.0)) / (ssw / (n - static_cast<double>(ng)));
}
constexpr double kPi = 3.14159265358979323846;
inline double tie(double f) { return std::isfinite(f) ? f - 1e-9 * (1 + f) : f; }

inline double pkol(double t) {
  if (t <= 0) return 1;
  double s = 0;
  if (t < 1) {
    const double z = -(kPi * kPi / 8) / (t * t);
    for (int k = 1; k <= 100; ++k) s += std::exp((2.0 * k - 1) * (2.0 * k - 1) * z);
    return 1 - std::sqrt(2 * kPi) / t * s;
  }
  for (int k = 1; k <= 100; ++k) s += (k % 2 ? 1.0 : -1.0) * std::exp(-2.0 * k * k * t * t);
  return 2 * s;
}

// Groups: given (len) or formed (.j2grp()).
struct Grp {
  std::vector<int> code;  // 0: none
  Svec lev;
  int ncell = 0;
  bool made = false;
  bool has = false;
};
inline bool grp(Ctx &c, const Lv &L, const std::vector<std::size_t> &ix, const std::vector<int> &dm, const Dvec &rel,
                const std::vector<int> &cell, const Dvec &w, Grp &G) {
  G = Grp();
  if (L.has) {
    code(L, ix, G.code, G.lev);
    G.has = true;
    return true;
  }
  if (dm.empty()) return true;
  double q = 5, mj = 0;
  CK(cknum1(c, "q", 5, 2, 1000, true, q));
  CK(cknum1(c, "minj", q, 2, 1e6, true, mj));
  len(dm, rel, cell, w, sat<int>(q), sat<int>(mj), G.code, G.ncell);
  for (int j = 1; j <= sat<int>(q); ++j) G.lev.push_back(std::to_string(j));
  G.made = G.has = true;
  return true;
}

bool jdgbal(Ctx &c, Val &out) {
  const std::size_t n = vlen(c["idx"]);
  Dvec x, rel;
  CK(rnum(c, c["idx"], "idx", n, x));
  Lv st, dm, ln;
  CK(vlab(c, c["strata"], "strata", n, st));
  CK(vlab(c, c["dm"], "dm", n, dm));
  CK(vlab(c, c["len"], "len", n, ln));
  if (c.has("rel")) CK(vbin(c, c["rel"], "rel", n, rel));
  if (!ln.has && (!dm.has || rel.empty())) return stop(c, "`len`, or `dm` and `rel` to form the groups, must be given");
  bool narm = false;
  CK(flag1(c, "narm", false, narm));
  std::vector<char> k;
  CK(keep(c, {{"idx", isna(x)}, {"strata", st.na}, {"dm", dm.na}, {"rel", isna(rel)}}, narm, n, k));
  double np = 1000, sd = 0;
  CK(cknum1(c, "nperm", 1000, 1, 1e6, true, np));
  CK(seed1(c, sd));
  std::vector<std::size_t> ix;
  for (std::size_t i = 0; i < n; ++i) {
    if (k[i]) ix.push_back(i);
  }
  const std::size_t m = ix.size();
  std::vector<int> cell(m, 1), dmc;
  Svec clev = {"all"}, dlev;
  if (st.has) code(st, ix, cell, clev);
  if (!ln.has) code(dm, ix, dmc, dlev);
  Dvec rk(m, 0), xk(m), w1(m, 1.0);
  for (std::size_t j = 0; j < m; ++j) {
    xk[j] = x[ix[j]];
    if (!rel.empty()) rk[j] = rel[ix[j]];
  }
  Grp G;
  CK(grp(c, ln, ix, dmc, rk, cell, w1, G));
  std::vector<int> cs;
  for (std::size_t j = 0; j < m; ++j) {
    if (G.code[j]) cs.push_back(cell[j]);
  }
  std::sort(cs.begin(), cs.end());
  cs.erase(std::unique(cs.begin(), cs.end()), cs.end());
  Dvec cf, cp, cn, cg, cnp;
  std::vector<int> cex, ccell, mc;
  for (int cc : cs) {
    Dvec xi;
    std::vector<int> gi;
    for (std::size_t j = 0; j < m; ++j) {
      if (G.code[j] && cell[j] == cc) {
        xi.push_back(xk[j]);
        gi.push_back(G.code[j]);
      }
    }
    std::vector<int> u(gi);
    std::sort(u.begin(), u.end());
    u.erase(std::unique(u.begin(), u.end()), u.end());
    const std::size_t ng = u.size();
    const double f = ng >= 2 && xi.size() > ng ? fstat(xi, gi) : nan_();
    double la = std::lgamma(xi.size() + 1.0);
    for (int g : u) la -= std::lgamma(static_cast<double>(std::count(gi.begin(), gi.end(), g)) + 1.0);
    const bool ex = !std::isnan(f) && la <= std::log(np) + 1e-9;
    double p = NA;
    if (ex) {
      std::vector<int> a(gi);
      std::sort(a.begin(), a.end());
      double hit = 0, tot = 0;
      do {
        tot += 1;
        if (fstat(xi, a) >= tie(f)) hit += 1;
      } while (std::next_permutation(a.begin(), a.end()));
      p = hit / tot;
    } else if (!std::isnan(f)) {
      mc.push_back(cc);
    }
    ccell.push_back(cc);
    cn.push_back(static_cast<double>(xi.size()));
    cg.push_back(static_cast<double>(ng));
    cf.push_back(f);
    cp.push_back(p);
    cex.push_back(ex);
    cnp.push_back(ex ? std::round(std::exp(la)) : np);
  }
  if (!mc.empty()) {
    std::vector<std::size_t> ii;
    for (std::size_t j = 0; j < m; ++j) {
      if (G.code[j] && std::find(mc.begin(), mc.end(), cell[j]) != mc.end()) ii.push_back(j);
    }
    std::vector<std::size_t> o0(ii.size());
    for (std::size_t t = 0; t < ii.size(); ++t) o0[t] = t;
    std::stable_sort(o0.begin(), o0.end(), [&](std::size_t a, std::size_t b) { return cell[ii[a]] < cell[ii[b]]; });
    const Dvec ea = each(sat<std::size_t>(np), sd);
    Dvec hit(mc.size(), 0);
    for (double e : ea) {
      const Dvec u = unif(ii.size(), e);
      std::vector<std::size_t> o(o0);
      std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) {
        if (cell[ii[a]] != cell[ii[b]]) return cell[ii[a]] < cell[ii[b]];
        return u[a] < u[b];
      });
      std::vector<int> gp(ii.size());
      for (std::size_t t = 0; t < ii.size(); ++t) gp[o[t]] = G.code[ii[o0[t]]];
      for (std::size_t q = 0; q < mc.size(); ++q) {
        Dvec xi;
        std::vector<int> gi;
        for (std::size_t t = 0; t < ii.size(); ++t) {
          if (cell[ii[t]] == mc[q]) {
            xi.push_back(xk[ii[t]]);
            gi.push_back(gp[t]);
          }
        }
        const std::size_t r = sat<std::size_t>(std::find(ccell.begin(), ccell.end(), mc[q]) - ccell.begin());
        const double fb = fstat(xi, gi);
        if (!std::isnan(fb) && fb >= tie(cf[r])) hit[q] += 1;
      }
    }
    for (std::size_t q = 0; q < mc.size(); ++q) {
      const std::size_t r = sat<std::size_t>(std::find(ccell.begin(), ccell.end(), mc[q]) - ccell.begin());
      cp[r] = (1 + hit[q]) / (1 + np);
    }
  }
  Svec ocl;
  Dvec on, og, of, opv, onp, pv;
  std::vector<int> oex;
  for (std::size_t r = 0; r < ccell.size(); ++r) {
    if (std::isnan(cf[r])) continue;
    ocl.push_back(clev[sat<std::size_t>(ccell[r] - 1)]);
    on.push_back(cn[r]);
    og.push_back(cg[r]);
    of.push_back(cf[r]);
    opv.push_back(cp[r]);
    oex.push_back(cex[r]);
    onp.push_back(cnp[r]);
  }
  Frame F;
  F.add("cell", vstrs(ocl));
  F.num("n", on);
  F.num("groups", og);
  F.num("f", of);
  F.num("p", opv);
  F.lgl("exact", oex.data(), oex.size());
  F.num("nperm", onp);
  Dvec s(opv);
  std::sort(s.begin(), s.end());
  const double mm = static_cast<double>(s.size());
  double ks[3] = {nan_(), nan_(), 0};
  if (!s.empty()) {
    double d = 0;
    for (std::size_t j = 0; j < s.size(); ++j) d = std::fmax(d, std::fmax((j + 1) / mm - s[j], s[j] - j / mm));
    ks[0] = d;
    ks[1] = pkol(std::sqrt(mm) * d);
    ks[2] = mm;
  }
  double hs[10] = {0};
  for (double p : opv) hs[sat<int>(std::fmax(1.0, std::fmin(10.0, std::ceil(10 * p - 1e-12)))) - 1] += 1;
  static const char *const kn[] = {"d", "p", "m"};
  double nout = 0;
  for (int g : G.code) nout += g == 0;
  out = vobj();
  put(out, "cells", F.o);
  put(out, "ks", nvec(3, kn, ks));
  put(out, "hist", vnums(hs, 10));
  put(out, "nskip", vnum(static_cast<double>(ccell.size() - ocl.size())));
  put(out, "nout", vnum(nout));
  put(out, "ncell", vnum(G.ncell));
  put(out, "ndrop", vnum(static_cast<double>(n - m)));
  put(out, "seed", vnum(sd));
  return true;
}

// ------------------------------------------------------------------
// The inputs of cntrct(), rernkr() and jdgdm() (.j2in()).

struct In {
  std::size_t n0 = 0, n = 0;  // cases given, kept
  std::vector<std::size_t> ix;
  Ym y;            // kept rows, outcome 0 where detained
  Dvec rel, s, w;  // kept
  std::vector<int> dm, cell;
  Grp g;
};

inline bool input(Ctx &c, const char *sname, std::vector<Miss> ex, In &I) {
  const std::size_t n = vlen(c["rel"]);
  I.n0 = n;
  Dvec rel, s, w;
  CK(vbin(c, c["rel"], "rel", n, rel));
  Ym Y;
  CK(ymat(c, c["y"], "y", n, Y));
  CK(rnum(c, c[sname], sname, n, s));
  if (c.has("w")) {
    CK(rnum(c, c["w"], "w", n, w));
    for (double x : w) {
      if (x < 0) return stop(c, "`w` must be at least 0");
    }
  } else {
    w.assign(n, 1.0);
  }
  Lv dm, st, ln;
  CK(vlab(c, c["dm"], "dm", n, dm));
  CK(vlab(c, c["strata"], "strata", n, st));
  CK(vlab(c, c["len"], "len", n, ln));
  std::vector<char> ym(n, 0);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < Y.k; ++j) {
      if (rel[i] == 0) Y.v[i + j * n] = 0;
      else if (std::isnan(Y.v[i + j * n])) ym[i] = 1;
    }
  }
  bool narm = false;
  CK(flag1(c, "narm", false, narm));
  std::vector<Miss> a = {{"rel", isna(rel)}, {"y", ym}, {sname, isna(s)}, {"w", isna(w)}, {"dm", dm.na},
                         {"strata", st.na}};
  for (Miss &m : ex) a.push_back(m);
  std::vector<char> k;
  CK(keep(c, a, narm, n, k));
  for (std::size_t i = 0; i < n; ++i) {
    if (k[i]) I.ix.push_back(i);
  }
  I.n = I.ix.size();
  I.y.k = Y.k;
  I.y.nm = Y.nm;
  I.y.v.assign(I.n * Y.k, 0);
  double tw = 0;
  for (std::size_t q = 0; q < I.n; ++q) {
    const std::size_t i = I.ix[q];
    for (std::size_t j = 0; j < Y.k; ++j) I.y.v[q + j * I.n] = Y.v[i + j * n];
    I.rel.push_back(rel[i]);
    I.s.push_back(s[i]);
    I.w.push_back(w[i]);
    tw += w[i];
  }
  Svec lv;
  if (dm.has) code(dm, I.ix, I.dm, lv);
  I.cell.assign(I.n, 1);
  if (st.has) code(st, I.ix, I.cell, lv);
  if (!(tw > 0)) return stop(c, "`w` must have a positive total");
  return grp(c, ln, I.ix, I.dm, I.rel, I.cell, I.w, I.g);
}

// .j2ref(): the reference group, from 1.
inline bool refg(Ctx &c, const Grp &g, const Dvec &rel, const Dvec &w, int &r) {
  if (c.has("ref")) {
    std::string t;
    const Val &o = c["ref"];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    if (!lab(*e, t)) return stop(c, "`ref` must be one of the leniency groups");
    const auto it = std::find(g.lev.begin(), g.lev.end(), t);
    if (it == g.lev.end()) return stop(c, "`ref` must be one of the leniency groups");
    r = sat<int>(it - g.lev.begin()) + 1;
    return true;
  }
  if (g.made) {
    r = 1;
    return true;
  }
  double best = -2;
  r = 1;
  for (std::size_t j = 1; j <= g.lev.size(); ++j) {
    double a = 0, b = 0;
    for (std::size_t i = 0; i < w.size(); ++i) {
      if (g.code[i] == sat<int>(j)) {
        a += w[i] * rel[i];
        b += w[i];
      }
    }
    double v = a / b;
    if (!std::isfinite(v)) v = -1;
    if (v > best) {
      best = v;
      r = sat<int>(j);
    }
  }
  return true;
}

// The replicate weights of the bootstrap of decision-makers within cells.
inline bool bootw(Ctx &c, const In &I, double nboot, double seed, std::vector<Dvec> &bw) {
  bw.clear();
  if (nboot == 0) return true;
  if (I.dm.empty()) return stop(c, "`dm` must be given for intervals (`nboot` above 0)");
  long long nd = 0;
  for (int d : I.dm) nd = std::max<long long>(nd, d);
  std::vector<long long> u(I.n);
  for (std::size_t i = 0; i < I.n; ++i) u[i] = (I.cell[i] - 1) * nd + I.dm[i];
  std::vector<long long> uc(u);
  std::sort(uc.begin(), uc.end());
  uc.erase(std::unique(uc.begin(), uc.end()), uc.end());
  std::vector<std::size_t> unit(I.n);
  for (std::size_t i = 0; i < I.n; ++i) unit[i] = sat<std::size_t>(std::lower_bound(uc.begin(), uc.end(), u[i]) - uc.begin());
  for (double e : each(sat<std::size_t>(nboot), seed)) {
    const Dvec uu = unif(uc.size(), e);
    std::vector<double> cnt(uc.size(), 0);
    std::size_t a = 0, pos = 0;
    while (a < uc.size()) {
      std::size_t b = a;
      while (b < uc.size() && (uc[b] - 1) / nd == (uc[a] - 1) / nd) ++b;
      const std::size_t gs = b - a;
      for (std::size_t t = 0; t < gs; ++t) {
        const double d = std::fmin(static_cast<double>(gs), std::floor(uu[pos + t] * gs) + 1);
        cnt[a + sat<std::size_t>(d) - 1] += 1;
      }
      pos += gs;
      a = b;
    }
    Dvec w(I.n);
    for (std::size_t i = 0; i < I.n; ++i) w[i] = I.w[i] * cnt[unit[i]];
    bw.push_back(w);
  }
  return true;
}

// ------------------------------------------------------------------
// cntrct()

struct Ctr {
  Dvec x, cr, bj, rnd;
  Dvec u;  // block priorities, descending
  double nl = 0, rl = 0, cl = 0;
  std::vector<Dvec> cmp;  // columns
};
static const char *const ccols[] = {"n", "rel", "crime", "djail", "dcrime", "cjail", "rcrime", "xcrime", "jratio",
                                    "cratio", "random", "tail", "intail", "fjail", "fshare", "frule", "fcrime",
                                    "xcap", "ccap"};

inline Ctr ctr(const In &I, const Dvec &w, int nl, int ref, const Dvec &fb) {
  Ctr R;
  const Dvec &rel = I.rel, &s = I.s;
  Dvec y(I.n);
  for (std::size_t i = 0; i < I.n; ++i) y[i] = I.y.v[i] * rel[i];
  const std::vector<int> &gc = I.g.code;
  std::vector<std::size_t> L, ii;
  for (std::size_t i = 0; i < I.n; ++i) {
    if (gc[i] == ref) {
      L.push_back(i);
      R.nl += w[i];
      if (rel[i] == 1 && w[i] > 0) ii.push_back(i);
    }
  }
  double fl = 0, wr = 0;
  for (std::size_t i : ii) {
    wr += w[i];
    fl += w[i] * y[i];
  }
  R.rl = wr / R.nl;
  R.cl = fl / R.nl;
  for (std::size_t i : ii) R.u.push_back(s[i]);
  std::sort(R.u.begin(), R.u.end(), std::greater<double>());
  R.u.erase(std::unique(R.u.begin(), R.u.end()), R.u.end());
  Dvec bw(R.u.size(), 0), bf(R.u.size(), 0), bb(R.u.size(), 0);
  for (std::size_t i : ii) {
    const std::size_t k = sat<std::size_t>(std::lower_bound(R.u.begin(), R.u.end(), s[i], std::greater<double>()) - R.u.begin());
    bw[k] += w[i];
    bf[k] += w[i] * y[i];
    if (!fb.empty()) bb[k] += w[i] * fb[i];
  }
  double a = 0, b = 0, d = 0;
  R.x.push_back(0);
  R.cr.push_back(R.cl - 0.0 / R.nl);
  R.bj.push_back(0);
  for (std::size_t k = 0; k < R.u.size(); ++k) {
    a += bw[k];
    b += bf[k];
    d += bb[k];
    R.x.push_back(a / R.nl);
    R.cr.push_back(R.cl - b / R.nl);
    R.bj.push_back(d / R.nl);
  }
  for (double x : R.x) R.rnd.push_back(std::isfinite(R.rl) && R.rl > 0 ? R.cl * (1 - x / R.rl) : R.cl);
  R.cmp.assign(19, Dvec());
  for (int h = 1; h <= nl; ++h) {
    if (h == ref) continue;
    double nh = 0, rh = 0, ch = 0;
    for (std::size_t i = 0; i < I.n; ++i) {
      if (gc[i] == h) {
        nh += w[i];
        rh += w[i] * rel[i];
        ch += w[i] * y[i];
      }
    }
    rh /= nh;
    ch /= nh;
    const double dj = R.rl - rh;
    const bool st = std::isfinite(dj) && dj > 1e-12;
    const double cj = st ? at(R.x, R.cr, dj) : NA;
    const double xc = st ? inv(R.x, R.cr, ch, true) : NA;
    double tl = NA, it = NA;
    if (st) {
      std::size_t m = 0;
      while (m + 1 < R.x.size() && !(R.x[m + 1] >= dj - 1e-12)) ++m;
      const double cc = R.u[m];
      double tL = 0, dL = 0, dH = 0;
      for (std::size_t i = 0; i < I.n; ++i) {
        if (s[i] < cc) continue;
        if (gc[i] == ref) {
          tL += w[i];
          dL += w[i] * (1 - rel[i]);
        } else if (gc[i] == h) {
          dH += w[i] * (1 - rel[i]);
        }
      }
      tl = tL / R.nl;
      it = (dH / nh - dL / R.nl) / dj;
    }
    const double v[13] = {nh, rh, ch, dj, R.cl - ch, cj, st ? R.cl - cj : NA, xc, st ? xc / dj : NA,
                          st ? (R.cl - cj) / (R.cl - ch) : NA, st ? R.cl * (1 - dj / R.rl) : NA, tl, it};
    for (int j = 0; j < 13; ++j) R.cmp[sat<std::size_t>(j)].push_back(v[j]);
    if (!fb.empty()) {
      double fh = 0, fL = 0;
      for (std::size_t i = 0; i < I.n; ++i) {
        if (gc[i] == h) fh += w[i] * (1 - rel[i]) * fb[i];
        if (gc[i] == ref) fL += w[i] * (1 - rel[i]) * fb[i];
      }
      const double fj = fh / nh - fL / R.nl;
      const double xi = st ? inv(R.x, R.bj, fj, false) : NA;
      const double xp = st ? std::fmin(dj, std::isnan(xi) ? dj : xi) : NA;
      const double f[6] = {fj, fj / dj, st ? at(R.x, R.bj, dj) : NA, st ? at(R.x, R.bj, xc) : NA, xp,
                           st ? at(R.x, R.cr, xp) : NA};
      for (int j = 0; j < 6; ++j) R.cmp[sat<std::size_t>(13 + j)].push_back(f[j]);
    }
  }
  return R;
}

bool cntrct(Ctx &c, Val &out) {
  const std::size_t n = vlen(c["rel"]);
  Lv gl;
  CK(vlab(c, c["grp"], "grp", n, gl));
  In I;
  CK(input(c, "pri", {{"grp", gl.na}}, I));
  if (!I.g.has) return stop(c, "`len`, or `dm` to form the leniency groups, must be given");
  if (I.y.k != 1) return stop(c, "`y` must be one outcome");
  double nb = 20, nboot = 0, lv = 0.95, sd = 0;
  CK(cknum1(c, "bins", 20, 1, 1e6, true, nb));
  CK(cknum1(c, "nboot", 0, 0, 1e6, true, nboot));
  CK(level1(c, lv));
  if (nboot > 0) CK(seed1(c, sd));
  Dvec fb;
  if (gl.has) {
    Svec lv2;
    for (std::size_t q = 0; q < I.n; ++q) {
      if (I.g.code[q]) lv2.push_back(gl.s[I.ix[q]]);
    }
    std::sort(lv2.begin(), lv2.end());
    lv2.erase(std::unique(lv2.begin(), lv2.end()), lv2.end());
    if (lv2.size() != 2) return stop(c, "`grp` must hold exactly two groups");
    for (std::size_t q = 0; q < I.n; ++q) fb.push_back(gl.s[I.ix[q]] == lv2[1] ? 1.0 : 0.0);
  }
  int ref = 1;
  CK(refg(c, I.g, I.rel, I.w, ref));
  const int nl = sat<int>(I.g.lev.size());
  const Ctr R = ctr(I, I.w, nl, ref, fb);
  out = vobj();
  Frame cv;
  cv.num("jail", R.x);
  Dvec rls;
  for (double x : R.x) rls.push_back(R.rl - x);
  cv.num("release", rls);
  cv.num("crime", R.cr);
  cv.num("random", R.rnd);
  if (!fb.empty()) cv.num("fjail", R.bj);
  put(out, "curve", cv.o);
  Svec gn;
  for (int h = 1; h <= nl; ++h) {
    if (h != ref) gn.push_back(I.g.lev[sat<std::size_t>(h - 1)]);
  }
  Frame cm;
  cm.add("grp", vstrs(gn));
  const int nc = fb.empty() ? 13 : 19;
  for (int j = 0; j < nc; ++j) {
    Dvec v = R.cmp[sat<std::size_t>(j)];
    cm.num(ccols[j], v);
  }
  put(out, "cmp", cm.o);
  put(out, "nl", vnum(R.nl));
  put(out, "rl", vnum(R.rl));
  put(out, "cl", vnum(R.cl));
  // marg
  {
    Dvec sv, wv;
    std::vector<int> gc;
    for (std::size_t i = 0; i < I.n; ++i) {
      if (I.g.code[i]) {
        sv.push_back(I.s[i]);
        wv.push_back(I.w[i]);
        gc.push_back(I.g.code[i]);
      }
    }
    const std::vector<int> b = bins(sv, wv, sat<int>(nb));
    std::map<long long, std::pair<double, double>> acc;
    std::size_t t = 0;
    for (std::size_t i = 0; i < I.n; ++i) {
      if (!I.g.code[i]) continue;
      auto &p = acc[(b[t] - 1LL) * nl + gc[t]];
      p.first += I.w[i];
      p.second += I.w[i] * I.rel[i];
      ++t;
    }
    Dvec bn, nn, rt, df;
    Svec gg;
    std::map<long long, double> rref;
    for (auto &e : acc) {
      if ((e.first - 1) % nl + 1 == ref) rref[(e.first - 1) / nl + 1] = e.second.second / e.second.first;
    }
    for (auto &e : acc) {
      const long long bin = (e.first - 1) / nl + 1;
      const int g = sat<int>((e.first - 1) % nl) + 1;
      bn.push_back(static_cast<double>(bin));
      gg.push_back(I.g.lev[sat<std::size_t>(g - 1)]);
      nn.push_back(e.second.first);
      const double r = e.second.second / e.second.first;
      rt.push_back(r);
      const auto it = rref.find(bin);
      df.push_back(it == rref.end() ? NA : it->second - r);
    }
    Frame mg;
    mg.num("bin", bn);
    mg.add("grp", vstrs(gg));
    mg.num("n", nn);
    mg.num("rate", rt);
    mg.num("diff", df);
    put(out, "marg", mg.o);
  }
  std::vector<Dvec> bw;
  CK(bootw(c, I, nboot, sd, bw));
  if (!bw.empty() && !gn.empty()) {
    static const int sj[] = {5, 7, 8, 9};
    static const char *const sn[] = {"cjail", "xcrime", "jratio", "cratio"};
    std::vector<Dvec> rep(4 * gn.size());
    for (const Dvec &w : bw) {
      const Ctr B = ctr(I, w, nl, ref, fb);
      for (int q = 0; q < 4; ++q) {
        for (std::size_t h = 0; h < gn.size(); ++h) rep[q * gn.size() + h].push_back(B.cmp[sat<std::size_t>(sj[q])][h]);
      }
    }
    Svec cg, cs;
    Dvec ce, clo, chi;
    for (int q = 0; q < 4; ++q) {
      for (std::size_t h = 0; h < gn.size(); ++h) {
        double lo = 0, hi = 0;
        ci(rep[q * gn.size() + h], lv, lo, hi);
        cg.push_back(gn[h]);
        cs.push_back(sn[q]);
        ce.push_back(R.cmp[sat<std::size_t>(sj[q])][h]);
        clo.push_back(lo);
        chi.push_back(hi);
      }
    }
    Frame F;
    F.add("grp", vstrs(cg));
    F.add("stat", vstrs(cs));
    F.num("est", ce);
    F.num("lo", clo);
    F.num("hi", chi);
    put(out, "ci", F.o);
  } else {
    put(out, "ci", Val());
  }
  double ncase = 0;
  for (int g : I.g.code) ncase += g != 0;
  put(out, "ref", vstr(I.g.lev[sat<std::size_t>(ref - 1)]));
  put(out, "ncase", vnum(ncase));
  put(out, "nout", vnum(static_cast<double>(I.n) - ncase));
  put(out, "ncell", vnum(I.g.ncell));
  put(out, "ndrop", vnum(static_cast<double>(I.n0 - I.n)));
  put(out, "nboot", vnum(nboot));
  put(out, "level", vnum(lv));
  put(out, "seed", nboot > 0 ? vnum(sd) : Val());
  return true;
}

// ------------------------------------------------------------------
// rernkr() and jdgdm()

struct Bud {
  std::vector<int> b;
  Dvec bud;
};
// .j2bud()
inline Bud budget(const Dvec &w, const Dvec &rel, const Dvec &v, int nb, const Dvec &rmax, const std::vector<char> &rg) {
  Bud B;
  B.b = bins(v, w, nb);
  Dvec n(sat<std::size_t>(nb), 0), q(sat<std::size_t>(nb), 0), gn(sat<std::size_t>(nb), 0), gr(sat<std::size_t>(nb), 0);
  for (std::size_t i = 0; i < w.size(); ++i) {
    const std::size_t k = sat<std::size_t>(B.b[i] - 1);
    n[k] += w[i];
    q[k] += w[i] * rel[i];
    if (!rg.empty() && rg[i]) {
      gn[k] += w[i];
      gr[k] += w[i] * rel[i];
    }
  }
  B.bud.assign(sat<std::size_t>(nb), 0);
  for (std::size_t k = 0; k < sat<std::size_t>(nb); ++k) {
    double cap = q[k];
    if (!rmax.empty()) {
      cap = rmax[k] * n[k];
    } else if (!rg.empty()) {
      const double r = gr[k] / gn[k];
      cap = std::isfinite(r) ? r * n[k] : q[k];
    }
    B.bud[k] = std::fmax(0.0, cap - q[k]);
  }
  return B;
}

// .j2con(): contributions, in the cases' order.
inline Dvec contrib(const Dvec &w, const Dvec &rel, const Dvec &y, const Dvec &v, const Dvec &sc, double a, const Bud &B,
                    const std::vector<char> &e) {
  const std::size_t n = w.size();
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t z) {
    if (sc[x] != sc[z]) return sc[x] < sc[z];
    return v[x] < v[z];
  });
  Dvec used(B.bud.size(), 0), con(n, 0);
  for (std::size_t i : o) {
    if (!e[i]) continue;
    if (rel[i] == 1) {
      con[i] = w[i] * y[i];
      continue;
    }
    const std::size_t k = sat<std::size_t>(B.b[i] - 1);
    const double tk = std::fmin(w[i], std::fmax(0.0, B.bud[k] - used[k]));
    used[k] += w[i];
    const double hi = std::isinf(a) ? 1.0 : std::fmin(1.0, a * v[i]);
    con[i] = tk * v[i] + (w[i] - tk) * hi;
  }
  return con;
}

// .j2rcv(): knots of the rule releasing by sc from the lowest.
inline void knots(const Dvec &w, const Dvec &rel, const Dvec &sc, const Dvec &con, Dvec &s, Dvec &cr, Dvec &un) {
  Dvec u(sc);
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  Dvec bw(u.size(), 0), bc(u.size(), 0), bd(u.size(), 0);
  double tw = 0;
  for (std::size_t i = 0; i < w.size(); ++i) {
    const std::size_t k = sat<std::size_t>(std::lower_bound(u.begin(), u.end(), sc[i]) - u.begin());
    bw[k] += w[i];
    bc[k] += con[i];
    bd[k] += w[i] * (1 - rel[i]);
    tw += w[i];
  }
  s.assign(1, 0);
  cr.assign(1, 0);
  un.assign(1, 0);
  double a = 0, b = 0, d = 0;
  for (std::size_t k = 0; k < u.size(); ++k) {
    a += bw[k];
    b += bc[k];
    d += bd[k];
    s.push_back(a / tw);
    cr.push_back(b / tw);
    un.push_back(d / tw);
  }
}

// One evaluation of rernkr(): rows per alpha (columns as R's).
inline void rr1(const Dvec &w, const Dvec &rel, const Dvec &y, const Dvec &v, const Dvec &sc, const Dvec &al, int nb,
                const Dvec &rmax, const std::vector<char> &rg, const std::vector<char> &rule, bool hr,
                std::vector<Dvec> &cols) {
  double tw = 0, rj = 0, cj = 0;
  for (std::size_t i = 0; i < w.size(); ++i) {
    tw += w[i];
    rj += w[i] * rel[i];
    cj += w[i] * rel[i] * y[i];
  }
  rj /= tw;
  cj /= tw;
  const bool ok = tw > 0;
  const Bud B = ok ? budget(w, rel, v, nb, rmax, rg) : Bud();
  const std::vector<char> e = hr ? rule : std::vector<char>(w.size(), 1);
  for (double a : al) {
    if (!ok) {
      cols[0].push_back(a);
      for (std::size_t j = 1; j < cols.size(); ++j) cols[j].push_back(NA);
      continue;
    }
    const Dvec con = contrib(w, rel, y, v, sc, a, B, e);
    cols[0].push_back(a);
    cols[1].push_back(rj);
    cols[2].push_back(cj);
    if (hr) {
      double wm = 0, cs = 0, ud = 0;
      for (std::size_t i = 0; i < w.size(); ++i) {
        cs += con[i];
        if (rule[i]) {
          wm += w[i];
          if (rel[i] == 0) ud += w[i];
        }
      }
      cols[3].push_back(wm / tw);
      cols[4].push_back(cs / tw);
      cols[5].push_back(ud / tw);
    } else {
      Dvec s, cr, un;
      knots(w, rel, sc, con, s, cr, un);
      cols[3].push_back(at(s, cr, rj));
      cols[4].push_back(at(s, un, rj));
      cols[5].push_back(last(s, cr, cj));
    }
  }
}

struct Rr {
  Svec by, yn;
  std::vector<Dvec> cols;
};
inline Rr rrall(const In &I, const Dvec &w, const Ym &imp, const Lv &by, const Dvec &rule, const Dvec &al, int nb,
                const Dvec &rmax, const std::vector<char> &rg) {
  Rr R;
  const bool hr = !rule.empty();
  R.cols.assign(6, Dvec());
  std::vector<std::vector<std::size_t>> sets;
  Svec names;
  if (by.has) {
    std::vector<int> cd;
    code(by, I.ix, cd, names);
    sets.assign(names.size(), {});
    for (std::size_t q = 0; q < I.n; ++q) sets[sat<std::size_t>(cd[q] - 1)].push_back(q);
  } else {
    names = {"all"};
    sets.assign(1, {});
    for (std::size_t q = 0; q < I.n; ++q) sets[0].push_back(q);
  }
  for (std::size_t t = 0; t < sets.size(); ++t) {
    const auto &ii = sets[t];
    for (std::size_t k = 0; k < I.y.k; ++k) {
      Dvec ws, rl, ys, vs, ss;
      std::vector<char> rg2, ru;
      for (std::size_t q : ii) {
        ws.push_back(w[q]);
        rl.push_back(I.rel[q]);
        ys.push_back(I.y.v[q + k * I.n]);
        vs.push_back(imp.v[I.ix[q] + k * I.n0]);
        ss.push_back(I.s[q]);
        if (!rg.empty()) rg2.push_back(rg[q]);
        if (hr) ru.push_back(rule[I.ix[q]] == 1);
      }
      const std::size_t before = R.cols[0].size();
      rr1(ws, rl, ys, vs, ss, al, nb, rmax, rg2, ru, hr, R.cols);
      for (std::size_t j = before; j < R.cols[0].size(); ++j) {
        R.by.push_back(names[t]);
        R.yn.push_back(I.y.nm[k]);
      }
    }
  }
  return R;
}

// imp: numbers from 0 to 1, a column per outcome (as .j2imp()).
inline bool impm(Ctx &c, const char *nm, std::size_t n, Ym &M) {
  M = Ym();
  const Val &o = c.has(nm) ? c[nm] : c["risk"];
  auto bad = [&]() { return stop(c, "`%s` must be numbers from 0 to 1, one row per case, %d", nm, sat<int>(n)); };
  if (o.t == Val::ARR && !o.a.empty() && o.a[0].t == Val::ARR) {
    if (o.a.size() != n) return bad();
    M.k = o.a[0].a.size();
    M.v.assign(n * M.k, 0);
    for (std::size_t i = 0; i < n; ++i) {
      Dv d;
      if (readd(o.a[i], d) != NUM || d.n() != M.k) return bad();
      for (std::size_t j = 0; j < M.k; ++j) M.v[i + j * n] = d[j];
    }
  } else if (o.t == Val::OBJ) {
    M.k = o.a.size();
    for (const Val &cl : o.a) {
      Dv d;
      if (readd(cl, d) != NUM || d.n() != n) return bad();
      M.v.insert(M.v.end(), d.v.begin(), d.v.end());
    }
  } else {
    Dv d;
    if (readd(o, d) != NUM || d.n() != n) return bad();
    M.k = 1;
    M.v = d.v;
  }
  for (double x : M.v) {
    if (!std::isnan(x) && (x < 0 || x > 1)) return bad();
  }
  return true;
}
inline std::vector<char> rowna(const Ym &M, std::size_t n) {
  std::vector<char> m(n, 0);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < M.k; ++j) m[i] = m[i] || std::isnan(M.v[i + j * n]);
  }
  return m;
}
inline bool alphas(Ctx &c, const char *nm, Dvec &al, bool one) {
  if (!c.has(nm)) {
    al = one ? Dvec{1} : Dvec{1, 1.25, 1.5, 2, 3, HUGE_VAL};
    return true;
  }
  Dv d;
  bool ok = readd(c[nm], d) == NUM && d.n() >= 1;
  for (double x : d.v) ok = ok && !std::isnan(x) && x >= 1;
  if (one && ok && (d.n() != 1 || std::isinf(d[0]))) {
    return stop(c, "`alpha` must be %s", d.n() != 1 ? "a single number" : "finite, with no missing values");
  }
  if (!ok) {
    if (one) return stop(c, "`alpha` must be at least 1");
    return stop(c, "`alpha` must be numbers from 1 (`Inf` allowed)");
  }
  al = d.v;
  return true;
}
inline bool rmaxv(Ctx &c, double nb, Dvec &rm) {
  rm.clear();
  if (!c.has("rmax")) return true;
  Dv d;
  if (readd(c["rmax"], d) != NUM) return stop(c, "`rmax` must be numeric, got character");
  for (double x : d.v) {
    if (!std::isfinite(x)) return stop(c, "`rmax` must be finite, with no missing values");
  }
  for (double x : d.v) {
    if (x < 0 || x > 1) return stop(c, "`rmax` must be between 0 and 1");
  }
  if (d.n() != sat<std::size_t>(nb)) return stop(c, "`rmax` must give one rate per bin");
  rm = d.v;
  return true;
}
inline std::vector<char> refmask(Ctx &c, const In &I) {
  std::vector<char> rg;
  if (!I.g.has) return rg;
  int r0 = 1;
  if (!I.g.made) {
    double best = -2;
    for (std::size_t j = 1; j <= I.g.lev.size(); ++j) {
      double a = 0, b = 0;
      for (std::size_t i = 0; i < I.n; ++i) {
        if (I.g.code[i] == sat<int>(j)) {
          a += I.w[i] * I.rel[i];
          b += I.w[i];
        }
      }
      double v = a / b;
      if (!std::isfinite(v)) v = -1;
      if (v > best) {
        best = v;
        r0 = sat<int>(j);
      }
    }
  }
  (void)c;
  for (int g : I.g.code) rg.push_back(g == r0);
  return rg;
}

bool rernkr(Ctx &c, Val &out) {
  const std::size_t n = vlen(c["rel"]);
  Ym imp;
  CK(impm(c, "imp", n, imp));
  Dvec rule;
  if (c.has("rule")) CK(vbin(c, c["rule"], "rule", n, rule));
  Lv by;
  CK(vlab(c, c["by"], "by", n, by));
  In I;
  CK(input(c, "risk", {{"imp", rowna(imp, n)}, {"rule", isna(rule)}, {"by", by.na}}, I));
  if (imp.k != I.y.k) return stop(c, "`imp` must have one column per outcome of `y`");
  Dvec al, rm;
  CK(alphas(c, "alpha", al, false));
  double nb = 100, nboot = 0, lv = 0.95, sd = 0;
  CK(cknum1(c, "bins", 100, 1, 1e6, true, nb));
  CK(rmaxv(c, nb, rm));
  CK(cknum1(c, "nboot", 0, 0, 1e6, true, nboot));
  CK(level1(c, lv));
  if (nboot > 0) CK(seed1(c, sd));
  const std::vector<char> rg = refmask(c, I);
  const Rr R = rrall(I, I.w, imp, by, rule, al, sat<int>(nb), rm, rg);
  const bool hr = !rule.empty();
  static const char *const c1[] = {"alpha", "rj", "cj", "crel", "unobs", "rcrime"};
  static const char *const c2[] = {"alpha", "rj", "cj", "rrule", "crule", "unobs"};
  Frame F;
  if (by.has) F.add("by", vstrs(R.by));
  F.add("y", vstrs(R.yn));
  for (int j = 0; j < 6; ++j) F.num(hr ? c2[j] : c1[j], R.cols[sat<std::size_t>(j)]);
  std::vector<Dvec> bw;
  CK(bootw(c, I, nboot, sd, bw));
  if (!bw.empty()) {
    const std::size_t m = R.cols[0].size();
    std::vector<Dvec> r1(m), r2(m);
    for (const Dvec &w : bw) {
      const Rr B = rrall(I, w, imp, by, rule, al, sat<int>(nb), rm, rg);
      for (std::size_t t = 0; t < m; ++t) {
        r1[t].push_back(B.cols[hr ? 4 : 3][t]);
        if (!hr) r2[t].push_back(B.cols[5][t]);
      }
    }
    Dvec lo(m), hi(m), rlo(m), rhi(m);
    for (std::size_t t = 0; t < m; ++t) {
      ci(r1[t], lv, lo[t], hi[t]);
      if (!hr) ci(r2[t], lv, rlo[t], rhi[t]);
    }
    F.num("lo", lo);
    F.num("hi", hi);
    if (!hr) {
      F.num("rlo", rlo);
      F.num("rhi", rhi);
    }
  }
  out = vobj();
  put(out, "tab", F.o);
  put(out, "n", vnum(static_cast<double>(I.n)));
  put(out, "ndrop", vnum(static_cast<double>(I.n0 - I.n)));
  put(out, "nboot", vnum(nboot));
  put(out, "level", vnum(lv));
  put(out, "seed", nboot > 0 ? vnum(sd) : Val());
  return true;
}

bool jdgdm(Ctx &c, Val &out) {
  const std::size_t n = vlen(c["rel"]);
  Dvec jh;
  CK(rnum(c, c["jhat"], "jhat", n, jh));
  Ym imp;
  CK(impm(c, "imp", n, imp));
  In I;
  CK(input(c, "risk", {{"jhat", isna(jh)}, {"imp", rowna(imp, n)}}, I));
  if (I.y.k != 1 || imp.k != 1) return stop(c, "`y` and `imp` must be one outcome");
  Dvec al, rm;
  CK(alphas(c, "alpha", al, true));
  double cells = 100, nb = 100, nq = 5;
  CK(cknum1(c, "cells", 100, 1, 1e6, true, cells));
  CK(cknum1(c, "bins", 100, 1, 1e6, true, nb));
  CK(cknum1(c, "nq", 5, 1, 1e6, true, nq));
  CK(rmaxv(c, nb, rm));
  const std::vector<char> rg = refmask(c, I);
  const Dvec &w = I.w, &rel = I.rel, &m = I.s;
  Dvec y(I.n), v(I.n), j(I.n);
  double tw = 0, rj = 0, cj = 0;
  for (std::size_t q = 0; q < I.n; ++q) {
    y[q] = I.y.v[q];
    v[q] = imp.v[I.ix[q]];
    j[q] = jh[I.ix[q]];
    tw += w[q];
    rj += w[q] * rel[q];
    cj += w[q] * rel[q] * y[q];
  }
  rj /= tw;
  cj /= tw;
  const Bud B = budget(w, rel, v, sat<int>(nb), rm, rg);
  const std::vector<char> e(I.n, 1);
  auto atr = [&](const Dvec &sc) {
    const Dvec con = contrib(w, rel, y, v, sc, al[0], B, e);
    Dvec s, cr, un;
    knots(w, rel, sc, con, s, cr, un);
    return at(s, cr, rj);
  };
  Dvec nj(I.n);
  for (std::size_t q = 0; q < I.n; ++q) nj[q] = -j[q];
  const std::vector<int> ck = bins(j, w, sat<int>(cells));
  std::map<int, std::pair<double, double>> cm;
  for (std::size_t q = 0; q < I.n; ++q) {
    cm[ck[q]].first += w[q] * m[q];
    cm[ck[q]].second += w[q];
  }
  Dvec gm(I.n);
  for (std::size_t q = 0; q < I.n; ++q) gm[q] = cm[ck[q]].first / cm[ck[q]].second;
  const double cv[4] = {cj, atr(nj), atr(gm), atr(m)};
  const double gap = cv[0] - cv[3];
  const double sh[3] = {(cv[0] - cv[1]) / gap, (cv[1] - cv[2]) / gap, (cv[2] - cv[3]) / gap};
  static const char *const cn[] = {"cj", "cJ", "cG", "cd"};
  static const char *const sn[] = {"incon", "order", "struct"};
  const std::vector<int> qb = bins(m, w, sat<int>(nq));
  std::map<int, double> sw, sj, sm;
  for (std::size_t q = 0; q < I.n; ++q) {
    sw[qb[q]] += w[q];
    sj[qb[q]] += w[q] * j[q];
    sm[qb[q]] += w[q] * m[q];
  }
  std::map<int, double> sd2;
  for (std::size_t q = 0; q < I.n; ++q) {
    const double d = j[q] - sj[qb[q]] / sw[qb[q]];
    sd2[qb[q]] += w[q] * d * d;
  }
  Dvec bb, bn, br, bm, bs;
  for (auto &e2 : sw) {
    bb.push_back(e2.first);
    bn.push_back(e2.second);
    br.push_back(sm[e2.first] / e2.second);
    bm.push_back(sj[e2.first] / e2.second);
    bs.push_back(std::sqrt(sd2[e2.first] / e2.second));
  }
  Frame F;
  F.num("bin", bb);
  F.num("n", bn);
  F.num("risk", br);
  F.num("mean", bm);
  F.num("sd", bs);
  out = vobj();
  put(out, "c", nvec(4, cn, cv));
  put(out, "share", nvec(3, sn, sh));
  put(out, "spread", F.o);
  put(out, "rj", vnum(rj));
  put(out, "alpha", vnum(al[0]));
  put(out, "n", vnum(static_cast<double>(I.n)));
  put(out, "ndrop", vnum(static_cast<double>(I.n0 - I.n)));
  return true;
}

// ------------------------------------------------------------------
// prxaud()

inline double auc(const Dvec &p, const Dvec &y) {
  const std::size_t n = p.size();
  double n1 = 0;
  for (double v : y) n1 += v == 1;
  const double n0 = static_cast<double>(n) - n1;
  if (n1 == 0 || n0 == 0) return nan_();
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&p](std::size_t a, std::size_t b) { return p[a] < p[b]; });
  Dvec r(n);
  for (std::size_t a = 0; a < n;) {
    std::size_t b = a;
    while (b < n && p[o[b]] == p[o[a]]) ++b;
    for (std::size_t k = a; k < b; ++k) r[o[k]] = (a + 1 + b) / 2.0;
    a = b;
  }
  double s = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (y[i] == 1) s += r[i];
  }
  return (s - n1 * (n1 + 1) / 2) / (n1 * n0);
}

bool prxaud(Ctx &c, Val &out) {
  // x: an array of rows (names x1, x2, ...) or an object of columns
  const Val &xo = c["x"];
  Svec xn;
  std::vector<Dvec> xc;
  bool okx = true;
  if (xo.t == Val::OBJ) {
    for (std::size_t j = 0; j < xo.a.size(); ++j) {
      Dv d;
      okx = okx && readd(xo.a[j], d) == NUM && xo.a[j].t == Val::ARR;
      xc.push_back(d.v);
      xn.push_back(xo.k[j]);
    }
  } else if (xo.t == Val::ARR && !xo.a.empty() && xo.a[0].t == Val::ARR) {
    const std::size_t p = xo.a[0].a.size();
    xc.assign(p, Dvec());
    for (const Val &r : xo.a) {
      Dv d;
      okx = okx && readd(r, d) == NUM && d.n() == p;
      for (std::size_t j = 0; okx && j < p; ++j) xc[j].push_back(d[j]);
    }
    for (std::size_t j = 0; j < p; ++j) xn.push_back("x" + std::to_string(j + 1));
  } else {
    okx = false;
  }
  const std::size_t n = okx && !xc.empty() ? xc[0].size() : 0;
  for (const Dvec &v : xc) okx = okx && v.size() == n;
  if (!okx || n == 0 || xc.empty()) return stop(c, "`x` must be numbers (a numeric matrix or data frame)");
  for (const Dvec &v : xc) {
    for (double x : v) {
      if (std::isinf(x)) return stop(c, "`x` must be finite");
    }
  }
  {
    Svec t(xn);
    std::sort(t.begin(), t.end());
    if (std::adjacent_find(t.begin(), t.end()) != t.end()) return stop(c, "the columns of `x` must have distinct names");
  }
  const std::size_t p = xc.size();
  Ym Y;
  CK(ymat(c, c["y"], "y", n, Y));
  if (Y.k != 1) return stop(c, "`y` must be one outcome");
  Lv gl, sl;
  CK(vlab(c, c["grp"], "grp", n, gl));
  if (!gl.has) return stop(c, "`grp` must be labels (numbers, text or a factor), one per case, %d", sat<int>(n));
  CK(vlab(c, c["strata"], "strata", n, sl));
  bool narm = false;
  CK(flag1(c, "narm", false, narm));
  std::vector<char> xm(n, 0);
  for (std::size_t i = 0; i < n; ++i) {
    for (const Dvec &v : xc) xm[i] = xm[i] || std::isnan(v[i]);
  }
  std::vector<char> k;
  CK(keep(c, {{"x", xm}, {"y", isna(Y.v)}, {"grp", gl.na}, {"strata", sl.na}}, narm, n, k));
  std::vector<std::size_t> ix;
  for (std::size_t i = 0; i < n; ++i) {
    if (k[i]) ix.push_back(i);
  }
  const std::size_t m = ix.size();
  Svec lev;
  for (std::size_t i : ix) lev.push_back(gl.s[i]);
  std::sort(lev.begin(), lev.end());
  lev.erase(std::unique(lev.begin(), lev.end()), lev.end());
  if (lev.size() != 2) return stop(c, "`grp` must hold exactly two groups");
  Dvec y(m), a(m);
  std::vector<Dvec> X(p, Dvec(m));
  for (std::size_t q = 0; q < m; ++q) {
    y[q] = Y.v[ix[q]];
    a[q] = gl.s[ix[q]] == lev[1] ? 1 : 0;
    for (std::size_t j = 0; j < p; ++j) X[j][q] = xc[j][ix[q]];
  }
  {
    bool b0 = false, b1 = false;
    for (double v : y) (v == 1 ? b1 : b0) = true;
    if (!(b0 && b1)) return stop(c, "`y` must take both values");
  }
  int lrn = 0;
  if (c.has("lrn")) {
    std::string t;
    const Val &o = c["lrn"];
    const Val *e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
    if (e->t == Val::STR && !e->s.empty() && std::string("forest").compare(0, e->s.size(), e->s) == 0) lrn = 0;
    else if (e->t == Val::STR && !e->s.empty() && std::string("logit").compare(0, e->s.size(), e->s) == 0) lrn = 1;
    else return stop(c, "`lrn` must be one of \"forest\", \"logit\", not %s", e->t == Val::STR ? ("\"" + e->s + "\"").c_str() : "it");
  }
  double nf = 5, nt = 500, sd = 1, cut = 0;
  CK(cknum1(c, "nfold", 5, 2, static_cast<double>(m), true, nf));
  CK(cknum1(c, "ntree", 500, 1, 1e6, true, nt));
  CK(cknum1(c, "seed", 1, 0, 2147483647.0, true, sd));
  for (double v : y) cut += v;
  cut /= m;
  if (c.has("cut")) CK(cknum1(c, "cut", 0, -HUGE_VAL, HUGE_VAL, false, cut));
  double np = 0;
  CK(cknum1(c, "nperm", 0, 0, 1e6, true, np));
  // drop sets
  std::vector<std::vector<std::size_t>> sets;
  if (!c.has("drop")) {
    for (std::size_t j = 0; j < p; ++j) sets.push_back({j});
  } else {
    const Val &d = c["drop"];
    std::vector<const Val *> items;
    if (d.t == Val::ARR) {
      for (const Val &e : d.a) items.push_back(&e);
    } else {
      items.push_back(&d);
    }
    for (const Val *e : items) {
      std::vector<const Val *> el;
      if (e->t == Val::ARR) {
        for (const Val &z : e->a) el.push_back(&z);
      } else {
        el.push_back(e);
      }
      std::vector<std::size_t> s;
      bool ok = !el.empty();
      for (const Val *z : el) {
        if (z->t == Val::STR) {
          const auto it = std::find(xn.begin(), xn.end(), z->s);
          ok = ok && it != xn.end();
          if (ok) s.push_back(sat<std::size_t>(it - xn.begin()));
        } else if (z->t == Val::NUM && z->n == std::round(z->n) && z->n >= 1 && z->n <= p) {
          s.push_back(sat<std::size_t>(z->n) - 1);
        } else {
          ok = false;
        }
      }
      if (!ok) return stop(c, "`drop` must name columns of `x` (names or numbers)");
      std::sort(s.begin(), s.end());
      s.erase(std::unique(s.begin(), s.end()), s.end());
      sets.push_back(s);
    }
  }
  // collinearity (logit): Gram-Schmidt on [1, x] with the tolerance of qr()
  if (lrn == 1) {
    std::vector<Dvec> basis;
    Dvec one(m, 1.0);
    double nrm = std::sqrt(static_cast<double>(m));
    for (double &v : one) v /= nrm;
    basis.push_back(one);
    for (std::size_t j = 0; j < p; ++j) {
      Dvec r = X[j];
      double n0 = 0;
      for (double v : r) n0 += v * v;
      n0 = std::sqrt(n0);
      for (int pass = 0; pass < 2; ++pass) {
        for (const Dvec &b : basis) {
          double d = 0;
          for (std::size_t q = 0; q < m; ++q) d += r[q] * b[q];
          for (std::size_t q = 0; q < m; ++q) r[q] -= d * b[q];
        }
      }
      double n1 = 0;
      for (double v : r) n1 += v * v;
      n1 = std::sqrt(n1);
      if (!(n1 > 1e-7 * n0)) {
        return stop(c, "column `%s` of `x` is a linear combination of the intercept and the columns before it",
                    xn[j].c_str());
      }
      for (double &v : r) v /= n1;
      basis.push_back(r);
    }
  }
  // folds
  std::vector<int> fold(m);
  {
    const Dvec u = unif(m, sd);
    std::vector<std::size_t> o(m);
    for (std::size_t q = 0; q < m; ++q) o[q] = q;
    std::stable_sort(o.begin(), o.end(), [&u](std::size_t x, std::size_t z) { return u[x] < u[z]; });
    for (std::size_t q = 0; q < m; ++q) fold[o[q]] = sat<int>(q % sat<std::size_t>(nf)) + 1;
  }
  const int K = sat<int>(nf);
  auto oof = [&](const std::vector<std::size_t> &cols, const Dvec &o, const std::string &what, Dvec &pr) {
    pr.assign(m, 0);
    const int pp = sat<int>(cols.size());
    for (int f = 1; f <= K; ++f) {
      std::vector<std::size_t> tr, te;
      for (std::size_t q = 0; q < m; ++q) (fold[q] == f ? te : tr).push_back(q);
      if (te.empty()) continue;
      const int ntr = sat<int>(tr.size()), nte = sat<int>(te.size());
      std::vector<double> xt(tr.size() * cols.size()), xe(te.size() * cols.size()), yt(tr.size());
      for (std::size_t j = 0; j < cols.size(); ++j) {
        for (std::size_t q = 0; q < tr.size(); ++q) xt[q + j * tr.size()] = X[cols[j]][tr[q]];
        for (std::size_t q = 0; q < te.size(); ++q) xe[q + j * te.size()] = X[cols[j]][te[q]];
      }
      for (std::size_t q = 0; q < tr.size(); ++q) yt[q] = o[tr[q]];
      if (lrn == 1) {
        const std::size_t qq = cols.size() + 1;
        bool b0 = false, b1 = false;
        for (double v : yt) (v == 1 ? b1 : b0) = true;
        if (!(b0 && b1)) return stop(c, "the logistic fit %s found no fit in fold %d (`y` is constant)", what.c_str(), f);
        if (ntr <= pp + 1) {
          return stop(c, "the logistic fit %s found no fit in fold %d (`x` needs more rows than columns plus one)",
                      what.c_str(), f);
        }
        std::vector<double> w(2 * qq * qq + 4 * qq), cf(qq), se(qq);
        std::vector<int> iw(tr.size());
        double dev = 0;
        if (clab_lgtreg(xt.data(), ntr, pp, yt.data(), 1e-10, 50, cf.data(), se.data(), &dev, w.data(), iw.data()) !=
            CLAB_OK) {
          return stop(c,
                      "the logistic fit %s found no fit in fold %d (no fit: collinear columns, or separated outcomes "
                      "(no convergence within `maxit` steps))",
                      what.c_str(), f);
        }
        for (std::size_t q = 0; q < te.size(); ++q) {
          double eta = cf[0];
          for (std::size_t j = 0; j < cols.size(); ++j) eta += cf[j + 1] * xe[q + j * te.size()];
          pr[te[q]] = 1 / (1 + std::exp(-eta));
        }
      } else {
        const int mt = sat<int>(std::fmin(std::ceil(std::sqrt(pp) + 20.0), pp));
        std::vector<double> pv(te.size()), ob(tr.size());
        std::vector<double> w(sat<std::size_t>(lrn::fwork(ntr, pp, nte)) + 1);
        std::vector<int> iw(sat<std::size_t>(lrn::fiwork(ntr, pp, nte)) + sat<std::size_t>(ntr + nte) + 1);
        CK(kchk(c, clab_rfor(xt.data(), ntr, pp, yt.data(), xe.data(), nte, sat<int>(nt), mt, 5, 1.0, 1, 0, 0.0,
                             static_cast<unsigned int>(sd), pv.data(), ob.data(), w.data(), iw.data())));
        for (std::size_t q = 0; q < te.size(); ++q) pr[te[q]] = pv[q];
      }
    }
    return true;
  };
  auto lab_ = [&](const std::vector<std::size_t> &s) {
    std::string t;
    for (std::size_t j = 0; j < s.size(); ++j) t += (j ? "+" : "") + xn[s[j]];
    return t;
  };
  std::vector<Dvec> cols(5);
  Svec dn = {""};
  std::vector<std::vector<std::size_t>> all = {{}};
  all.insert(all.end(), sets.begin(), sets.end());
  for (std::size_t t = 0; t < all.size(); ++t) {
    std::vector<std::size_t> keepc;
    for (std::size_t j = 0; j < p; ++j) {
      if (!std::binary_search(all[t].begin(), all[t].end(), j)) keepc.push_back(j);
    }
    if (t) dn.push_back(lab_(all[t]));
    Dvec pr;
    if (keepc.empty()) {
      double mu = 0;
      for (double v : y) mu += v;
      pr.assign(m, mu / m);
    } else {
      CK(oof(keepc, y, t ? "of `y` without " + lab_(all[t]) : std::string("of `y`"), pr));
    }
    double br = 0;
    for (std::size_t q = 0; q < m; ++q) br += (pr[q] - y[q]) * (pr[q] - y[q]);
    auto gap = [&](int sel) {
      double f1 = 0, n1 = 0, f0 = 0, n0 = 0;
      for (std::size_t q = 0; q < m; ++q) {
        if (sel >= 0 && y[q] != sel) continue;
        const double f = pr[q] >= cut;
        if (a[q] == 1) {
          f1 += f;
          n1 += 1;
        } else {
          f0 += f;
          n0 += 1;
        }
      }
      return f1 / n1 - f0 / n0;
    };
    cols[0].push_back(br / m);
    cols[1].push_back(auc(pr, y));
    cols[2].push_back(gap(-1));
    cols[3].push_back(gap(0));
    cols[4].push_back(-gap(1));
  }
  std::vector<std::size_t> allc(p);
  for (std::size_t j = 0; j < p; ++j) allc[j] = j;
  Dvec pg;
  CK(oof(allc, a, "of `grp`", pg));
  const double ag = auc(pg, a);
  double pp = NA;
  if (np > 0) {
    std::vector<int> scd(m, 1);
    Svec slev;
    if (sl.has) code(sl, ix, scd, slev);
    std::vector<std::size_t> o0(m);
    for (std::size_t q = 0; q < m; ++q) o0[q] = q;
    std::stable_sort(o0.begin(), o0.end(), [&](std::size_t x, std::size_t z) { return scd[x] < scd[z]; });
    double hit = 0;
    for (double e : each(sat<std::size_t>(np), sd)) {
      const Dvec u = unif(m, e);
      std::vector<std::size_t> o(o0);
      std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t z) {
        if (scd[x] != scd[z]) return scd[x] < scd[z];
        return u[x] < u[z];
      });
      Dvec ap(m);
      for (std::size_t q = 0; q < m; ++q) ap[o[q]] = a[o0[q]];
      Dvec pb;
      CK(oof(allc, ap, "of permuted `grp`", pb));
      const double tb = auc(pb, ap);
      if (std::isfinite(tb) && tb >= ag - 1e-9) hit += 1;
    }
    pp = (1 + hit) / (1 + np);
  }
  static const char *const cn[] = {"brier", "auc", "gflag", "gfpr", "gfnr"};
  static const char *const dn2[] = {"dbrier", "dauc", "dflag", "dfpr", "dfnr"};
  Frame F;
  F.add("drop", vstrs(dn));
  for (int j = 0; j < 5; ++j) F.num(cn[j], cols[sat<std::size_t>(j)]);
  for (int j = 0; j < 5; ++j) {
    Dvec d;
    for (double v : cols[sat<std::size_t>(j)]) d.push_back(v - cols[sat<std::size_t>(j)][0]);
    F.num(dn2[j], d);
  }
  out = vobj();
  put(out, "auc", vnum(ag));
  put(out, "pperm", vnum(pp));
  put(out, "nperm", vnum(np));
  put(out, "tab", F.o);
  put(out, "cut", vnum(cut));
  put(out, "lrn", vstr(lrn ? "logit" : "forest"));
  put(out, "nfold", vnum(nf));
  put(out, "seed", vnum(sd));
  put(out, "n", vnum(static_cast<double>(m)));
  put(out, "ndrop", vnum(static_cast<double>(n - m)));
  return true;
}

}  // namespace jd2
