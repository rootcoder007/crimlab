// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Places and periods (R/vodprp.R, R/itsreg.R, R/sndcmp.R, R/locqt.R,
// R/snapln.R): the veil-of-darkness preparation, segmented regression of
// an interrupted series, classical and STL seasonal decomposition, the
// location quotient and points snapped to lines. Each entry mirrors the R
// function of its name: the same checks in the same order with the same
// words, the same formulas in the same order of operations where that
// order matters (STL follows the authors' program step by step, as R
// does). What R takes that JSON cannot carry: an Olson time zone name for
// `tz` (offsets only here), a `ts` object for sndcmp() (give `per` and
// `start`), a data frame of counts for locqt() (give a matrix).

namespace pl {

using Mat = std::vector<double>;  // column-major

// .eblev(): the level of the intervals.
inline bool lvl(Ctx& c, double& lv) {
  lv = 0.95;
  if (!c.has("level")) return true;
  const Val& o = c["level"];
  const Val* e = o.t == Val::ARR && o.a.size() == 1 ? &o.a[0] : &o;
  if (e->t != Val::NUM || !std::isfinite(e->n) || e->n <= 0 || e->n >= 1) {
    return ckstop(c, "`level` must be one number in (0, 1)");
  }
  lv = e->n;
  return true;
}

// Labels with null as missing (na 1 there); false at an element that is
// not a label.
inline bool labna(const Val& o, std::vector<std::string>& s, std::vector<char>& na) {
  s.clear();
  na.clear();
  std::string t;
  auto one = [&](const Val& e) {
    if (e.t == Val::NUL) {
      s.emplace_back();
      na.push_back(1);
      return true;
    }
    if (!lab(e, t)) return false;
    s.push_back(t);
    na.push_back(0);
    return true;
  };
  if (o.t == Val::ARR) {
    for (const Val& e : o.a) {
      if (!one(e)) return false;
    }
    return true;
  }
  if (o.t == Val::OBJ) return false;
  return one(o);
}

struct Lb {
  std::vector<int> code;
  std::vector<std::string> lev;
};

// The codes from 0 of labels by their sorted distinct values (byte order,
// as sort(method = "radix")).
inline void lbl(const std::vector<std::string>& s, Lb& L) {
  auto lt = [](const std::string& a, const std::string& b) {
    return std::strcmp(a.c_str(), b.c_str()) < 0;
  };
  L.lev = s;
  std::sort(L.lev.begin(), L.lev.end(), lt);
  L.lev.erase(std::unique(L.lev.begin(), L.lev.end()), L.lev.end());
  L.code.resize(s.size());
  for (std::size_t i = 0; i < s.size(); ++i) {
    L.code[i] = sat<int>(std::lower_bound(L.lev.begin(), L.lev.end(), s[i], lt) - L.lev.begin());
  }
}

inline bool labmsg(Ctx& c, const char* what) {
  return ckstop(c, "`%s` must be labels (numbers, text or a factor) with no missing values", what);
}

// .eblab(): labels with no missing value; n of them when n >= 0.
inline bool eblab(Ctx& c, const Val& o, const char* what, Lb& L, std::int64_t n = -1) {
  std::vector<std::string> s;
  std::vector<char> na;
  const bool ok = o.t != Val::NUL && labna(o, s, na);
  if (n >= 0 && (o.t == Val::ARR ? sat<std::int64_t>(o.a.size()) : o.t == Val::NUL ? 0 : 1) != n) {
    return ckstop(c, "`%s` must have one label per value, %d", what, sat<int>(n));
  }
  if (!ok || s.empty()) return labmsg(c, what);
  for (char k : na) {
    if (k) return labmsg(c, what);
  }
  lbl(s, L);
  return true;
}

inline std::size_t alen(const Val& o) {
  if (o.t == Val::ARR || o.t == Val::OBJ) return o.a.size();
  return o.t == Val::NUL ? 0 : 1;
}

inline double sumv(const std::vector<double>& v) {
  double s = 0;
  for (double x : v) s += x;
  return s;
}

// R's var(): the mean, then the sum of squares about it over n - 1.
inline double var(const std::vector<double>& v) {
  const std::size_t n = v.size();
  if (n < 2) return NA;
  double m = 0;
  for (double x : v) m += x;
  m /= static_cast<double>(n);
  double s = 0;
  for (double x : v) s += (x - m) * (x - m);
  return s / static_cast<double>(n - 1);
}

// Least squares by Householder QR of the n x k matrix a (column-major)
// with rows scaled by sw (empty: 1). Q is n x k, ri the inverse of R
// (k x k, column-major, upper). bad: the first column whose remaining
// norm falls below 1e-7 of its own (as the rank of R's qr() is found),
// -1 when none.
struct Qr {
  int n = 0, k = 0, bad = -1;
  Mat q, ri;
  // Q'z, then R^-1 of it
  std::vector<double> coef(const std::vector<double>& z) const {
    std::vector<double> t(sat<std::size_t>(k), 0.0), b(sat<std::size_t>(k), 0.0);
    for (int j = 0; j < k; ++j) {
      double s = 0;
      for (int i = 0; i < n; ++i) s += q[sat<std::size_t>(i + n * j)] * z[sat<std::size_t>(i)];
      t[sat<std::size_t>(j)] = s;
    }
    for (int i = 0; i < k; ++i) {
      double s = 0;
      for (int j = i; j < k; ++j) s += ri[sat<std::size_t>(i + k * j)] * t[sat<std::size_t>(j)];
      b[sat<std::size_t>(i)] = s;
    }
    return b;
  }
  // (R'R)^-1 = ri ri'
  Mat cov() const {
    Mat v(sat<std::size_t>(k * k), 0.0);
    for (int i = 0; i < k; ++i) {
      for (int j = 0; j < k; ++j) {
        double s = 0;
        for (int l = std::max(i, j); l < k; ++l) s += ri[sat<std::size_t>(i + k * l)] * ri[sat<std::size_t>(j + k * l)];
        v[sat<std::size_t>(i + k * j)] = s;
      }
    }
    return v;
  }
};

inline Qr qr(const Mat& a0, int n, int k, const std::vector<double>& sw = {}) {
  Qr f;
  f.n = n;
  f.k = k;
  Mat a = a0;
  if (!sw.empty()) {
    for (int j = 0; j < k; ++j) {
      for (int i = 0; i < n; ++i) a[sat<std::size_t>(i + n * j)] *= sw[sat<std::size_t>(i)];
    }
  }
  std::vector<double> nrm0(sat<std::size_t>(k));
  for (int j = 0; j < k; ++j) {
    double s = 0;
    for (int i = 0; i < n; ++i) s += a[sat<std::size_t>(i + n * j)] * a[sat<std::size_t>(i + n * j)];
    nrm0[sat<std::size_t>(j)] = std::sqrt(s);
  }
  Mat v(sat<std::size_t>(n * k), 0.0);  // the Householder vectors
  std::vector<double> beta(sat<std::size_t>(k), 0.0);
  Mat r(sat<std::size_t>(k * k), 0.0);
  for (int j = 0; j < k && j < n; ++j) {
    double s = 0;
    for (int i = j; i < n; ++i) s += a[sat<std::size_t>(i + n * j)] * a[sat<std::size_t>(i + n * j)];
    const double nr = std::sqrt(s);
    if (f.bad < 0 && !(nr > 1e-7 * nrm0[sat<std::size_t>(j)])) f.bad = j;
    const double x0 = a[sat<std::size_t>(j + n * j)];
    const double al = x0 >= 0 ? -nr : nr;
    double vn = 0;
    for (int i = j; i < n; ++i) {
      const double e = i == j ? x0 - al : a[sat<std::size_t>(i + n * j)];
      v[sat<std::size_t>(i + n * j)] = e;
      vn += e * e;
    }
    beta[sat<std::size_t>(j)] = vn > 0 ? 2 / vn : 0;
    for (int l = j; l < k; ++l) {
      double d = 0;
      for (int i = j; i < n; ++i) d += v[sat<std::size_t>(i + n * j)] * a[sat<std::size_t>(i + n * l)];
      d *= beta[sat<std::size_t>(j)];
      for (int i = j; i < n; ++i) a[sat<std::size_t>(i + n * l)] -= d * v[sat<std::size_t>(i + n * j)];
    }
    for (int l = j; l < k; ++l) r[sat<std::size_t>(j + k * l)] = a[sat<std::size_t>(j + n * l)];
  }
  if (k > n && f.bad < 0) f.bad = n;
  // thin Q: the reflections applied to the first k columns of I
  f.q.assign(sat<std::size_t>(n * k), 0.0);
  for (int j = 0; j < k && j < n; ++j) f.q[sat<std::size_t>(j + n * j)] = 1;
  for (int j = std::min(k, n) - 1; j >= 0; --j) {
    for (int l = 0; l < k; ++l) {
      double d = 0;
      for (int i = j; i < n; ++i) d += v[sat<std::size_t>(i + n * j)] * f.q[sat<std::size_t>(i + n * l)];
      d *= beta[sat<std::size_t>(j)];
      for (int i = j; i < n; ++i) f.q[sat<std::size_t>(i + n * l)] -= d * v[sat<std::size_t>(i + n * j)];
    }
  }
  f.ri.assign(sat<std::size_t>(k * k), 0.0);
  for (int c0 = 0; c0 < k; ++c0) {
    for (int i = c0; i >= 0; --i) {
      double s = i == c0 ? 1.0 : 0.0;
      for (int l = i + 1; l <= c0; ++l) s -= r[sat<std::size_t>(i + k * l)] * f.ri[sat<std::size_t>(l + k * c0)];
      f.ri[sat<std::size_t>(i + k * c0)] = s / r[sat<std::size_t>(i + k * i)];
    }
  }
  return f;
}

inline double at2(const Mat& m, int nr, int i, int j) {
  return m[sat<std::size_t>(i + nr * j)];
}

// ---------------------------------------------------------------- locqt

// .lqper(): one positive number per label, matched by name when named.
inline bool lqper(Ctx& c, const Val& o, const std::vector<std::string>& lev, const char* what, const char* of,
                  std::vector<double>& out) {
  Nv v;
  CK(cknum(c, o, what, v, false, -HUGE_VAL, HUGE_VAL, true));
  out.clear();
  if (o.t == Val::OBJ) {
    for (const std::string& l : lev) {
      const auto it = std::find(o.k.begin(), o.k.end(), l);
      if (it == o.k.end()) return ckstop(c, "`%s` has no value for %s", what, l.c_str());
      out.push_back(v.v[sat<std::size_t>(it - o.k.begin())]);
    }
    return true;
  }
  if (v.n() != lev.size()) return ckstop(c, "`%s` must have one value per %s, %d", what, of, sat<int>(lev.size()));
  out = v.v;
  return true;
}

inline std::vector<std::string> seqlab(int n) {
  std::vector<std::string> s;
  for (int i = 1; i <= n; ++i) s.push_back(std::to_string(i));
  return s;
}

// The table of areas by types counted from events (.lqcnt()).
inline bool lqcnt(Ctx& c, Mat& n, std::vector<std::string>& rn, std::vector<std::string>& cn, double& miss) {
  const Val &ar = c["area"], &ty = c["type"];
  const std::size_t k = alen(ar);
  if (alen(ty) != k) return ckstop(c, "`type` must have one label per value of `area`, %d", sat<int>(k));
  std::vector<double> w(k, 1.0);
  if (c.has("w")) {
    Nv v;
    CK(cknum(c, c["w"], "w", v, false, 0));
    if (v.n() != k) return ckstop(c, "`w` must have one count per value of `area`, %d", sat<int>(k));
    w = v.v;
  }
  std::vector<std::string> sa, st;
  std::vector<char> na, nt;
  const bool oka = labna(ar, sa, na), okt = labna(ty, st, nt);
  std::vector<std::string> ga, gt;
  std::vector<double> gw;
  miss = 0;
  for (std::size_t i = 0; i < k; ++i) {
    if ((oka && na[i]) || (okt && nt[i])) {
      miss += w[i];
      continue;
    }
    if (oka) ga.push_back(sa[i]);
    if (okt) gt.push_back(st[i]);
    gw.push_back(w[i]);
  }
  if (gw.empty()) return ckstop(c, "there are no events");
  if (!oka) return labmsg(c, "area");
  if (!okt) return labmsg(c, "type");
  Lb la, lt;
  lbl(ga, la);
  lbl(gt, lt);
  rn = la.lev;
  cn = lt.lev;
  const int nr = sat<int>(rn.size());
  n.assign(rn.size() * cn.size(), 0.0);
  for (std::size_t i = 0; i < gw.size(); ++i) n[sat<std::size_t>(la.code[i] + nr * lt.code[i])] += gw[i];
  return true;
}

bool locqt(Ctx& c, Val& out) {
  int ci = 0;
  CK(ckarg(c, "ci", {"delta", "exact"}, ci));
  double lv = 0.95;
  CK(lvl(c, lv));
  if (c.has("ref") && c.has("pop")) return ckstop(c, "give `ref` or `pop`, not both");
  Mat n;
  std::vector<std::string> rn, cn;
  double miss = 0;
  if (!c.has("type")) {
    if (c.has("w")) return ckstop(c, "`w` goes with `type`: a table holds its own counts");
    const Val& a = c["area"];
    if (!(a.t == Val::ARR && !a.a.empty() && a.a[0].t == Val::ARR)) {
      return ckstop(c, "`area` must be a table of areas by types (a numeric matrix), or labels with `type`");
    }
    Nv v;
    CK(cknum(c, a, "area", v, false, 0));
    n = v.v;
    rn = seqlab(v.nr);
    cn = seqlab(v.nc);
  } else {
    CK(lqcnt(c, n, rn, cn, miss));
  }
  const int nr = sat<int>(rn.size()), nc = sat<int>(cn.size());
  const std::size_t nn = n.size();
  if (!(sumv(n) > 0)) return ckstop(c, "there are no events");
  std::vector<double> ri(sat<std::size_t>(nr), 0.0), cj(sat<std::size_t>(nc), 0.0);
  double tot = 0;
  for (int j = 0; j < nc; ++j) {
    for (int i = 0; i < nr; ++i) {
      const double x = at2(n, nr, i, j);
      ri[sat<std::size_t>(i)] += x;
      cj[sat<std::size_t>(j)] += x;
    }
  }
  tot = sumv(n);
  Mat e(nn), v(nn), bt(nn), q(nn);
  std::string base = "table";
  if (c.has("pop")) {
    std::vector<double> p;
    CK(lqper(c, c["pop"], rn, "pop", "area", p));
    const double sp = sumv(p);
    base = "pop";
    for (int j = 0; j < nc; ++j) {
      for (int i = 0; i < nr; ++i) {
        const std::size_t u = sat<std::size_t>(i + nr * j);
        q[u] = p[sat<std::size_t>(i)] / sp;
        e[u] = cj[sat<std::size_t>(j)] * q[u];
        v[u] = 1 / n[u] - 1 / cj[sat<std::size_t>(j)];
        bt[u] = cj[sat<std::size_t>(j)];
      }
    }
  } else if (c.has("ref")) {
    std::vector<double> r;
    CK(lqper(c, c["ref"], cn, "ref", "type", r));
    const double sr = sumv(r);
    bool known = sr <= 1 + 1e-8;
    for (double x : r) known = known && x <= 1;
    base = "ref";
    for (int j = 0; j < nc; ++j) {
      const double vr = known ? 0 : 1 / r[sat<std::size_t>(j)] - 1 / sr;
      for (int i = 0; i < nr; ++i) {
        const std::size_t u = sat<std::size_t>(i + nr * j);
        q[u] = r[sat<std::size_t>(j)] / sr;
        e[u] = ri[sat<std::size_t>(i)] * q[u];
        v[u] = 1 / n[u] - 1 / ri[sat<std::size_t>(i)] + vr;
        bt[u] = ri[sat<std::size_t>(i)];
      }
    }
  } else {
    for (int j = 0; j < nc; ++j) {
      for (int i = 0; i < nr; ++i) {
        const std::size_t u = sat<std::size_t>(i + nr * j);
        const double rr = ri[sat<std::size_t>(i)], cc = cj[sat<std::size_t>(j)];
        q[u] = cc / tot;
        e[u] = rr * q[u];
        v[u] = 1 / n[u] - 1 / rr - 1 / cc - 1 / tot + 2 * n[u] / (rr * cc);
        bt[u] = rr;
      }
    }
  }
  const double a = 1 - lv, z = qnorm(1 - a / 2);
  Mat lq(nn), s(nn), lo(nn), hi(nn);
  for (std::size_t u = 0; u < nn; ++u) {
    lq[u] = n[u] / e[u];
    if (!std::isfinite(lq[u])) lq[u] = NA;
    s[u] = std::sqrt(std::max(v[u], 0.0));
    if (std::isnan(v[u])) s[u] = NA;
    if (std::isnan(lq[u]) || n[u] == 0) s[u] = NA;
    if (std::isnan(lq[u])) {
      lo[u] = hi[u] = NA;
    } else if (ci == 0) {
      if (n[u] == 0) {
        lo[u] = 0;
        hi[u] = -std::log(a / 2) / e[u];
      } else {
        lo[u] = lq[u] * std::exp(-z * s[u]);
        hi[u] = lq[u] * std::exp(z * s[u]);
      }
    } else {
      const double m = bt[u], x = n[u];
      lo[u] = (x > 0 ? clab_qbeta(a / 2, x, m - x + 1, 1) : 0) / q[u];
      hi[u] = (x < m ? clab_qbeta(1 - a / 2, x + 1, m - x, 1) : 1) / q[u];
    }
  }
  std::vector<std::string> ta, tt;
  std::vector<double> tn, te, tl, ts, tlo, thi;
  std::vector<int> sm;
  for (int i = 0; i < nr; ++i) {
    for (int j = 0; j < nc; ++j) {
      const std::size_t u = sat<std::size_t>(i + nr * j);
      ta.push_back(rn[sat<std::size_t>(i)]);
      tt.push_back(cn[sat<std::size_t>(j)]);
      tn.push_back(n[u]);
      te.push_back(e[u]);
      tl.push_back(lq[u]);
      ts.push_back(s[u]);
      tlo.push_back(lo[u]);
      thi.push_back(hi[u]);
      sm.push_back(e[u] < 5);
    }
  }
  Frame t;
  t.str("area", ta);
  t.str("type", tt);
  t.num("n", tn);
  t.num("expd", te);
  t.num("lq", tl);
  t.num("se", ts);
  t.num("lo", tlo);
  t.num("hi", thi);
  t.lgl("small", sm.data(), sm.size());
  out = vobj();
  put(out, "tab", t.o);
  put(out, "lq", vmat(lq, nr, nc));
  put(out, "n", vmat(n, nr, nc));
  put(out, "miss", vnum(miss));
  put(out, "base", vstr(base));
  put(out, "ci", vstr(ci == 0 ? "delta" : "exact"));
  put(out, "level", vnum(lv));
  return true;
}

// --------------------------------------------------------------- snapln

// A coordinate column of an object by name, as numbers with null missing.
inline bool coln(const Val& o, const char* nm, std::vector<double>& v, bool& found) {
  found = false;
  if (o.t != Val::OBJ) return true;
  for (std::size_t i = 0; i < o.k.size(); ++i) {
    if (o.k[i] == nm) {
      found = true;
      Dv d;
      if (readd(o.a[i], d) != NUM) return false;
      v = d.v;
      return true;
    }
  }
  return true;
}

// .snxyc(): the two coordinate columns of an object: x and y, or lon and
// lat (with lonlat only).
inline bool snxyc(Ctx& c, const Val& o, bool ll, const char* what, std::vector<double>& x, std::vector<double>& y) {
  bool f1 = false, f2 = false;
  coln(o, "x", x, f1);
  coln(o, "y", y, f2);
  if (f1 && f2) return true;
  coln(o, "lon", x, f1);
  coln(o, "lat", y, f2);
  if (f1 && f2) {
    if (!ll) return ckstop(c, "columns lon and lat hold degrees: set `lonlat = TRUE`");
    return true;
  }
  return ckstop(c, "`%s` must have columns named x and y, or lon and lat, or be a matrix of two unnamed columns", what);
}

// .snxy(): the points, missing values kept (NaN).
inline bool snxy(Ctx& c, bool ll, std::vector<double>& x, std::vector<double>& y) {
  const Val& ox = c["x"];
  if (!c.has("y")) {
    const bool mat = ox.t == Val::ARR && !ox.a.empty() && ox.a[0].t == Val::ARR;
    if (ox.t == Val::OBJ) {
      CK(snxyc(c, ox, ll, "x", x, y));
    } else if (mat) {
      x.clear();
      y.clear();
      for (const Val& r : ox.a) {
        Dv d;
        if (r.t != Val::ARR || readd(r, d) != NUM || d.n() != 2) {
          return ckstop(c,
                        "`x` must have columns named x and y, or lon and lat, or be a matrix of two unnamed columns");
        }
        x.push_back(d[0]);
        y.push_back(d[1]);
      }
    } else {
      return ckstop(c, "`y` is missing: give `x` and `y`, or a matrix or data frame of coordinates as `x`");
    }
  } else {
    Dv a, b;
    if (readd(ox, a) != NUM || readd(c["y"], b) != NUM || a.n() != b.n() || ox.t == Val::NUL) {
      return ckstop(c, "`x` and `y` must be numbers, one pair per point");
    }
    x = a.v;
    y = b.v;
  }
  for (std::size_t i = 0; i < x.size(); ++i) {
    if (std::isinf(x[i]) || std::isinf(y[i])) return ckstop(c, "`x` and `y` must be finite or missing");
  }
  return true;
}

struct Seg {
  std::vector<std::string> id;
  std::vector<double> vx, vy;
  std::vector<int> vl;
};

inline bool segmsg(Ctx& c) {
  return ckstop(c, "`seg` must be a data frame of x, y and id, or a list of two-column matrices");
}

// .snseg(): the lines, vertices sorted by line.
inline bool snseg(Ctx& c, const Val& o, bool ll, Seg& s) {
  bool df = false;
  if (o.t == Val::OBJ) {
    for (const std::string& k : o.k) df = df || k == "id";
    if (df) {
      for (const Val& e : o.a) df = df && e.t == Val::ARR;
    }
  }
  if (df) {
    std::vector<double> x, y;
    CK(snxyc(c, o, ll, "seg", x, y));
    Lb L;
    for (std::size_t i = 0; i < o.k.size(); ++i) {
      if (o.k[i] == "id") CK(eblab(c, o.a[i], "seg$id", L));
    }
    if (L.code.size() != x.size() || y.size() != x.size()) return segmsg(c);
    std::vector<std::size_t> ord(x.size());
    for (std::size_t i = 0; i < ord.size(); ++i) ord[i] = i;
    std::stable_sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return L.code[a] < L.code[b]; });
    s.id = L.lev;
    for (std::size_t i : ord) {
      s.vl.push_back(L.code[i]);
      s.vx.push_back(x[i]);
      s.vy.push_back(y[i]);
    }
  } else {
    if (!(o.t == Val::OBJ || o.t == Val::ARR) || o.a.empty()) return segmsg(c);
    for (std::size_t k = 0; k < o.a.size(); ++k) {
      const Val& m = o.a[k];
      if (m.t != Val::ARR || m.a.empty()) return segmsg(c);
      for (const Val& r : m.a) {
        Dv d;
        if (r.t != Val::ARR || readd(r, d) != NUM || d.n() != 2) return segmsg(c);
        s.vx.push_back(d[0]);
        s.vy.push_back(d[1]);
        s.vl.push_back(sat<int>(k));
      }
    }
    s.id = o.t == Val::OBJ ? o.k : seqlab(sat<int>(o.a.size()));
    std::vector<std::string> u = s.id;
    std::sort(u.begin(), u.end());
    bool bad = std::adjacent_find(u.begin(), u.end()) != u.end();
    for (const std::string& t : u) bad = bad || t.empty();
    if (bad) return ckstop(c, "the names of `seg` must be the lines' labels, each once");
  }
  for (std::size_t i = 0; i < s.vx.size(); ++i) {
    if (!std::isfinite(s.vx[i]) || !std::isfinite(s.vy[i])) {
      return ckstop(c, "the coordinates of `seg` must be finite numbers");
    }
  }
  std::vector<int> cnt(s.id.size(), 0);
  for (int l : s.vl) ++cnt[sat<std::size_t>(l)];
  for (std::size_t k = 0; k < cnt.size(); ++k) {
    if (cnt[k] < 2) return ckstop(c, "each line of `seg` needs two or more vertices (line %s)", s.id[k].c_str());
  }
  return true;
}

struct Pcs {
  std::vector<double> ax, ay, bx, by, pl, cum, len;
  std::vector<int> ln;
};

// .snd2(): the squared distance, the place u and the foot on a piece.
inline double snd2(double px, double py, const Pcs& g, std::size_t k, double& u, double& qx, double& qy) {
  const double dx = g.bx[k] - g.ax[k], dy = g.by[k] - g.ay[k];
  const double l2 = dx * dx + dy * dy;
  u = l2 == 0 ? 0 : ((px - g.ax[k]) * dx + (py - g.ay[k]) * dy) / l2;
  u = std::min(1.0, std::max(0.0, u));
  qx = u <= 0 ? g.ax[k] : u >= 1 ? g.bx[k] : g.ax[k] + u * dx;
  qy = u <= 0 ? g.ay[k] : u >= 1 ? g.by[k] : g.ay[k] + u * dy;
  return (px - qx) * (px - qx) + (py - qy) * (py - qy);
}

// The grid of .sngrid(): cells of side h from (x0, y0), the pieces whose
// bounding box meets each cell.
struct Grid {
  double x0 = 0, y0 = 0, h = 1;
  long long nx = 1, ny = 1;
  std::unordered_map<long long, std::vector<int>> cell;
};

inline Grid sngrid(const Pcs& g) {
  Grid G;
  const std::size_t np = g.ax.size();
  double x1 = -HUGE_VAL, y1 = -HUGE_VAL;
  G.x0 = G.y0 = HUGE_VAL;
  for (std::size_t k = 0; k < np; ++k) {
    G.x0 = std::min({G.x0, g.ax[k], g.bx[k]});
    G.y0 = std::min({G.y0, g.ay[k], g.by[k]});
    x1 = std::max({x1, g.ax[k], g.bx[k]});
    y1 = std::max({y1, g.ay[k], g.by[k]});
  }
  const double w = std::max(x1 - G.x0, y1 - G.y0);
  G.h = w > 0 ? w / std::ceil(std::sqrt(static_cast<double>(np))) : 1;
  std::vector<long long> i0(np), i1(np), j0(np), j1(np);
  for (;;) {
    double tot = 0;
    for (std::size_t k = 0; k < np; ++k) {
      i0[k] = static_cast<long long>(std::floor((std::min(g.ax[k], g.bx[k]) - G.x0) / G.h));
      i1[k] = static_cast<long long>(std::floor((std::max(g.ax[k], g.bx[k]) - G.x0) / G.h));
      j0[k] = static_cast<long long>(std::floor((std::min(g.ay[k], g.by[k]) - G.y0) / G.h));
      j1[k] = static_cast<long long>(std::floor((std::max(g.ay[k], g.by[k]) - G.y0) / G.h));
      tot += static_cast<double>((i1[k] - i0[k] + 1) * (j1[k] - j0[k] + 1));
    }
    // long pieces fill many cells: coarser cells until the index is small
    if (tot <= 16.0 * static_cast<double>(np) + 64) break;
    G.h *= 2;
  }
  G.nx = 1;
  G.ny = 1;
  for (std::size_t k = 0; k < np; ++k) {
    G.nx = std::max(G.nx, i1[k] + 1);
    G.ny = std::max(G.ny, j1[k] + 1);
  }
  for (std::size_t k = 0; k < np; ++k) {
    for (long long j = j0[k]; j <= j1[k]; ++j) {
      for (long long i = i0[k]; i <= i1[k]; ++i) G.cell[i + G.nx * j].push_back(sat<int>(k));
    }
  }
  return G;
}

// The nearest piece of a point: the first by line, then piece, of those
// within the tolerance of the least distance, and the number of lines so
// tied. The squares of cells grow until nothing unseen can be nearer.
inline int snnear(double px, double py, const Pcs& g, const Grid& G, int& ties) {
  const long long ci = static_cast<long long>(std::floor((px - G.x0) / G.h));
  const long long cj = static_cast<long long>(std::floor((py - G.y0) / G.h));
  const long long rmax = std::max({ci, G.nx - 1 - ci, cj, G.ny - 1 - cj, -ci, -cj}) + 1;
  std::vector<std::pair<int, double>> cand;
  double best = HUGE_VAL, u = 0, qx = 0, qy = 0;
  auto look = [&](long long i, long long j) {
    if (i < 0 || j < 0 || i >= G.nx || j >= G.ny) return;
    const auto it = G.cell.find(i + G.nx * j);
    if (it == G.cell.end()) return;
    for (int k : it->second) {
      const double d2 = snd2(px, py, g, sat<std::size_t>(k), u, qx, qy);
      cand.emplace_back(k, d2);
      best = std::min(best, d2);
    }
  };
  // rings before the grid is reached hold nothing; past 32 rings into it,
  // every piece is compared
  const long long r0 = std::max({0LL, -ci, ci - (G.nx - 1), -cj, cj - (G.ny - 1)});
  bool all = true;
  for (long long r = r0; r <= std::min(rmax, r0 + 32); ++r) {
    if (r == 0) {
      look(ci, cj);
    } else {
      for (long long d = -r; d <= r; ++d) {
        look(ci + d, cj - r);
        look(ci + d, cj + r);
      }
      for (long long d = -r + 1; d <= r - 1; ++d) {
        look(ci - r, cj + d);
        look(ci + r, cj + d);
      }
    }
    const double lim = static_cast<double>(r) * G.h;
    if (best < lim * lim * (1 - 1e-8) || r == rmax) {
      all = false;
      break;
    }
  }
  if (all) {
    cand.clear();
    for (std::size_t k = 0; k < g.ax.size(); ++k) {
      const double d2 = snd2(px, py, g, k, u, qx, qy);
      cand.emplace_back(sat<int>(k), d2);
      best = std::min(best, d2);
    }
  }
  int pc = -1;
  std::vector<int> lines;
  for (const auto& e : cand) {
    if (!(e.second <= best * (1 + 2e-9))) continue;
    const int k = e.first;
    lines.push_back(g.ln[sat<std::size_t>(k)]);
    if (pc < 0 || g.ln[sat<std::size_t>(k)] < g.ln[sat<std::size_t>(pc)] ||
        (g.ln[sat<std::size_t>(k)] == g.ln[sat<std::size_t>(pc)] && k < pc)) {
      pc = k;
    }
  }
  std::sort(lines.begin(), lines.end());
  ties = sat<int>(std::unique(lines.begin(), lines.end()) - lines.begin());
  return pc;
}

bool snapln(Ctx& c, Val& out) {
  bool ll = false;
  CK(flagj(c, "lonlat", false, ll));
  double maxd = HUGE_VAL;
  if (c.has("maxd")) {
    Dv d;
    const Val& o = c["maxd"];
    if (readd(o, d) != NUM || d.n() != 1 || std::isnan(d[0]) || d[0] < 0) {
      return ckstop(c, "`maxd` must be one number from 0");
    }
    maxd = d[0];
  }
  std::vector<double> px, py;
  CK(snxy(c, ll, px, py));
  if (!c.has("seg")) return ckstop(c, "`seg` is missing: give the lines");
  Seg s;
  CK(snseg(c, c["seg"], ll, s));
  const std::size_t n = px.size();
  std::vector<char> ok(n);
  for (std::size_t i = 0; i < n; ++i) ok[i] = !(std::isnan(px[i]) || std::isnan(py[i]));
  if (ll) {
    double ss = 0, sc = 0, sl = 0;
    for (std::size_t i = 0; i < s.vx.size(); ++i) {
      ss += std::sin(s.vx[i] * deg);
      sc += std::cos(s.vx[i] * deg);
      sl += s.vy[i];
    }
    const double lon0 = std::atan2(ss, sc) / deg, lat0 = sl / static_cast<double>(s.vx.size());
    std::vector<double> x(s.vx.size()), y(s.vx.size());
    if (clab_eqproj(s.vx.data(), s.vy.data(), sat<int>(s.vx.size()), lon0, lat0, earth, x.data(), y.data()) !=
        CLAB_OK) {
      return ckstop(c, "a point lies at the antipode of the centre");
    }
    s.vx = x;
    s.vy = y;
    for (std::size_t i = 0; i < n; ++i) {
      if (!ok[i]) continue;
      double a = 0, b = 0;
      if (clab_eqproj(&px[i], &py[i], 1, lon0, lat0, earth, &a, &b) != CLAB_OK) {
        return ckstop(c, "a point lies at the antipode of the centre");
      }
      px[i] = a;
      py[i] = b;
    }
  }
  // the pieces
  Pcs g;
  const std::size_t nl = s.id.size();
  g.len.assign(nl, 0.0);
  for (std::size_t i = 0; i + 1 < s.vx.size(); ++i) {
    if (s.vl[i] != s.vl[i + 1]) continue;
    g.ax.push_back(s.vx[i]);
    g.ay.push_back(s.vy[i]);
    g.bx.push_back(s.vx[i + 1]);
    g.by.push_back(s.vy[i + 1]);
    g.ln.push_back(s.vl[i]);
    const double dx = s.vx[i + 1] - s.vx[i], dy = s.vy[i + 1] - s.vy[i];
    g.pl.push_back(std::sqrt(dx * dx + dy * dy));
  }
  std::vector<double> run(nl, 0.0);
  for (std::size_t k = 0; k < g.pl.size(); ++k) {
    const std::size_t l = sat<std::size_t>(g.ln[k]);
    run[l] += g.pl[k];
    g.cum.push_back(run[l] - g.pl[k]);
    g.len[l] += g.pl[k];
  }
  const Grid G = sngrid(g);
  std::vector<std::string> sg(n);
  std::vector<double> dist(n, NA), pos(n, NA), fx(n, NA), fy(n, NA), tie(n, NA);
  std::vector<char> segna(n, 1);
  std::vector<double> cnt(nl, 0.0);
  int nties = 0, nout = 0, nmiss = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (!ok[i]) {
      ++nmiss;
      continue;
    }
    int tt = 0;
    const int pc = snnear(px[i], py[i], g, G, tt);
    double u = 0, qx = 0, qy = 0;
    const double d = std::sqrt(snd2(px[i], py[i], g, sat<std::size_t>(pc), u, qx, qy));
    dist[i] = d;
    if (d > maxd) {
      ++nout;
      continue;
    }
    const std::size_t l = sat<std::size_t>(g.ln[sat<std::size_t>(pc)]);
    sg[i] = s.id[l];
    segna[i] = 0;
    pos[i] = g.len[l] == 0 ? 0 : (g.cum[sat<std::size_t>(pc)] + u * g.pl[sat<std::size_t>(pc)]) / g.len[l];
    fx[i] = qx;
    fy[i] = qy;
    tie[i] = tt;
    if (tt > 1) ++nties;
    cnt[l] += 1;
  }
  Val sv = varr();
  for (std::size_t i = 0; i < n; ++i) sv.a.push_back(segna[i] ? Val() : vstr(sg[i]));
  Frame p;
  p.add("seg", sv);
  p.num("dist", dist);
  p.num("pos", pos);
  p.num("ties", tie);
  p.num("fx", fx);
  p.num("fy", fy);
  std::vector<double> rate(nl);
  for (std::size_t l = 0; l < nl; ++l) rate[l] = g.len[l] > 0 ? cnt[l] / g.len[l] : NA;
  Frame q;
  q.str("id", s.id);
  q.num("len", g.len);
  q.num("n", cnt);
  q.num("rate", rate);
  // .snconc()
  std::vector<double> srt = cnt;
  std::sort(srt.begin(), srt.end(), std::greater<double>());
  const double tot = sumv(cnt);
  auto sh = [&](double f) {
    if (!(tot > 0)) return NA;
    double cs = 0;
    for (std::size_t k = 0; k < srt.size(); ++k) {
      cs += srt[k];
      if (cs >= f * tot) return static_cast<double>(k + 1) / static_cast<double>(nl);
    }
    return NA;
  };
  double zero = 0;
  for (double x : cnt) zero += x == 0;
  const double cv[5] = {static_cast<double>(nl), tot, sh(0.5), sh(0.25), zero / static_cast<double>(nl)};
  const char* cnm[5] = {"segs", "n", "half", "quarter", "zero"};
  out = vobj();
  put(out, "pts", p.o);
  put(out, "cnt", q.o);
  put(out, "conc", nvec(5, cnm, cv));
  put(out, "ties", vnum(nties));
  put(out, "out", vnum(nout));
  put(out, "miss", vnum(nmiss));
  return true;
}

// --------------------------------------------------------------- sndcmp

// .sdest(): loess at xs over the window nl..nr (positions from 1) of y,
// span len, degree deg, robustness weights rw (empty: none); NaN where
// every weight is 0.
inline double sdest(const std::vector<double>& y, double len, int dg, double xs, long nl, long nr,
                    const std::vector<double>& rw) {
  const double n = static_cast<double>(y.size());
  double h = std::max(xs - static_cast<double>(nl), static_cast<double>(nr) - xs);
  if (len > n) h += std::floor((len - n) / 2);
  const std::size_t m = sat<std::size_t>(nr - nl + 1);
  std::vector<double> w(m);
  double a = 0;
  for (std::size_t k = 0; k < m; ++k) {
    const double j = static_cast<double>(nl) + static_cast<double>(k);
    const double r = std::fabs(j - xs);
    double v = 0;
    if (r <= h * 0.999) {
      if (r <= h * 0.001) {
        v = 1;
      } else {
        double u = r / h;
        u = u * u * u;
        v = 1 - u;
        v = v * v * v;
      }
    }
    if (!rw.empty()) v = rw[sat<std::size_t>(nl - 1) + k] * v;
    w[k] = v;
    a += v;
  }
  if (!(a > 0)) return NaN;
  for (double& v : w) v /= a;
  if (dg > 0) {
    double mm = 0;
    for (std::size_t k = 0; k < m; ++k) mm += w[k] * (static_cast<double>(nl) + static_cast<double>(k));
    const double b = xs - mm;
    double cc = 0;
    for (std::size_t k = 0; k < m; ++k) {
      const double d = static_cast<double>(nl) + static_cast<double>(k) - mm;
      cc += w[k] * (d * d);
    }
    if (h > 0 && std::sqrt(cc) > (n - 1) * 0.001) {
      for (std::size_t k = 0; k < m; ++k) {
        w[k] = w[k] * ((b / cc) * (static_cast<double>(nl) + static_cast<double>(k) - mm) + 1);
      }
    }
  }
  double ys = 0;
  for (std::size_t k = 0; k < m; ++k) ys += w[k] * y[sat<std::size_t>(nl - 1) + k];
  return ys;
}

// .sdess(): loess at every jump-th point, straight lines between.
inline std::vector<double> sdess(const std::vector<double>& y, double len, int dg, double jump,
                                 const std::vector<double>& rw) {
  const long n = sat<long>(y.size());
  if (n < 2) return y;
  const long nj = sat<long>(std::min(jump, static_cast<double>(n - 1)));
  std::vector<long> at, nl, nr;
  for (long i = 1; i <= n; i += nj) at.push_back(i);
  const long L = sat<long>(len);
  for (long a : at) {
    long l = 1, r = n;
    if (len < static_cast<double>(n)) {
      l = std::min(std::max(a - (L + 1) / 2 + 1, 1L), n - L + 1);
      r = l + L - 1;
    }
    nl.push_back(l);
    nr.push_back(r);
  }
  std::vector<double> ys(sat<std::size_t>(n), 0.0);
  for (std::size_t k = 0; k < at.size(); ++k) {
    const double e = sdest(y, len, dg, static_cast<double>(at[k]), nl[k], nr[k], rw);
    ys[sat<std::size_t>(at[k] - 1)] = std::isnan(e) ? y[sat<std::size_t>(at[k] - 1)] : e;
  }
  if (nj == 1) return ys;
  const long k = at.back();
  for (std::size_t q = 0; q + 1 < at.size(); ++q) {
    const long a = at[q];
    const double d = (ys[sat<std::size_t>(a + nj - 1)] - ys[sat<std::size_t>(a - 1)]) / static_cast<double>(nj);
    for (long t = 1; t < nj; ++t) {
      ys[sat<std::size_t>(a + t - 1)] = ys[sat<std::size_t>(a - 1)] + d * static_cast<double>(t);
    }
  }
  if (k != n) {
    const double e = sdest(y, len, dg, static_cast<double>(n), nl.back(), nr.back(), rw);
    ys[sat<std::size_t>(n - 1)] = std::isnan(e) ? y[sat<std::size_t>(n - 1)] : e;
    if (k != n - 1) {
      for (long t = 1; t <= n - k - 1; ++t) {
        ys[sat<std::size_t>(k + t - 1)] =
            ys[sat<std::size_t>(k - 1)] + (ys[sat<std::size_t>(n - 1)] - ys[sat<std::size_t>(k - 1)]) /
                                              static_cast<double>(n - k) * static_cast<double>(t);
      }
    }
  }
  return ys;
}

// .sdss(): the cycle-subseries smoothed, extended one period each end.
inline std::vector<double> sdss(const std::vector<double>& y, long np, double ns, int dg, double jump,
                                const std::vector<double>& rw) {
  const long n = sat<long>(y.size());
  std::vector<double> out(sat<std::size_t>(n + 2 * np), 0.0);
  for (long j = 1; j <= np; ++j) {
    std::vector<double> yi, wi;
    for (long i = j; i <= n; i += np) {
      yi.push_back(y[sat<std::size_t>(i - 1)]);
      if (!rw.empty()) wi.push_back(rw[sat<std::size_t>(i - 1)]);
    }
    const long k = sat<long>(yi.size());
    const std::vector<double> mid = sdess(yi, ns, dg, jump, wi);
    const long L = sat<long>(ns);
    double lo = sdest(yi, ns, dg, 0, 1, std::min(L, k), wi);
    double hi = sdest(yi, ns, dg, static_cast<double>(k + 1), std::max(1L, k - L + 1), k, wi);
    if (std::isnan(lo)) lo = mid[0];
    if (std::isnan(hi)) hi = mid[sat<std::size_t>(k - 1)];
    out[sat<std::size_t>(j - 1)] = lo;
    for (long t = 0; t < k; ++t) out[sat<std::size_t>(j - 1 + np * (t + 1))] = mid[sat<std::size_t>(t)];
    out[sat<std::size_t>(j - 1 + np * (k + 1))] = hi;
  }
  return out;
}

// .sdma(): the moving average of length len by a running sum.
inline std::vector<double> sdma(const std::vector<double>& x, long len) {
  const long m = sat<long>(x.size()) - len + 1;
  std::vector<double> out(sat<std::size_t>(std::max(m, 0L)), 0.0);
  if (m < 1) return out;
  double v = 0;
  for (long i = 0; i < len; ++i) v += x[sat<std::size_t>(i)];
  out[0] = v / static_cast<double>(len);
  for (long j = 1; j < m; ++j) {
    v = v + (x[sat<std::size_t>(len + j - 1)] - x[sat<std::size_t>(j - 1)]);
    out[sat<std::size_t>(j)] = v / static_cast<double>(len);
  }
  return out;
}

// .sdpsort(): the authors' partial sort, step for step (positions from 1).
inline void sdpsort(std::vector<double>& a0, const long* ind, int ni) {
  const long n = sat<long>(a0.size());
  if (n < 2) return;
  std::vector<double> a(sat<std::size_t>(n + 1));
  for (long i = 0; i < n; ++i) a[sat<std::size_t>(i + 1)] = a0[sat<std::size_t>(i)];
  auto A = [&](long i) -> double& {
    return a[sat<std::size_t>(i)];
  };
  long il[33] = {0}, iu[33] = {0}, indl[33] = {0}, indu[33] = {0};
  long jl = 1, ju = ni, i = 1, j = n, m = 1, k = 0, l = 0, ij = 0;
  double t = 0, tt = 0;
  indl[1] = 1;
  indu[1] = ju;
  int st = i < j ? 2 : 1;
  for (;;) {
    if (st == 1) {
      m = m - 1;
      if (m < 1) break;
      i = il[m];
      j = iu[m];
      jl = indl[m];
      ju = indu[m];
      if (jl <= ju) st = j - i > 10 ? 2 : 3;
    } else if (st == 2) {
      k = i;
      l = j;
      ij = (i + j) / 2;
      t = A(ij);
      if (A(i) > t) {
        A(ij) = A(i);
        A(i) = t;
        t = A(ij);
      }
      if (A(j) < t) {
        A(ij) = A(j);
        A(j) = t;
        t = A(ij);
        if (A(i) > t) {
          A(ij) = A(i);
          A(i) = t;
          t = A(ij);
        }
      }
      for (;;) {
        l = l - 1;
        if (A(l) <= t) {
          tt = A(l);
          for (;;) {
            k = k + 1;
            if (!(A(k) < t)) break;
          }
          if (k > l) break;
          A(l) = A(k);
          A(k) = tt;
        }
      }
      indl[m] = jl;
      indu[m] = ju;
      const long p = m;
      m = m + 1;
      if (l - i <= j - k) {
        il[p] = k;
        iu[p] = j;
        j = l;
        while (jl <= ju && ind[ju - 1] > j) ju = ju - 1;
        if (jl <= ju) indl[p] = ju + 1;
      } else {
        il[p] = i;
        iu[p] = l;
        i = k;
        while (jl <= ju && ind[jl - 1] < i) jl = jl + 1;
        if (jl <= ju) indu[p] = jl - 1;
      }
      st = jl > ju ? 1 : j - i > 10 ? 2 : 3;
    } else if (i == 1) {
      st = i < j ? 2 : 1;
    } else {
      while (i < j) {
        t = A(i + 1);
        if (A(i) > t) {
          k = i;
          for (;;) {
            A(k + 1) = A(k);
            k = k - 1;
            if (t >= A(k)) break;
          }
          A(k + 1) = t;
        }
        i = i + 1;
      }
      st = 1;
    }
  }
  for (long q = 0; q < n; ++q) a0[sat<std::size_t>(q)] = a[sat<std::size_t>(q + 1)];
}

// .sdrw(): the robustness weights.
inline std::vector<double> sdrw(const std::vector<double>& y, const std::vector<double>& fit) {
  const long n = sat<long>(y.size());
  std::vector<double> r(y.size());
  for (std::size_t i = 0; i < y.size(); ++i) r[i] = std::fabs(y[i] - fit[i]);
  const long m = n / 2 + 1;
  std::vector<double> s = r;
  const long ind[2] = {m, n - m + 1};
  sdpsort(s, ind, 2);
  const double cm = (s[sat<std::size_t>(m - 1)] + s[sat<std::size_t>(n - m)]) * 3;
  std::vector<double> w(y.size());
  for (std::size_t i = 0; i < y.size(); ++i) {
    const double u = r[i] / cm;
    double v = 1 - u * u;
    v = v * v;
    if (r[i] <= cm * 0.001) v = 1;
    if (r[i] > cm * 0.999) v = 0;
    w[i] = v;
  }
  return w;
}

struct Stlp {
  double np, ns, nt, nl, ni, no, sdeg, tdeg, ldeg, sjump, tjump, ljump;
};

// .sdstl()
inline void sdstl(const std::vector<double>& y, const Stlp& p, bool periodic, std::vector<double>& tr,
                  std::vector<double>& se, std::vector<double>& rw) {
  const std::size_t n = y.size();
  const long np = sat<long>(p.np);
  tr.assign(n, 0.0);
  se.assign(n, 0.0);
  rw.clear();
  std::vector<double> d(n);
  for (int k = 0; k <= sat<int>(p.no); ++k) {
    for (int it = 0; it < sat<int>(p.ni); ++it) {
      for (std::size_t i = 0; i < n; ++i) d[i] = y[i] - tr[i];
      const std::vector<double> cs = sdss(d, np, p.ns, sat<int>(p.sdeg), p.sjump, rw);
      std::vector<double> lp = sdma(sdma(sdma(cs, np), np), 3);
      lp = sdess(lp, p.nl, sat<int>(p.ldeg), p.ljump, {});
      for (std::size_t i = 0; i < n; ++i) se[i] = cs[sat<std::size_t>(np) + i] - lp[i];
      for (std::size_t i = 0; i < n; ++i) d[i] = y[i] - se[i];
      tr = sdess(d, p.nt, sat<int>(p.tdeg), p.tjump, rw);
    }
    if (k < sat<int>(p.no)) {
      std::vector<double> f(n);
      for (std::size_t i = 0; i < n; ++i) f[i] = tr[i] + se[i];
      rw = sdrw(y, f);
    }
  }
  if (rw.empty()) rw.assign(n, 1.0);
  if (periodic) {
    std::vector<double> mn(sat<std::size_t>(np), 0.0), ct(sat<std::size_t>(np), 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      mn[i % sat<std::size_t>(np)] += se[i];
      ct[i % sat<std::size_t>(np)] += 1;
    }
    for (std::size_t i = 0; i < n; ++i) se[i] = mn[i % sat<std::size_t>(np)] / ct[i % sat<std::size_t>(np)];
  }
}

// A whole number of the STL parameters, from lo (.sdint()).
inline bool sdint(Ctx& c, const char* nm, double lo, double& v) {
  Nv d;
  CK(cknum(c, c[nm], nm, d, true, lo, INT_MAX, false, true));
  v = d[0];
  return true;
}

inline double odd(double v) {
  v = std::nearbyint(v);
  return std::fmod(v, 2.0) == 0 ? v + 1 : v;
}

// .sdpar()
inline bool sdpar(Ctx& c, double n, double np, Stlp& p, bool& periodic) {
  bool robust = false;
  CK(flagj(c, "robust", false, robust));
  double dg[3] = {0, 1, 1};
  const Val& ns = c["ns"];
  periodic = !c.has("ns") || (ns.t == Val::STR && ns.s == "periodic") ||
             (ns.t == Val::ARR && ns.a.size() == 1 && ns.a[0].t == Val::STR && ns.a[0].s == "periodic");
  double nsv = 0;
  const char* dn[3] = {"sdeg", "tdeg", "ldeg"};
  if (periodic) {
    nsv = 10 * n + 1;
  } else {
    bool lg = false;
    if (jcls(ns, lg) != nullptr && !lg) return ckstop(c, "`ns` must be \"periodic\" or a whole number from 1");
    CK(sdint(c, "ns", 1, nsv));
  }
  // with "periodic" the seasonal degree is 0, whatever `sdeg` says
  for (int k = periodic ? 1 : 0; k < 3; ++k) {
    const char* nm = k == 2 && !c.has("ldeg") ? "tdeg" : dn[k];
    if (c.has(nm)) {
      Nv d;
      CK(cknum(c, c[nm], dn[k], d, true, 0, 1, false, true));
      dg[k] = d[0];
    }
  }
  if (periodic) dg[0] = 0;
  double nt = 0, nl = 0, ni = robust ? 1 : 2, no = robust ? 15 : 0;
  if (c.has("nt")) {
    CK(sdint(c, "nt", 1, nt));
  } else {
    nt = odd(std::ceil(1.5 * np / (1 - 1.5 / nsv)));
  }
  if (c.has("nl")) {
    CK(sdint(c, "nl", 1, nl));
  } else {
    nl = odd(np);
  }
  if (c.has("ni")) CK(sdint(c, "ni", 1, ni));
  if (c.has("no")) CK(sdint(c, "no", 0, no));
  const double w[3] = {std::max(3.0, odd(nsv)), std::max(3.0, odd(nt)), std::max(3.0, odd(nl))};
  const char* jn[3] = {"sjump", "tjump", "ljump"};
  double jp[3];
  for (int k = 0; k < 3; ++k) {
    if (c.has(jn[k])) {
      CK(sdint(c, jn[k], 1, jp[k]));
    } else {
      jp[k] = std::max(1.0, std::ceil(w[k] / 10));
    }
  }
  p = Stlp{np, w[0], w[1], w[2], ni, no, dg[0], dg[1], dg[2], jp[0], jp[1], jp[2]};
  return true;
}

bool sndcmp(Ctx& c, Val& out) {
  int mt = 0, ty = 0;
  CK(ckarg(c, "mthd", {"classical", "stl"}, mt));
  CK(ckarg(c, "type", {"add", "mult"}, ty));
  const bool mult = ty == 1;
  // .sdy(): missing values for the classical method only
  std::vector<double> y;
  {
    Dv d;
    const Got gy = readd(c["y"], d);
    bool anyna = false;
    for (double x : d.v) anyna = anyna || (std::isnan(x) && !std::isinf(x));
    bool lg = false;
    if (mt == 1 || gy != NUM || jcls(c["y"], lg) != nullptr || !anyna) {
      Nv v;
      CK(cknum(c, c["y"], "y", v, false));
      y = v.v;
    } else {
      for (double x : d.v) {
        if (std::isinf(x)) return ckstop(c, "`y` must be finite or missing");
      }
      y = d.v;
      for (double& x : y) {
        if (std::isnan(x)) x = NA;
      }
    }
  }
  if (mult) {
    for (double x : y) {
      if (x <= 0) return ckstop(c, "`y` must be positive for type \"mult\"");
    }
  }
  Nv pv, sv;
  CK(cknum(c, c["per"], "per", pv, true, 2, HUGE_VAL, false, true));
  const long per = sat<long>(pv[0]);
  CK(cknumd(c, "start", 1, sv, 1, pv[0], false, true));
  const long start = sat<long>(sv[0]);
  const std::size_t n = y.size();
  std::vector<double> tr(n, NA), se(n, 0.0), rw;
  Stlp p{};
  if (mt == 0) {
    std::size_t nok = 0;
    for (double x : y) nok += !std::isnan(x);
    if (sat<long>(nok) < 2 * per) {
      return ckstop(c, "`y` must hold at least two periods of values, %d", sat<int>(2 * per));
    }
    // .sdcls()
    std::vector<double> f;
    if (per % 2 == 0) {
      f.push_back(0.5 / static_cast<double>(per));
      for (long k = 1; k < per; ++k) f.push_back(1.0 / static_cast<double>(per));
      f.push_back(0.5 / static_cast<double>(per));
    } else {
      f.assign(sat<std::size_t>(per), 1.0 / static_cast<double>(per));
    }
    const long o = sat<long>(f.size()) / 2, nn = sat<long>(n);
    for (long i = o + 1; i <= nn - o; ++i) {
      double z = 0;
      for (long j = 1; j <= sat<long>(f.size()); ++j) {
        z = z + f[sat<std::size_t>(j - 1)] * y[sat<std::size_t>(i + o - j)];
      }
      tr[sat<std::size_t>(i - 1)] = std::isnan(z) ? NA : z;
    }
    std::vector<double> fig(sat<std::size_t>(per), 0.0), ct(sat<std::size_t>(per), 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      const double d = mult ? y[i] / tr[i] : y[i] - tr[i];
      if (std::isnan(d)) continue;
      fig[i % sat<std::size_t>(per)] += d;
      ct[i % sat<std::size_t>(per)] += 1;
    }
    double fm = 0;
    for (std::size_t k = 0; k < fig.size(); ++k) {
      if (ct[k] == 0) return ckstop(c, "a season has no value with a trend: too many are missing");
      fig[k] /= ct[k];
      fm += fig[k];
    }
    fm /= static_cast<double>(per);
    for (double& v : fig) v = mult ? v / fm : v - fm;
    for (std::size_t i = 0; i < n; ++i) se[i] = fig[i % sat<std::size_t>(per)];
  } else {
    if (sat<long>(n) <= 2 * per) {
      return ckstop(c, "`y` must hold more than two periods of values, %d", sat<int>(2 * per));
    }
    bool periodic = false;
    CK(sdpar(c, static_cast<double>(n), static_cast<double>(per), p, periodic));
    std::vector<double> z = y;
    if (mult) {
      for (double& v : z) v = std::log(v);
    }
    sdstl(z, p, periodic, tr, se, rw);
    if (mult) {
      for (std::size_t i = 0; i < n; ++i) {
        tr[i] = std::exp(tr[i]);
        se[i] = std::exp(se[i]);
      }
    }
  }
  // .sdout()
  std::vector<double> tt(n), sn(n), rem(n), adj(n);
  for (std::size_t i = 0; i < n; ++i) {
    tt[i] = static_cast<double>(i + 1);
    sn[i] = static_cast<double>((static_cast<long>(i) + start - 1) % per + 1);
    rem[i] = mult ? y[i] / se[i] / tr[i] : y[i] - se[i] - tr[i];
    adj[i] = mult ? y[i] / se[i] : y[i] - se[i];
    if (std::isnan(rem[i])) rem[i] = NA;
    if (std::isnan(adj[i])) adj[i] = NA;
  }
  std::vector<double> fig(sat<std::size_t>(per));
  for (long k = 1; k <= per; ++k) {
    double s = 0, m = 0;
    for (std::size_t i = 0; i < n; ++i) {
      if (sn[i] == static_cast<double>(k)) {
        s += se[i];
        m += 1;
      }
    }
    fig[sat<std::size_t>(k - 1)] = m > 0 ? s / m : NaN;
  }
  auto L = [&](double v) {
    return mult ? std::log(v) : v;
  };
  auto stg = [&](const std::vector<double>& a) {
    std::vector<double> u, r;
    for (std::size_t i = 0; i < n; ++i) {
      if (std::isnan(rem[i]) || std::isnan(tr[i])) continue;
      u.push_back(L(a[i]) + L(rem[i]));
      r.push_back(L(rem[i]));
    }
    const double v = var(u);
    if (u.size() < 2 || !(v > 0)) return NA;
    return std::max(0.0, 1 - var(r) / v);
  };
  Frame cp;
  cp.num("t", tt);
  cp.num("season", sn);
  cp.num("y", y);
  cp.num("trend", tr);
  cp.num("seasonal", se);
  cp.num("remainder", rem);
  cp.num("adjusted", adj);
  std::vector<double> ss(sat<std::size_t>(per));
  for (long k = 0; k < per; ++k) ss[sat<std::size_t>(k)] = static_cast<double>(k + 1);
  Frame fg;
  fg.num("season", ss);
  fg.num("effect", fig);
  const double sv2[2] = {stg(tr), stg(se)};
  const char* snm[2] = {"trend", "seasonal"};
  out = vobj();
  put(out, "comp", cp.o);
  put(out, "figure", fg.o);
  put(out, "strength", nvec(2, snm, sv2));
  if (mt == 1) {
    put(out, "rw", vnums(rw));
    const double pa[12] = {p.np, p.ns, p.nt, p.nl, p.ni, p.no, p.sdeg, p.tdeg, p.ldeg, p.sjump, p.tjump, p.ljump};
    const char* pn[12] = {"np", "ns", "nt", "nl", "ni", "no", "sdeg", "tdeg", "ldeg", "sjump", "tjump", "ljump"};
    put(out, "par", nvec(12, pn, pa));
  } else {
    put(out, "rw", Val());
    put(out, "par", Val());
  }
  put(out, "mthd", vstr(mt == 1 ? "stl" : "classical"));
  put(out, "type", vstr(mult ? "mult" : "add"));
  put(out, "per", vnum(static_cast<double>(per)));
  return true;
}

// --------------------------------------------------------------- itsreg

struct Its {
  std::vector<double> y, t, at, ctl, off;
  bool hasctl = false;
};

// one() of .itdat(): an optional per-period vector.
inline bool itone(Ctx& c, const char* what, bool cnt, std::size_t n, std::vector<double>& v, bool& got) {
  got = c.has(what);
  if (!got) return true;
  const bool isc = std::strcmp(what, "ctl") == 0;
  Nv d;
  CK(cknum(c, c[what], what, d, false, cnt && isc ? 0 : -HUGE_VAL, HUGE_VAL, !isc));
  if (d.n() != n) return ckstop(c, "`%s` must have one value per period, %d", what, sat<int>(n));
  v = d.v;
  return true;
}

inline bool itdat(Ctx& c, int mthd, Its& d) {
  const bool cnt = mthd >= 2;
  Nv y;
  CK(cknum(c, c["y"], "y", y, false, cnt ? 0 : -HUGE_VAL));
  const std::size_t n = y.n();
  d.y = y.v;
  if (c.has("t")) {
    Nv t;
    CK(cknum(c, c["t"], "t", t, false));
    d.t = t.v;
  } else {
    for (std::size_t i = 0; i < n; ++i) d.t.push_back(static_cast<double>(i + 1));
  }
  bool inc = d.t.size() == n;
  for (std::size_t i = 1; inc && i < n; ++i) inc = d.t[i] - d.t[i - 1] > 0;
  if (!inc) return ckstop(c, "`t` must be strictly increasing, one period per value of `y`");
  if (!c.has("at")) return ckstop(c, "`at` is missing: give the interruption");
  Nv a;
  CK(cknum(c, c["at"], "at", a, false));
  d.at = a.v;
  std::sort(d.at.begin(), d.at.end());
  d.at.erase(std::unique(d.at.begin(), d.at.end()), d.at.end());
  if (d.at.front() < d.t.front() || d.at.back() >= d.t.back()) {
    return ckstop(c, "`at` must lie within the periods, before the last");
  }
  std::vector<int> seg(d.at.size() + 1, 0);
  for (double t : d.t) {
    std::size_t k = 0;
    while (k < d.at.size() && d.at[k] < t) ++k;
    ++seg[k];
  }
  for (int s : seg) {
    if (s < 3) return ckstop(c, "there must be three or more periods before, between and after the interruptions");
  }
  bool hc = false, he = false, hx = false;
  std::vector<double> ex, cx;
  CK(itone(c, "ctl", cnt, n, d.ctl, hc));
  d.hasctl = hc;
  if (!cnt && (c.has("expo") || c.has("cexpo"))) {
    return ckstop(c, "`expo` and `cexpo` go with \"poisson\" and \"quasi\"");
  }
  if (!hc && c.has("cexpo")) return ckstop(c, "`cexpo` goes with `ctl`");
  if (mthd == 1) {
    if (hc) return ckstop(c, "\"pw\" is not available with `ctl`");
    const double s0 = d.t[1] - d.t[0];
    for (std::size_t i = 1; i < n; ++i) {
      if (std::fabs(d.t[i] - d.t[i - 1] - s0) > 1e-8 * std::fabs(s0)) {
        return ckstop(c, "\"pw\" needs equally spaced periods");
      }
    }
  }
  CK(itone(c, "expo", cnt, n, ex, he));
  CK(itone(c, "cexpo", cnt, n, cx, hx));
  if (cnt) {
    for (std::size_t i = 0; i < n; ++i) d.off.push_back(std::log(he ? ex[i] : 1.0));
    if (hc) {
      for (std::size_t i = 0; i < n; ++i) d.off.push_back(std::log(hx ? cx[i] : 1.0));
    }
  }
  return true;
}

struct Itx {
  Mat x;
  int nr = 0, k = 0;
  std::vector<std::string> nm;
  std::vector<int> lev, slp;
};

// .itx() with .itseas()
inline bool itx(Ctx& c, const Its& d, Itx& X) {
  const std::size_t n = d.t.size(), m = d.at.size();
  std::vector<std::vector<double>> col;
  col.emplace_back(n, 1.0);
  col.push_back(d.t);
  X.nm = {"(const)", "trend"};
  for (std::size_t j = 0; j < m; ++j) {
    std::vector<double> lv(n), sl(n);
    for (std::size_t i = 0; i < n; ++i) {
      const double p = d.t[i] > d.at[j] ? 1 : 0;
      lv[i] = p;
      sl[i] = (d.t[i] - d.at[j]) * p;
    }
    col.push_back(lv);
    col.push_back(sl);
    const std::string sf = m > 1 ? std::to_string(j + 1) : "";
    X.nm.push_back("level" + sf);
    X.nm.push_back("slope" + sf);
  }
  // seasons
  std::vector<std::vector<double>> sc;
  std::vector<std::string> sn;
  if (c.has("seas")) {
    Lb L;
    CK(eblab(c, c["seas"], "seas", L, sat<std::int64_t>(n)));
    for (double a : d.at) {
      std::vector<char> b(L.lev.size(), 0), f(L.lev.size(), 0);
      for (std::size_t i = 0; i < n; ++i) (d.t[i] <= a ? b : f)[sat<std::size_t>(L.code[i])] = 1;
      if (b != f) c.warn.push_back("itsreg: the seasons before and after " + rfmt(a) + " differ.");
    }
    for (std::size_t l = 1; l < L.lev.size(); ++l) {
      std::vector<double> z(n);
      for (std::size_t i = 0; i < n; ++i) z[i] = L.code[i] == sat<int>(l) ? 1 : 0;
      sc.push_back(z);
      sn.push_back("seas:" + L.lev[l]);
    }
  }
  Nv hv;
  CK(cknumd(c, "harm", 0, hv, 0, 50, false, true));
  const int harm = sat<int>(hv[0]);
  if (harm > 0) {
    if (!c.has("per")) return ckstop(c, "`harm` needs the cycle length `per`");
    Nv pv;
    CK(cknum(c, c["per"], "per", pv, true, -HUGE_VAL, HUGE_VAL, true));
    for (int h = 1; h <= harm; ++h) {
      std::vector<double> s1(n), c1(n);
      for (std::size_t i = 0; i < n; ++i) {
        s1[i] = std::sin(2 * 3.14159265358979323846 * h * d.t[i] / pv[0]);
        c1[i] = std::cos(2 * 3.14159265358979323846 * h * d.t[i] / pv[0]);
      }
      sc.push_back(s1);
      sc.push_back(c1);
      sn.push_back("sin" + std::to_string(h));
      sn.push_back("cos" + std::to_string(h));
    }
  }
  const int nb = sat<int>(col.size());
  for (int j = 0; j < sat<int>(m); ++j) {
    X.lev.push_back(2 + 2 * j);
    X.slp.push_back(3 + 2 * j);
  }
  if (d.hasctl) {
    std::vector<std::vector<double>> c2;
    for (const auto& v : col) {
      std::vector<double> w = v;
      w.insert(w.end(), v.begin(), v.end());
      c2.push_back(w);
    }
    for (int j = 0; j < nb; ++j) {
      std::vector<double> w(2 * n, 0.0);
      for (std::size_t i = 0; i < n; ++i) w[i] = col[sat<std::size_t>(j)][i];
      c2.push_back(w);
      X.nm.push_back(j == 0 ? "grp" : "grp:" + X.nm[sat<std::size_t>(j)]);
    }
    col = c2;
    for (auto& v : sc) {
      const auto w = v;  // a range of v inserted into v is undefined
      v.insert(v.end(), w.begin(), w.end());
    }
    for (int& l : X.lev) l += nb;
    for (int& l : X.slp) l += nb;
  }
  for (std::size_t j = 0; j < sc.size(); ++j) {
    col.push_back(sc[j]);
    X.nm.push_back(sn[j]);
  }
  X.nr = sat<int>(col[0].size());
  X.k = sat<int>(col.size());
  X.x.clear();
  for (const auto& v : col) X.x.insert(X.x.end(), v.begin(), v.end());
  const Qr f = qr(X.x, X.nr, X.k);
  if (f.bad >= 0) {
    return ckstop(c, "the term `%s` is a linear combination of the others",
                  X.nm[sat<std::size_t>(std::min(f.bad, X.k - 1))].c_str());
  }
  return true;
}

struct Fit {
  std::vector<double> b, r;
  Mat v;
  double lag = NA, rho = NA, disp = NA, df = 0;
  bool conv = true;
};

// .itlag()
inline double itlag(const std::vector<double>& h) {
  const std::size_t n = h.size();
  const int q = sat<int>(std::floor(4 * std::pow(static_cast<double>(n) / 100, 2.0 / 9)));
  std::vector<double> sg(sat<std::size_t>(q + 1));
  for (int j = 0; j <= q; ++j) {
    double s = 0;
    for (std::size_t i = 0; i + sat<std::size_t>(j) < n; ++i) s += h[i] * h[i + sat<std::size_t>(j)];
    sg[sat<std::size_t>(j)] = s / static_cast<double>(n);
  }
  double s0 = sg[0], s1 = 0, a = 0;
  for (int j = 1; j <= q; ++j) a += sg[sat<std::size_t>(j)];
  s0 = sg[0] + 2 * a;
  for (int j = 1; j <= q; ++j) s1 += j * sg[sat<std::size_t>(j)];
  s1 *= 2;
  const double l =
      std::floor(1.1447 * std::pow(std::pow(s1 / s0, 2), 1.0 / 3) * std::pow(static_cast<double>(n), 1.0 / 3));
  return std::isfinite(l) ? std::min(l, static_cast<double>(n) - 1) : 0;
}

// .itnw(): the Newey-West variance from the fit f, scaled residuals e and
// residuals u (for the lag rule), n periods.
inline Mat itnw(const Qr& f, const Itx& X, const std::vector<double>& e, const std::vector<double>& u, double& lag,
                std::size_t n) {
  const int k = X.k, nr = X.nr;
  Mat s(sat<std::size_t>(nr * k));
  for (int j = 0; j < k; ++j) {
    for (int i = 0; i < nr; ++i)
      s[sat<std::size_t>(i + nr * j)] = f.q[sat<std::size_t>(i + nr * j)] * e[sat<std::size_t>(i)];
  }
  std::vector<double> hx(sat<std::size_t>(nr), 0.0);
  for (int i = 0; i < nr; ++i) {
    double a = 0;
    for (int j = 0; j < k; ++j) {
      if (X.nm[sat<std::size_t>(j)] != "(const)") a += at2(X.x, nr, i, j);
    }
    hx[sat<std::size_t>(i)] = a * u[sat<std::size_t>(i)];
  }
  const int pn = sat<int>(n);
  if (nr > pn) {
    Mat s2(sat<std::size_t>(pn * k));
    for (int j = 0; j < k; ++j) {
      for (int i = 0; i < pn; ++i) {
        s2[sat<std::size_t>(i + pn * j)] = s[sat<std::size_t>(i + nr * j)] + s[sat<std::size_t>(i + pn + nr * j)];
      }
    }
    s = s2;
    for (int i = 0; i < pn; ++i) hx[sat<std::size_t>(i)] += hx[sat<std::size_t>(i + pn)];
    hx.resize(sat<std::size_t>(pn));
  }
  if (std::isnan(lag)) lag = itlag(hx);
  Mat m(sat<std::size_t>(k * k), 0.0);
  for (int a = 0; a < k; ++a) {
    for (int b = 0; b < k; ++b) {
      double z = 0;
      for (int i = 0; i < pn; ++i) z += at2(s, pn, i, a) * at2(s, pn, i, b);
      m[sat<std::size_t>(a + k * b)] = z;
    }
  }
  for (int l = 1; l <= sat<int>(lag); ++l) {
    const double w = 1 - l / (lag + 1);
    for (int a = 0; a < k; ++a) {
      for (int b = 0; b < k; ++b) {
        double g = 0, gt = 0;
        for (int i = l; i < pn; ++i) {
          g += at2(s, pn, i, a) * at2(s, pn, i - l, b);
          gt += at2(s, pn, i, b) * at2(s, pn, i - l, a);
        }
        m[sat<std::size_t>(a + k * b)] += w * (g + gt);
      }
    }
  }
  Mat v(sat<std::size_t>(k * k), 0.0);
  const double fac = static_cast<double>(nr) / static_cast<double>(nr - k);
  for (int a = 0; a < k; ++a) {
    for (int b = 0; b < k; ++b) {
      double z = 0;
      for (int p = 0; p < k; ++p) {
        for (int q = 0; q < k; ++q) z += at2(f.ri, k, a, p) * at2(m, k, p, q) * at2(f.ri, k, b, q);
      }
      v[sat<std::size_t>(a + k * b)] = z * fac;
    }
  }
  return v;
}

inline std::vector<double> xb(const Itx& X, const std::vector<double>& b) {
  std::vector<double> r(sat<std::size_t>(X.nr), 0.0);
  for (int j = 0; j < X.k; ++j) {
    for (int i = 0; i < X.nr; ++i) r[sat<std::size_t>(i)] += at2(X.x, X.nr, i, j) * b[sat<std::size_t>(j)];
  }
  return r;
}

inline Fit itols(const Itx& X, const Its& d, double lag) {
  Fit F;
  std::vector<double> yy = d.y;
  yy.insert(yy.end(), d.ctl.begin(), d.ctl.end());
  const Qr f = qr(X.x, X.nr, X.k);
  F.b = f.coef(yy);
  const std::vector<double> fv = xb(X, F.b);
  double ss = 0, sy = 0;
  F.r.resize(yy.size());
  for (std::size_t i = 0; i < yy.size(); ++i) {
    F.r[i] = yy[i] - fv[i];
    ss += F.r[i] * F.r[i];
    sy += yy[i] * yy[i];
  }
  // an exact fit leaves rounding error only: no variance to estimate
  if (ss <= 1e-20 * sy) {
    for (double& v : F.r) v = 0;
    ss = 0;
  }
  F.lag = lag;
  F.v = itnw(f, X, F.r, F.r, F.lag, d.t.size());
  F.df = X.nr - X.k;
  F.disp = ss / F.df;
  return F;
}

inline bool itpw(Ctx& c, const Itx& X, const Its& d, Fit& F) {
  const int n = X.nr, k = X.k;
  const std::vector<double>& y = d.y;
  std::vector<double> b = qr(X.x, n, k).coef(y);
  double rho = 0;
  bool conv = false;
  Mat xs(X.x.size());
  std::vector<double> ys(sat<std::size_t>(n));
  Qr f;
  for (int it = 0; it < 200; ++it) {
    const std::vector<double> fv = xb(X, b);
    double num = 0, den = 0, su = 0, sy = 0;
    for (int i = 0; i < n; ++i) {
      const double u = y[sat<std::size_t>(i)] - fv[sat<std::size_t>(i)];
      su += u * u;
      sy += y[sat<std::size_t>(i)] * y[sat<std::size_t>(i)];
    }
    for (int i = 1; i < n; ++i) {
      const double u1 = y[sat<std::size_t>(i)] - fv[sat<std::size_t>(i)];
      const double u0 = y[sat<std::size_t>(i - 1)] - fv[sat<std::size_t>(i - 1)];
      num += u1 * u0;
      den += u0 * u0;
    }
    // an exact fit (as in itols): rounding residuals have no
    // autocorrelation to estimate
    const double nw = den > 0 && su > 1e-20 * sy ? num / den : 0;
    if (std::fabs(nw) >= 1) {
      return ckstop(c, "the autocorrelation of the residuals reached 1: \"pw\" does not fit this series");
    }
    conv = std::fabs(nw - rho) < 1e-10;
    rho = nw;
    const double c1 = std::sqrt(1 - rho * rho);
    for (int j = 0; j < k; ++j) {
      xs[sat<std::size_t>(n * j)] = c1 * at2(X.x, n, 0, j);
      for (int i = 1; i < n; ++i) xs[sat<std::size_t>(i + n * j)] = at2(X.x, n, i, j) - rho * at2(X.x, n, i - 1, j);
    }
    ys[0] = c1 * y[0];
    for (int i = 1; i < n; ++i) ys[sat<std::size_t>(i)] = y[sat<std::size_t>(i)] - rho * y[sat<std::size_t>(i - 1)];
    f = qr(xs, n, k);
    b = f.coef(ys);
    if (conv) break;
  }
  if (!conv) c.warn.push_back("itsreg: the Prais-Winsten iterations did not converge.");
  F.r.assign(sat<std::size_t>(n), 0.0);
  double ss = 0;
  for (int i = 0; i < n; ++i) {
    double a = 0;
    for (int j = 0; j < k; ++j) a += at2(xs, n, i, j) * b[sat<std::size_t>(j)];
    F.r[sat<std::size_t>(i)] = ys[sat<std::size_t>(i)] - a;
    ss += F.r[sat<std::size_t>(i)] * F.r[sat<std::size_t>(i)];
  }
  F.df = n - k;
  const double s2 = ss / F.df;
  F.b = b;
  F.v = f.cov();
  for (double& v : F.v) v *= s2;
  F.lag = NA;
  F.rho = rho;
  F.disp = s2;
  F.conv = conv;
  return true;
}

inline Fit itpois(Ctx& c, const Itx& X, const Its& d, double lag, bool quasi) {
  Fit F;
  std::vector<double> y = d.y;
  y.insert(y.end(), d.ctl.begin(), d.ctl.end());
  const std::size_t n = y.size();
  std::vector<double> mu(n), z(n), sw(n);
  for (std::size_t i = 0; i < n; ++i) mu[i] = y[i] + 0.1;
  double dev = HUGE_VAL;
  bool conv = false;
  for (int it = 0; it < 100; ++it) {
    for (std::size_t i = 0; i < n; ++i) {
      z[i] = std::log(mu[i]) - d.off[i] + (y[i] - mu[i]) / mu[i];
      sw[i] = std::sqrt(mu[i]);
    }
    std::vector<double> zw(n);
    for (std::size_t i = 0; i < n; ++i) zw[i] = z[i] * sw[i];
    const Qr f = qr(X.x, X.nr, X.k, sw);
    const std::vector<double> b = f.coef(zw);
    const std::vector<double> e = xb(X, b);
    double nw = 0;
    for (std::size_t i = 0; i < n; ++i) {
      mu[i] = std::exp(d.off[i] + e[i]);
      nw += 2 * ((y[i] > 0 ? y[i] * std::log(y[i] / mu[i]) : 0) - (y[i] - mu[i]));
    }
    // or a change below the rounding of a deviance summed from counts as
    // large as y: near 0 the relative rule cannot be met (.itpois())
    conv = std::fabs(nw - dev) / (std::fabs(nw) + 0.1) < 1e-10 ||
           std::fabs(nw - dev) <= 8 * std::numeric_limits<double>::epsilon() * nsum(y.data(), n);
    dev = nw;
    if (conv) break;
  }
  if (!conv) c.warn.push_back("itsreg: the Poisson fit did not converge.");
  for (std::size_t i = 0; i < n; ++i) sw[i] = std::sqrt(mu[i]);
  const Qr f = qr(X.x, X.nr, X.k, sw);
  std::vector<double> zw(n), pr(n), u(n);
  for (std::size_t i = 0; i < n; ++i) {
    zw[i] = sw[i] * (std::log(mu[i]) - d.off[i]);
    pr[i] = (y[i] - mu[i]) / sw[i];
    u[i] = y[i] - mu[i];
  }
  F.b = f.coef(zw);
  F.r = pr;
  F.df = X.nr - X.k;
  double phi = 0;
  for (double v : pr) phi += v * v;
  phi /= F.df;
  F.disp = phi;
  F.conv = conv;
  if (quasi) {
    F.v = f.cov();
    for (double& v : F.v) v *= phi;
    F.lag = NA;
    return F;
  }
  F.lag = lag;
  F.v = itnw(f, X, pr, u, F.lag, d.t.size());
  return F;
}

bool itsreg(Ctx& c, Val& out) {
  int mthd = 0;
  CK(ckarg(c, "mthd", {"ols", "pw", "poisson", "quasi"}, mthd));
  double lv = 0.95;
  CK(lvl(c, lv));
  Its d;
  CK(itdat(c, mthd, d));
  Itx X;
  CK(itx(c, d, X));
  const std::size_t n = d.t.size();
  double lag = NA;
  if (c.has("lag")) {
    Nv l;
    CK(cknum(c, c["lag"], "lag", l, true, 0, static_cast<double>(n) - 1, false, true));
    lag = l[0];
  }
  std::vector<double> kk;
  const bool hask = c.has("k");
  if (hask) {
    Nv kv;
    CK(cknum(c, c["k"], "k", kv, false, 0));
    kk = kv.v;
  }
  Fit F;
  if (mthd == 0) {
    F = itols(X, d, lag);
  } else if (mthd == 1) {
    CK(itpw(c, X, d, F));
  } else {
    F = itpois(c, X, d, lag, mthd == 3);
  }
  const bool cnt = mthd >= 2;
  const double a2 = 1 - (1 - lv) / 2;
  const double q = mthd == 2 ? qnorm(a2) : clab_qt(a2, F.df, 1);
  auto pv = [&](double z) {
    if (std::isnan(z)) return NA;
    return mthd == 2 ? 2 * clab_pnorm(-std::fabs(z)) : 2 * clab_pt(-std::fabs(z), F.df, 1);
  };
  const int k = X.k;
  std::vector<double> se(sat<std::size_t>(k)), st(se), p(se), lo(se), hi(se);
  for (int j = 0; j < k; ++j) {
    const std::size_t u = sat<std::size_t>(j);
    se[u] = std::sqrt(std::max(at2(F.v, k, j, j), 0.0));
    st[u] = se[u] > 0 ? F.b[u] / se[u] : NA;
    p[u] = pv(st[u]);
    lo[u] = F.b[u] - q * se[u];
    hi[u] = F.b[u] + q * se[u];
  }
  Frame co;
  co.str("term", X.nm);
  co.num("est", F.b);
  co.num("se", se);
  co.num("stat", st);
  co.num("p", p);
  co.num("lo", lo);
  co.num("hi", hi);
  // .iteff()
  std::vector<double> ea, ek, ee, es, el, eh, ep;
  for (std::size_t j = 0; j < d.at.size(); ++j) {
    std::vector<double> hz = kk;
    if (!hask) {
      hz = {1};
      if (d.t.back() - d.at[j] != 1) hz.push_back(d.t.back() - d.at[j]);
    }
    const int il = X.lev[j], is = X.slp[j];
    for (double h : hz) {
      const double est = F.b[sat<std::size_t>(il)] + h * F.b[sat<std::size_t>(is)];
      const double s =
          std::sqrt(std::max(at2(F.v, k, il, il) + 2 * h * at2(F.v, k, il, is) + h * h * at2(F.v, k, is, is), 0.0));
      ea.push_back(d.at[j]);
      ek.push_back(h);
      ee.push_back(cnt ? std::exp(est) : est);
      es.push_back(s);
      el.push_back(cnt ? std::exp(est - q * s) : est - q * s);
      eh.push_back(cnt ? std::exp(est + q * s) : est + q * s);
      ep.push_back(pv(s > 0 ? est / s : NA));
    }
  }
  Frame ef;
  ef.num("at", ea);
  ef.num("k", ek);
  ef.num("est", ee);
  ef.num("se", es);
  ef.num("lo", el);
  ef.num("hi", eh);
  ef.num("p", ep);
  // .itfit()
  std::vector<double> fv[6];
  for (std::size_t i = 0; i < n; ++i) {
    for (int w = 0; w < 2; ++w) {
      std::vector<double> xr(sat<std::size_t>(k));
      for (int j = 0; j < k; ++j) xr[sat<std::size_t>(j)] = at2(X.x, X.nr, sat<int>(i), j);
      if (w == 1) {
        for (int l : X.lev) xr[sat<std::size_t>(l)] = 0;
        for (int l : X.slp) xr[sat<std::size_t>(l)] = 0;
      }
      double e = 0, s = 0;
      for (int j = 0; j < k; ++j) e += xr[sat<std::size_t>(j)] * F.b[sat<std::size_t>(j)];
      for (int a = 0; a < k; ++a) {
        double r = 0;
        for (int b = 0; b < k; ++b) r += xr[sat<std::size_t>(b)] * at2(F.v, k, b, a);
        s += r * xr[sat<std::size_t>(a)];
      }
      s = std::sqrt(std::max(s, 0.0));
      double v3[3] = {e, e - q * s, e + q * s};
      for (double& v : v3) {
        if (cnt) v = std::exp(v + d.off[i]);
      }
      for (int m = 0; m < 3; ++m) fv[3 * w + m].push_back(v3[m]);
    }
  }
  Frame ft;
  ft.num("t", d.t);
  ft.num("y", d.y);
  const char* fn6[6] = {"fit", "lo", "hi", "cf", "cflo", "cfhi"};
  for (int m = 0; m < 6; ++m) ft.num(fn6[m], fv[m]);
  // .itchk() on the residuals of the series
  std::vector<double> r(F.r.begin(), F.r.begin() + sat<std::ptrdiff_t>(n));
  const int h = std::max(1, std::min(10, sat<int>(n) / 5));
  double ss = 0;
  for (double v : r) ss += v * v;
  double ck[4] = {NA, NA, static_cast<double>(h), NA};
  std::vector<double> ac(sat<std::size_t>(h), NA);
  if (ss > 0) {
    double mr = 0;
    for (double v : r) mr += v;
    mr /= static_cast<double>(n);
    std::vector<double> e(n);
    double se2 = 0;
    for (std::size_t i = 0; i < n; ++i) {
      e[i] = r[i] - mr;
      se2 += e[i] * e[i];
    }
    double lb = 0, dw = 0;
    for (int l = 1; l <= h; ++l) {
      double s = 0;
      for (std::size_t i = sat<std::size_t>(l); i < n; ++i) s += e[i] * e[i - sat<std::size_t>(l)];
      ac[sat<std::size_t>(l - 1)] = s / se2;
      lb += ac[sat<std::size_t>(l - 1)] * ac[sat<std::size_t>(l - 1)] / (static_cast<double>(n) - l);
    }
    lb *= static_cast<double>(n) * (static_cast<double>(n) + 2);
    for (std::size_t i = 1; i < n; ++i) dw += (r[i] - r[i - 1]) * (r[i] - r[i - 1]);
    ck[0] = dw / ss;
    ck[1] = lb;
    ck[3] = clab_pchisq(lb, h, 0);
  }
  const char* ckn[4] = {"dw", "lb", "df", "p"};
  out = vobj();
  put(out, "coef", co.o);
  put(out, "eff", ef.o);
  put(out, "fit", ft.o);
  put(out, "vcov", vmat(F.v, k, k));
  put(out, "chk", nvec(4, ckn, ck));
  put(out, "acf", vauto(ac));
  put(out, "lag", vnum(F.lag));
  put(out, "rho", vnum(F.rho));
  put(out, "disp", vnum(F.disp));
  put(out, "conv", vbool(F.conv));
  put(out, "n", vnum(static_cast<double>(n)));
  put(out, "df", vnum(F.df));
  put(out, "at", vauto(d.at));
  put(out, "mthd", vstr(mthd == 0 ? "ols" : mthd == 1 ? "pw" : mthd == 2 ? "poisson" : "quasi"));
  put(out, "level", vnum(lv));
  return true;
}

// --------------------------------------------------------------- vodprp

// Days from 1970-01-01 of a civil date (Hinnant's days_from_civil).
inline double civil(long y, long m, long d) {
  y -= m <= 2;
  const long era = (y >= 0 ? y : y - 399) / 400;
  const long yoe = y - era * 400;
  const long doy = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + d - 1;
  const long doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
  return static_cast<double>(era * 146097 + doe - 719468);
}

// strptime() with "%Y<sep>%m<sep>%d" of the start of s; NaN when it fails.
inline double ymd(const std::string& s, char sep) {
  std::size_t i = 0;
  while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) ++i;
  auto digits = [&](int mx, long& v) {
    const std::size_t a = i;
    v = 0;
    while (i < s.size() && i - a < static_cast<std::size_t>(mx) && std::isdigit(static_cast<unsigned char>(s[i]))) {
      v = v * 10 + (s[i] - '0');
      ++i;
    }
    return i > a;
  };
  long y = 0, m = 0, d = 0;
  if (!digits(4, y) || i >= s.size() || s[i++] != sep || !digits(2, m) || i >= s.size() || s[i++] != sep ||
      !digits(2, d)) {
    return NaN;
  }
  static const int md[12] = {31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
  if (m < 1 || m > 12 || d < 1 || d > md[m - 1]) return NaN;
  if (m == 2 && d == 29 && !((y % 4 == 0 && y % 100 != 0) || y % 400 == 0)) return NaN;
  return civil(y, m, d);
}

// The dates as days from 1970-01-01: numbers (a Date as JSON writes it)
// or text read as as.Date() reads it; null missing (NaN).
inline bool vddate(Ctx& c, std::vector<double>& dd) {
  const Val& o = c["date"];
  const char* msg = "`date` must be dates, as \"2018-06-21\"";
  std::vector<const Val*> e;
  if (o.t == Val::ARR) {
    for (const Val& v : o.a) e.push_back(&v);
  } else if (o.t == Val::NUM || o.t == Val::STR) {
    e.push_back(&o);
  } else {
    return ckstop(c, msg);
  }
  bool str = false;
  for (const Val* v : e) {
    if (v->t == Val::STR)
      str = true;
    else if (v->t != Val::NUM && v->t != Val::NUL)
      return ckstop(c, msg);
  }
  char sep = '-';
  if (str) {
    const Val* f = nullptr;
    for (const Val* v : e) {
      if (v->t == Val::STR) {
        f = v;
        break;
      }
    }
    if (std::isnan(ymd(f->s, '-'))) {
      if (std::isnan(ymd(f->s, '/'))) return ckstop(c, msg);
      sep = '/';
    }
  }
  dd.clear();
  for (const Val* v : e) {
    if (v->t == Val::NUM)
      dd.push_back(str ? NaN : v->n);
    else if (v->t == Val::STR)
      dd.push_back(ymd(v->s, sep));
    else
      dd.push_back(NaN);
  }
  if (dd.empty()) return ckstop(c, "`date` must have at least one value");
  return true;
}

// .vdtime(): hours, or "HH:MM(:SS)".
inline bool vdtime(Ctx& c, std::size_t n, std::vector<double>& tm) {
  const Val& o = c["time"];
  tm.clear();
  std::vector<const Val*> e;
  if (o.t == Val::ARR) {
    for (const Val& v : o.a) e.push_back(&v);
  } else if (o.t != Val::NUL) {
    e.push_back(&o);
  }
  static const std::regex re("^\\s*(\\d{1,2}):(\\d{2})(:(\\d{2}(\\.\\d*)?))?\\s*$");
  for (const Val* v : e) {
    if (v->t == Val::NUM) {
      tm.push_back(v->n);
    } else if (v->t == Val::NUL) {
      tm.push_back(NaN);
    } else if (v->t == Val::STR) {
      std::smatch m;
      if (std::regex_match(v->s, m, re)) {
        tm.push_back(std::stod(m[1].str()) + std::stod(m[2].str()) / 60 +
                     (m[4].matched ? std::stod(m[4].str()) / 3600 : 0));
      } else {
        bool blank = true;
        for (char ch : v->s) blank = blank && std::isspace(static_cast<unsigned char>(ch));
        if (!blank) return ckstop(c, "`time` must be hours or text as \"HH:MM\", not \"%s\"", v->s.c_str());
        tm.push_back(NaN);
      }
    } else {
      return ckstop(c, "`time` must be hours or text as \"HH:MM\"");
    }
  }
  if (tm.size() != n) return ckstop(c, "`time` must have one value per stop, %d", sat<int>(n));
  for (double x : tm) {
    if (x < 0 || x >= 24) return ckstop(c, "`time` must be from 0 to below 24 hours");
  }
  return true;
}

// one() of .vdin(): one number or one per stop, within [lo, hi].
inline bool vdone(Ctx& c, const char* what, double lo, double hi, std::size_t n, std::vector<double>& v) {
  Nv d;
  CK(cknum(c, c[what], what, d, false, lo, hi));
  if (d.n() != 1 && d.n() != n) return ckstop(c, "`%s` must be one number, or one per stop, %d", what, sat<int>(n));
  v.assign(n, d[0]);
  if (d.n() == n) v = d.v;
  return true;
}

// .vdpos(): declination (radians) and equation of time (minutes).
inline void vdpos(double jd, double& dec, double& eq) {
  const double rad = 3.14159265358979323846 / 180;
  const double tc = (jd - 2451545) / 36525;
  double l0 = std::fmod(280.46646 + tc * (36000.76983 + 0.0003032 * tc), 360.0);
  if (l0 < 0) l0 += 360;
  const double m = 357.52911 + tc * (35999.05029 - 0.0001537 * tc);
  const double e = 0.016708634 - tc * (0.000042037 + 0.0000001267 * tc);
  const double c0 = (1.914602 - tc * (0.004817 + 0.000014 * tc)) * std::sin(rad * m) +
                    (0.019993 - 0.000101 * tc) * std::sin(2 * rad * m) + 0.000289 * std::sin(3 * rad * m);
  const double om = 125.04 - 1934.136 * tc;
  const double lam = l0 + c0 - 0.00569 - 0.00478 * std::sin(rad * om);
  const double eps =
      23 + (26 + (21.448 - tc * (46.815 + tc * (0.00059 - tc * 0.001813))) / 60) / 60 + 0.00256 * std::cos(rad * om);
  double y = std::tan(rad * eps / 2);
  y = y * y;
  eq =
      4 / rad *
      (y * std::sin(2 * rad * l0) - 2 * e * std::sin(rad * m) + 4 * e * y * std::sin(rad * m) * std::cos(2 * rad * l0) -
       0.5 * y * y * std::sin(4 * rad * l0) - 1.25 * e * e * std::sin(2 * rad * m));
  dec = std::asin(std::sin(rad * eps) * std::sin(rad * lam));
}

// .vdev(): one event in minutes UTC (NaN when not reached); st -1 when
// the sun stays above zen, 1 below, 0 otherwise.
inline double vdev(double jd, double lat, double lon, double zen, double sgn, int& st) {
  const double rad = 3.14159265358979323846 / 180;
  double m = 720 - 4 * lon, a = 0;
  for (int it = 0; it < 3; ++it) {
    double dec = 0, eq = 0;
    vdpos(jd + m / 1440, dec, eq);
    a = std::cos(rad * zen) / (std::cos(rad * lat) * std::cos(dec)) - std::tan(rad * lat) * std::tan(dec);
    const double ha = std::acos(std::min(1.0, std::max(-1.0, a))) / rad;
    m = 720 - 4 * (lon + sgn * ha) - eq;
  }
  st = a < -1 ? -1 : a > 1 ? 1 : 0;
  return std::fabs(a) > 1 ? NaN : m;
}

// Quantile type 7 of sorted x at p.
inline double q7s(const std::vector<double>& x, double p) {
  const double idx = 1 + static_cast<double>(x.size() - 1) * p;
  const std::size_t lo = sat<std::size_t>(std::floor(idx)), hi = sat<std::size_t>(std::ceil(idx));
  const double qs = x[lo - 1];
  if (idx > static_cast<double>(lo) && x[hi - 1] != qs) {
    const double h = idx - static_cast<double>(lo);
    return (1 - h) * qs + h * x[hi - 1];
  }
  return qs;
}

// The columns of a design that are not linear combinations of earlier
// ones (as qr() keeps them with its tolerance 1e-7).
inline std::vector<int> keep(const Mat& x, int n, int k) {
  std::vector<int> kp;
  Mat qb;
  for (int j = 0; j < k; ++j) {
    std::vector<double> v(x.begin() + sat<std::ptrdiff_t>(n * j), x.begin() + sat<std::ptrdiff_t>(n * (j + 1)));
    double n0 = 0;
    for (double a : v) n0 += a * a;
    n0 = std::sqrt(n0);
    for (std::size_t b = 0; b < kp.size(); ++b) {
      double d = 0;
      for (int i = 0; i < n; ++i) d += qb[sat<std::size_t>(i + n * sat<int>(b))] * v[sat<std::size_t>(i)];
      for (int i = 0; i < n; ++i) v[sat<std::size_t>(i)] -= d * qb[sat<std::size_t>(i + n * sat<int>(b))];
    }
    double nr = 0;
    for (double a : v) nr += a * a;
    nr = std::sqrt(nr);
    if (!(nr > 1e-7 * n0)) continue;
    kp.push_back(j);
    for (double a : v) qb.push_back(a / nr);
  }
  return kp;
}

// .vdlgt(): logistic regression by IRLS; false without a fit.
inline bool vdlgt(const Mat& x, int n, int k, const std::vector<double>& y, const std::vector<int>& cl, bool hascl,
                  std::vector<double>& b, Mat& v) {
  b.assign(sat<std::size_t>(k), 0.0);
  double dev = HUGE_VAL;
  bool ok = false;
  std::vector<double> p(sat<std::size_t>(n)), eta(sat<std::size_t>(n)), sw(sat<std::size_t>(n)), z(sat<std::size_t>(n));
  auto lin = [&](const std::vector<double>& bb, std::vector<double>& e) {
    for (int i = 0; i < n; ++i) {
      double s = 0;
      for (int j = 0; j < k; ++j) s += at2(x, n, i, j) * bb[sat<std::size_t>(j)];
      e[sat<std::size_t>(i)] = s;
    }
  };
  auto plg = [](double e) {
    return 1 / (1 + std::exp(-e));
  };
  for (int it = 0; it < 50; ++it) {
    lin(b, eta);
    bool big = false;
    for (double e : eta) big = big || std::fabs(e) > 30;
    if (big) break;
    for (int i = 0; i < n; ++i) {
      const std::size_t u = sat<std::size_t>(i);
      p[u] = plg(eta[u]);
      const double w = p[u] * (1 - p[u]);
      sw[u] = std::sqrt(w);
      z[u] = sw[u] * (eta[u] + (y[u] - p[u]) / w);
    }
    b = qr(x, n, k, sw).coef(z);
    lin(b, eta);
    double nw = 0;
    for (int i = 0; i < n; ++i) {
      const std::size_t u = sat<std::size_t>(i);
      p[u] = plg(eta[u]);
      nw += y[u] == 1 ? std::log(p[u]) : std::log1p(-p[u]);
    }
    nw *= -2;
    ok = std::fabs(nw - dev) / (std::fabs(nw) + 0.1) < 1e-10;
    dev = nw;
    if (ok) break;
  }
  lin(b, eta);
  bool big = false;
  for (double e : eta) big = big || std::fabs(e) > 15;
  if (!ok || !std::isfinite(dev) || big) return false;
  for (int i = 0; i < n; ++i)
    sw[sat<std::size_t>(i)] = std::sqrt(p[sat<std::size_t>(i)] * (1 - p[sat<std::size_t>(i)]));
  v = qr(x, n, k, sw).cov();
  if (hascl) {
    std::map<int, std::vector<double>> u;
    for (int i = 0; i < n; ++i) {
      auto& r = u[cl[sat<std::size_t>(i)]];
      r.resize(sat<std::size_t>(k), 0.0);
      for (int j = 0; j < k; ++j)
        r[sat<std::size_t>(j)] += at2(x, n, i, j) * (y[sat<std::size_t>(i)] - p[sat<std::size_t>(i)]);
    }
    const double q = static_cast<double>(u.size());
    Mat m(sat<std::size_t>(k * k), 0.0);
    for (const auto& e : u) {
      for (int a = 0; a < k; ++a) {
        for (int bb = 0; bb < k; ++bb)
          m[sat<std::size_t>(a + k * bb)] += e.second[sat<std::size_t>(a)] * e.second[sat<std::size_t>(bb)];
      }
    }
    Mat w(sat<std::size_t>(k * k), 0.0);
    for (int a = 0; a < k; ++a) {
      for (int bb = 0; bb < k; ++bb) {
        double s = 0;
        for (int r = 0; r < k; ++r) {
          for (int t = 0; t < k; ++t) s += at2(v, k, a, r) * at2(m, k, r, t) * at2(v, k, t, bb);
        }
        w[sat<std::size_t>(a + k * bb)] = s * (q / (q - 1));
      }
    }
    v = w;
  }
  return true;
}

// Indicator columns of the labels of `what` but the first (.vdind()).
inline bool vdind(Ctx& c, const Val& o, const char* pre, const char* what, std::size_t n,
                  const std::vector<std::size_t>& use, std::vector<std::vector<double>>& cols,
                  std::vector<std::string>& nm) {
  if (alen(o) != n) return ckstop(c, "`%s` must have one value per stop, %d", what, sat<int>(n));
  Val sub = varr();
  for (std::size_t i : use) sub.a.push_back(o.t == Val::ARR ? o.a[i] : o);
  Lb L;
  CK(eblab(c, sub, what, L));
  for (std::size_t l = 1; l < L.lev.size(); ++l) {
    std::vector<double> z(use.size());
    for (std::size_t i = 0; i < use.size(); ++i) z[i] = L.code[i] == sat<int>(l) ? 1 : 0;
    cols.push_back(z);
    nm.push_back(pre + L.lev[l]);
  }
  return true;
}

bool vodprp(Ctx& c, Val& out) {
  int wn = 0;
  CK(ckarg(c, "win", {"evening", "morning"}, wn));
  const bool morn = wn == 1;
  double lv = 0.95;
  CK(lvl(c, lv));
  bool drop = true, dow = false;
  CK(flagj(c, "drop", true, drop));
  CK(flagj(c, "dow", false, dow));
  Nv zv, kv;
  CK(cknumd(c, "zen", 96, zv, 90.834, 108));
  CK(cknumd(c, "k", 5, kv, 3, 7, false, true));
  const double zen = zv[0];
  const int kn = sat<int>(kv[0]);
  // .vdin()
  std::vector<double> days;
  CK(vddate(c, days));
  const std::size_t n = days.size();
  std::vector<double> tm;
  CK(vdtime(c, n, tm));
  std::vector<std::string> gs;
  std::vector<char> gna;
  const Val& go = c["grp"];
  if (alen(go) != n || go.t == Val::OBJ || !labna(go, gs, gna)) {
    return ckstop(c, "`grp` must be labels, one per stop, %d", sat<int>(n));
  }
  std::vector<double> lat, lon, tz;
  CK(vdone(c, "lat", -90, 90, n, lat));
  CK(vdone(c, "lon", -180, 180, n, lon));
  if (c.has("tz")) {
    bool lg = false;
    if (jcls(c["tz"], lg) != nullptr && !lg) {
      return ckstop(c, "`tz` must be offsets from UTC in hours, or one time zone name of OlsonNames()");
    }
    CK(vdone(c, "tz", -14, 14, n, tz));
  } else {
    tz.assign(n, 0.0);
  }
  // .vdsun(), .vdcls()
  std::vector<double> ev[4];
  std::vector<int> sh(n), stw(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double jd = days[i] + 2440587.5;
    int s0 = 0, s1 = 0, s2 = 0, s3 = 0;
    const double r = vdev(jd, lat[i], lon[i], 90.833, 1, s0), s = vdev(jd, lat[i], lon[i], 90.833, -1, s1),
                 a = vdev(jd, lat[i], lon[i], zen, 1, s2), b = vdev(jd, lat[i], lon[i], zen, -1, s3);
    const double e4[4] = {r, s, a, b};
    for (int q = 0; q < 4; ++q) ev[q].push_back(std::isnan(e4[q]) || std::isnan(days[i]) ? NA : e4[q] / 60 + tz[i]);
    sh[i] = s1;
    stw[i] = s3;
  }
  std::vector<double> tw(n), su(n);
  double lo = HUGE_VAL, hi = -HUGE_VAL;
  for (std::size_t i = 0; i < n; ++i) {
    tw[i] = morn ? std::max(ev[2][i], 0.0) : std::min(ev[3][i], 24.0);
    su[i] = morn ? std::max(ev[0][i], 0.0) : std::min(ev[1][i], 24.0);
    if (std::isnan(ev[morn ? 2 : 3][i])) tw[i] = NaN;
    if (std::isnan(ev[morn ? 0 : 1][i])) su[i] = NaN;
    if (!std::isnan(tw[i])) {
      lo = std::min(lo, tw[i]);
      hi = std::max(hi, tw[i]);
    }
  }
  const bool nowin = !std::isfinite(lo);
  if (nowin) lo = hi = NA;
  const double sg = morn ? -1 : 1;
  // light: 0 day, 1 night, 2 twilight, 3 outside, -1 missing
  std::vector<int> lt(n);
  std::vector<char> ok(n), none(n);
  for (std::size_t i = 0; i < n; ++i) {
    ok[i] = !std::isnan(days[i]) && !std::isnan(tm[i]) && !gna[i];
    none[i] = std::isnan(tw[i]);
    int v = -1;
    if (!std::isnan(tm[i]) && !std::isnan(days[i])) {
      const bool dk = std::isnan(tw[i]) ? stw[i] == 1 : sg * (tm[i] - tw[i]) >= 0;
      const bool dy = std::isnan(su[i]) ? sh[i] == -1 : sg * (tm[i] - su[i]) <= 0;
      v = dk ? 1 : dy ? 0 : drop ? 2 : 0;
      if (nowin || tm[i] < lo || tm[i] > hi) v = 3;
    } else if (nowin) {
      v = 3;
    }
    lt[i] = ok[i] ? v : -1;
  }
  std::vector<std::size_t> use;
  for (std::size_t i = 0; i < n; ++i) {
    if (lt[i] == 0 || lt[i] == 1) use.push_back(i);
  }
  const std::size_t nu = use.size();
  std::vector<double> dark(nu);
  double nlight = 0, ndark = 0, ntw = 0, nout = 0, nmiss = 0, nnod = 0, nm0 = 0, ntm = 0;
  for (std::size_t j = 0; j < nu; ++j) {
    dark[j] = lt[use[j]] == 1;
    (dark[j] != 0 ? ndark : nlight) += 1;
  }
  for (std::size_t i = 0; i < n; ++i) {
    ntw += lt[i] == 2;
    nout += lt[i] == 3;
    nmiss += !ok[i];
    nnod += none[i] && ok[i];
    if (!std::isnan(tm[i])) {
      ntm += 1;
      nm0 += tm[i] == 0;
    }
  }
  const double wv[11] = {lo,    hi,   static_cast<double>(n),  static_cast<double>(nu), nlight, ndark, ntw, nout,
                         nmiss, nnod, ntm > 0 ? nm0 / ntm : NA};
  const char* wnm[11] = {"lo", "hi", "n", "kept", "light", "dark", "twil", "outside", "miss", "nodusk", "midn"};
  out = vobj();
  put(out, "win", nvec(11, wnm, wv));
  if (!nu) {
    put(out, "tab", Val());
    put(out, "or", Val());
  } else {
    // .vdgrp()
    Val gsub = varr();
    for (std::size_t i : use) gsub.a.push_back(vstr(gs[i]));
    Lb G;
    CK(eblab(c, gsub, "grp", G));
    const int ng = sat<int>(G.lev.size());
    int r = 0;
    if (c.has("ref")) {
      const Val& ro = c["ref"];
      const Val* e = ro.t == Val::ARR && ro.a.size() == 1 ? &ro.a[0] : &ro;
      std::string s;
      const auto it = lab(*e, s) ? std::find(G.lev.begin(), G.lev.end(), s) : G.lev.end();
      if (it == G.lev.end()) {
        std::string all;
        for (std::size_t q = 0; q < G.lev.size(); ++q) all += (q ? ", " : "") + G.lev[q];
        return ckstop(c, "`ref` must be one of the groups in the window: %s", all.c_str());
      }
      r = sat<int>(it - G.lev.begin());
    }
    std::vector<double> dy(sat<std::size_t>(ng), 0.0), nt(sat<std::size_t>(ng), 0.0);
    for (std::size_t j = 0; j < nu; ++j) (dark[j] != 0 ? nt : dy)[sat<std::size_t>(G.code[j])] += 1;
    // .vdx()
    std::vector<double> ut(nu);
    for (std::size_t j = 0; j < nu; ++j) ut[j] = tm[use[j]];
    std::vector<double> srt = ut;
    std::sort(srt.begin(), srt.end());
    static const double pr[5][7] = {{0.1, 0.5, 0.9},
                                    {0.05, 0.35, 0.65, 0.95},
                                    {0.05, 0.275, 0.5, 0.725, 0.95},
                                    {0.05, 0.23, 0.41, 0.59, 0.77, 0.95},
                                    {0.025, 0.1833, 0.3417, 0.5, 0.6583, 0.8167, 0.975}};
    std::vector<double> kt;
    for (int q = 0; q < kn; ++q) kt.push_back(q7s(srt, pr[kn - 3][q]));
    // the quantiles are in order: duplicated knots are adjacent
    bool nosp = false;
    for (int q = 1; q < kn; ++q) nosp = nosp || kt[sat<std::size_t>(q)] == kt[sat<std::size_t>(q - 1)];
    std::vector<std::vector<double>> zc;
    std::vector<std::string> zn;
    if (!nosp) {
      auto p3 = [](double u) {
        u = std::max(u, 0.0);
        return u * u * u;
      };
      zc.push_back(ut);
      for (int j = 0; j < kn - 2; ++j) {
        std::vector<double> z(nu);
        const double tk = kt[sat<std::size_t>(kn - 1)], tk1 = kt[sat<std::size_t>(kn - 2)],
                     tj = kt[sat<std::size_t>(j)], t1 = kt[0];
        for (std::size_t i = 0; i < nu; ++i) {
          z[i] =
              (p3(ut[i] - tj) - p3(ut[i] - tk1) * (tk - tj) / (tk - tk1) + p3(ut[i] - tk) * (tk1 - tj) / (tk - tk1)) /
              ((tk - t1) * (tk - t1));
        }
        zc.push_back(z);
      }
      for (std::size_t j = 0; j < zc.size(); ++j) zn.push_back("time" + std::to_string(j + 1));
    }
    if (dow) {
      static const char* wd[7] = {"Sun", "Mon", "Tue", "Wed", "Thu", "Fri", "Sat"};
      Val dv = varr();
      for (std::size_t j = 0; j < nu; ++j) {
        const double w = std::fmod(days[use[j]] + 4, 7.0);
        dv.a.push_back(vstr(wd[sat<int>(w < 0 ? w + 7 : w)]));
      }
      std::vector<std::size_t> all(nu);
      for (std::size_t j = 0; j < nu; ++j) all[j] = j;
      CK(vdind(c, dv, "dow:", "dow", nu, all, zc, zn));
    }
    if (c.has("by")) CK(vdind(c, c["by"], "by:", "by", n, use, zc, zn));
    if (c.has("x")) {
      const Val& xo = c["x"];
      std::vector<std::vector<double>> xc;
      std::vector<std::string> xn;
      bool bad = false;
      if (xo.t == Val::OBJ) {
        for (std::size_t j = 0; j < xo.a.size(); ++j) {
          Dv d;
          bad = bad || readd(xo.a[j], d) != NUM;
          xc.push_back(d.v);
          xn.push_back(xo.k[j]);
        }
      } else if (xo.t == Val::ARR && !xo.a.empty() && xo.a[0].t == Val::ARR) {
        for (const Val& row : xo.a) {
          Dv d;
          bad = bad || readd(row, d) != NUM || (!xc.empty() && d.n() != xc.size());
          if (bad) break;
          if (xc.empty()) xc.resize(d.n());
          for (std::size_t j = 0; j < d.n(); ++j) xc[j].push_back(d[j]);
        }
        for (std::size_t j = 0; j < xc.size(); ++j) xn.push_back("x" + std::to_string(j + 1));
      } else {
        Dv d;
        bad = readd(xo, d) != NUM;
        xc.push_back(d.v);
        xn.push_back("x1");
      }
      for (const auto& v : xc) {
        bad = bad || v.size() != n;
        for (std::size_t j = 0; !bad && j < nu; ++j) bad = std::isnan(v[use[j]]);
      }
      if (bad || xc.empty()) return ckstop(c, "`x` must be numeric with a row per stop and no missing value");
      for (std::size_t j = 0; j < xc.size(); ++j) {
        std::vector<double> z(nu);
        for (std::size_t i = 0; i < nu; ++i) z[i] = xc[j][use[i]];
        zc.push_back(z);
        zn.push_back(xn[j]);
      }
    }
    std::vector<int> cl;
    const bool hascl = c.has("clus");
    if (hascl) {
      const Val& co = c["clus"];
      if (alen(co) != n) return ckstop(c, "`clus` must have one value per stop, %d", sat<int>(n));
      Val sub = varr();
      for (std::size_t i : use) sub.a.push_back(co.t == Val::ARR ? co.a[i] : co);
      Lb L;
      CK(eblab(c, sub, "clus", L));
      cl = L.code;
    }
    // .vdor()
    const double zq = qnorm(1 - (1 - lv) / 2);
    std::vector<double> raw(sat<std::size_t>(ng)), rlo(raw), rhi(raw), adj(sat<std::size_t>(ng), NA), alo(adj),
        ahi(adj), bb(adj), bse(adj), bp(adj), bn(adj);
    const double dr = dy[sat<std::size_t>(r)], nr0 = nt[sat<std::size_t>(r)];
    for (int g = 0; g < ng; ++g) {
      const std::size_t u = sat<std::size_t>(g);
      const double rw = (dy[u] / dr) / (nt[u] / nr0);
      const double rs = std::sqrt(1 / dy[u] + 1 / dr + 1 / nt[u] + 1 / nr0);
      const bool bad = !std::isfinite(rs) || !std::isfinite(rw) || rw == 0;
      raw[u] = std::isfinite(rw) ? rw : NA;
      const double s = bad ? NA : rs;
      rlo[u] = g == r || std::isnan(s) || std::isnan(raw[u]) ? NA : raw[u] * std::exp(-zq * s);
      rhi[u] = g == r || std::isnan(s) || std::isnan(raw[u]) ? NA : raw[u] * std::exp(zq * s);
    }
    if (nosp) {
      c.warn.push_back("vodprp: the clock times in the window are too few for the knots: no adjusted ratio.");
    } else {
      for (int g = 0; g < ng; ++g) {
        if (g == r) continue;
        std::vector<std::size_t> s;
        for (std::size_t j = 0; j < nu; ++j) {
          if (G.code[j] == g || G.code[j] == r) s.push_back(j);
        }
        const int m = sat<int>(s.size());
        const int k0 = 2 + sat<int>(zc.size());
        Mat x(sat<std::size_t>(m * k0));
        for (int i = 0; i < m; ++i) {
          x[sat<std::size_t>(i)] = 1;
          x[sat<std::size_t>(i + m)] = dark[s[sat<std::size_t>(i)]];
          for (std::size_t j = 0; j < zc.size(); ++j)
            x[sat<std::size_t>(i + m * (2 + sat<int>(j)))] = zc[j][s[sat<std::size_t>(i)]];
        }
        const std::vector<int> kp = keep(x, m, k0);
        Mat xk;
        for (int j : kp)
          xk.insert(xk.end(), x.begin() + sat<std::ptrdiff_t>(m * j), x.begin() + sat<std::ptrdiff_t>(m * (j + 1)));
        bn[sat<std::size_t>(g)] = m;
        const auto di = std::find(kp.begin(), kp.end(), 1);
        std::vector<double> yv(sat<std::size_t>(m)), b;
        std::vector<int> cs;
        for (int i = 0; i < m; ++i) {
          yv[sat<std::size_t>(i)] = G.code[s[sat<std::size_t>(i)]] == g;
          if (hascl) cs.push_back(cl[s[sat<std::size_t>(i)]]);
        }
        Mat v;
        if (di == kp.end() || !vdlgt(xk, m, sat<int>(kp.size()), yv, cs, hascl, b, v)) {
          c.warn.push_back("vodprp: no adjusted ratio for group " + G.lev[sat<std::size_t>(g)] +
                           " (separation, or darkness does not vary).");
          continue;
        }
        const int i = sat<int>(di - kp.begin());
        const double se = std::sqrt(at2(v, sat<int>(kp.size()), i, i)), be = b[sat<std::size_t>(i)];
        const std::size_t u = sat<std::size_t>(g);
        adj[u] = std::exp(-be);
        alo[u] = std::exp(-be - zq * se);
        ahi[u] = std::exp(-be + zq * se);
        bb[u] = be;
        bse[u] = se;
        bp[u] = 2 * clab_pnorm(-std::fabs(be / se));
      }
    }
    Frame tb;
    tb.num("day", dy);
    tb.num("night", nt);
    put(out, "tab", tb.o);
    std::vector<int> rf(sat<std::size_t>(ng), 0);
    rf[sat<std::size_t>(r)] = 1;
    Frame o;
    o.str("group", G.lev);
    o.lgl("ref", rf.data(), rf.size());
    o.num("raw", raw);
    o.num("rlo", rlo);
    o.num("rhi", rhi);
    o.num("adj", adj);
    o.num("lo", alo);
    o.num("hi", ahi);
    o.num("b", bb);
    o.num("se", bse);
    o.num("p", bp);
    o.num("n", bn);
    put(out, "or", o.o);
    Frame st;
    const char* ln[4] = {"day", "night", "twilight", "outside"};
    Val lv2 = varr();
    for (std::size_t i = 0; i < n; ++i) lv2.a.push_back(lt[i] < 0 ? Val() : vstr(ln[lt[i]]));
    st.num("rise", ev[0]);
    st.num("set", ev[1]);
    st.num("dawn", ev[2]);
    st.num("dusk", ev[3]);
    st.add("light", lv2);
    put(out, "stops", st.o);
    put(out, "knots", nosp ? Val() : vauto(kt));
    put(out, "level", vnum(lv));
    return true;
  }
  Frame st;
  const char* ln[4] = {"day", "night", "twilight", "outside"};
  Val lv2 = varr();
  for (std::size_t i = 0; i < n; ++i) lv2.a.push_back(lt[i] < 0 ? Val() : vstr(ln[lt[i]]));
  st.num("rise", ev[0]);
  st.num("set", ev[1]);
  st.num("dawn", ev[2]);
  st.num("dusk", ev[3]);
  st.add("light", lv2);
  put(out, "stops", st.o);
  put(out, "knots", Val());
  put(out, "level", vnum(lv));
  return true;
}

}  // namespace pl
