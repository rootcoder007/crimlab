// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// mnlogt(), mlvlgt() and qntreg() (R/mnlogt.R, R/mlvlgt.R, R/qntreg.R) for
// clab_jrun(): the checks in the order and words of R, and the same
// arithmetic. Matrices are column-major. A factor reaches this entry as
// its labels, so the levels of a text column are in the order of its
// bytes (R: sort(method = "radix")), which is also R's order for text.

namespace vr {
namespace md {

using Vec = std::vector<double>;
using Strs = std::vector<std::string>;
using Ix = std::vector<std::size_t>;

inline double nan2na(double x) { return std::isnan(x) ? NA : x; }

// ---- linear algebra ----

// The lower Cholesky factor of the symmetric a (p x p); false when a is
// not positive definite.
inline bool chol(const Vec &a, std::size_t p, Vec &l) {
  l.assign(p * p, 0.0);
  for (std::size_t j = 0; j < p; ++j) {
    double d = a[j * p + j];
    for (std::size_t k = 0; k < j; ++k) d -= l[k * p + j] * l[k * p + j];
    if (!(d > 0) || !std::isfinite(d)) return false;
    d = std::sqrt(d);
    l[j * p + j] = d;
    for (std::size_t i = j + 1; i < p; ++i) {
      double s = a[j * p + i];
      for (std::size_t k = 0; k < j; ++k) s -= l[k * p + i] * l[k * p + j];
      l[j * p + i] = s / d;
    }
  }
  return true;
}
// The solution of (L L') x = b.
inline Vec csolve(const Vec &l, std::size_t p, Vec b) {
  for (std::size_t i = 0; i < p; ++i) {
    for (std::size_t k = 0; k < i; ++k) b[i] -= l[k * p + i] * b[k];
    b[i] /= l[i * p + i];
  }
  for (std::size_t i = p; i-- > 0;) {
    for (std::size_t k = i + 1; k < p; ++k) b[i] -= l[i * p + k] * b[k];
    b[i] /= l[i * p + i];
  }
  return b;
}
// (L L')^-1.
inline Vec cinv(const Vec &l, std::size_t p) {
  Vec v(p * p, 0.0);
  for (std::size_t j = 0; j < p; ++j) {
    Vec e(p, 0.0);
    e[j] = 1.0;
    e = csolve(l, p, e);
    for (std::size_t i = 0; i < p; ++i) v[j * p + i] = e[i];
  }
  return v;
}
// The inverse of the general a (p x p) by elimination with row pivoting;
// false when a is singular or holds a value that is not finite.
inline bool ginv(Vec a, std::size_t p, Vec &out) {
  out.assign(p * p, 0.0);
  for (std::size_t i = 0; i < p; ++i) out[i * p + i] = 1.0;
  for (double x : a) {
    if (!std::isfinite(x)) return false;
  }
  for (std::size_t k = 0; k < p; ++k) {
    std::size_t r = k;
    for (std::size_t i = k + 1; i < p; ++i) {
      if (std::fabs(a[k * p + i]) > std::fabs(a[k * p + r])) r = i;
    }
    if (a[k * p + r] == 0.0) return false;
    if (r != k) {
      for (std::size_t j = 0; j < p; ++j) {
        std::swap(a[j * p + k], a[j * p + r]);
        std::swap(out[j * p + k], out[j * p + r]);
      }
    }
    const double d = a[k * p + k];
    for (std::size_t j = 0; j < p; ++j) {
      a[j * p + k] /= d;
      out[j * p + k] /= d;
    }
    for (std::size_t i = 0; i < p; ++i) {
      if (i == k) continue;
      const double f = a[k * p + i];
      if (f == 0.0) continue;
      for (std::size_t j = 0; j < p; ++j) {
        a[j * p + i] -= f * a[j * p + k];
        out[j * p + i] -= f * out[j * p + k];
      }
    }
  }
  return true;
}
// a (r x k) times b (k x c).
inline Vec mmul(const Vec &a, std::size_t r, std::size_t k, const Vec &b, std::size_t c) {
  Vec o(r * c, 0.0);
  for (std::size_t j = 0; j < c; ++j) {
    for (std::size_t m = 0; m < k; ++m) {
      const double f = b[j * k + m];
      if (f == 0.0) continue;
      for (std::size_t i = 0; i < r; ++i) o[j * r + i] += a[m * r + i] * f;
    }
  }
  return o;
}
// g'Vg for the symmetric v (q x q).
inline double qform(const Vec &g, const Vec &v) {
  const std::size_t q = g.size();
  double s = 0.0;
  for (std::size_t j = 0; j < q; ++j) {
    double t = 0.0;
    for (std::size_t i = 0; i < q; ++i) t += v[j * q + i] * g[i];
    s += t * g[j];
  }
  return s;
}
// The columns of x (n x p), taken in order, that are independent of those
// kept before them (what remains after projecting them out is at least
// 1e-7 of the column's length, as R's qr()); the others in bad.
inline Ix indep(const Vec &x, std::size_t n, std::size_t p, Ix &bad) {
  Ix keep;
  std::vector<Vec> q;
  bad.clear();
  for (std::size_t j = 0; j < p; ++j) {
    Vec v(x.begin() + sat<std::ptrdiff_t>(j * n), x.begin() + sat<std::ptrdiff_t>((j + 1) * n));
    double n0 = 0.0;
    for (double e : v) n0 += e * e;
    n0 = std::sqrt(n0);
    for (int pass = 0; pass < 2; ++pass) {
      for (const Vec &u : q) {
        double d = 0.0;
        for (std::size_t i = 0; i < n; ++i) d += u[i] * v[i];
        for (std::size_t i = 0; i < n; ++i) v[i] -= d * u[i];
      }
    }
    double n1 = 0.0;
    for (double e : v) n1 += e * e;
    n1 = std::sqrt(n1);
    if (!(n1 > 1e-7 * n0) || n0 == 0.0) {
      bad.push_back(j);
      continue;
    }
    for (double &e : v) e /= n1;
    q.push_back(v);
    keep.push_back(j);
  }
  return keep;
}

// ---- the design (.mdlx(), .mdlbld(), .mdlat(), .mdlrk(), .mdlw()) ----

struct Ds {
  std::size_t n = 0, p = 0;
  Vec X;
  Strs nm, var;
  std::vector<int> asg;
  std::vector<char> fac, isf;
  std::vector<Strs> xl;
};

// The columns of a data frame or numeric matrix argument: names and
// arrays; false when it is neither, or not of n rows.
inline bool xcols(const Val &o, std::size_t n, Strs &nm, std::vector<Val> &col) {
  nm.clear();
  col.clear();
  if (o.t == Val::OBJ) {
    for (std::size_t j = 0; j < o.a.size(); ++j) {
      const Val a = ax::asarr(o.a[j]);
      if (o.a[j].t == Val::OBJ || o.a[j].t == Val::NUL || a.a.size() != n) return false;
      for (const Val &e : a.a) {
        if (e.t == Val::ARR || e.t == Val::OBJ) return false;
      }
      nm.push_back(o.k[j]);
      col.push_back(a);
    }
    return true;
  }
  if (o.t != Val::ARR || o.a.size() != n || n == 0 || o.a[0].t != Val::ARR) return false;
  const std::size_t k = o.a[0].a.size();
  for (const Val &r : o.a) {
    if (r.t != Val::ARR || r.a.size() != k) return false;
    for (const Val &e : r.a) {
      double x = 0.0;
      if (!(e.t == Val::NUM || e.t == Val::BOOL || e.t == Val::NUL || snum(e, x))) return false;
    }
  }
  for (std::size_t j = 0; j < k; ++j) {
    Val a = varr();
    for (const Val &r : o.a) a.a.push_back(r.a[j]);
    nm.push_back("V" + std::to_string(j + 1));
    col.push_back(a);
  }
  return true;
}

// .mdlbld(): the design of the columns col named nm; with lev, the levels
// of a fit (xl, isf) are used, else they are found.
inline bool build(Ctx &c, const Strs &nm, const std::vector<Val> &col, std::size_t n, const char *what,
                  const Ds *lev, Ds &d) {
  d = Ds();
  d.n = n;
  d.var = nm;
  std::vector<Vec> cols;
  cols.push_back(Vec(n, 1.0));
  d.nm.push_back("(Intercept)");
  d.asg.push_back(0);
  d.fac.push_back(0);
  for (std::size_t j = 0; j < col.size(); ++j) {
    const Val &a = col[j];
    const bool txt = lev != nullptr ? lev->isf[j] != 0 : std::strcmp(ax::ccls(a), "character") == 0;
    Strs l;
    if (!txt) {
      Vec v(n);
      bool ok = std::strcmp(ax::ccls(a), "character") != 0;
      for (std::size_t i = 0; ok && i < n; ++i) {
        v[i] = ax::nv(a.a[i]);
        ok = std::isfinite(v[i]);
      }
      if (!ok) {
        return ckstop(c, "column `%s` of `%s` must be finite numbers%s", nm[j].c_str(), what,
                      std::strcmp(what, "x") == 0 ? ", text, logicals or a factor" : "");
      }
      cols.push_back(v);
      d.nm.push_back(nm[j]);
      d.asg.push_back(sat<int>(j + 1));
      d.fac.push_back(0);
    } else {
      Strs s = ax::coll(a);
      if (lev != nullptr) {
        l = lev->xl[j];
      } else {
        l = s;
        std::sort(l.begin(), l.end());
        l.erase(std::unique(l.begin(), l.end()), l.end());
      }
      bool ok = true;
      for (std::size_t i = 0; i < n; ++i) ok = ok && !ax::vna(a.a[i]) && ax::has(l, s[i]);
      if (!ok) {
        return ckstop(c, "column `%s` of `%s` must be one of %s", nm[j].c_str(), what, ax::join(l, ", ").c_str());
      }
      for (std::size_t u = 1; u < l.size(); ++u) {
        Vec v(n);
        for (std::size_t i = 0; i < n; ++i) v[i] = s[i] == l[u] ? 1.0 : 0.0;
        cols.push_back(v);
        d.nm.push_back(nm[j] + l[u]);
        d.asg.push_back(sat<int>(j + 1));
        d.fac.push_back(1);
      }
    }
    d.xl.push_back(l);
    d.isf.push_back(txt ? 1 : 0);
  }
  d.p = cols.size();
  for (std::size_t i = 0; i < d.p; ++i) {
    for (std::size_t j = 0; j < i; ++j) {
      if (d.nm[i] == d.nm[j]) return ckstop(c, "`%s` gives two columns named %s", what, d.nm[i].c_str());
    }
  }
  d.X.assign(n * d.p, 0.0);
  for (std::size_t j = 0; j < d.p; ++j) std::copy(cols[j].begin(), cols[j].end(), d.X.begin() + sat<std::ptrdiff_t>(j * n));
  return true;
}

// .mdlx(): the design of the argument x (a data frame or numeric matrix
// of n rows).
inline bool design(Ctx &c, const Val &o, std::size_t n, Ds &d) {
  Strs nm;
  std::vector<Val> col;
  if (!xcols(o, n, nm, col)) {
    return ckstop(c, "`x` must be a data frame or numeric matrix with %d row(s)", sat<int>(n));
  }
  for (std::size_t j = 0; j < nm.size(); ++j) {
    if (nm[j].empty()) nm[j] = "x" + std::to_string(j + 1);
  }
  for (std::size_t i = 0; i < nm.size(); ++i) {
    for (std::size_t j = 0; j < i; ++j) {
      if (nm[i] == nm[j]) return ckstop(c, "`x` has two columns named %s", nm[i].c_str());
    }
  }
  return build(c, nm, col, n, "x", nullptr, d);
}

// .mdlat(): the design at the profiles of `at`; np its rows.
inline bool atx(Ctx &c, const Ds &ds, Ds &a) {
  Val d;
  CK(ax::dat(c, c["at"], "at", d));
  Strs miss;
  for (const std::string &v : ds.var) {
    if (ax::fc(d, v) == nullptr) miss.push_back(v);
  }
  if (!miss.empty()) return ckstop(c, "`at` has no column for %s", ax::join(miss, ", ").c_str());
  std::vector<Val> col;
  for (const std::string &v : ds.var) {
    col.push_back(*ax::fc(d, v));
    for (const Val &e : col.back().a) {
      if (ax::vna(e)) return ckstop(c, "`at` has missing values");
    }
  }
  return build(c, ds.var, col, ax::nr(d), "at", &ds, a);
}

// .mdlrk(): refuses a design that is not of full column rank.
inline bool fullrk(Ctx &c, const Ds &d) {
  Ix bad;
  indep(d.X, d.n, d.p, bad);
  if (bad.empty()) return true;
  Strs s;
  for (std::size_t j : bad) s.push_back(d.nm[j]);
  return ckstop(c, "column(s) %s of the design: constant, or a combination of the others", ax::join(s, ", ").c_str());
}

// .mdlw(): the weights o (null: 1 for every row).
inline bool wts(Ctx &c, const Val &o, std::size_t n, Vec &w) {
  if (o.t == Val::NUL) {
    w.assign(n, 1.0);
    return true;
  }
  Nv d;
  CK(cknum(c, o, "w", d, false, 0));
  if (d.n() != n) return ckstop(c, "`w` must have one value per row");
  bool any = false;
  for (double x : d.v) any = any || x > 0;
  if (!any) return ckstop(c, "`w` is 0 throughout");
  w = d.v;
  return true;
}

// The rows keep of the design.
inline void rowsel(Ds &d, const Ix &keep) {
  Vec x(keep.size() * d.p);
  for (std::size_t j = 0; j < d.p; ++j) {
    for (std::size_t i = 0; i < keep.size(); ++i) x[j * keep.size() + i] = d.X[j * d.n + keep[i]];
  }
  d.X = x;
  d.n = keep.size();
}

// The level of the intervals (.xpopen()).
inline bool lvl(Ctx &c, double &v) { return trlopen(c, "level", 0.95, v); }

// The sorted distinct labels of a column, numbers in their order, text
// in the order of its bytes, FALSE before TRUE; lab the label of each row.
inline Strs levels(const Val &a, Strs &lab) {
  lab = ax::coll(a);
  const std::size_t n = lab.size();
  Ix o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  if (std::strcmp(ax::ccls(a), "character") == 0) {
    std::stable_sort(o.begin(), o.end(), [&](std::size_t i, std::size_t j) { return lab[i] < lab[j]; });
  } else {
    Vec v(n);
    for (std::size_t i = 0; i < n; ++i) v[i] = ax::nv(a.a[i]);
    std::stable_sort(o.begin(), o.end(), [&](std::size_t i, std::size_t j) { return v[i] < v[j]; });
  }
  Strs l;
  for (std::size_t i : o) {
    if (l.empty() || l.back() != lab[i]) l.push_back(lab[i]);
  }
  return l;
}

// A vector of text as R writes it outside a data frame.
inline Val vnote(const Strs &s) { return unbox(vstrs(s)); }

// ---- mnlogt() ----

struct Pr {
  Vec p, lp;
};
// .mnlp(): the probabilities and their logs (n x K, the reference first)
// at the coefficients b (p x J).
inline Pr mprob(const Vec &X, std::size_t n, std::size_t p, const Vec &b, std::size_t J) {
  const std::size_t K = J + 1;
  Vec e(n * K, 0.0);
  for (std::size_t a = 0; a < J; ++a) {
    for (std::size_t m = 0; m < p; ++m) {
      const double f = b[a * p + m];
      for (std::size_t i = 0; i < n; ++i) e[(a + 1) * n + i] += X[m * n + i] * f;
    }
  }
  Pr r;
  r.p.assign(n * K, 0.0);
  r.lp.assign(n * K, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    double mx = e[i];
    for (std::size_t k = 1; k < K; ++k) mx = e[k * n + i] > mx ? e[k * n + i] : mx;
    double s = 0.0;
    for (std::size_t k = 0; k < K; ++k) s += std::exp(e[k * n + i] - mx);
    const double ls = std::log(s);
    for (std::size_t k = 0; k < K; ++k) {
      r.lp[k * n + i] = e[k * n + i] - mx - ls;
      r.p[k * n + i] = std::exp(r.lp[k * n + i]);
    }
  }
  return r;
}
inline double mll(const Pr &r, std::size_t n, const std::vector<int> &yc, const Vec &w) {
  double s = 0.0;
  for (std::size_t i = 0; i < n; ++i) s += w[i] * r.lp[sat<std::size_t>(yc[i]) * n + i];
  return s;
}
// .mnlinf(): the information, category-major.
inline Vec minf(const Vec &X, std::size_t n, std::size_t p, const Vec &P, std::size_t J, const Vec &w) {
  const std::size_t q = p * J;
  Vec A(q * q, 0.0), f(n);
  for (std::size_t a = 0; a < J; ++a) {
    for (std::size_t b = 0; b <= a; ++b) {
      for (std::size_t i = 0; i < n; ++i) {
        f[i] = w[i] * P[(a + 1) * n + i] * ((a == b ? 1.0 : 0.0) - P[(b + 1) * n + i]);
      }
      for (std::size_t u = 0; u < p; ++u) {
        for (std::size_t v = 0; v < p; ++v) {
          double s = 0.0;
          for (std::size_t i = 0; i < n; ++i) s += X[u * n + i] * f[i] * X[v * n + i];
          A[(b * p + v) * q + a * p + u] = s;
          A[(a * p + u) * q + b * p + v] = s;
        }
      }
    }
  }
  return A;
}
// The score: X'(w (1(y = k) - p_k)), category-major.
inline Vec mscore(const Vec &X, std::size_t n, std::size_t p, const Vec &P, std::size_t J, const std::vector<int> &yc,
                  const Vec &w) {
  Vec g(p * J, 0.0);
  for (std::size_t a = 0; a < J; ++a) {
    for (std::size_t m = 0; m < p; ++m) {
      double s = 0.0;
      for (std::size_t i = 0; i < n; ++i) {
        s += X[m * n + i] * w[i] * ((sat<std::size_t>(yc[i]) == a + 1 ? 1.0 : 0.0) - P[(a + 1) * n + i]);
      }
      g[a * p + m] = s;
    }
  }
  return g;
}

struct Mf {
  Vec b;
  double ll = 0;
  int iter = 0, conv = 0;
  Ix sep;
  bool sing = false;
};
// .mnlfit(): Newton-Raphson with step halving.
inline Mf mfit(const Vec &X, std::size_t n, std::size_t p, const std::vector<int> &yc, const Vec &w, std::size_t K,
               int maxit) {
  const std::size_t J = K - 1, q = p * J;
  Mf k;
  k.b.assign(q, 0.0);
  k.ll = mll(mprob(X, n, p, k.b, J), n, yc, w);
  int flat = 0;
  while (k.iter < maxit && k.conv == 0 && !k.sing && k.sep.empty()) {
    ++k.iter;
    const Pr pr = mprob(X, n, p, k.b, J);
    const Vec g = mscore(X, n, p, pr.p, J, yc, w);
    Vec L;
    if (!chol(minf(X, n, p, pr.p, J, w), q, L)) {
      k.sing = true;
      break;
    }
    const Vec s = csolve(L, q, g);
    double t = 1.0, l1 = 0.0;
    Vec b1(q);
    bool ok = false;
    for (int h = 0; h <= 30 && !ok; ++h) {
      for (std::size_t u = 0; u < q; ++u) b1[u] = k.b[u] + t * s[u];
      l1 = mll(mprob(X, n, p, b1, J), n, yc, w);
      ok = std::isfinite(l1) && l1 >= k.ll - 1e-12 * (1 + std::fabs(k.ll));
      if (!ok) t /= 2;
    }
    if (!ok) {
      b1 = k.b;
      l1 = k.ll;
    }
    double mx = 0.0;
    Vec mv(q);
    for (std::size_t u = 0; u < q; ++u) {
      mv[u] = std::fabs(b1[u] - k.b[u]) / (1 + std::fabs(k.b[u]));
      mx = mv[u] > mx ? mv[u] : mx;
    }
    if (mx <= 1e-10) {
      k.conv = 1;
    } else if (l1 - k.ll <= 1e-10 * (1 + std::fabs(k.ll)) && mx > 1e-3) {
      if (++flat >= 2) {
        for (std::size_t u = 0; u < q; ++u) {
          if (mv[u] > 1e-3) k.sep.push_back(u);
        }
      }
    } else {
      flat = 0;
    }
    k.b = b1;
    k.ll = l1;
  }
  return k;
}

// .mnlgr(): the gradient of sum_i wt_i P_ik in the coefficients.
inline Vec mgr(const Vec &X, std::size_t n, std::size_t p, const Vec &P, std::size_t J, std::size_t k, const Vec &wt) {
  Vec g(p * J, 0.0);
  for (std::size_t l = 0; l < J; ++l) {
    for (std::size_t m = 0; m < p; ++m) {
      double s = 0.0;
      for (std::size_t i = 0; i < n; ++i) {
        s += X[m * n + i] * wt[i] * P[k * n + i] * ((k == l + 1 ? 1.0 : 0.0) - P[(l + 1) * n + i]);
      }
      g[l * p + m] = s;
    }
  }
  return g;
}

// .mnlam1(): the average effect of column j on each category (est, K) and
// the gradients (K rows of q).
inline void mame1(std::size_t j, const Ds &d, const Vec &b, std::size_t J, const Vec &wn, Vec &est,
                  std::vector<Vec> &gr) {
  const std::size_t n = d.n, p = d.p, K = J + 1;
  est.assign(K, 0.0);
  gr.assign(K, Vec());
  bool bin = d.fac[j] != 0;
  if (!bin) {
    bin = true;
    for (std::size_t i = 0; i < n; ++i) bin = bin && (d.X[j * n + i] == 0.0 || d.X[j * n + i] == 1.0);
  }
  if (bin) {
    Vec X0 = d.X;
    if (d.fac[j] != 0) {
      for (std::size_t m = 0; m < p; ++m) {
        if (d.asg[m] == d.asg[j]) std::fill(X0.begin() + sat<std::ptrdiff_t>(m * n), X0.begin() + sat<std::ptrdiff_t>((m + 1) * n), 0.0);
      }
    }
    Vec X1 = X0;
    std::fill(X0.begin() + sat<std::ptrdiff_t>(j * n), X0.begin() + sat<std::ptrdiff_t>((j + 1) * n), 0.0);
    std::fill(X1.begin() + sat<std::ptrdiff_t>(j * n), X1.begin() + sat<std::ptrdiff_t>((j + 1) * n), 1.0);
    const Pr p0 = mprob(X0, n, p, b, J), p1 = mprob(X1, n, p, b, J);
    for (std::size_t k = 0; k < K; ++k) {
      for (std::size_t i = 0; i < n; ++i) est[k] += wn[i] * (p1.p[k * n + i] - p0.p[k * n + i]);
      const Vec g1 = mgr(X1, n, p, p1.p, J, k, wn), g0 = mgr(X0, n, p, p0.p, J, k, wn);
      gr[k].assign(p * J, 0.0);
      for (std::size_t u = 0; u < p * J; ++u) gr[k][u] = g1[u] - g0[u];
    }
    return;
  }
  const Pr pr = mprob(d.X, n, p, b, J);
  const Vec &P = pr.p;
  Vec bj(K, 0.0), dv(n * K);
  for (std::size_t l = 0; l < J; ++l) bj[l + 1] = b[l * p + j];
  for (std::size_t i = 0; i < n; ++i) {
    double m = 0.0;
    for (std::size_t k = 0; k < K; ++k) m += P[k * n + i] * bj[k];
    for (std::size_t k = 0; k < K; ++k) dv[k * n + i] = bj[k] - m;
  }
  for (std::size_t k = 0; k < K; ++k) {
    for (std::size_t i = 0; i < n; ++i) est[k] += wn[i] * P[k * n + i] * dv[k * n + i];
    gr[k].assign(p * J, 0.0);
    for (std::size_t l = 0; l < J; ++l) {
      double ej = 0.0;
      for (std::size_t i = 0; i < n; ++i) {
        const double dl = (k == l + 1 ? 1.0 : 0.0) - P[(l + 1) * n + i];
        const double a = wn[i] * P[k * n + i] * (dl * dv[k * n + i] - P[(l + 1) * n + i] * dv[(l + 1) * n + i]);
        for (std::size_t m = 0; m < p; ++m) gr[k][l * p + m] += d.X[m * n + i] * a;
        ej += wn[i] * P[k * n + i] * dl;
      }
      gr[k][l * p + j] += ej;
    }
  }
}

// ---- mlvlgt() ----

struct Gh {
  Vec z, lw;
};
// .mlvgh(): the nodes and the log of each weight times exp(z^2).
inline bool ghrule(Ctx &c, int nq, Gh &q) {
  const std::size_t m = sat<std::size_t>(nq);
  q.z.assign(m, 0.0);
  if (nq > 1) {
    Vec t(m), w(m);
    CK(kchk(c, clab_sargs(nq, 0, t.data(), w.data())));
    std::sort(t.begin(), t.end());
    for (std::size_t i = 0; i < m; ++i) q.z[i] = (t[i] - t[m - 1 - i]) / 2;
  }
  q.lw.assign(m, 0.0);
  for (std::size_t i = 0; i < m; ++i) {
    const double z = q.z[i];
    double a = std::pow(3.14159265358979323846, -0.25) * std::exp(-z * z / 2), b = 0.0, s = a * a;
    for (std::size_t j = 1; j < m; ++j) {
      const double dj = static_cast<double>(j);
      const double cc = z * std::sqrt(2 / dj) * a - std::sqrt((dj - 1) / dj) * b;
      b = a;
      a = cc;
      s += a * a;
    }
    q.lw[i] = -std::log(s);
  }
  return true;
}

inline double plogis(double e) { return e >= 0 ? 1 / (1 + std::exp(-e)) : std::exp(e) / (1 + std::exp(e)); }
inline double l1pexp(double e) { return (e > 0 ? e : 0.0) + std::log1p(std::exp(-std::fabs(e))); }

struct Lv {
  std::size_t n = 0, p = 0, G = 0;
  Vec y, X, w;
  Ix g;
  Strs lab;
  Vec ng;
};
struct Ev {
  double ll = 0;
  Vec g, v, sh, vk, om;
};
// .mlvmod(): the mode of each group's h(v).
inline Vec lvmode(const Vec &e0, double s, const Lv &d) {
  Vec v(d.G, 0.0), gr(d.G), h(d.G);
  for (int it = 0; it < 200; ++it) {
    std::fill(gr.begin(), gr.end(), 0.0);
    std::fill(h.begin(), h.end(), 0.0);
    for (std::size_t i = 0; i < d.n; ++i) {
      const double pr = plogis(e0[i] + s * v[d.g[i]]);
      gr[d.g[i]] += d.w[i] * (d.y[i] - pr);
      h[d.g[i]] += d.w[i] * pr * (1 - pr);
    }
    double mx = 0.0;
    for (std::size_t j = 0; j < d.G; ++j) {
      double st = (s * gr[j] - v[j]) / (-s * s * h[j] - 1);
      st = st > 2 ? 2 : (st < -2 ? -2 : st);
      v[j] -= st;
      mx = std::fabs(st) > mx ? std::fabs(st) : mx;
    }
    if (mx < 1e-13) break;
  }
  return v;
}
// .mlvev(): the log-likelihood at par = (beta, log sigma), its gradient
// (grad), and the modes, scales, nodes and posterior weights (G x nq).
inline Ev lvev(const Vec &par, const Lv &d, const Gh &q, bool grad) {
  const std::size_t n = d.n, p = d.p, G = d.G, nq = q.z.size();
  const double s = std::exp(par[p]), r2 = std::sqrt(2.0);
  Vec e0(n, 0.0);
  for (std::size_t m = 0; m < p; ++m) {
    for (std::size_t i = 0; i < n; ++i) e0[i] += d.X[m * n + i] * par[m];
  }
  Ev r;
  r.v = lvmode(e0, s, d);
  Vec pr(n), pq(n), S2(G, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    pr[i] = plogis(e0[i] + s * r.v[d.g[i]]);
    pq[i] = d.w[i] * pr[i] * (1 - pr[i]);
    S2[d.g[i]] += pq[i];
  }
  r.sh.assign(G, 0.0);
  for (std::size_t j = 0; j < G; ++j) r.sh[j] = 1 / std::sqrt(s * s * S2[j] + 1);
  r.vk.assign(G * nq, 0.0);
  Vec lk(G * nq, 0.0);
  for (std::size_t k = 0; k < nq; ++k) {
    for (std::size_t j = 0; j < G; ++j) r.vk[k * G + j] = r2 * r.sh[j] * q.z[k] + r.v[j];
    for (std::size_t i = 0; i < n; ++i) {
      const double e = e0[i] + s * r.vk[k * G + d.g[i]];
      lk[k * G + d.g[i]] += d.w[i] * (d.y[i] * e - l1pexp(e));
    }
    for (std::size_t j = 0; j < G; ++j) {
      const double v = r.vk[k * G + j];
      lk[k * G + j] += -v * v / 2 + q.lw[k] - 0.5 * std::log(2 * 3.14159265358979323846);
    }
  }
  r.om.assign(G * nq, 0.0);
  r.ll = 0.0;
  for (std::size_t j = 0; j < G; ++j) {
    double m = lk[j];
    for (std::size_t k = 1; k < nq; ++k) m = lk[k * G + j] > m ? lk[k * G + j] : m;
    double sm = 0.0;
    for (std::size_t k = 0; k < nq; ++k) sm += std::exp(lk[k * G + j] - m);
    for (std::size_t k = 0; k < nq; ++k) r.om[k * G + j] = std::exp(lk[k * G + j] - m) / sm;
    r.ll += std::log(r2 * r.sh[j]) + m + std::log(sm);
  }
  if (!std::isfinite(r.ll)) r.ll = -1e300;
  if (!grad) return r;
  Vec S3(G, 0.0), S2x(G * p, 0.0), S3x(G * p, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    const double t = pq[i] * (1 - 2 * pr[i]);
    S3[d.g[i]] += t;
    for (std::size_t m = 0; m < p; ++m) {
      S2x[m * G + d.g[i]] += pq[i] * d.X[m * n + i];
      S3x[m * G + d.g[i]] += t * d.X[m * n + i];
    }
  }
  Vec dvb(G * p), dsb(G * p), dvt(G), dst(G);
  r.g.assign(p + 1, 0.0);
  for (std::size_t j = 0; j < G; ++j) {
    const double hvv = -1 / (r.sh[j] * r.sh[j]), hvvv = -s * s * s * S3[j], sh3 = 0.5 * r.sh[j] * r.sh[j] * r.sh[j];
    dvt[j] = r.v[j] * (1 - s * s * S2[j]) / -hvv;
    dst[j] = sh3 * (-2 * s * s * S2[j] - s * s * s * r.v[j] * S3[j] + hvvv * dvt[j]);
    r.g[p] += dst[j] / r.sh[j];
    for (std::size_t m = 0; m < p; ++m) {
      dvb[m * G + j] = (-s * S2x[m * G + j]) / -hvv;
      dsb[m * G + j] = sh3 * (-s * s * S3x[m * G + j] + hvvv * dvb[m * G + j]);
      r.g[m] += dsb[m * G + j] / r.sh[j];
    }
  }
  Vec S1(G), Sx(G * p);
  for (std::size_t k = 0; k < nq; ++k) {
    std::fill(S1.begin(), S1.end(), 0.0);
    std::fill(Sx.begin(), Sx.end(), 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      const double rr = d.w[i] * (d.y[i] - plogis(e0[i] + s * r.vk[k * G + d.g[i]]));
      S1[d.g[i]] += rr;
      for (std::size_t m = 0; m < p; ++m) Sx[m * G + d.g[i]] += rr * d.X[m * n + i];
    }
    for (std::size_t j = 0; j < G; ++j) {
      const double hv = s * S1[j] - r.vk[k * G + j], o = r.om[k * G + j];
      for (std::size_t m = 0; m < p; ++m) {
        r.g[m] += o * (Sx[m * G + j] + hv * (dvb[m * G + j] + r2 * q.z[k] * dsb[m * G + j]));
      }
      r.g[p] += o * (s * r.vk[k * G + j] * S1[j] + hv * (dvt[j] + r2 * q.z[k] * dst[j]));
    }
  }
  return r;
}
// .mlvhs(): the Hessian by central differences of the gradient.
inline Vec lvhs1(const Vec &par, const Lv &d, const Gh &q, double h) {
  const std::size_t n = par.size();
  Vec H(n * n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    const double e = h * (1 + std::fabs(par[i]));
    Vec a = par, b = par;
    a[i] += e;
    b[i] -= e;
    const Vec ga = lvev(a, d, q, true).g, gb = lvev(b, d, q, true).g;
    for (std::size_t j = 0; j < n; ++j) H[i * n + j] = (ga[j] - gb[j]) / (2 * e);
  }
  Vec S(n * n);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < n; ++j) S[i * n + j] = (H[i * n + j] + H[j * n + i]) / 2;
  }
  return S;
}
inline Vec lvhs(const Vec &par, const Lv &d, const Gh &q, double h, bool rich) {
  if (!rich) return lvhs1(par, d, q, h);
  const Vec a = lvhs1(par, d, q, h / 2), b = lvhs1(par, d, q, h);
  Vec o(a.size());
  for (std::size_t i = 0; i < a.size(); ++i) o[i] = (4 * a[i] - b[i]) / 3;
  return o;
}
struct Lf {
  Vec par, H;
  double ll = 0;
  int iter = 0, conv = 0;
  bool bnd = false;
  Ev post;
};
// .mlvfit(): Newton's method on (beta, log sigma).
inline Lf lvfit(Vec par, const Lv &d, const Gh &q) {
  const std::size_t n = par.size();
  Lf k;
  Ev f = lvev(par, d, q, true);
  while (k.iter < 200 && k.conv == 0 && !k.bnd) {
    ++k.iter;
    Vec A = lvhs(par, d, q, 1e-5, false);
    for (double &x : A) x = -x;
    // .mlvstp(): the diagonal inflated until positive definite
    Vec D(n), L, Al;
    for (std::size_t i = 0; i < n; ++i) D[i] = std::fabs(A[i * n + i]) > 1e-8 ? std::fabs(A[i * n + i]) : 1e-8;
    double lam = 0.0;
    for (;;) {
      Al = A;
      for (std::size_t i = 0; i < n; ++i) Al[i * n + i] += lam * D[i];
      if (chol(Al, n, L)) break;
      lam = lam == 0.0 ? 1e-3 : 10 * lam;
      if (!std::isfinite(lam)) break;
    }
    if (!std::isfinite(lam)) break;
    const Vec s = csolve(L, n, f.g);
    double t = 1.0;
    Vec p1 = par;
    Ev f1 = f;
    bool ok = false;
    for (int h = 0; h <= 30 && !ok; ++h) {
      for (std::size_t u = 0; u < n; ++u) p1[u] = par[u] + t * s[u];
      f1 = lvev(p1, d, q, true);
      ok = f1.ll >= f.ll - 1e-12 * (1 + std::fabs(f.ll));
      if (!ok) t /= 2;
    }
    if (!ok) {
      p1 = par;
      f1 = f;
    }
    double mx = 0.0;
    for (std::size_t u = 0; u < n; ++u) {
      const double m = std::fabs(p1[u] - par[u]) / (1 + std::fabs(par[u]));
      mx = m > mx ? m : mx;
    }
    if (mx <= 1e-9) k.conv = 1;
    par = p1;
    f = f1;
    k.bnd = par[n - 1] < std::log(1e-3);
  }
  k.par = par;
  k.ll = f.ll;
  if (!k.bnd) k.H = lvhs(par, d, q, 1e-3, true);
  k.post = lvev(par, d, q, false);
  return k;
}

// ---- qntreg() ----

struct Lp {
  Vec b, r;
  Ix h;
  int iter = 0;
  bool uniq = true, ok = false;
};
// .qntlp(): the exact minimiser of sum_i rho_tau(y_i - x_i'b) by the
// simplex method of qntreg()'s help; ok false when X is not of full
// column rank or the steps do not end.
inline Lp qlp(const Vec &X, std::size_t n, std::size_t p, const Vec &y, double tau, const Ix *h0) {
  Lp o;
  if (n == 0 || p == 0) return o;
  Ix h;
  if (h0 != nullptr) {
    h = *h0;
  } else {
    // the first p independent rows: the columns of X'
    Vec xt(n * p);
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t m = 0; m < p; ++m) xt[i * p + m] = X[m * n + i];
    }
    Ix bad;
    std::vector<Vec> qv;
    for (std::size_t i = 0; i < n && h.size() < p; ++i) {
      Vec v(xt.begin() + sat<std::ptrdiff_t>(i * p), xt.begin() + sat<std::ptrdiff_t>((i + 1) * p));
      double n0 = 0.0, n1 = 0.0;
      for (double e : v) n0 += e * e;
      for (int pass = 0; pass < 2; ++pass) {
        for (const Vec &u : qv) {
          double dd = 0.0;
          for (std::size_t m = 0; m < p; ++m) dd += u[m] * v[m];
          for (std::size_t m = 0; m < p; ++m) v[m] -= dd * u[m];
        }
      }
      for (double e : v) n1 += e * e;
      if (n0 == 0.0 || !(std::sqrt(n1) > 1e-7 * std::sqrt(n0))) continue;
      for (double &e : v) e /= std::sqrt(n1);
      qv.push_back(v);
      h.push_back(i);
    }
    if (h.size() < p) return o;
  }
  double ym = 1.0;
  for (double v : y) ym = std::fabs(v) > ym ? std::fabs(v) : ym;
  const double tol = 1e-10 * ym;
  Vec cs(p, 0.0);
  for (std::size_t m = 0; m < p; ++m) {
    for (std::size_t i = 0; i < n; ++i) cs[m] += X[m * n + i];
    cs[m] *= 1 - tau;
  }
  Vec a(n, 1.0), r(n), b(p), Xh(p * p), Bi, ah(p), v(p), g(n);
  std::vector<char> inh(n, 0);
  bool bland = false;
  const std::size_t cap = 50 * n + 1000;
  for (std::size_t it = 0; it < cap; ++it) {
    for (std::size_t k = 0; k < p; ++k) {
      for (std::size_t m = 0; m < p; ++m) Xh[m * p + k] = X[m * n + h[k]];
    }
    if (!ginv(Xh, p, Bi)) return o;
    for (std::size_t m = 0; m < p; ++m) {
      b[m] = 0.0;
      for (std::size_t k = 0; k < p; ++k) b[m] += Bi[k * p + m] * y[h[k]];
    }
    for (std::size_t i = 0; i < n; ++i) {
      double f = 0.0;
      for (std::size_t m = 0; m < p; ++m) f += X[m * n + i] * b[m];
      r[i] = y[i] - f;
    }
    std::fill(inh.begin(), inh.end(), char(0));
    for (std::size_t k = 0; k < p; ++k) {
      r[h[k]] = 0.0;
      inh[h[k]] = 1;
    }
    for (std::size_t i = 0; i < n; ++i) {
      if (r[i] > tol) a[i] = 1.0;
      if (r[i] < -tol) a[i] = 0.0;
      if (inh[i]) a[i] = 0.0;
    }
    double vmax = -HUGE_VAL;
    for (std::size_t k = 0; k < p; ++k) {
      double s = 0.0;
      for (std::size_t m = 0; m < p; ++m) {
        double xa = 0.0;
        for (std::size_t i = 0; i < n; ++i) xa += X[m * n + i] * a[i];
        s += Bi[k * p + m] * (cs[m] - xa);
      }
      ah[k] = s;
      v[k] = -s > s - 1 ? -s : s - 1;
      vmax = v[k] > vmax ? v[k] : vmax;
    }
    if (vmax <= 1e-10) {
      o.b = b;
      o.h = h;
      o.r = r;
      o.iter = sat<int>(it);
      o.uniq = true;
      for (std::size_t k = 0; k < p; ++k) o.uniq = o.uniq && (ah[k] < 1 - ah[k] ? ah[k] : 1 - ah[k]) > 1e-8;
      o.ok = true;
      return o;
    }
    // .qntpiv()
    std::size_t l = 0;
    if (bland) {
      bool first = true;
      for (std::size_t k = 0; k < p; ++k) {
        if (v[k] > 1e-10 && (first || h[k] < h[l])) {
          l = k;
          first = false;
        }
      }
    } else {
      for (std::size_t k = 1; k < p; ++k) {
        if (v[k] > v[l]) l = k;
      }
    }
    const bool up = ah[l] > 1;
    double gmax = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      double f = 0.0;
      for (std::size_t m = 0; m < p; ++m) f += X[m * n + i] * Bi[l * p + m];
      g[i] = inh[i] ? 0.0 : (up ? -f : f);
      gmax = std::fabs(g[i]) > gmax ? std::fabs(g[i]) : gmax;
    }
    Ix cand;
    Vec t;
    for (std::size_t i = 0; i < n; ++i) {
      if ((2 * a[i] - 1) * g[i] > 1e-9 * gmax) {
        cand.push_back(i);
        const double q = r[i] / g[i];
        t.push_back(q > 0 ? q : 0.0);
      }
    }
    Ix ord(cand.size());
    for (std::size_t u = 0; u < ord.size(); ++u) ord[u] = u;
    std::sort(ord.begin(), ord.end(), [&](std::size_t x1, std::size_t x2) {
      return t[x1] < t[x2] || (t[x1] == t[x2] && cand[x1] < cand[x2]);
    });
    double cum = up ? 1 - ah[l] : ah[l];
    std::size_t kk = ord.size();
    for (std::size_t u = 0; u < ord.size(); ++u) {
      cum += std::fabs(g[cand[ord[u]]]);
      if (cum >= -1e-10) {
        kk = u;
        break;
      }
    }
    if (kk == ord.size()) return o;
    for (std::size_t u = 0; u < kk; ++u) a[cand[ord[u]]] = 1 - a[cand[ord[u]]];
    bland = t[ord[kk]] <= 0;
    a[h[l]] = up ? 1.0 : 0.0;
    h[l] = cand[ord[kk]];
  }
  return o;
}
inline double qrho(const Vec &r, double tau) {
  double s = 0.0;
  for (double e : r) s += e * (tau - (e < 0 ? 1.0 : 0.0));
  return s;
}
// .qntbw(): the bandwidth of Hall and Sheather.
inline double qbw(double tau, std::size_t n) {
  const double x0 = clab_qnorm(tau), f0 = std::exp(-x0 * x0 / 2) / std::sqrt(2 * 3.14159265358979323846);
  double h = std::pow(static_cast<double>(n), -1.0 / 3) * std::pow(clab_qnorm(0.975), 2.0 / 3) *
             std::pow(1.5 * f0 * f0 / (2 * x0 * x0 + 1), 1.0 / 3);
  while (tau - h <= 0 || tau + h >= 1) h /= 2;
  return h;
}
// stats::quantile(type = 7) of the sorted e at probability pr.
inline double q7(const Vec &e, double pr) {
  const double hh = (static_cast<double>(e.size()) - 1) * pr, lo = std::floor(hh + 4 * 2.220446049250313e-16);
  const std::size_t i = sat<std::size_t>(lo), j = i + 1 < e.size() ? i + 1 : i;
  const double f = hh - lo;
  return f <= 0 ? e[i] : e[i] + f * (e[j] - e[i]);
}
// The text of a tau in the notes: sprintf("%.7g").
inline std::string qfmt(double t) {
  char buf[32];
  std::snprintf(buf, sizeof buf, "%.7g", t);
  return buf;
}

}  // namespace md

bool mnlogt(Ctx &c, Val &out) {
  using namespace md;
  Val d;
  CK(ax::dat(c, c["data"], "data", d));
  ax::Cols yn, xn, cn, wn;
  CK(ax::acol(c, d, "y", {1}, false, yn));
  CK(ax::acol(c, d, "x", {}, false, xn));
  CK(ax::acol(c, d, "clus", {1}, true, cn));
  CK(ax::acol(c, d, "w", {1}, true, wn));
  const std::size_t n0 = ax::nr(d);
  Vec w;
  CK(wts(c, wn.empty() ? nul : *ax::fc(d, wn[0]), n0, w));
  Ix keep;
  for (std::size_t i = 0; i < n0; ++i) {
    if (w[i] > 0) keep.push_back(i);
  }
  d = ax::rows(d, keep);
  Vec ww;
  for (std::size_t i : keep) ww.push_back(w[i]);
  w = ww;
  const std::size_t n = keep.size();
  Strs s, lev = levels(*ax::fc(d, yn[0]), s);
  if (lev.size() < 2) return ckstop(c, "column `%s` must have at least two categories with rows", yn[0].c_str());
  if (c.has("ref")) {
    const Val ra = ax::asarr(c["ref"]);
    const bool ok = ra.a.size() == 1 && ra.a[0].t != Val::ARR && ra.a[0].t != Val::OBJ && !ax::vna(ra.a[0]) &&
                    ax::has(lev, ax::vlab(ra.a[0]));
    if (!ok) return ckstop(c, "`ref` must be one of the categories: %s", ax::join(lev, ", ").c_str());
    const std::string rf = ax::vlab(ra.a[0]);
    Strs l2;
    l2.push_back(rf);
    for (const std::string &v : lev) {
      if (v != rf) l2.push_back(v);
    }
    lev = l2;
  }
  Ds ds;
  std::vector<Val> col;
  for (const std::string &v : xn) col.push_back(*ax::fc(d, v));
  CK(build(c, xn, col, n, "x", nullptr, ds));
  CK(fullrk(c, ds));
  std::vector<int> g;
  int G = 0;
  if (!cn.empty()) {
    const ax::Cols key = ax::kcol(*ax::fc(d, cn[0]));
    Strs seen;
    for (const std::string &k : key) {
      const auto it = std::find(seen.begin(), seen.end(), k);
      g.push_back(sat<int>(it - seen.begin()));
      if (it == seen.end()) seen.push_back(k);
    }
    G = sat<int>(seen.size());
    if (G < 2) return ckstop(c, "column `%s` must hold at least two clusters", cn[0].c_str());
  }
  double level = 0;
  CK(lvl(c, level));
  Nv mi;
  CK(cknumd(c, "maxit", 100, mi, 1, 10000, false, true));
  const int maxit = sat<int>(mi[0]);
  Ds xa;
  const bool hat = c.has("at");
  if (hat) CK(atx(c, ds, xa));
  const std::size_t K = lev.size(), J = K - 1, p = ds.p, q = p * J;
  std::vector<int> yc(n);
  for (std::size_t i = 0; i < n; ++i) yc[i] = sat<int>(std::find(lev.begin(), lev.end(), s[i]) - lev.begin());
  const Mf k = mfit(ds.X, n, p, yc, w, K, maxit);
  // .mnlvc()
  const Pr pr = mprob(ds.X, n, p, k.b, J);
  Vec v(q * q, NA), L;
  const bool pd = chol(minf(ds.X, n, p, pr.p, J, w), q, L);
  if (pd) {
    v = cinv(L, q);
    if (!g.empty()) {
      Vec S(sat<std::size_t>(G) * q, 0.0);
      for (std::size_t a = 0; a < J; ++a) {
        for (std::size_t i = 0; i < n; ++i) {
          const double r = w[i] * ((sat<std::size_t>(yc[i]) == a + 1 ? 1.0 : 0.0) - pr.p[(a + 1) * n + i]);
          for (std::size_t m = 0; m < p; ++m) S[(a * p + m) * sat<std::size_t>(G) + sat<std::size_t>(g[i])] += ds.X[m * n + i] * r;
        }
      }
      Vec B(q * q, 0.0);
      for (std::size_t a = 0; a < q; ++a) {
        for (std::size_t b = 0; b < q; ++b) {
          double t = 0.0;
          for (std::size_t u = 0; u < sat<std::size_t>(G); ++u) t += S[a * sat<std::size_t>(G) + u] * S[b * sat<std::size_t>(G) + u];
          B[b * q + a] = t;
        }
      }
      v = mmul(mmul(v, q, q, B, q), q, q, v, q);
      for (double &x : v) x *= static_cast<double>(G) / (G - 1);
    }
  }
  const double z = clab_qnorm(0.5 + 0.5 * level);
  Strs nm;
  for (std::size_t a = 0; a < J; ++a) {
    for (std::size_t m = 0; m < p; ++m) nm.push_back(lev[a + 1] + ":" + ds.nm[m]);
  }
  double W = 0.0, ll0 = 0.0;
  Vec Wk(K, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    Wk[sat<std::size_t>(yc[i])] += w[i];
    W += w[i];
  }
  for (double x : Wk) ll0 += x * std::log(x / W);
  // .mnlwrn()
  Strs notes;
  if (k.conv != 1) {
    char buf[256];
    std::string m;
    if (!k.sep.empty()) {
      Strs sn;
      for (std::size_t u : k.sep) sn.push_back(nm[u]);
      std::snprintf(buf, sizeof buf, " had no finite estimate after %d steps (the log-likelihood had stopped rising)", k.iter);
      m = "the outcome is separated: " + ax::join(sn, ", ") + buf;
    } else if (k.sing) {
      std::snprintf(buf, sizeof buf, "the information matrix was not positive definite at step %d: ", k.iter);
      m = std::string(buf) + "the outcome is separated, or a category has too few rows";
    } else {
      std::snprintf(buf, sizeof buf, "no convergence in %d steps: raise `maxit`", maxit);
      m = buf;
    }
    ax::wrn(c, m + ".");
    notes.push_back(m);
  }
  // .mnlcf()
  Strs co, ct;
  Vec se(q), zz_(q), pp(q), rrr(q), lo(q), hi(q);
  for (std::size_t a = 0; a < J; ++a) {
    for (std::size_t m = 0; m < p; ++m) {
      const std::size_t u = a * p + m;
      co.push_back(lev[a + 1]);
      ct.push_back(ds.nm[m]);
      se[u] = pd ? std::sqrt(v[u * q + u]) : NA;
      zz_[u] = pd ? k.b[u] / se[u] : NA;
      pp[u] = pd ? 2 * clab_pnorm(-std::fabs(zz_[u])) : NA;
      rrr[u] = std::exp(k.b[u]);
      lo[u] = pd ? std::exp(k.b[u] - z * se[u]) : NA;
      hi[u] = pd ? std::exp(k.b[u] + z * se[u]) : NA;
    }
  }
  Frame cf;
  cf.str("out", co);
  cf.str("term", ct);
  cf.num("est", k.b);
  cf.num("se", se);
  cf.num("z", zz_);
  cf.num("p", pp);
  cf.num("rrr", rrr);
  cf.num("lo", lo);
  cf.num("hi", hi);
  // .mnltst()
  const std::size_t nv = ds.var.size();
  Vec tl(nv), tf(nv), tp(nv), tw(nv), tpw(nv);
  for (std::size_t j = 0; j < nv; ++j) {
    Ix cj, rest;
    for (std::size_t m = 0; m < p; ++m) (ds.asg[m] == sat<int>(j + 1) ? cj : rest).push_back(m);
    Vec X0(n * rest.size());
    for (std::size_t u = 0; u < rest.size(); ++u) {
      std::copy(ds.X.begin() + sat<std::ptrdiff_t>(rest[u] * n), ds.X.begin() + sat<std::ptrdiff_t>((rest[u] + 1) * n),
                X0.begin() + sat<std::ptrdiff_t>(u * n));
    }
    const Mf k0 = mfit(X0, n, rest.size(), yc, w, K, maxit);
    Ix idx;
    for (std::size_t a = 0; a < J; ++a) {
      for (std::size_t m : cj) idx.push_back(a * p + m);
    }
    const std::size_t di = idx.size();
    Vec vi(di * di), bi(di), inv;
    for (std::size_t a = 0; a < di; ++a) {
      bi[a] = k.b[idx[a]];
      for (std::size_t b = 0; b < di; ++b) vi[b * di + a] = v[idx[b] * q + idx[a]];
    }
    double wd = NA;
    if (pd && ginv(vi, di, inv)) {
      wd = 0.0;
      for (std::size_t a = 0; a < di; ++a) {
        for (std::size_t b = 0; b < di; ++b) wd += bi[a] * inv[b * di + a] * bi[b];
      }
    }
    const double lr = 2 * (k.ll - k0.ll);
    tl[j] = lr > 0 ? lr : 0.0;
    tf[j] = static_cast<double>(di);
    tp[j] = clab_pchisq(tl[j], tf[j], 0);
    tw[j] = wd;
    tpw[j] = std::isnan(wd) ? NA : clab_pchisq(wd, tf[j], 0);
  }
  Frame tst;
  tst.str("term", ds.var);
  tst.num("lr", tl);
  tst.num("df", tf);
  tst.num("p", tp);
  tst.num("wald", tw);
  tst.num("pw", tpw);
  // .mnlame()
  Vec wnn(n);
  for (std::size_t i = 0; i < n; ++i) wnn[i] = w[i] / W;
  Strs at_, al;
  Vec ae, as, az, ap, alo, ahi;
  for (std::size_t j = 1; j < p; ++j) {
    Vec est;
    std::vector<Vec> gr;
    mame1(j, ds, k.b, J, wnn, est, gr);
    for (std::size_t kk = 0; kk < K; ++kk) {
      const double sv = pd ? qform(gr[kk], v) : NA;
      const double s1 = pd ? std::sqrt(sv > 0 ? sv : 0.0) : NA;
      at_.push_back(ds.nm[j]);
      al.push_back(lev[kk]);
      ae.push_back(est[kk]);
      as.push_back(s1);
      az.push_back(pd ? nan2na(est[kk] / s1) : NA);
      ap.push_back(pd ? nan2na(2 * clab_pnorm(-std::fabs(est[kk] / s1))) : NA);
      alo.push_back(pd ? est[kk] - z * s1 : NA);
      ahi.push_back(pd ? est[kk] + z * s1 : NA);
    }
  }
  Frame am;
  am.str("term", at_);
  am.str("lev", al);
  am.num("est", ae);
  am.num("se", as);
  am.num("z", az);
  am.num("p", ap);
  am.num("lo", alo);
  am.num("hi", ahi);
  const double lr = 2 * (k.ll - ll0), dq = static_cast<double>(q);
  static const char *const lrn[] = {"stat", "df", "p"};
  static const char *const fn[] = {"loglik", "null", "r2", "aic", "bic", "iter", "conv"};
  const double lrv[3] = {lr, dq - static_cast<double>(J), clab_pchisq(lr, dq - static_cast<double>(J), 0)};
  const double ft[7] = {k.ll, ll0, 1 - k.ll / ll0, -2 * k.ll + 2 * dq, -2 * k.ll + dq * std::log(W),
                        static_cast<double>(k.iter), static_cast<double>(k.conv)};
  out = vobj();
  put(out, "coef", cf.o);
  put(out, "test", tst.o);
  put(out, "lr", nvec(3, lrn, lrv));
  put(out, "fit", nvec(7, fn, ft));
  put(out, "ame", am.o);
  if (hat) {
    // .mnlprb()
    const std::size_t np = xa.n;
    const Pr pa = mprob(xa.X, np, p, k.b, J);
    std::vector<int> prof;
    Strs pl;
    Vec pe, ps, plo, phi;
    for (std::size_t i = 0; i < np; ++i) {
      Vec xi(p), pi(K), one(1, 1.0);
      for (std::size_t m = 0; m < p; ++m) xi[m] = xa.X[m * np + i];
      for (std::size_t kk = 0; kk < K; ++kk) pi[kk] = pa.p[kk * np + i];
      for (std::size_t kk = 0; kk < K; ++kk) {
        const double sv = pd ? qform(mgr(xi, 1, p, pi, J, kk, one), v) : NA;
        const double s1 = pd ? std::sqrt(sv > 0 ? sv : 0.0) : NA;
        const double e = pi[kk];
        prof.push_back(sat<int>(i + 1));
        pl.push_back(lev[kk]);
        pe.push_back(e);
        ps.push_back(s1);
        plo.push_back(pd ? (e - z * s1 > 0 ? e - z * s1 : 0.0) : NA);
        phi.push_back(pd ? (e + z * s1 < 1 ? e + z * s1 : 1.0) : NA);
      }
    }
    Frame pf;
    pf.ints("prof", prof.data(), prof.size());
    pf.str("lev", pl);
    pf.num("p", pe);
    pf.num("se", ps);
    pf.num("lo", plo);
    pf.num("hi", phi);
    put(out, "prob", pf.o);
  } else {
    put(out, "prob", Val());
  }
  put(out, "vcov", vmat(v, sat<int>(q), sat<int>(q)));
  put(out, "lev", vnote(lev));
  put(out, "ref", vstr(lev[0]));
  put(out, "n", vnum(static_cast<double>(n)));
  put(out, "ncl", g.empty() ? Val() : vnum(G));
  put(out, "level", vnum(level));
  put(out, "notes", vnote(notes));
  return true;
}

bool mlvlgt(Ctx &c, Val &out) {
  using namespace md;
  Nv yv;
  CK(cknum(c, c["y"], "y", yv, false));
  const std::size_t n0 = yv.n();
  for (double v : yv.v) {
    if (v != 0.0 && v != 1.0) return ckstop(c, "`y` must be 0 or 1");
  }
  Vec w;
  CK(wts(c, c["w"], n0, w));
  const Val ga = ax::asarr(c["grp"]);
  bool gok = c["grp"].t != Val::OBJ && ga.a.size() == n0;
  for (const Val &e : ga.a) gok = gok && e.t != Val::ARR && e.t != Val::OBJ && !ax::vna(e);
  if (!gok) return ckstop(c, "`grp` must give a group for every row");
  Ds ds;
  CK(design(c, c["x"], n0, ds));
  Ix keep;
  for (std::size_t i = 0; i < n0; ++i) {
    if (w[i] > 0) keep.push_back(i);
  }
  Lv d;
  d.n = keep.size();
  Val gk = varr();
  for (std::size_t i : keep) {
    d.y.push_back(yv[i]);
    d.w.push_back(w[i]);
    gk.a.push_back(ga.a[i]);
  }
  rowsel(ds, keep);
  bool same = true;
  for (double v : d.y) same = same && v == d.y[0];
  if (same) return ckstop(c, "`y` is %g throughout: there is nothing to model", d.y[0]);
  CK(fullrk(c, ds));
  Strs gl;
  d.lab = levels(gk, gl);
  d.G = d.lab.size();
  d.ng.assign(d.G, 0.0);
  d.g.assign(d.n, 0);
  for (std::size_t i = 0; i < d.n; ++i) {
    d.g[i] = sat<std::size_t>(std::find(d.lab.begin(), d.lab.end(), gl[i]) - d.lab.begin());
    d.ng[d.g[i]] += 1;
  }
  bool two = false;
  for (double v : d.ng) two = two || v >= 2;
  if (d.G < 2 || !two) return ckstop(c, "`grp` needs two groups or more, one with two rows or more");
  d.p = ds.p;
  d.X = ds.X;
  Nv nqv;
  CK(cknumd(c, "nq", 12, nqv, 1, 100, false, true));
  const int nq = sat<int>(nqv[0]);
  double level = 0;
  CK(lvl(c, level));
  Ds xa;
  const bool hat = c.has("at");
  if (hat) CK(atx(c, ds, xa));
  const std::size_t n = d.n, p = d.p, G = d.G;
  // .mlvst()
  std::vector<int> yc(n);
  for (std::size_t i = 0; i < n; ++i) yc[i] = sat<int>(d.y[i]);
  const Mf k0 = mfit(d.X, n, p, yc, d.w, 2, 100);
  if (k0.conv != 1) {
    Strs sn;
    if (!k0.sep.empty()) {
      for (std::size_t u : k0.sep) sn.push_back(ds.nm[u]);
    } else {
      sn = ds.nm;
    }
    return ckstop(c, "%s: no finite estimate (the outcome is separated by the covariates)", ax::join(sn, ", ").c_str());
  }
  Gh q, q2;
  CK(ghrule(c, nq, q));
  CK(ghrule(c, 2 * nq, q2));
  Vec st = k0.b;
  st.push_back(0.0);
  const Lf k = lvfit(st, d, q);
  const double z = clab_qnorm(0.5 + 0.5 * level), W = [&] {
    double s = 0.0;
    for (double v : d.w) s += v;
    return s;
  }();
  const double dp1 = static_cast<double>(p + 1);
  static const char *const e3[] = {"est", "lo", "hi"};
  static const char *const e4[] = {"est", "se", "lo", "hi"};
  static const char *const lrn[] = {"stat", "df", "p"};
  static const char *const fn[] = {"loglik", "ll0", "aic", "bic", "iter", "conv"};
  static const char *const sn4[] = {"nq", "loglik", "dll", "dmax"};
  Strs notes;
  Vec b(p), se(p, NA), v((p + 1) * (p + 1), NA);
  double sg[4], ic[3], mo[3], lrv[3], ft[6], sb[4];
  Vec rmode(G, 0.0), rmean(G, 0.0), rsd(G, 0.0), rlo(G, 0.0), rhi(G, 0.0);
  Val prob;
  Vec vb;
  if (k.bnd) {
    // .mlvbnd(): the logistic regression
    const Pr pr = mprob(d.X, n, p, k0.b, 1);
    Vec L;
    if (!chol(minf(d.X, n, p, pr.p, 1, d.w), p, L)) return ckstop(c, "the information matrix is not positive definite");
    vb = cinv(L, p);
    for (std::size_t i = 0; i < p; ++i) {
      b[i] = k0.b[i];
      se[i] = std::sqrt(vb[i * p + i]);
      for (std::size_t j = 0; j < p; ++j) v[j * (p + 1) + i] = vb[j * p + i];
    }
    sg[0] = 0;
    sg[1] = sg[2] = sg[3] = NA;
    ic[0] = 0;
    ic[1] = ic[2] = NA;
    mo[0] = 1;
    mo[1] = mo[2] = NA;
    lrv[0] = 0;
    lrv[1] = 1;
    lrv[2] = 1;
    const double f6[6] = {k0.ll, k0.ll, -2 * k0.ll + 2 * dp1, -2 * k0.ll + dp1 * std::log(W),
                          static_cast<double>(k.iter), 1.0};
    std::copy(f6, f6 + 6, ft);
    sb[0] = 2.0 * nq;
    sb[1] = k0.ll;
    sb[2] = 0;
    sb[3] = 0;
    notes.push_back("the estimate of sigma is 0 (the groups differ no more than chance allows): the logistic "
                    "regression without random intercepts is reported");
    if (hat) {
      const std::size_t np = xa.n;
      std::vector<int> prof;
      Vec cond, pe, ps, plo, phi;
      for (std::size_t i = 0; i < np; ++i) {
        Vec xi(p);
        double a = 0.0;
        for (std::size_t m = 0; m < p; ++m) {
          xi[m] = xa.X[m * np + i];
          a += xi[m] * k0.b[m];
        }
        const double pa = plogis(a), s1 = std::sqrt(qform(xi, vb)) * pa * (1 - pa);
        prof.push_back(sat<int>(i + 1));
        cond.push_back(pa);
        pe.push_back(pa);
        ps.push_back(s1);
        plo.push_back(pa - z * s1 > 0 ? pa - z * s1 : 0.0);
        phi.push_back(pa + z * s1 < 1 ? pa + z * s1 : 1.0);
      }
      Frame pf;
      pf.ints("prof", prof.data(), prof.size());
      pf.num("cond", cond);
      pf.num("p", pe);
      pf.num("se", ps);
      pf.num("lo", plo);
      pf.num("hi", phi);
      prob = pf.o;
    }
  } else {
    // .mlvvc()
    Vec A = k.H, L;
    for (double &x : A) x = -x;
    const bool pd = chol(A, p + 1, L);
    if (pd) v = cinv(L, p + 1);
    Vec sa(p + 1, NA);
    for (std::size_t i = 0; i <= p && pd; ++i) sa[i] = std::sqrt(v[i * (p + 1) + i]);
    const Lf k2 = lvfit(k.par, d, q2);
    double dm = pd ? 0.0 : NA;
    for (std::size_t i = 0; i <= p && pd; ++i) {
      const double e = std::fabs(k2.par[i] - k.par[i]) / sa[i];
      dm = e > dm ? e : dm;
    }
    if (k.conv != 1) notes.push_back("the steps did not settle: the estimates are not final");
    if (!std::isfinite(dm) || dm > 0.01) {
      char buf[160];
      std::snprintf(buf, sizeof buf, "with %d nodes an estimate moves by %.2g standard errors: raise `nq`", 2 * nq, dm);
      notes.push_back(buf);
    }
    const double lr = 2 * (k.ll - k0.ll) > 0 ? 2 * (k.ll - k0.ll) : 0.0, s = std::exp(k.par[p]), sts = sa[p];
    for (std::size_t i = 0; i < p; ++i) {
      b[i] = k.par[i];
      se[i] = sa[i];
    }
    lrv[0] = lr;
    lrv[1] = 1;
    lrv[2] = lr > 0 ? 0.5 * clab_pchisq(lr, 1, 0) : 1.0;
    // .mlvre()
    const std::size_t m = q.z.size();
    for (std::size_t j = 0; j < G; ++j) {
      double mn = 0.0, m2 = 0.0;
      for (std::size_t u = 0; u < m; ++u) {
        mn += k.post.om[u * G + j] * k.post.vk[u * G + j];
        m2 += k.post.om[u * G + j] * k.post.vk[u * G + j] * k.post.vk[u * G + j];
      }
      double sd = std::sqrt(m2 - mn * mn > 0 ? m2 - mn * mn : 0.0);
      if (m == 1) sd = k.post.sh[j];
      rmode[j] = s * k.post.v[j];
      rmean[j] = s * mn;
      rsd[j] = s * sd;
      rlo[j] = s * (mn - z * sd);
      rhi[j] = s * (mn + z * sd);
    }
    const double f6[6] = {k.ll, k0.ll, -2 * k.ll + 2 * dp1, -2 * k.ll + dp1 * std::log(W),
                          static_cast<double>(k.iter), static_cast<double>(k.conv)};
    std::copy(f6, f6 + 6, ft);
    sb[0] = 2.0 * nq;
    sb[1] = k2.ll;
    sb[2] = k2.ll - k.ll;
    sb[3] = dm;
    // .mlvsig()
    const double ci[3] = {s, pd ? s * std::exp(-z * sts) : NA, pd ? s * std::exp(z * sts) : NA};
    sg[0] = s;
    sg[1] = pd ? s * sts : NA;
    sg[2] = ci[1];
    sg[3] = ci[2];
    for (int i = 0; i < 3; ++i) {
      const bool okc = i == 0 || pd;
      ic[i] = okc ? ci[i] * ci[i] / (ci[i] * ci[i] + 3.14159265358979323846 * 3.14159265358979323846 / 3) : NA;
      mo[i] = okc ? std::exp(std::sqrt(2.0) * ci[i] * clab_qnorm(0.75)) : NA;
    }
    if (hat) {
      // .mlvprb(): the trapezoid rule on 2001 points of [-9, 9]
      const std::size_t np = xa.n;
      std::vector<int> prof;
      Vec cond, pe, ps, plo, phi;
      for (std::size_t i = 0; i < np; ++i) {
        Vec gg(p + 1);
        double a = 0.0;
        for (std::size_t u = 0; u < p; ++u) a += xa.X[u * np + i] * k.par[u];
        double r0 = 0.0, r1 = 0.0, r2 = 0.0;
        for (int t = -1000; t <= 1000; ++t) {
          const double u = t * 0.009;
          double wk = std::exp(-u * u / 2) / std::sqrt(2 * 3.14159265358979323846) * 0.009;
          if (t == -1000 || t == 1000) wk /= 2;
          const double pk = plogis(a + s * u);
          r0 += wk * pk;
          r1 += wk * pk * (1 - pk);
          r2 += wk * u * pk * (1 - pk);
        }
        r2 *= s;
        for (std::size_t u = 0; u < p; ++u) gg[u] = r1 * xa.X[u * np + i];
        gg[p] = r2;
        const double sv = pd ? qform(gg, v) : NA, s1 = pd ? std::sqrt(sv > 0 ? sv : 0.0) : NA;
        prof.push_back(sat<int>(i + 1));
        cond.push_back(plogis(a));
        pe.push_back(r0);
        ps.push_back(s1);
        plo.push_back(pd ? (r0 - z * s1 > 0 ? r0 - z * s1 : 0.0) : NA);
        phi.push_back(pd ? (r0 + z * s1 < 1 ? r0 + z * s1 : 1.0) : NA);
      }
      Frame pf;
      pf.ints("prof", prof.data(), prof.size());
      pf.num("cond", cond);
      pf.num("p", pe);
      pf.num("se", ps);
      pf.num("lo", plo);
      pf.num("hi", phi);
      prob = pf.o;
    }
  }
  // .mlvcf()
  Vec zz_(p), pp(p), orr(p), lo(p), hi(p);
  for (std::size_t i = 0; i < p; ++i) {
    const bool okc = !std::isnan(se[i]);
    zz_[i] = okc ? b[i] / se[i] : NA;
    pp[i] = okc ? 2 * clab_pnorm(-std::fabs(zz_[i])) : NA;
    orr[i] = std::exp(b[i]);
    lo[i] = okc ? std::exp(b[i] - z * se[i]) : NA;
    hi[i] = okc ? std::exp(b[i] + z * se[i]) : NA;
  }
  Frame cf;
  cf.str("term", ds.nm);
  cf.num("est", b);
  cf.num("se", se);
  cf.num("z", zz_);
  cf.num("p", pp);
  cf.num("or", orr);
  cf.num("lo", lo);
  cf.num("hi", hi);
  Frame re;
  re.str("grp", d.lab);
  re.num("n", d.ng);
  re.num("mode", rmode);
  re.num("mean", rmean);
  re.num("sd", rsd);
  re.num("lo", rlo);
  re.num("hi", rhi);
  out = vobj();
  put(out, "coef", cf.o);
  put(out, "sigma", nvec(4, e4, sg));
  put(out, "icc", nvec(3, e3, ic));
  put(out, "mor", nvec(3, e3, mo));
  put(out, "lr", nvec(3, lrn, lrv));
  put(out, "re", re.o);
  put(out, "fit", nvec(6, fn, ft));
  put(out, "stab", nvec(4, sn4, sb));
  put(out, "prob", prob);
  put(out, "vcov", vmat(v, sat<int>(p + 1), sat<int>(p + 1)));
  put(out, "n", vnum(static_cast<double>(n)));
  put(out, "ngrp", vnum(static_cast<double>(G)));
  put(out, "nq", vnum(nq));
  put(out, "level", vnum(level));
  put(out, "notes", vnote(notes));
  return true;
}

bool qntreg(Ctx &c, Val &out) {
  using namespace md;
  int sek = 0;
  CK(ax::marg(c, "se", {"boot", "iid", "nid"}, sek));
  Nv tv;
  if (c.has("tau")) {
    CK(cknum(c, c["tau"], "tau", tv, false));
  } else {
    tv.v = {0.25, 0.5, 0.75};
  }
  Vec tau = tv.v;
  bool tok = true;
  for (std::size_t i = 0; i < tau.size(); ++i) {
    tok = tok && tau[i] > 0 && tau[i] < 1;
    for (std::size_t j = 0; j < i; ++j) tok = tok && tau[i] != tau[j];
  }
  if (!tok) return ckstop(c, "`tau` must be distinct numbers strictly between 0 and 1");
  std::sort(tau.begin(), tau.end());
  double level = 0;
  CK(lvl(c, level));
  // .qntdat()
  Nv yv;
  CK(cknum(c, c["y"], "y", yv, false));
  const std::size_t n0 = yv.n();
  Vec w0;
  CK(wts(c, c["w"], n0, w0));
  Ds ds;
  CK(design(c, c["x"], n0, ds));
  const bool hcl = c.has("clus");
  Val ca;
  if (hcl) {
    if (sek != 0) return ckstop(c, "`clus` is for the cluster bootstrap: use `se = \"boot\"`");
    ca = ax::asarr(c["clus"]);
    bool ok = c["clus"].t != Val::OBJ && ca.a.size() == n0;
    for (const Val &e : ca.a) ok = ok && e.t != Val::ARR && e.t != Val::OBJ && !ax::vna(e);
    if (!ok) return ckstop(c, "`clus` must give a cluster for every row");
  }
  Ix keep;
  for (std::size_t i = 0; i < n0; ++i) {
    if (w0[i] > 0) keep.push_back(i);
  }
  rowsel(ds, keep);
  const std::size_t n = keep.size(), p = ds.p;
  Vec y(n), w(n);
  for (std::size_t i = 0; i < n; ++i) {
    y[i] = yv[keep[i]];
    w[i] = w0[keep[i]];
  }
  CK(fullrk(c, ds));
  if (n <= p) return ckstop(c, "%d row(s) for %d columns of the design: too few", sat<int>(n), sat<int>(p));
  std::vector<Ix> rows;
  if (hcl) {
    Strs seen;
    for (std::size_t i = 0; i < n; ++i) {
      const Val &e = ca.a[keep[i]];
      const std::string k = ckey::esc(ax::vlab(e), ax::vna(e));
      const auto it = std::find(seen.begin(), seen.end(), k);
      const std::size_t u = sat<std::size_t>(it - seen.begin());
      if (it == seen.end()) {
        seen.push_back(k);
        rows.push_back(Ix());
      }
      rows[u].push_back(i);
    }
    if (rows.size() < 2) return ckstop(c, "`clus` must hold at least two clusters");
  } else {
    for (std::size_t i = 0; i < n; ++i) rows.push_back(Ix(1, i));
  }
  const bool bt = sek == 0;
  int nboot = 0;
  double seed = 0;
  if (bt) {
    Nv nb;
    CK(cknumd(c, "nboot", 200, nb, 2, 1e5, false, true));
    nboot = sat<int>(nb[0]);
    CK(ln::seed(c, seed));
  }
  Vec Xs(n * p), ys(n);
  for (std::size_t i = 0; i < n; ++i) {
    ys[i] = y[i] * w[i];
    for (std::size_t m = 0; m < p; ++m) Xs[m * n + i] = ds.X[m * n + i] * w[i];
  }
  // .qntfit()
  const std::size_t m = tau.size(), q = m * p;
  Vec B(q), R(n * m), obj(m), obj0(m), iters(m);
  std::vector<int> uq(m);
  Ix h;
  for (std::size_t i = 0; i < m; ++i) {
    const Lp k = qlp(Xs, n, p, ys, tau[i], i == 0 ? nullptr : &h);
    const Lp k0 = qlp(w, n, 1, ys, tau[i], nullptr);
    if (!k.ok || !k0.ok) return ckstop(c, "the simplex did not end at tau %s", qfmt(tau[i]).c_str());
    h = k.h;
    std::copy(k.b.begin(), k.b.end(), B.begin() + sat<std::ptrdiff_t>(i * p));
    std::copy(k.r.begin(), k.r.end(), R.begin() + sat<std::ptrdiff_t>(i * n));
    obj[i] = qrho(k.r, tau[i]);
    obj0[i] = qrho(k0.r, tau[i]);
    iters[i] = k.iter;
    uq[i] = k.uniq ? 1 : 0;
  }
  Strs notes;
  {
    Strs nu;
    for (std::size_t i = 0; i < m; ++i) {
      if (!uq[i]) nu.push_back(qfmt(tau[i]));
    }
    if (!nu.empty()) {
      notes.push_back("tau " + ax::join(nu, ", ") +
                      ": the minimum may not be unique (a dual value at its bound); the vertex reported depends on "
                      "the order of the rows");
    }
  }
  Vec v(q * q, NA);
  double nbu = NA;
  if (bt) {
    // .qntbt()
    const std::size_t G = rows.size(), nb = sat<std::size_t>(nboot);
    Vec u;
    // a failed allocation is answered at clab_jrun() ("qntreg: not enough
    // memory for this size."), or by the new-handler without exceptions
    u.assign(nb * G, 0.0);
    clab_unif(seed, sat<int>(nb * G), u.data());
    std::vector<Vec> est;
    for (std::size_t r = 0; r < nb; ++r) {
      Ix idx;
      for (std::size_t j = 0; j < G; ++j) {
        std::size_t pk = sat<std::size_t>(std::floor(u[r * G + j] * static_cast<double>(G)));
        pk = pk >= G ? G - 1 : pk;
        idx.insert(idx.end(), rows[pk].begin(), rows[pk].end());
      }
      const std::size_t nn = idx.size();
      Vec Xb(nn * p), yb(nn);
      for (std::size_t i = 0; i < nn; ++i) {
        yb[i] = ys[idx[i]];
        for (std::size_t mm = 0; mm < p; ++mm) Xb[mm * nn + i] = Xs[mm * n + idx[i]];
      }
      Vec bb;
      Ix hb;
      bool ok = true;
      for (std::size_t i = 0; i < m && ok; ++i) {
        const Lp k = qlp(Xb, nn, p, yb, tau[i], i == 0 ? nullptr : &hb);
        ok = k.ok;
        if (ok) {
          hb = k.h;
          bb.insert(bb.end(), k.b.begin(), k.b.end());
        }
      }
      if (ok) est.push_back(bb);
    }
    const std::size_t ne = est.size();
    if (ne < 2) return ckstop(c, "fewer than two bootstrap samples have a design of full rank");
    Vec mu(q, 0.0);
    for (const Vec &e : est) {
      for (std::size_t a = 0; a < q; ++a) mu[a] += e[a];
    }
    for (double &x : mu) x /= static_cast<double>(ne);
    for (std::size_t a = 0; a < q; ++a) {
      for (std::size_t b = 0; b <= a; ++b) {
        double s = 0.0;
        for (const Vec &e : est) s += (e[a] - mu[a]) * (e[b] - mu[b]);
        v[b * q + a] = v[a * q + b] = s / static_cast<double>(ne - 1);
      }
    }
    nbu = static_cast<double>(ne);
    if (ne < nb) {
      char buf[96];
      std::snprintf(buf, sizeof buf, "%d bootstrap sample(s) left out: design not of full rank", sat<int>(nb - ne));
      notes.push_back(buf);
    }
  } else {
    // .qntan()
    Vec Jm(p * p, 0.0), L, xxi;
    for (std::size_t a = 0; a < p; ++a) {
      for (std::size_t b = 0; b < p; ++b) {
        double s = 0.0;
        for (std::size_t i = 0; i < n; ++i) s += Xs[a * n + i] * Xs[b * n + i];
        Jm[b * p + a] = s;
      }
    }
    if (!chol(Jm, p, L)) return ckstop(c, "the design is not of full rank");
    xxi = cinv(L, p);
    const double eps = std::sqrt(2.220446049250313e-16);
    std::vector<Vec> hi(m);
    Strs bad;
    for (std::size_t i = 0; i < m; ++i) {
      const double hh = qbw(tau[i], n);
      if (sek == 1) {
        Vec e;
        for (std::size_t r = 0; r < n; ++r) {
          if (std::fabs(R[i * n + r]) >= eps) e.push_back(R[i * n + r]);
        }
        if (e.size() >= 2) {
          std::sort(e.begin(), e.end());
          const double sp = (q7(e, tau[i] + hh) - q7(e, tau[i] - hh)) / (2 * hh);
          hi[i] = xxi;
          for (double &x : hi[i]) x *= sp;
        }
      } else {
        const Lp kh = qlp(Xs, n, p, ys, tau[i] + hh, nullptr), kl = qlp(Xs, n, p, ys, tau[i] - hh, nullptr);
        if (kh.ok && kl.ok) {
          Vec F(p * p, 0.0), Lf2;
          for (std::size_t r = 0; r < n; ++r) {
            double dy = 0.0;
            for (std::size_t a = 0; a < p; ++a) dy += Xs[a * n + r] * (kh.b[a] - kl.b[a]);
            const double f0 = 2 * hh / (dy - eps), fi = f0 > 0 ? f0 : 0.0;
            for (std::size_t a = 0; a < p; ++a) {
              for (std::size_t b = 0; b < p; ++b) F[b * p + a] += fi * Xs[a * n + r] * Xs[b * n + r];
            }
          }
          if (chol(F, p, Lf2)) hi[i] = cinv(Lf2, p);
        }
      }
      if (hi[i].empty()) bad.push_back(qfmt(tau[i]));
    }
    for (std::size_t i = 0; i < m; ++i) {
      for (std::size_t j = 0; j < m; ++j) {
        if (hi[i].empty() || hi[j].empty()) continue;
        const double om = (tau[i] < tau[j] ? tau[i] : tau[j]) - tau[i] * tau[j];
        const Vec blk = mmul(mmul(hi[i], p, p, Jm, p), p, p, hi[j], p);
        for (std::size_t a = 0; a < p; ++a) {
          for (std::size_t b = 0; b < p; ++b) v[(j * p + b) * q + i * p + a] = om * blk[b * p + a];
        }
      }
    }
    if (!bad.empty()) {
      notes.push_back("tau " + ax::join(bad, ", ") +
                      ": no standard errors (the density at the quantile cannot be estimated from these rows); try "
                      "`se = \"boot\"`");
    }
  }
  const double z = clab_qnorm(0.5 + 0.5 * level);
  // .qntcf()
  Strs term;
  Vec ctau(q), se(q), zz_(q), pp(q), lo(q), hi2(q);
  for (std::size_t i = 0; i < m; ++i) {
    for (std::size_t a = 0; a < p; ++a) {
      const std::size_t u = i * p + a;
      const double vv = v[u * q + u];
      const bool ok = !std::isnan(vv);
      ctau[u] = tau[i];
      term.push_back(ds.nm[a]);
      se[u] = ok ? std::sqrt(vv) : NA;
      zz_[u] = ok ? nan2na(B[u] / se[u]) : NA;
      pp[u] = ok ? nan2na(2 * clab_pnorm(-std::fabs(B[u] / se[u]))) : NA;
      lo[u] = ok ? B[u] - z * se[u] : NA;
      hi2[u] = ok ? B[u] + z * se[u] : NA;
    }
  }
  Frame cf;
  cf.num("tau", ctau);
  cf.str("term", term);
  cf.num("est", B);
  cf.num("se", se);
  cf.num("z", zz_);
  cf.num("p", pp);
  cf.num("lo", lo);
  cf.num("hi", hi2);
  Vec r1(m);
  for (std::size_t i = 0; i < m; ++i) r1[i] = obj0[i] > 0 ? 1 - obj[i] / obj0[i] : NA;
  Frame ft;
  ft.num("tau", tau);
  ft.num("obj", obj);
  ft.num("obj0", obj0);
  ft.num("r1", r1);
  ft.num("iter", iters);
  ft.lgl("uniq", uq.data(), uq.size());
  out = vobj();
  put(out, "coef", cf.o);
  put(out, "fit", ft.o);
  if (m > 1) {
    // .qnteq()
    Strs et;
    Vec es, ed, ep;
    for (std::size_t t = 0; t < p; ++t) {
      Ix js;
      if (t + 1 < p) {
        js.push_back(t + 1);
        et.push_back(ds.nm[t + 1]);
      } else {
        for (std::size_t a = 1; a < p; ++a) js.push_back(a);
        et.push_back("(all)");
      }
      const std::size_t nr = (m - 1) * js.size();
      Vec Rm(nr * q, 0.0), e(nr, 0.0);
      std::size_t k = 0;
      for (std::size_t i = 0; i + 1 < m; ++i) {
        for (std::size_t j : js) {
          Rm[(i * p + j) * nr + k] = -1;
          Rm[((i + 1) * p + j) * nr + k] = 1;
          e[k] = B[(i + 1) * p + j] - B[i * p + j];
          ++k;
        }
      }
      Vec Rt(q * nr);
      for (std::size_t a = 0; a < nr; ++a) {
        for (std::size_t b = 0; b < q; ++b) Rt[a * q + b] = Rm[b * nr + a];
      }
      const Vec rv = mmul(mmul(Rm, nr, q, v, q), nr, q, Rt, nr);
      Vec inv;
      double stt = NA;
      if (ginv(rv, nr, inv)) {
        stt = 0.0;
        for (std::size_t a = 0; a < nr; ++a) {
          for (std::size_t b = 0; b < nr; ++b) stt += e[a] * inv[b * nr + a] * e[b];
        }
      }
      es.push_back(stt);
      ed.push_back(static_cast<double>(nr));
      ep.push_back(std::isnan(stt) ? NA : clab_pchisq(stt, static_cast<double>(nr), 0));
    }
    Frame eq;
    eq.str("term", et);
    eq.num("stat", es);
    eq.num("df", ed);
    eq.num("p", ep);
    put(out, "eq", eq.o);
  } else {
    put(out, "eq", Val());
  }
  // the least-squares coefficients
  Val ols = varr();
  {
    Vec A(p * p, 0.0), bb(p, 0.0), L;
    for (std::size_t a = 0; a < p; ++a) {
      for (std::size_t i = 0; i < n; ++i) bb[a] += w[i] * ds.X[a * n + i] * y[i];
      for (std::size_t b = 0; b < p; ++b) {
        double s = 0.0;
        for (std::size_t i = 0; i < n; ++i) s += w[i] * ds.X[a * n + i] * ds.X[b * n + i];
        A[b * p + a] = s;
      }
    }
    if (!chol(A, p, L)) return ckstop(c, "the design is not of full rank");
    const Vec o = csolve(L, p, bb);
    for (std::size_t a = 0; a < p; ++a) put(ols, ds.nm[a].c_str(), vnum(o[a]));
  }
  static const char *const sen[] = {"boot", "iid", "nid"};
  put(out, "ols", ols);
  put(out, "vcov", vmat(v, sat<int>(q), sat<int>(q)));
  put(out, "n", vnum(static_cast<double>(n)));
  put(out, "se", vstr(sen[sek]));
  put(out, "nboot", bt ? vnum(nbu) : Val());
  put(out, "seed", bt ? vnum(seed) : Val());
  put(out, "ncl", hcl ? vnum(static_cast<double>(rows.size())) : Val());
  put(out, "level", vnum(level));
  put(out, "notes", vnote(notes));
  return true;
}

}  // namespace vr
