// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// goprob(), acatlg(), lmspd() and bayord() (R/lan.R) for clab_jrun(): the
// same numbers in the same order of operations. A sum over the rows (or
// draws, or pairs of weights) is R's sum(), the values added in order in
// long double; every other sum runs left to right in double. Matrices are
// column-major. In R a seed left out is drawn from R's generator; here it
// is needed.

namespace vr {
namespace ln {

using Vec = std::vector<double>;
using Strs = std::vector<std::string>;

constexpr double PI = 3.14159265358979323846;

// R's sum().
inline double rs(const Vec &x) {
  long double s = 0;
  for (double e : x) s += e;
  return static_cast<double>(s);
}
// The sum of squares, left to right.
inline double ss(const Vec &v) {
  double s = 0;
  for (double e : v) s = s + e * e;
  return s;
}
// g'Vg, left to right.
inline double qf(const Vec &g, const Vec &v) {
  const std::size_t p = g.size();
  double s = 0;
  for (std::size_t u = 0; u < p; ++u) {
    for (std::size_t w = 0; w < p; ++w) s = s + g[u] * v[u + p * w] * g[w];
  }
  return s;
}

// The lower Cholesky factor of the p x p a; false when not positive
// definite.
inline bool chol(const Vec &a, std::size_t p, Vec &l) {
  l.assign(p * p, 0.0);
  for (std::size_t j = 0; j < p; ++j) {
    double s = a[j + p * j];
    for (std::size_t k = 0; k < j; ++k) s = s - l[j + p * k] * l[j + p * k];
    if (!(s > 0)) return false;
    l[j + p * j] = std::sqrt(s);
    for (std::size_t i = j + 1; i < p; ++i) {
      s = a[i + p * j];
      for (std::size_t k = 0; k < j; ++k) s = s - l[i + p * k] * l[j + p * k];
      l[i + p * j] = s / l[j + p * j];
    }
  }
  return true;
}
// L z = b.
inline Vec fw(const Vec &l, const Vec &b) {
  const std::size_t p = b.size();
  Vec z(p, 0.0);
  for (std::size_t i = 0; i < p; ++i) {
    double s = b[i];
    for (std::size_t k = 0; k < i; ++k) s = s - l[i + p * k] * z[k];
    z[i] = s / l[i + p * i];
  }
  return z;
}
// L L' x = b.
inline Vec slv(const Vec &l, const Vec &b) {
  Vec z = fw(l, b);
  const std::size_t p = b.size();
  for (std::size_t q = p; q-- > 0;) {
    double s = z[q];
    for (std::size_t k = q + 1; k < p; ++k) s = s - l[k + p * q] * z[k];
    z[q] = s / l[q + p * q];
  }
  return z;
}
// The inverse of L L'.
inline Vec vinv(const Vec &l, std::size_t p) {
  Vec v(p * p, 0.0), e(p, 0.0);
  for (std::size_t j = 0; j < p; ++j) {
    for (std::size_t i = 0; i < p; ++i) e[i] = i == j ? 1.0 : 0.0;
    const Vec x = slv(l, e);
    for (std::size_t i = 0; i < p; ++i) v[i + p * j] = x[i];
  }
  return v;
}

// quantile() of type 7, and the median as median() takes it.
inline double qt7(Vec s, double p) {
  std::sort(s.begin(), s.end());
  const double h = (static_cast<double>(s.size()) - 1) * p + 1, lo = std::floor(h), g = h - lo;
  return (1 - g) * s[sat<std::size_t>(lo) - 1] + g * s[sat<std::size_t>(std::ceil(h)) - 1];
}
inline double med(Vec s) {
  std::sort(s.begin(), s.end());
  const std::size_t n = s.size();
  return n % 2 == 1 ? s[(n + 1) / 2 - 1] : (s[n / 2 - 1] + s[n / 2]) / 2;
}

// Standard normals by Box-Muller from the uniforms u[o], u[o + 1], ...,
// k pairs.
inline void bm(const Vec &u, std::size_t o, std::size_t k, Vec &z) {
  z.assign(2 * k, 0.0);
  for (std::size_t q = 0; q < k; ++q) {
    const double r = std::sqrt(-2 * std::log(1 - u[o + 2 * q])), a = 2 * PI * u[o + 2 * q + 1];
    z[2 * q] = r * std::cos(a);
    z[2 * q + 1] = r * std::sin(a);
  }
}
inline Vec unif(double seed, std::size_t n) {
  Vec u(n);
  if (n) clab_unif(seed, sat<int>(n), u.data());
  return u;
}

// The ordered outcome and its design (.lanord()): x1 n x (k + 1), a column
// of 1 first; y the levels from 1.
struct Dat {
  int n = 0, M = 0;
  Vec x1;
  std::vector<int> y, pv;
  Strs lv, xn;
};
// The parameters (.lanmap()): col, the column of x1 from 0; thr, 0 for all
// thresholds, else the threshold from 1.
struct Map {
  std::vector<int> col, thr;
};
inline Map map(const std::vector<int> &pv, int J) {
  Map m;
  for (int j = 1; j <= J; ++j) {
    m.col.push_back(0);
    m.thr.push_back(j);
  }
  for (std::size_t k = 0; k < pv.size(); ++k) {
    for (int j = 1; j <= (pv[k] ? 1 : J); ++j) {
      m.col.push_back(sat<int>(k) + 1);
      m.thr.push_back(pv[k] ? 0 : j);
    }
  }
  return m;
}

// The checks of gologt() for data, y, x, par and lev.
inline bool dat(Ctx &c, Dat &o) {
  Val d;
  CK(ax::dat(c, c["data"], "data", d));
  ax::Cols yc, x;
  CK(ax::acol(c, d, "y", {1}, false, yc));
  CK(ax::acol(c, d, "x", {}, false, x));
  Vec xm;
  CK(ax::amat(c, d, x, xm));
  o.pv.assign(x.size(), 0);
  if (c.has("par")) {
    const Val pa = ax::asarr(c["par"]);
    bool ok = !pa.a.empty();
    Strs seen;
    for (const Val &e : pa.a) {
      ok = ok && e.t == Val::STR && ax::has(x, e.s) && !ax::has(seen, e.s);
      if (ok) seen.push_back(e.s);
    }
    if (!ok) return ckstop(c, "`par` must name columns of `x`, each once");
    for (std::size_t k = 0; k < x.size(); ++k) o.pv[k] = ax::has(seen, x[k]) ? 1 : 0;
  }
  const Val &ya = *ax::fc(d, yc[0]);
  CK(gol::lev(c, ya, yc[0], o.lv));
  o.n = sat<int>(ax::nr(d));
  o.M = sat<int>(o.lv.size());
  o.xn = x;
  const std::size_t n = zz(o.n);
  o.y.assign(n, 0);
  for (std::size_t i = 0; i < n; ++i) {
    o.y[i] = sat<int>(std::find(o.lv.begin(), o.lv.end(), ax::vlab(ya.a[i])) - o.lv.begin()) + 1;
  }
  o.x1.assign(n * (x.size() + 1), 1.0);
  for (std::size_t q = 0; q < xm.size(); ++q) o.x1[n + q] = xm[q];
  return true;
}

// The linear predictors, n x J.
inline Vec eta(const Vec &th, const Vec &x1, std::size_t n, const Map &mp, int J) {
  Vec e(n * zz(J), 0.0);
  for (std::size_t u = 0; u < th.size(); ++u) {
    const int t = mp.thr[u], j0 = t == 0 ? 0 : t - 1, j1 = t == 0 ? J : t;
    const double *x = &x1[zz(mp.col[u]) * n];
    for (int j = j0; j < j1; ++j) {
      double *ej = &e[zz(j) * n];
      for (std::size_t i = 0; i < n; ++i) ej[i] = ej[i] + x[i] * th[u];
    }
  }
  return e;
}

// The probabilities p (n x M) and a: P(y > j) or F(eta_j), n x J.
struct Pr {
  Vec p, a;
};
inline Pr prob(const Vec &e, std::size_t n, int J, bool acat) {
  const std::size_t sj = zz(J), M = sj + 1;
  Pr r;
  r.p.assign(n * M, 0.0);
  if (acat) {
    Vec s(n * M, 0.0), mx(n), tot(n), ex(n * M);
    r.a.assign(n * sj, 0.0);
    for (std::size_t j = 0; j < sj; ++j) {
      for (std::size_t i = 0; i < n; ++i) s[(j + 1) * n + i] = s[j * n + i] + e[j * n + i];
    }
    for (std::size_t i = 0; i < n; ++i) {
      mx[i] = s[i];
      for (std::size_t m = 1; m < M; ++m) mx[i] = s[m * n + i] > mx[i] ? s[m * n + i] : mx[i];
      for (std::size_t m = 0; m < M; ++m) ex[m * n + i] = std::exp(s[m * n + i] - mx[i]);
      tot[i] = ex[i];
      for (std::size_t m = 1; m < M; ++m) tot[i] = tot[i] + ex[m * n + i];
      for (std::size_t m = 0; m < M; ++m) r.p[m * n + i] = ex[m * n + i] / tot[i];
      r.a[(sj - 1) * n + i] = r.p[(M - 1) * n + i];
      for (std::size_t j = sj - 1; j-- > 0;) r.a[j * n + i] = r.a[(j + 1) * n + i] + r.p[(j + 1) * n + i];
    }
  } else {
    r.a.assign(n * sj, 0.0);
    for (std::size_t q = 0; q < n * sj; ++q) r.a[q] = 1 / (1 + std::exp(-e[q]));
    for (std::size_t i = 0; i < n; ++i) {
      r.p[i] = 1 - r.a[i];
      for (std::size_t m = 1; m < sj; ++m) r.p[m * n + i] = r.a[(m - 1) * n + i] - r.a[m * n + i];
      r.p[(M - 1) * n + i] = r.a[(sj - 1) * n + i];
    }
  }
  return r;
}

// The log-likelihood; -Inf where an observed level's probability is not
// positive.
inline double loglik(const Pr &pr, const std::vector<int> &y, Vec &lp) {
  const std::size_t n = y.size();
  lp.assign(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) lp[i] = pr.p[zz(y[i] - 1) * n + i];
  Vec lg(n);
  for (std::size_t i = 0; i < n; ++i) {
    if (!(lp[i] > 0)) return -Inf;
    lg[i] = std::log(lp[i]);
  }
  return rs(lg);
}

// The gradient of the log-likelihood in the parameters.
inline Vec grad(const Dat &d, const Map &mp, const Pr &pr, const Vec &lp, bool acat) {
  const std::size_t n = zz(d.n), J = zz(d.M) - 1;
  Vec r(n * J);
  for (std::size_t j = 0; j < J; ++j) {
    for (std::size_t i = 0; i < n; ++i) {
      const double a = pr.a[j * n + i];
      const int y = d.y[i], j1 = sat<int>(j) + 1;
      if (acat) {
        r[j * n + i] = static_cast<double>(y > j1) - a;
      } else {
        const double ind = static_cast<double>(static_cast<int>(y == j1 + 1) - static_cast<int>(y == j1));
        r[j * n + i] = a * (1 - a) * ind / lp[i];
      }
    }
  }
  const std::size_t P = mp.col.size();
  Vec g(P), rr(n), t(n);
  for (std::size_t u = 0; u < P; ++u) {
    const int th = mp.thr[u];
    const std::size_t f = th == 0 ? 0 : zz(th) - 1;
    for (std::size_t i = 0; i < n; ++i) rr[i] = r[f * n + i];
    if (th == 0) {
      for (std::size_t j = 1; j < J; ++j) {
        for (std::size_t i = 0; i < n; ++i) rr[i] = rr[i] + r[j * n + i];
      }
    }
    const double *x = &d.x1[zz(mp.col[u]) * n];
    for (std::size_t i = 0; i < n; ++i) t[i] = x[i] * rr[i];
    g[u] = rs(t);
  }
  return g;
}

// The information matrix of the parameters, plus the prior precision.
inline Vec hess(const Dat &d, const Map &mp, const Pr &pr, bool acat, double psd) {
  const std::size_t n = zz(d.n), J = zz(d.M) - 1, P = mp.col.size();
  std::vector<Vec> inf(J * J);
  for (std::size_t j = 0; j < J; ++j) {
    for (std::size_t k = j; k < J; ++k) {
      Vec &v = inf[j * J + k];
      v.assign(n, 0.0);
      for (std::size_t i = 0; i < n; ++i) {
        const double aj = pr.a[j * n + i], ak = pr.a[k * n + i];
        if (acat) {
          v[i] = ak - aj * ak;
        } else if (k == j) {
          v[i] = aj * (1 - aj) * (aj * (1 - aj)) * (1 / pr.p[j * n + i] + 1 / pr.p[(j + 1) * n + i]);
        } else if (k == j + 1) {
          v[i] = -(aj * (1 - aj) * (ak * (1 - ak))) / pr.p[k * n + i];
        } else {
          v[i] = 0 * pr.p[i];
        }
      }
    }
  }
  Vec h(P * P, 0.0), w(n), t(n);
  for (std::size_t u = 0; u < P; ++u) {
    for (std::size_t v = u; v < P; ++v) {
      const int tu = mp.thr[u], tv = mp.thr[v];
      const std::size_t u0 = tu == 0 ? 0 : zz(tu) - 1, u1 = tu == 0 ? J : zz(tu);
      const std::size_t v0 = tv == 0 ? 0 : zz(tv) - 1, v1 = tv == 0 ? J : zz(tv);
      std::fill(w.begin(), w.end(), 0.0);
      for (std::size_t j = u0; j < u1; ++j) {
        for (std::size_t k = v0; k < v1; ++k) {
          const Vec &e = j <= k ? inf[j * J + k] : inf[k * J + j];
          for (std::size_t i = 0; i < n; ++i) w[i] = w[i] + e[i];
        }
      }
      const double *xu = &d.x1[zz(mp.col[u]) * n], *xv = &d.x1[zz(mp.col[v]) * n];
      for (std::size_t i = 0; i < n; ++i) t[i] = xu[i] * xv[i] * w[i];
      h[u + P * v] = rs(t);
      h[v + P * u] = h[u + P * v];
    }
  }
  if (std::isfinite(psd)) {
    for (std::size_t u = 0; u < P; ++u) h[u + P * u] = h[u + P * u] + 1 / (psd * psd);
  }
  return h;
}

// The log posterior; with what 1 its gradient, with 2 its information.
struct Ev {
  double ll = 0;
  Vec g, h;
};
inline Ev ev(const Vec &th, const Dat &d, const Map &mp, bool acat, double psd, int what) {
  const Pr pr = prob(eta(th, d.x1, zz(d.n), mp, d.M - 1), zz(d.n), d.M - 1, acat);
  Ev o;
  Vec lp;
  o.ll = loglik(pr, d.y, lp);
  if (std::isfinite(psd)) o.ll = o.ll - ss(th) / (2 * psd * psd);
  if (what < 1 || !std::isfinite(o.ll)) return o;
  o.g = grad(d, mp, pr, lp, acat);
  if (std::isfinite(psd)) {
    for (std::size_t u = 0; u < th.size(); ++u) o.g[u] = o.g[u] - th[u] / (psd * psd);
  }
  if (what >= 2) o.h = hess(d, mp, pr, acat, psd);
  return o;
}

// The fixed start: intercepts from the levels' shares, slopes 0.
inline Vec start(const Dat &d, const Map &mp, bool acat) {
  const int M = d.M;
  std::vector<int> cn(zz(M), 0);
  for (int y : d.y) ++cn[zz(y - 1)];
  Vec th(mp.col.size(), 0.0);
  for (int j = 0; j < M - 1; ++j) {
    if (acat) {
      th[zz(j)] = std::log(static_cast<double>(cn[zz(j + 1)]) / static_cast<double>(cn[zz(j)]));
    } else {
      int s = 0;
      for (int m = j + 1; m < M; ++m) s += cn[zz(m)];
      const double g = static_cast<double>(s) / static_cast<double>(d.n);
      th[zz(j)] = std::log(g / (1 - g));
    }
  }
  return th;
}

constexpr const char *npd =
    "the information matrix is not positive definite: collinear columns in `x`, or levels of `y` that the covariates "
    "separate";

// Newton's method from the fixed start (.lanml()).
struct Ml {
  Vec th, v;
  double ll = 0;
  int iter = 0, conv = 0;
  Map mp;
};
inline bool ml(Ctx &c, const Dat &d, bool acat, double psd, int maxit, Ml &o) {
  o.mp = map(d.pv, d.M - 1);
  const std::size_t P = o.mp.col.size();
  Vec th = start(d, o.mp, acat), l;
  Ev e = ev(th, d, o.mp, acat, psd, 2);
  int it = 0, conv = 0;
  while (it < maxit && conv == 0) {
    ++it;
    if (!chol(e.h, P, l)) return ckstop(c, "%s", npd);
    const Vec s = slv(l, e.g);
    double t = 1;
    int k = 0;
    bool ok = false;
    Vec tn(P);
    Ev en;
    for (;;) {
      for (std::size_t u = 0; u < P; ++u) tn[u] = th[u] + t * s[u];
      en = ev(tn, d, o.mp, acat, psd, 2);
      ok = std::isfinite(en.ll) && en.ll >= e.ll - 1e-12 * (1 + std::fabs(e.ll));
      if (ok || k == 30) break;
      ++k;
      t = t / 2;
    }
    double mx = 0;
    if (!ok) {
      for (std::size_t u = 0; u < P; ++u) mx = std::fmax(mx, std::fabs(s[u]) / (1 + std::fabs(th[u])));
      conv = mx <= 1e-6 ? 1 : 0;
      break;
    }
    for (std::size_t u = 0; u < P; ++u) mx = std::fmax(mx, std::fabs(t * s[u]) / (1 + std::fabs(th[u])));
    conv = mx <= 1e-10 ? 1 : 0;
    th = tn;
    e = en;
  }
  if (!chol(e.h, P, l)) return ckstop(c, "%s", npd);
  o.th = th;
  o.v = vinv(l, P);
  o.ll = e.ll;
  o.iter = it;
  o.conv = conv;
  return true;
}

// The term and threshold labels of the parameters.
inline void labs(const Dat &d, const Map &mp, Strs &term, Strs &thr) {
  term.clear();
  thr.clear();
  for (std::size_t u = 0; u < mp.col.size(); ++u) {
    term.push_back(mp.col[u] == 0 ? "(Intercept)" : d.xn[zz(mp.col[u]) - 1]);
    const int t = mp.thr[u];
    thr.push_back(t == 0 ? "all" : d.lv[zz(t) - 1] + "|" + d.lv[zz(t)]);
  }
}

// The Wald tests of equal slopes (.lanwd()).
inline void wald(const Ml &k, const Dat &d, Vec &st, Vec &df, Vec &pv) {
  const std::size_t J = zz(d.M) - 1, P = k.th.size();
  st.clear();
  df.clear();
  pv.clear();
  for (std::size_t q = 0; q < d.pv.size(); ++q) {
    if (d.pv[q]) {
      st.push_back(NA);
      df.push_back(NA);
      pv.push_back(NA);
      continue;
    }
    std::vector<std::size_t> ix;
    for (std::size_t u = 0; u < P; ++u) {
      if (k.mp.col[u] == sat<int>(q) + 1) ix.push_back(u);
    }
    const std::size_t m = J - 1;
    Vec dd(m), vd(m * m), l;
    for (std::size_t a = 0; a < m; ++a) dd[a] = k.th[ix[a + 1]] - k.th[ix[a]];
    const Vec &v = k.v;
    for (std::size_t b = 0; b < m; ++b) {
      for (std::size_t a = 0; a < m; ++a) {
        vd[a + m * b] = v[ix[a + 1] + P * ix[b + 1]] - v[ix[a + 1] + P * ix[b]] - v[ix[a] + P * ix[b + 1]] +
                        v[ix[a] + P * ix[b]];
      }
    }
    df.push_back(static_cast<double>(m));
    if (!chol(vd, m, l)) {
      st.push_back(NA);
      pv.push_back(NA);
      continue;
    }
    const double s = ss(fw(l, dd));
    st.push_back(s);
    pv.push_back(clab_pchisq(s, static_cast<double>(m), 0));
  }
}

// The table of a fit laid out as gologt()'s (.lanout()).
inline Val coef(const Ml &k, const Dat &d, double z, Strs &term, Strs &thr, Vec &se) {
  labs(d, k.mp, term, thr);
  const std::size_t P = k.th.size();
  Vec zv(P), pr(P), lo(P), hi(P);
  se.assign(P, 0.0);
  for (std::size_t u = 0; u < P; ++u) {
    const double e = k.th[u], s = std::sqrt(k.v[u + P * u]);
    se[u] = s;
    zv[u] = e / s;
    pr[u] = 2 * clab_pnorm(-std::fabs(zv[u]));
    lo[u] = e - z * s;
    hi[u] = e + z * s;
  }
  Frame f;
  f.str("term", term);
  f.str("thr", thr);
  f.num("est", k.th);
  f.num("se", se);
  f.num("z", zv);
  f.num("p", pr);
  f.num("lo", lo);
  f.num("hi", hi);
  return f.o;
}

// level, strictly between 0 and 1.
inline bool level(Ctx &c, double &lv) {
  Nv d;
  CK(cknumd(c, "level", 0.95, d));
  if (d[0] <= 0 || d[0] >= 1) return ckstop(c, "`level` must be strictly between 0 and 1");
  lv = d[0];
  return true;
}
// The seed of the package's generator: needed here.
inline bool seed(Ctx &c, double &s) {
  if (!c.has("seed")) return c.fail("`seed` is needed outside R: one whole number from 0.");
  const Val &o = c["seed"];
  const Val &e = o.t == Val::ARR && o.a.size() == 1 ? o.a[0] : o;
  const double v = e.t == Val::NUM ? e.n : NaN;
  if (std::isnan(v) || v < 0 || v != std::floor(v) || v >= 9007199254740992.0) {
    return c.fail("`seed` must be one whole number from 0, below 2^53.");
  }
  s = v;
  return true;
}

// goprob()'s model of a fit (.lanfm()).
struct Mod {
  Vec th, v, dr;
  Map mp;
  int J = 0;
  std::size_t S = 0;
  Strs lev, cov;
  bool acat = false;
};
// A matrix given as an array of rows, without a refusal.
inline bool qmat(const Val &o, int &nr, int &nc, Vec &v) {
  int dim[2] = {-1, -1};
  if (o.t != Val::ARR || o.a.empty() || o.a[0].t != Val::ARR || !shape(o, 2, dim, 0)) return false;
  v.assign(zz(dim[0]) * zz(dim[1]), 0.0);
  bool bad = false;
  fill(o, 2, dim, 0, 0, 1, v, bad, true);
  nr = dim[0];
  nc = dim[1];
  return true;
}
inline bool strs(const Val &o, Strs &s) {
  s.clear();
  if (o.t != Val::ARR) return false;
  for (const Val &e : o.a) {
    if (e.t != Val::STR) return false;
    s.push_back(e.s);
  }
  return true;
}
constexpr const char *badfit = "`fit` must be a result of gologt(), acatlg(), bayord() or lgtreg()";

inline bool fmo(Ctx &c, const Val &fit, Mod &m) {
  const Val &cf = col(fit, "coef");
  Strs tm, tr;
  const Val &ev = col(cf, "est");
  int nr = 0, nc = 0;
  bool ok = strs(col(cf, "term"), tm) && strs(col(cf, "thr"), tr) && ev.t == Val::ARR && isnum(ev) &&
            !tm.empty() && tm.size() == tr.size() && vlen(ev) == tm.size() && qmat(col(fit, "vcov"), nr, nc, m.v) &&
            zz(nr) == tm.size() && zz(nc) == tm.size() && strs(ax::asarr(col(fit, "lev")), m.lev);
  const std::size_t P = tm.size();
  int J = 0;
  for (std::size_t u = 0; ok && u < P; ++u) J += tm[u] == "(Intercept)" ? 1 : 0;
  if (!ok || J < 1 || zz(J) != m.lev.size() - 1) return ckstop(c, "%s", badfit);
  std::vector<int> pv;
  for (std::size_t u = 0; u < P; ++u) {
    if (tm[u] == "(Intercept)" || ax::has(m.cov, tm[u])) continue;
    m.cov.push_back(tm[u]);
    int any = 0;
    for (std::size_t w = 0; w < P; ++w) any = any || (tm[w] == tm[u] && tr[w] == "all");
    pv.push_back(any);
  }
  m.mp = map(pv, J);
  m.J = J;
  m.th = dbl(ev);
  const Val &dv = col(fit, "draws");
  if (dv.t != Val::NUL) {
    ok = qmat(dv, nr, nc, m.dr) && zz(nc) == P;
    m.S = zz(nr);
  }
  if (m.mp.col.size() != P || !ok) return ckstop(c, "%s", badfit);
  const Val &fm = col(fit, "fam");
  const Val &fe = fm.t == Val::ARR && fm.a.size() == 1 ? fm.a[0] : fm;
  m.acat = fe.t == Val::STR && fe.s == "acat";
  return true;
}

inline bool fml(Ctx &c, const Val &fit, Mod &m) {
  const Val &cf = col(fit, "coef");
  bool ok = cf.t == Val::OBJ && cf.a.size() >= 2 && col(fit, "dev").t != Val::NUL;
  for (const Val &e : cf.a) ok = ok && e.t == Val::NUM;
  if (!ok) return ckstop(c, "%s", badfit);
  if (!c.has("x")) return ckstop(c, "`x` is needed with a fit of lgtreg(): the matrix it was given");
  Nv x;
  CK(cknum(c, c["x"], "x", x, false));
  const std::size_t n = x.nr < 0 ? x.n() : zz(x.nr), p = x.nr < 0 ? 1 : zz(x.nc);
  if (p != cf.a.size() - 1) return ckstop(c, "`x` must have the %d columns of the fit", sat<int>(cf.a.size()) - 1);
  Dat d;
  d.n = sat<int>(n);
  d.M = 2;
  d.x1.assign(n * (p + 1), 1.0);
  for (std::size_t q = 0; q < n * p; ++q) d.x1[n + q] = x.v[q];
  m.th.clear();
  for (const Val &e : cf.a) m.th.push_back(e.n);
  m.mp = map(std::vector<int>(p, 0), 1);
  m.J = 1;
  const Pr pr = prob(eta(m.th, d.x1, n, m.mp, 1), n, 1, false);
  Vec l;
  if (!chol(hess(d, m.mp, pr, false, Inf), p + 1, l)) return ckstop(c, "the covariance of the fit is singular");
  m.v = vinv(l, p + 1);
  m.lev = {"0", "1"};
  m.cov.assign(cf.k.begin() + 1, cf.k.end());
  m.acat = false;
  return true;
}

inline bool fm(Ctx &c, Mod &m) {
  const Val &fit = c["fit"];
  const Val &cf = fit.t == Val::OBJ ? col(fit, "coef") : nul;
  if (cf.t == Val::OBJ && col(cf, "term").t != Val::NUL && col(cf, "est").t != Val::NUL) return fmo(c, fit, m);
  return fml(c, fit, m);
}

// The probabilities at the profiles (np x M) and their gradients: g[m] np
// x P.
inline void pg(const Mod &m, const Vec &x1, std::size_t np, Vec &p, std::vector<Vec> &g) {
  const std::size_t J = zz(m.J), M = J + 1, P = m.th.size();
  const Pr pr = prob(eta(m.th, x1, np, m.mp, m.J), np, m.J, m.acat);
  p = pr.p;
  g.assign(M, Vec(np * P, 0.0));
  std::vector<Vec> dm(J, Vec(np));
  Vec s(np);
  for (std::size_t q = 0; q < M; ++q) {
    for (std::size_t j = 0; j < J; ++j) {
      for (std::size_t i = 0; i < np; ++i) {
        const double a = pr.a[j * np + i];
        if (m.acat) {
          dm[j][i] = pr.p[q * np + i] * (static_cast<double>(q + 1 > j + 1) - a);
        } else {
          const double ind = static_cast<double>(static_cast<int>(q == j + 1) - static_cast<int>(q == j));
          dm[j][i] = a * (1 - a) * ind;
        }
      }
    }
    for (std::size_t u = 0; u < P; ++u) {
      const int t = m.mp.thr[u];
      s = dm[t == 0 ? 0 : zz(t) - 1];
      if (t == 0) {
        for (std::size_t j = 1; j < J; ++j) {
          for (std::size_t i = 0; i < np; ++i) s[i] = s[i] + dm[j][i];
        }
      }
      const double *x = &x1[zz(m.mp.col[u]) * np];
      for (std::size_t i = 0; i < np; ++i) g[q][i + np * u] = x[i] * s[i];
    }
  }
}

inline double pmx0(double x) { return std::isnan(x) ? x : (x < 0 ? 0.0 : x); }
inline double pmn1(double x) { return std::isnan(x) ? x : (x > 1 ? 1.0 : x); }

// The columns of goprob()'s three tables, profile-major.
struct Tab {
  Vec c[12];
};
inline Val tabs(std::size_t np, const std::vector<std::size_t> &ot, std::size_t ref, const Strs &lev, const Tab &t) {
  const std::size_t M = lev.size();
  std::vector<int> pp, po, pr;
  Strs lp, lo;
  for (std::size_t i = 0; i < np; ++i) {
    for (std::size_t q = 0; q < M; ++q) {
      pp.push_back(sat<int>(i) + 1);
      lp.push_back(lev[q]);
    }
  }
  for (std::size_t i : ot) {
    for (std::size_t q = 0; q < M; ++q) {
      po.push_back(sat<int>(i) + 1);
      pr.push_back(sat<int>(ref) + 1);
      lo.push_back(lev[q]);
    }
  }
  static const char *const pn[] = {"p", "se", "lo", "hi"}, *const dn[] = {"d", "se", "lo", "hi"},
                           *const rn[] = {"r", "se", "lo", "hi"};
  Frame a, b, r;
  a.ints("prof", pp.data(), pp.size());
  a.str("lev", lp);
  for (int k = 0; k < 4; ++k) a.num(pn[k], t.c[k]);
  for (Frame *f : {&b, &r}) {
    f->ints("prof", po.data(), po.size());
    f->ints("ref", pr.data(), pr.size());
    f->str("lev", lo);
  }
  for (int k = 0; k < 4; ++k) {
    b.num(dn[k], t.c[4 + k]);
    r.num(rn[k], t.c[8 + k]);
  }
  Val o = vobj();
  put(o, "prob", a.o);
  put(o, "diff", b.o);
  put(o, "ratio", r.o);
  return o;
}

// goprob() by the delta method.
inline Val del(const Mod &m, const Vec &x1, std::size_t np, std::size_t ref, double z) {
  Vec p;
  std::vector<Vec> g;
  pg(m, x1, np, p, g);
  const std::size_t M = zz(m.J) + 1, P = m.th.size();
  std::vector<std::size_t> ot;
  for (std::size_t i = 0; i < np; ++i) {
    if (i != ref) ot.push_back(i);
  }
  auto row = [&](std::size_t q, std::size_t i) {
    Vec r(P);
    for (std::size_t u = 0; u < P; ++u) r[u] = g[q][i + np * u];
    return r;
  };
  Tab t;
  for (std::size_t i = 0; i < np; ++i) {
    for (std::size_t q = 0; q < M; ++q) {
      const double e = p[q * np + i], s = std::sqrt(qf(row(q, i), m.v));
      t.c[0].push_back(e);
      t.c[1].push_back(s);
      t.c[2].push_back(pmx0(e - z * s));
      t.c[3].push_back(pmn1(e + z * s));
    }
  }
  for (std::size_t i : ot) {
    for (std::size_t q = 0; q < M; ++q) {
      const Vec ga = row(q, i), gr = row(q, ref);
      const double pa = p[q * np + i], pr = p[q * np + ref];
      Vec hd(P), hr(P);
      for (std::size_t u = 0; u < P; ++u) {
        hd[u] = 100 * (ga[u] - gr[u]);
        hr[u] = ga[u] / pa - gr[u] / pr;
      }
      const double d = 100 * (pa - pr), sd = std::sqrt(qf(hd, m.v));
      const double r = pa / pr, sl = std::sqrt(qf(hr, m.v));
      t.c[4].push_back(d);
      t.c[5].push_back(sd);
      t.c[6].push_back(d - z * sd);
      t.c[7].push_back(d + z * sd);
      t.c[8].push_back(r);
      t.c[9].push_back(r * sl);
      t.c[10].push_back(std::exp(std::log(r) - z * sl));
      t.c[11].push_back(std::exp(std::log(r) + z * sl));
    }
  }
  return tabs(np, ot, ref, m.lev, t);
}

// goprob() over draws (S x P, column-major): simulated (point estimates
// the fit's) or posterior (their means).
inline Val sims(const Mod &m, const Vec &x1, std::size_t np, std::size_t ref, const Vec &dr, std::size_t S, double lvl,
                bool post) {
  const std::size_t M = zz(m.J) + 1, P = m.th.size();
  std::vector<Vec> ps(S);
  Vec th(P);
  for (std::size_t s = 0; s < S; ++s) {
    for (std::size_t u = 0; u < P; ++u) th[u] = dr[s + S * u];
    ps[s] = prob(eta(th, x1, np, m.mp, m.J), np, m.J, m.acat).p;
  }
  const Vec p0 = prob(eta(m.th, x1, np, m.mp, m.J), np, m.J, m.acat).p;
  const double a = (1 - lvl) / 2;
  Tab t;
  Vec v(S);
  auto sm = [&](double pt, int k) {
    const double mn = rs(v) / static_cast<double>(S);
    Vec d2(S);
    for (std::size_t s = 0; s < S; ++s) d2[s] = (v[s] - mn) * (v[s] - mn);
    t.c[k].push_back(post ? mn : pt);
    t.c[k + 1].push_back(std::sqrt(rs(d2) / (static_cast<double>(S) - 1)));
    t.c[k + 2].push_back(qt7(v, a));
    t.c[k + 3].push_back(qt7(v, 1 - a));
  };
  std::vector<std::size_t> ot;
  for (std::size_t i = 0; i < np; ++i) {
    if (i != ref) ot.push_back(i);
  }
  for (std::size_t i = 0; i < np; ++i) {
    for (std::size_t q = 0; q < M; ++q) {
      for (std::size_t s = 0; s < S; ++s) v[s] = ps[s][q * np + i];
      sm(p0[q * np + i], 0);
    }
  }
  for (std::size_t i : ot) {
    for (std::size_t q = 0; q < M; ++q) {
      const std::size_t ia = q * np + i, ir = q * np + ref;
      for (std::size_t s = 0; s < S; ++s) v[s] = 100 * (ps[s][ia] - ps[s][ir]);
      sm(100 * (p0[ia] - p0[ir]), 4);
      for (std::size_t s = 0; s < S; ++s) v[s] = ps[s][ia] / ps[s][ir];
      sm(p0[ia] / p0[ir], 8);
    }
  }
  return tabs(np, ot, ref, m.lev, t);
}

// nsim coefficient vectors th + L z (.lansim()), nsim x P column-major.
inline bool sim(Ctx &c, const Mod &m, std::size_t nsim, double sd, Vec &out) {
  const std::size_t P = m.th.size(), nz = 2 * ((P + 1) / 2);
  Vec l, z;
  if (!chol(m.v, P, l)) return ckstop(c, "the covariance of the fit is not positive definite");
  bm(unif(sd, nz * nsim), 0, nz * nsim / 2, z);
  out.assign(nsim * P, 0.0);
  for (std::size_t j = 0; j < P; ++j) {
    for (std::size_t s = 0; s < nsim; ++s) {
      double a = m.th[j];
      for (std::size_t k = 0; k <= j; ++k) a = a + l[j + P * k] * z[s * nz + k];
      out[s + nsim * j] = a;
    }
  }
  return true;
}

// Least squares (.lanols()): residuals, fit and the inverse of X'X.
inline bool ols(Ctx &c, const Vec &y, const Vec &x1, std::size_t n, std::size_t k, Vec &e, Vec &ft, Vec &xi) {
  Vec a(k * k), xy(k), t(n), l;
  for (std::size_t i = 0; i < k; ++i) {
    for (std::size_t q = 0; q < n; ++q) t[q] = x1[i * n + q] * y[q];
    xy[i] = rs(t);
    for (std::size_t j = 0; j <= i; ++j) {
      for (std::size_t q = 0; q < n; ++q) t[q] = x1[i * n + q] * x1[j * n + q];
      a[i + k * j] = rs(t);
      a[j + k * i] = a[i + k * j];
    }
  }
  if (!chol(a, k, l)) return ckstop(c, "the columns of `x` are collinear");
  const Vec b = slv(l, xy);
  ft.assign(n, 0.0);
  for (std::size_t i = 0; i < k; ++i) {
    for (std::size_t q = 0; q < n; ++q) ft[q] = ft[q] + x1[i * n + q] * b[i];
  }
  e.assign(n, 0.0);
  for (std::size_t q = 0; q < n; ++q) e[q] = y[q] - ft[q];
  xi = vinv(l, k);
  return true;
}

// W v and W'v (.lanwv(), .lanwtv()): per unit, in the order of the pairs.
inline Vec wv(const Wcsr &w, const Vec &v, std::size_t n) {
  Vec o(n);
  for (std::size_t i = 0; i < n; ++i) {
    long double s = 0;
    for (int q = w.rp[i]; q < w.rp[i + 1]; ++q) s += w.w[zz(q)] * v[zz(w.ci[zz(q)])];
    o[i] = static_cast<double>(s);
  }
  return o;
}
inline Vec wtv(const Wcsr &w, const Vec &v, std::size_t n) {
  std::vector<long double> s(n, 0);
  for (std::size_t i = 0; i < n; ++i) {
    for (int q = w.rp[i]; q < w.rp[i + 1]; ++q) s[zz(w.ci[zz(q)])] += w.w[zz(q)] * v[i];
  }
  Vec o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = static_cast<double>(s[i]);
  return o;
}
// tr(A B) and A B of k x k matrices, left to right.
inline double tab(const Vec &a, const Vec &b, std::size_t k) {
  double s = 0;
  for (std::size_t i = 0; i < k; ++i) {
    for (std::size_t j = 0; j < k; ++j) s = s + a[i + k * j] * b[j + k * i];
  }
  return s;
}
inline Vec mm(const Vec &a, const Vec &b, std::size_t k) {
  Vec m(k * k);
  for (std::size_t i = 0; i < k; ++i) {
    for (std::size_t j = 0; j < k; ++j) {
      double s = 0;
      for (std::size_t q = 0; q < k; ++q) s = s + a[i + k * q] * b[q + k * j];
      m[i + k * j] = s;
    }
  }
  return m;
}
// A'B of two n x k matrices, each entry R's sum().
inline Vec cp(const Vec &a, const Vec &b, std::size_t n, std::size_t k) {
  Vec m(k * k), t(n);
  for (std::size_t i = 0; i < k; ++i) {
    for (std::size_t j = 0; j < k; ++j) {
      for (std::size_t q = 0; q < n; ++q) t[q] = a[i * n + q] * b[j * n + q];
      m[i + k * j] = rs(t);
    }
  }
  return m;
}

// One chain of Hamiltonian Monte Carlo (.lanhmc()).
struct Chain {
  Vec d;  // iter x P, column-major
  double acc = 0, div = 0;
};
struct Hmc {
  const Dat *d;
  const Ml *k;
  bool acat = false;
  double psd;
  Vec l;
  std::size_t P;
  // m + L z
  Vec lz(const Vec &z) const {
    Vec t(P);
    for (std::size_t j = 0; j < P; ++j) {
      double s = k->th[j];
      for (std::size_t q = 0; q <= j; ++q) s = s + l[j + P * q] * z[q];
      t[j] = s;
    }
    return t;
  }
  // the potential and its gradient in z; false where impossible
  bool uz(const Vec &z, double &u, Vec &gz) const {
    const Ev e = ev(lz(z), *d, k->mp, acat, psd, 1);
    if (!std::isfinite(e.ll)) {
      u = Inf;
      return false;
    }
    gz.assign(P, 0.0);
    for (std::size_t j = 0; j < P; ++j) {
      double s = 0;
      for (std::size_t q = j; q < P; ++q) s = s + l[q + P * j] * e.g[q];
      gz[j] = -s;
    }
    u = -e.ll;
    return true;
  }
  Chain run(double eps, int nl, std::size_t iter, std::size_t warm, double sd) const {
    const std::size_t nz = 2 * ((P + 1) / 2), tot = warm + iter;
    const Vec u = unif(sd, nz + tot * (nz + 2));
    Vec z, p, g, gn, zn, pn;
    bm(u, 0, nz / 2, z);
    z.resize(P);
    for (double &e : z) e = 2 * e;
    double cu = 0;
    if (!uz(z, cu, g)) {
      for (double &e : z) e = 0 * e;
      uz(z, cu, g);
    }
    Chain o;
    o.d.assign(iter * P, 0.0);
    for (std::size_t t = 1; t <= tot; ++t) {
      const std::size_t of = nz + (t - 1) * (nz + 2);
      bm(u, of, nz / 2, p);
      p.resize(P);
      const double e = eps * (0.8 + 0.4 * u[of + nz]), h = 0.5 * e;
      const double h0 = cu + 0.5 * ss(p);
      pn = p;
      for (std::size_t j = 0; j < P; ++j) pn[j] = pn[j] - h * g[j];
      zn = z;
      double un = 0;
      bool ok = true;
      for (int s = 1; s <= nl && ok; ++s) {
        for (std::size_t j = 0; j < P; ++j) zn[j] = zn[j] + e * pn[j];
        ok = uz(zn, un, gn);
        for (std::size_t j = 0; ok && j < P; ++j) ok = std::isfinite(gn[j]);
        const double f = s < nl ? e : h;
        for (std::size_t j = 0; ok && j < P; ++j) pn[j] = pn[j] - f * gn[j];
      }
      if (!ok) {
        if (t > warm) o.div = o.div + 1;
      } else if (std::log(u[of + nz + 1]) < h0 - (un + 0.5 * ss(pn))) {
        z = zn;
        cu = un;
        g = gn;
        if (t > warm) o.acc = o.acc + 1;
      }
      if (t > warm) {
        const Vec th = lz(z);
        for (std::size_t j = 0; j < P; ++j) o.d[(t - warm - 1) + iter * j] = th[j];
      }
    }
    o.acc = o.acc / static_cast<double>(iter);
    return o;
  }
};

// The split chains (.lansp()) of an n x m matrix: n2 rows, 2m columns.
inline Vec split(const Vec &x, std::size_t n, std::size_t m, std::size_t &n2) {
  const double h = static_cast<double>(n) / 2;
  const std::size_t a = static_cast<std::size_t>(std::floor(h)), b = static_cast<std::size_t>(std::ceil(h + 1));
  n2 = a;
  Vec o(a * 2 * m);
  for (std::size_t c = 0; c < m; ++c) {
    for (std::size_t i = 0; i < a; ++i) {
      o[i + a * c] = x[i + n * c];
      o[i + a * (m + c)] = x[b - 1 + i + n * c];
    }
  }
  return o;
}
// Rank-normalised values (.lanzs()).
// Values within 1e-12 of the largest magnitude of one another share their
// average rank (.lanzs()): the folded draws of the two middle draws are
// equal in exact arithmetic and differ by rounding.
inline Vec zs(const Vec &x) {
  const std::size_t N = x.size();
  Vec r(N);
  std::vector<std::size_t> o(N);
  for (std::size_t q = 0; q < N; ++q) o[q] = q;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return x[a] < x[b]; });
  double mx = 0;
  for (double e : x) mx = std::fmax(mx, std::fabs(e));
  for (std::size_t a = 0; a < N;) {
    std::size_t b = a + 1;
    while (b < N && x[o[b]] - x[o[b - 1]] <= 1e-12 * mx) ++b;
    for (std::size_t q = a; q < b; ++q) r[o[q]] = (static_cast<double>(a + b) + 1) / 2;
    a = b;
  }
  for (std::size_t q = 0; q < N; ++q) r[q] = clab_qnorm((r[q] - 3.0 / 8) / (static_cast<double>(N) - 2 * 3.0 / 8 + 1));
  return r;
}
// The chain means of an n x m matrix.
inline Vec cmean(const Vec &x, std::size_t n, std::size_t m) {
  Vec cm(m), t(n);
  for (std::size_t c = 0; c < m; ++c) {
    for (std::size_t i = 0; i < n; ++i) t[i] = x[i + n * c];
    cm[c] = rs(t) / static_cast<double>(n);
  }
  return cm;
}
// sum((v - c)^2), R's sum().
// Each square is a double before it joins the sum, as rs() of a vector of
// them would have it; no vector, whose destructor gcc 16 reports once this
// is inlined (-Wfree-nonheap-object).
inline double sdev(const Vec &v, double c) {
  long double s = 0;
  for (double e : v) {
    const double q = (e - c) * (e - c);
    s += q;
  }
  return static_cast<double>(s);
}
// R-hat of chains in columns (.lanr0()).
inline double rhat0(const Vec &x, std::size_t n, std::size_t m) {
  const Vec cm = cmean(x, n, m);
  Vec cv(m), t(n);
  for (std::size_t c = 0; c < m; ++c) {
    for (std::size_t i = 0; i < n; ++i) t[i] = x[i + n * c];
    cv[c] = sdev(t, cm[c]) / (static_cast<double>(n) - 1);
  }
  const double dn = static_cast<double>(n), dm = static_cast<double>(m), mm = rs(cm) / dm;
  const double vb = dn * (sdev(cm, mm) / (dm - 1)), vw = rs(cv) / dm;
  return std::sqrt((vb / vw + dn - 1) / dn);
}
inline bool flat(const Vec &v) {
  for (double e : v) {
    if (!std::isfinite(e)) return true;
  }
  return *std::max_element(v.begin(), v.end()) == *std::min_element(v.begin(), v.end());
}
// The rank-normalised split R-hat (.lanrh()).
inline double rhat(const Vec &x, std::size_t n, std::size_t m) {
  if (flat(x)) return NA;
  // the halves first: split() sets n2, and the order in which the
  // arguments of one call are evaluated is not fixed
  std::size_t n2 = 0;
  const Vec xs = zs(split(x, n, m, n2));
  const double b = rhat0(xs, n2, 2 * m);
  const double md = med(x);
  Vec f(x.size());
  for (std::size_t q = 0; q < x.size(); ++q) f[q] = std::fabs(x[q] - md);
  const Vec fs = zs(split(f, n, m, n2));
  const double t = rhat0(fs, n2, 2 * m);
  return std::fmax(b, t);
}
// The bulk effective sample size (.lanes(), .lanes0()).
inline double ess(const Vec &x0, std::size_t n0, std::size_t m0) {
  if (flat(x0) || n0 < 6) return NA;
  std::size_t n = 0;
  const Vec x = zs(split(x0, n0, m0, n));
  const std::size_t k = 2 * m0;
  const Vec cm = cmean(x, n, k);
  Vec yc(x.size());
  for (std::size_t c = 0; c < k; ++c) {
    for (std::size_t i = 0; i < n; ++i) yc[i + n * c] = x[i + n * c] - cm[c];
  }
  const double dn = static_cast<double>(n), dk = static_cast<double>(k);
  auto ac = [&](double lag) {
    const std::size_t L = static_cast<std::size_t>(lag);
    double s = 0;
    Vec t(n - L);
    for (std::size_t c = 0; c < k; ++c) {
      for (std::size_t i = 0; i + L < n; ++i) t[i] = yc[i + n * c] * yc[i + L + n * c];
      s = s + rs(t) / dn;
    }
    return s / dk;
  };
  const double mv = ac(0) * dn / (dn - 1);
  const double vp = mv * (dn - 1) / dn + sdev(cm, rs(cm) / dk) / (dk - 1);
  Vec rho(n, 0.0);
  rho[0] = 1;
  double t = 0, re = 1, ro = 1 - (mv - ac(1)) / vp;
  rho[1] = ro;
  while (t < dn - 5 && !std::isnan(re + ro) && re + ro > 0) {
    t = t + 2;
    re = 1 - (mv - ac(t)) / vp;
    ro = 1 - (mv - ac(t + 1)) / vp;
    if (re + ro >= 0) {
      rho[static_cast<std::size_t>(t)] = re;
      rho[static_cast<std::size_t>(t) + 1] = ro;
    }
  }
  const std::size_t mt = static_cast<std::size_t>(t);
  if (re > 0) rho[mt] = re;
  for (std::size_t q = 2; q + 2 <= mt; q += 2) {
    if (rho[q] + rho[q + 1] > rho[q - 2] + rho[q - 1]) {
      rho[q] = (rho[q - 2] + rho[q - 1]) / 2;
      rho[q + 1] = rho[q];
    }
  }
  const Vec hd(rho.begin(), rho.begin() + static_cast<std::ptrdiff_t>(mt > 0 ? mt : 1));
  const double e = dk * dn, tau = -1 + 2 * rs(hd) + rho[mt];
  return e / std::fmax(tau, 1 / std::log10(e));
}

}  // namespace ln

bool acatlg(Ctx &c, Val &out) {
  ln::Dat d;
  CK(ln::dat(c, d));
  double lvl = 0;
  CK(ln::level(c, lvl));
  Nv mi;
  CK(cknumd(c, "maxit", 100, mi, 1, 10000, false, true));
  const int mx = sat<int>(mi[0]);
  ln::Ml k;
  CK(ln::ml(c, d, true, Inf, mx, k));
  const int J = d.M - 1;
  int fr = 0;
  for (int v : d.pv) fr += v == 0 ? 1 : 0;
  double lr[3] = {NA, NA, NA};
  if (fr > 0) {
    ln::Dat d0 = d;
    d0.pv.assign(d.pv.size(), 1);
    ln::Ml k0;
    CK(ln::ml(c, d0, true, Inf, mx, k0));
    lr[0] = std::fmax(2 * (k.ll - k0.ll), 0.0);
    lr[1] = static_cast<double>(fr) * (J - 1);
    lr[2] = clab_pchisq(lr[0], lr[1], 0);
  }
  ln::Strs term, thr;
  ln::Vec se, ws, wf, wp;
  const Val cf = ln::coef(k, d, clab_qnorm(0.5 + 0.5 * lvl), term, thr, se);
  ln::wald(k, d, ws, wf, wp);
  Frame w;
  w.str("term", d.xn);
  w.num("stat", ws);
  w.num("df", wf);
  w.num("p", wp);
  const double np = static_cast<double>(k.th.size()), ll = k.ll;
  static const char *const lrn[] = {"stat", "df", "p"}, *const fn[] = {"loglik", "aic", "bic", "iter", "conv"};
  const double ft[5] = {ll, -2 * ll + 2 * np, -2 * ll + std::log(static_cast<double>(d.n)) * np,
                        static_cast<double>(k.iter), static_cast<double>(k.conv)};
  out = vobj();
  put(out, "coef", cf);
  put(out, "wald", w.o);
  put(out, "lr", nvec(3, lrn, lr));
  put(out, "fit", nvec(5, fn, ft));
  put(out, "vcov", vmat(k.v, sat<int>(k.th.size()), sat<int>(k.th.size())));
  put(out, "lev", vstrs(d.lv));
  put(out, "n", vnum(d.n));
  put(out, "fam", vstr("acat"));
  return true;
}

bool goprob(Ctx &c, Val &out) {
  ln::Mod m;
  CK(ln::fm(c, m));
  Val d;
  CK(ax::dat(c, c["at"], "at", d));
  ln::Strs miss;
  for (const std::string &v : m.cov) {
    if (!ax::fc(d, v)) miss.push_back(v);
  }
  if (!miss.empty()) return ckstop(c, "`at` has no column for %s", ax::join(miss, ", ").c_str());
  ln::Vec xm;
  CK(ax::amat(c, d, m.cov, xm));
  const std::size_t np = ax::nr(d);
  ln::Vec x1(np * (m.cov.size() + 1), 1.0);
  for (std::size_t q = 0; q < xm.size(); ++q) x1[np + q] = xm[q];
  Nv rf, ns;
  CK(cknumd(c, "ref", 1, rf, 1, static_cast<double>(np), false, true));
  double lvl = 0;
  CK(ln::level(c, lvl));
  CK(cknumd(c, "nsim", 0, ns, 0, 1e6, false, true));
  if (ns[0] == 1) return ckstop(c, "`nsim` must be 0 or at least 2");
  const std::size_t ref = static_cast<std::size_t>(rf[0]) - 1, nsim = static_cast<std::size_t>(ns[0]);
  if (m.S > 0) {
    out = ln::sims(m, x1, np, ref, m.dr, m.S, lvl, true);
    return true;
  }
  if (nsim > 0) {
    double sd = 0;
    CK(ln::seed(c, sd));
    ln::Vec dr;
    CK(ln::sim(c, m, nsim, sd, dr));
    out = ln::sims(m, x1, np, ref, dr, nsim, lvl, false);
    return true;
  }
  out = ln::del(m, x1, np, ref, clab_qnorm(0.5 + 0.5 * lvl));
  return true;
}

bool lmspd(Ctx &c, Val &out) {
  using ln::Vec;
  Nv yv, xv;
  CK(cknum(c, c["y"], "y", yv, false));
  CK(cknum(c, asmat(c["x"]), "x", xv, false));
  bool in = true;
  CK(flagd(c, "int", true, in));
  // int = NULL or NA is refused in R: a null that is given is not the
  // default here
  for (const std::string &k : c.in->k) {
    if (k == "int" && !c.has("int")) return ckstop(c, "`int` must be TRUE or FALSE");
  }
  const std::size_t n = yv.n(), xr = xv.nr < 0 ? xv.n() : zz(xv.nr), xc = xv.nr < 0 ? 1 : zz(xv.nc);
  if (xr != n) return ckstop(c, "`x` must have one row per value of `y`, %d", sat<int>(n));
  const std::size_t k = xc + (in ? 1 : 0);
  if (n < k + 2) return ckstop(c, "at least %d units are needed", sat<int>(k) + 2);
  Wcsr w;
  CK(wreadx(c, c["w"], sat<int>(n), w));
  const double s0 = ln::rs(w.w);
  if (!(s0 > 0)) return ckstop(c, "`w` has no positive weight: Moran's I is undefined");
  Vec x1(n * k, 1.0), e, ft, xi;
  for (std::size_t q = 0; q < n * xc; ++q) x1[(in ? n : 0) + q] = xv.v[q];
  CK(ln::ols(c, yv.v, x1, n, k, e, ft, xi));
  Vec t(n);
  for (std::size_t q = 0; q < n; ++q) t[q] = e[q] * e[q];
  const double ee = ln::rs(t);
  for (std::size_t q = 0; q < n; ++q) t[q] = yv.v[q] * yv.v[q];
  if (!(ee > 1e-20 * ln::rs(t))) return ckstop(c, "the fit leaves no residual: `y` is a combination of `x`");
  // the traces (.lantr())
  Vec wx(n * k), wtx(n * k), xc0(n);
  for (std::size_t j = 0; j < k; ++j) {
    for (std::size_t q = 0; q < n; ++q) xc0[q] = x1[j * n + q];
    const Vec a = ln::wv(w, xc0, n), b = ln::wtv(w, xc0, n);
    for (std::size_t q = 0; q < n; ++q) {
      wx[j * n + q] = a[q];
      wtx[j * n + q] = b[q];
    }
  }
  const Vec bm = ln::cp(x1, wx, n, k);
  Vec bt(k * k);
  for (std::size_t i = 0; i < k; ++i) {
    for (std::size_t j = 0; j < k; ++j) bt[i + k * j] = bm[j + k * i];
  }
  const Vec q = ln::mm(xi, bm, k), r = ln::mm(xi, bt, k);
  const std::size_t nw = w.w.size();
  Vec t1v(nw), t2v(nw), ewe(nw), ewy(nw);
  for (std::size_t i = 0; i < n; ++i) {
    for (int p = w.rp[i]; p < w.rp[i + 1]; ++p) {
      const std::size_t a = zz(p), j = zz(w.ci[a]);
      double wt = 0;
      for (int s = w.rp[j]; s < w.rp[j + 1]; ++s) {
        if (zz(w.ci[zz(s)]) == i) wt = w.w[zz(s)];
      }
      t1v[a] = w.w[a] * w.w[a];
      t2v[a] = w.w[a] * wt;
      ewe[a] = e[i] * w.w[a] * e[j];
      ewy[a] = e[i] * w.w[a] * yv.v[j];
    }
  }
  const double t1 = ln::rs(t1v), t2 = ln::rs(t2v);
  const double mw = -ln::tab(xi, bm, k);
  const double ta = t1 - ln::tab(xi, ln::cp(wtx, wtx, n, k), k) - ln::tab(xi, ln::cp(wx, wx, n, k), k) + ln::tab(q, r, k);
  const double tb = t2 - 2 * ln::tab(xi, ln::cp(wtx, wx, n, k), k) + ln::tab(q, q, k), tt = t1 + t2;
  const double sw = ln::rs(ewe), sy = ln::rs(ewy), dn = static_cast<double>(n), dk = static_cast<double>(k);
  const double qn = dn / s0, ei = qn * mw / (dn - dk);
  const double vi = qn * qn * (ta + tb + mw * mw) / ((dn - dk) * (dn - dk + 2)) - ei * ei;
  const double mi = qn * (sw / ee), z = (mi - ei) / std::sqrt(vi), s2 = ee / dn;
  // the Lagrange multiplier statistics (.lanlm())
  const double de = sw / s2, dl = sy / s2;
  const Vec u = ln::wv(w, ft, n);
  Vec rv(k);
  for (std::size_t j = 0; j < k; ++j) {
    for (std::size_t p = 0; p < n; ++p) t[p] = x1[j * n + p] * u[p];
    rv[j] = ln::rs(t);
  }
  for (std::size_t p = 0; p < n; ++p) t[p] = u[p] * u[p];
  const double nj = (ln::rs(t) - ln::qf(rv, xi) + tt * s2) / s2;
  const Vec st = {de * de / tt, dl * dl / nj, (de - tt * dl / nj) * (de - tt * dl / nj) / (tt - tt * tt / nj),
                  (dl - de) * (dl - de) / (nj - tt), (dl - de) * (dl - de) / (nj - tt) + de * de / tt};
  const Vec df = {1, 1, 1, 1, 2};
  Vec pv(5);
  for (std::size_t j = 0; j < 5; ++j) pv[j] = clab_pchisq(st[j], df[j], 0);
  Frame lm;
  lm.str("test", {"lmerr", "lmlag", "rlmerr", "rlmlag", "sarma"});
  lm.num("stat", st);
  lm.num("df", df);
  lm.num("p", pv);
  static const char *const mn[] = {"i", "e", "v", "z", "p"}, *const fn[] = {"n", "k", "s2", "s0"};
  const double mo[5] = {mi, ei, vi, z, clab_pnorm(-z)}, fv[4] = {dn, dk, s2, s0};
  out = vobj();
  put(out, "moran", nvec(5, mn, mo));
  put(out, "lm", lm.o);
  put(out, "fit", nvec(4, fn, fv));
  return true;
}

bool bayord(Ctx &c, Val &out) {
  using ln::Vec;
  int fam = 0;
  CK(ckarg(c, "fam", {"acat", "cum"}, fam));
  const bool acat = fam == 0;
  ln::Dat d;
  CK(ln::dat(c, d));
  double psd = 5;
  if (c.has("psd")) {
    const Val &o = c["psd"];
    const Vec v = isnum(o) ? dbl(o) : Vec();
    if (v.size() != 1 || std::isnan(v[0]) || !(v[0] > 0)) return ckstop(c, "`psd` must be one positive number, or Inf");
    psd = v[0];
  }
  Nv ch, it, wm;
  CK(cknumd(c, "chains", 4, ch, 1, 64, false, true));
  CK(cknumd(c, "iter", 1000, it, 4, 1e6, false, true));
  CK(cknumd(c, "warm", 500, wm, 0, 1e6, false, true));
  double lvl = 0;
  CK(ln::level(c, lvl));
  bool keep = false;
  CK(flagd(c, "keep", false, keep));
  double sd = 0;
  CK(ln::seed(c, sd));
  ln::Ml k;
  CK(ln::ml(c, d, acat, psd, 100, k));
  const std::size_t P = k.th.size(), C = static_cast<std::size_t>(ch[0]), S = static_cast<std::size_t>(it[0]);
  ln::Hmc h{&d, &k, acat, psd, {}, P};
  ln::chol(k.v, P, h.l);
  const double eps = std::fmin(1.0, std::pow(static_cast<double>(P), -0.25));
  const int nl = sat<int>(std::ceil(1.5 / eps));
  const Vec cu = ln::unif(sd, C);
  std::vector<ln::Chain> cs;
  double acc = 0, div = 0;
  for (std::size_t q = 0; q < C; ++q) {
    cs.push_back(h.run(eps, nl, S, static_cast<std::size_t>(wm[0]), std::floor(cu[q] * 4503599627370496.0)));
  }
  Vec av(C), dv(C);
  for (std::size_t q = 0; q < C; ++q) {
    av[q] = cs[q].acc;
    dv[q] = cs[q].div;
  }
  acc = ln::rs(av) / static_cast<double>(C);
  div = ln::rs(dv);
  // the summaries (.lanbo())
  const std::size_t N = S * C;
  const double a = (1 - lvl) / 2, dN = static_cast<double>(N);
  Vec dr(N * P);
  for (std::size_t u = 0; u < P; ++u) {
    for (std::size_t q = 0; q < C; ++q) {
      for (std::size_t s = 0; s < S; ++s) dr[q * S + s + N * u] = cs[q].d[s + S * u];
    }
  }
  Vec st[7];
  for (std::size_t u = 0; u < P; ++u) {
    const Vec v(dr.begin() + static_cast<std::ptrdiff_t>(N * u), dr.begin() + static_cast<std::ptrdiff_t>(N * (u + 1)));
    const double mn = ln::rs(v) / dN;
    st[0].push_back(mn);
    st[1].push_back(ln::med(v));
    st[2].push_back(std::sqrt(ln::sdev(v, mn) / (dN - 1)));
    st[3].push_back(ln::qt7(v, a));
    st[4].push_back(ln::qt7(v, 1 - a));
    st[5].push_back(ln::rhat(v, S, C));
    st[6].push_back(ln::ess(v, S, C));
  }
  Vec vc(P * P), t(N);
  for (std::size_t u = 0; u < P; ++u) {
    for (std::size_t w = 0; w <= u; ++w) {
      for (std::size_t s = 0; s < N; ++s) t[s] = (dr[s + N * u] - st[0][u]) * (dr[s + N * w] - st[0][w]);
      vc[u + P * w] = ln::rs(t) / (dN - 1);
      vc[w + P * u] = vc[u + P * w];
    }
  }
  ln::Strs term, thr;
  Vec se;
  ln::coef(k, d, clab_qnorm(0.5 + 0.5 * lvl), term, thr, se);
  static const char *const sn[] = {"est", "med", "sd", "lo", "hi", "rhat", "ess"};
  Frame cf, md;
  cf.str("term", term);
  cf.str("thr", thr);
  for (int j = 0; j < 7; ++j) cf.num(sn[j], st[j]);
  md.str("term", term);
  md.str("thr", thr);
  md.num("est", k.th);
  md.num("se", se);
  static const char *const fn[] = {"acc", "div", "eps", "steps", "chains", "iter", "warm", "psd", "seed"};
  const double fv[9] = {acc, div, eps, static_cast<double>(nl), ch[0], it[0], wm[0], psd, sd};
  out = vobj();
  put(out, "coef", cf.o);
  put(out, "mode", md.o);
  put(out, "vcov", vmat(vc, sat<int>(P), sat<int>(P)));
  put(out, "lev", vstrs(d.lv));
  put(out, "n", vnum(d.n));
  put(out, "fit", nvec(9, fn, fv));
  put(out, "fam", vstr(acat ? "acat" : "cum"));
  if (keep) put(out, "draws", vmat(dr, sat<int>(N), sat<int>(P)));
  return true;
}

}  // namespace vr
