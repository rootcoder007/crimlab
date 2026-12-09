// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// goprob(), acatlg(), lmspd() and bayord() (R/lan.R): the numbers, shared
// by the R package (src/lank.cpp) and clab_jrun() (cli/jlan.inc), which
// check the arguments and lay out the results. A sum over the rows (or
// draws, or pairs of weights) is R's sum(), the values added in order in
// long double; every other sum runs left to right in double. Matrices are
// column-major.
#ifndef CLAB_LAN_H
#define CLAB_LAN_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include "dstd.h"
#include "crimlab.h"
#include "json.h"
#include "kutil.h"

namespace lan {

using Vec = std::vector<double>;
using Strs = std::vector<std::string>;

constexpr double PI = 3.14159265358979323846;
constexpr double Inf = HUGE_VAL;
inline std::size_t zz(int i) { return static_cast<std::size_t>(i); }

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
    kutil::intr(static_cast<double>(p));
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
    // a column that is a combination of the earlier ones leaves a pivot of
    // rounding size, not exactly 0 (with fused multiply-add on arm64 it is
    // positive): relative to the column's own square sum it is singular
    if (!(s > 1e-12 * a[j + p * j])) return false;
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
    kutil::intr(static_cast<double>(p));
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
  return (1 - g) * s[static_cast<std::size_t>(lo) - 1] + g * s[static_cast<std::size_t>(std::ceil(h)) - 1];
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
  if (n) clab_unif(seed, static_cast<int>(n), u.data());
  return u;
}

// The ordered outcome and its design: x1 n x (k + 1), a column of 1 first;
// y the levels from 1; pv 1 for a covariate held parallel.
struct Dat {
  int n = 0, M = 0;
  Vec x1;
  std::vector<int> y, pv;
  Strs lv, xn;
};
// The parameters: col, the column of x1 from 0; thr, 0 for all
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
      m.col.push_back(static_cast<int>(k) + 1);
      m.thr.push_back(pv[k] ? 0 : j);
    }
  }
  return m;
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
      const int y = d.y[i], j1 = static_cast<int>(j) + 1;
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
    kutil::intr(static_cast<double>(J));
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
    kutil::intr(static_cast<double>(P));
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

// Newton's method from the fixed start, each step halved until the log
// posterior does not fall; false when the information matrix is not
// positive definite.
struct Ml {
  Vec th, v;
  double ll = 0;
  int iter = 0, conv = 0;
  Map mp;
};
inline bool ml0(const Dat &d, bool acat, double psd, int maxit, Ml &o) {
  o.mp = map(d.pv, d.M - 1);
  const std::size_t P = o.mp.col.size();
  Vec th = start(d, o.mp, acat), l;
  Ev e = ev(th, d, o.mp, acat, psd, 2);
  int it = 0, conv = 0;
  while (it < maxit && conv == 0) {
    ++it;
    if (!chol(e.h, P, l)) return false;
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
  if (!chol(e.h, P, l)) return false;
  o.th = th;
  o.v = vinv(l, P);
  o.ll = e.ll;
  o.iter = it;
  o.conv = conv;
  return true;
}

// The maximum likelihood fit: ml0() on the columns of x1 centred and
// scaled (dstd.h), the estimate and its covariance mapped back, so that
// Newton's steps and the test of convergence do not depend on the origin
// or units of a covariate. With a prior (psd finite, bayord()) the scale
// of the columns is part of the model and the fit is on x1 as given.
inline bool ml(const Dat &d, bool acat, double psd, int maxit, Ml &o) {
  const std::size_t n = zz(d.n), p = n ? d.x1.size() / n : 0;
  if (std::isfinite(psd) || p == 0) return ml0(d, acat, psd, maxit, o);
  Dat dz = d;
  const dstd::Std sd = dstd::make(d.x1.data(), n, p, false, dz.x1);
  if (!ml0(dz, acat, psd, maxit, o)) return false;
  const std::size_t P = o.th.size();
  dstd::Map m(P);
  for (int j = 1; j < d.M; ++j) {
    std::vector<long> pc(p, -1);
    for (std::size_t u = 0; u < P; ++u) {
      if (o.mp.thr[u] == j || o.mp.thr[u] == 0) pc[zz(o.mp.col[u])] = static_cast<long>(u);
    }
    m.blk(sd, sd.i0 >= 0 ? pc[static_cast<std::size_t>(sd.i0)] : -1, pc.data());
  }
  m.back(o.th.data(), o.v.data());
  return true;
}

// The Wald tests of equal slopes (.lanwd()).
inline void wald(const Ml &k, const Dat &d, Vec &st, Vec &df, Vec &pv) {
  const std::size_t J = zz(d.M) - 1, P = k.th.size();
  st.clear();
  df.clear();
  pv.clear();
  for (std::size_t q = 0; q < d.pv.size(); ++q) {
    if (d.pv[q]) {
      st.push_back(clabj::NA);
      df.push_back(clabj::NA);
      pv.push_back(clabj::NA);
      continue;
    }
    std::vector<std::size_t> ix;
    for (std::size_t u = 0; u < P; ++u) {
      if (k.mp.col[u] == static_cast<int>(q) + 1) ix.push_back(u);
    }
    const std::size_t m = J - 1;
    Vec dd(m), vd(m * m), l;
    for (std::size_t a = 0; a < m; ++a) dd[a] = k.th[ix[a + 1]] - k.th[ix[a]];
    const Vec &v = k.v;
    for (std::size_t b = 0; b < m; ++b) {
      kutil::intr(static_cast<double>(m));
      for (std::size_t a = 0; a < m; ++a) {
        vd[a + m * b] = v[ix[a + 1] + P * ix[b + 1]] - v[ix[a + 1] + P * ix[b]] - v[ix[a] + P * ix[b + 1]] +
                        v[ix[a] + P * ix[b]];
      }
    }
    df.push_back(static_cast<double>(m));
    if (!chol(vd, m, l)) {
      st.push_back(clabj::NA);
      pv.push_back(clabj::NA);
      continue;
    }
    const double s = ss(fw(l, dd));
    st.push_back(s);
    pv.push_back(clab_pchisq(s, static_cast<double>(m), 0));
  }
}

// goprob()'s model of a fit.
struct Mod {
  Vec th, v, dr;
  Map mp;
  int J = 0;
  std::size_t S = 0;
  Strs lev, cov;
  bool acat = false;
};

// The covariance of a fit of lgtreg() on x1 (n x p, a column of 1 first):
// the inverse information; false when it is singular.
inline bool lgv(const Vec &th, const Vec &x1, std::size_t n, Vec &v) {
  const std::size_t p = th.size();
  Dat d;
  d.n = static_cast<int>(n);
  d.M = 2;
  d.x1 = x1;
  const Map mp = map(std::vector<int>(p - 1, 0), 1);
  const Pr pr = prob(eta(th, x1, n, mp, 1), n, 1, false);
  Vec l;
  if (!chol(hess(d, mp, pr, false, Inf), p, l)) return false;
  v = vinv(l, p);
  return true;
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

// The columns of goprob()'s three tables, profile-major: p, se, lo, hi of
// the probabilities, then of the differences and of the ratios to the
// profile ref, for the other profiles ot.
struct Tab {
  Vec c[12];
  std::vector<std::size_t> ot;
};

// goprob() by the delta method.
inline Tab del(const Mod &m, const Vec &x1, std::size_t np, std::size_t ref, double z) {
  Vec p;
  std::vector<Vec> g;
  pg(m, x1, np, p, g);
  const std::size_t M = zz(m.J) + 1, P = m.th.size();
  Tab t;
  for (std::size_t i = 0; i < np; ++i) {
    if (i != ref) t.ot.push_back(i);
  }
  auto row = [&](std::size_t q, std::size_t i) {
    Vec r(P);
    for (std::size_t u = 0; u < P; ++u) r[u] = g[q][i + np * u];
    return r;
  };
  for (std::size_t i = 0; i < np; ++i) {
    for (std::size_t q = 0; q < M; ++q) {
      const double e = p[q * np + i], s = std::sqrt(qf(row(q, i), m.v));
      t.c[0].push_back(e);
      t.c[1].push_back(s);
      t.c[2].push_back(pmx0(e - z * s));
      t.c[3].push_back(pmn1(e + z * s));
    }
  }
  for (std::size_t i : t.ot) {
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
  return t;
}

// goprob() over draws (S x P, column-major): simulated (point estimates
// the fit's) or posterior (their means).
inline Tab sims(const Mod &m, const Vec &x1, std::size_t np, std::size_t ref, const Vec &dr, std::size_t S, double lvl,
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
  for (std::size_t i = 0; i < np; ++i) {
    if (i != ref) t.ot.push_back(i);
  }
  for (std::size_t i = 0; i < np; ++i) {
    for (std::size_t q = 0; q < M; ++q) {
      for (std::size_t s = 0; s < S; ++s) v[s] = ps[s][q * np + i];
      sm(p0[q * np + i], 0);
    }
  }
  for (std::size_t i : t.ot) {
    for (std::size_t q = 0; q < M; ++q) {
      const std::size_t ia = q * np + i, ir = q * np + ref;
      for (std::size_t s = 0; s < S; ++s) v[s] = 100 * (ps[s][ia] - ps[s][ir]);
      sm(100 * (p0[ia] - p0[ir]), 4);
      for (std::size_t s = 0; s < S; ++s) v[s] = ps[s][ia] / ps[s][ir];
      sm(p0[ia] / p0[ir], 8);
    }
  }
  return t;
}

// nsim coefficient vectors th + L z, nsim x P column-major; false when the
// covariance is not positive definite.
inline bool sim(const Mod &m, std::size_t nsim, double sd, Vec &out) {
  const std::size_t P = m.th.size(), nz = 2 * ((P + 1) / 2);
  Vec l, z;
  if (!chol(m.v, P, l)) return false;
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

// Least squares: residuals, fit and the inverse of X'X; false when the
// columns are collinear.
inline bool ols(const Vec &y, const Vec &x1, std::size_t n, std::size_t k, Vec &e, Vec &ft, Vec &xi) {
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
  if (!chol(a, k, l)) return false;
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

// Spatial weights by unit: the pairs of unit i are rp[i] to rp[i + 1] - 1,
// their neighbours ci (from 0) and weights w, in the order of the pairs.
struct Wt {
  std::vector<int> rp, ci;
  Vec w;
};

// W v and W'v (.lanwv(), .lanwtv()): per unit, in the order of the pairs.
inline Vec wv(const Wt &w, const Vec &v, std::size_t n) {
  Vec o(n);
  for (std::size_t i = 0; i < n; ++i) {
    long double s = 0;
    for (int q = w.rp[i]; q < w.rp[i + 1]; ++q) s += static_cast<long double>(w.w[zz(q)]) * v[zz(w.ci[zz(q)])];
    o[i] = static_cast<double>(s);
  }
  return o;
}
inline Vec wtv(const Wt &w, const Vec &v, std::size_t n) {
  std::vector<long double> s(n, 0);
  for (std::size_t i = 0; i < n; ++i) {
    for (int q = w.rp[i]; q < w.rp[i + 1]; ++q) s[zz(w.ci[zz(q)])] += static_cast<long double>(w.w[zz(q)]) * v[i];
  }
  Vec o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = static_cast<double>(s[i]);
  return o;
}
// tr(A B) and A B of k x k matrices, left to right.
inline double tab(const Vec &a, const Vec &b, std::size_t k) {
  double s = 0;
  for (std::size_t i = 0; i < k; ++i) {
    kutil::intr(static_cast<double>(k));
    for (std::size_t j = 0; j < k; ++j) s = s + a[i + k * j] * b[j + k * i];
  }
  return s;
}
inline Vec mm(const Vec &a, const Vec &b, std::size_t k) {
  Vec m(k * k);
  for (std::size_t i = 0; i < k; ++i) {
    kutil::intr(static_cast<double>(k));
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
    kutil::intr(static_cast<double>(k));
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
  if (flat(x)) return clabj::NA;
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
  if (flat(x0) || n0 < 6) return clabj::NA;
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


// lmspd(): Moran's I of the residuals (mi, ei, vi, z) and the five Lagrange
// multiplier statistics st. 0, or 3 when no weight is positive, 1 when
// the columns of x1 are collinear, 2 when the fit leaves no residual.
struct Lm {
  double mi = 0, ei = 0, vi = 0, z = 0, s2 = 0, s0 = 0;
  Vec st;
};
inline int lmsp(const Vec &y, const Vec &x1, std::size_t n, std::size_t k, const Wt &w, Lm &o) {
  o.s0 = rs(w.w);
  if (!(o.s0 > 0)) return 3;
  Vec e, ft, xi;
  if (!ols(y, x1, n, k, e, ft, xi)) return 1;
  Vec t(n);
  for (std::size_t q = 0; q < n; ++q) t[q] = e[q] * e[q];
  const double ee = rs(t);
  for (std::size_t q = 0; q < n; ++q) t[q] = y[q] * y[q];
  if (!(ee > 1e-20 * rs(t))) return 2;
  // the traces: mw = tr(MW), ta = tr(MWMW'), tb = tr(MWMW), tt = tr(W'W + WW)
  Vec wx(n * k), wtx(n * k), xc0(n);
  for (std::size_t j = 0; j < k; ++j) {
    for (std::size_t q = 0; q < n; ++q) xc0[q] = x1[j * n + q];
    const Vec a = wv(w, xc0, n), b = wtv(w, xc0, n);
    for (std::size_t q = 0; q < n; ++q) {
      wx[j * n + q] = a[q];
      wtx[j * n + q] = b[q];
    }
  }
  const Vec bm = cp(x1, wx, n, k);
  Vec bt(k * k);
  for (std::size_t i = 0; i < k; ++i) {
    kutil::intr(static_cast<double>(k));
    for (std::size_t j = 0; j < k; ++j) bt[i + k * j] = bm[j + k * i];
  }
  const Vec q = mm(xi, bm, k), r = mm(xi, bt, k);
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
      ewy[a] = e[i] * w.w[a] * y[j];
    }
  }
  const double t1 = rs(t1v), t2 = rs(t2v);
  const double mw = -tab(xi, bm, k);
  const double ta = t1 - tab(xi, cp(wtx, wtx, n, k), k) - tab(xi, cp(wx, wx, n, k), k) + tab(q, r, k);
  const double tb = t2 - 2 * tab(xi, cp(wtx, wx, n, k), k) + tab(q, q, k), tt = t1 + t2;
  const double sw = rs(ewe), sy = rs(ewy), dn = static_cast<double>(n), dk = static_cast<double>(k);
  const double qn = dn / o.s0;
  o.ei = qn * mw / (dn - dk);
  o.vi = qn * qn * (ta + tb + mw * mw) / ((dn - dk) * (dn - dk + 2)) - o.ei * o.ei;
  o.mi = qn * (sw / ee);
  o.z = (o.mi - o.ei) / std::sqrt(o.vi);
  o.s2 = ee / dn;
  const double s2 = o.s2, de = sw / s2, dl = sy / s2;
  const Vec u = wv(w, ft, n);
  Vec rv(k);
  for (std::size_t j = 0; j < k; ++j) {
    for (std::size_t p = 0; p < n; ++p) t[p] = x1[j * n + p] * u[p];
    rv[j] = rs(t);
  }
  for (std::size_t p = 0; p < n; ++p) t[p] = u[p] * u[p];
  const double nj = (rs(t) - qf(rv, xi) + tt * s2) / s2;
  o.st = {de * de / tt, dl * dl / nj, (de - tt * dl / nj) * (de - tt * dl / nj) / (tt - tt * tt / nj),
          (dl - de) * (dl - de) / (nj - tt), (dl - de) * (dl - de) / (nj - tt) + de * de / tt};
  return 0;
}

// bayord(): C chains of S draws after W of warm-up from the mode k, the
// chains' seeds from the package's generator at sd; st the mean, median,
// sd, the level's interval, R-hat and the bulk effective sample size of
// each parameter, vc the draws' covariance, dr the draws (N x P).
struct Bay {
  Vec st[7], vc, dr;
  double acc = 0, div = 0, eps = 0;
  int nl = 0;
};
// The step eps (and nl) is P^(-1/4) unless o has one; sc multiplies the
// Cholesky factor of the mode's covariance (1 but in a test).
inline void bay(const Dat &d, const Ml &k, bool acat, double psd, std::size_t C, std::size_t S, std::size_t W,
                double sd, double lvl, Bay &o, double sc = 1) {
  const std::size_t P = k.th.size();
  Hmc h{&d, &k, acat, psd, {}, P};
  chol(k.v, P, h.l);
  for (double &e : h.l) e = sc * e;
  if (o.eps == 0) {
    o.eps = std::fmin(1.0, std::pow(static_cast<double>(P), -0.25));
    o.nl = static_cast<int>(std::ceil(1.5 / o.eps));
  }
  const Vec cu = unif(sd, C);
  std::vector<Chain> cs;
  for (std::size_t q = 0; q < C; ++q) {
    cs.push_back(h.run(o.eps, o.nl, S, W, std::floor(cu[q] * 4503599627370496.0)));
  }
  Vec av(C), dv(C);
  for (std::size_t q = 0; q < C; ++q) {
    av[q] = cs[q].acc;
    dv[q] = cs[q].div;
  }
  o.acc = rs(av) / static_cast<double>(C);
  o.div = rs(dv);
  const std::size_t N = S * C;
  const double a = (1 - lvl) / 2, dN = static_cast<double>(N);
  o.dr.assign(N * P, 0.0);
  for (std::size_t u = 0; u < P; ++u) {
    for (std::size_t q = 0; q < C; ++q) {
      for (std::size_t s = 0; s < S; ++s) o.dr[q * S + s + N * u] = cs[q].d[s + S * u];
    }
  }
  for (std::size_t u = 0; u < P; ++u) {
    const Vec v(o.dr.begin() + static_cast<std::ptrdiff_t>(N * u), o.dr.begin() + static_cast<std::ptrdiff_t>(N * (u + 1)));
    const double mn = rs(v) / dN;
    o.st[0].push_back(mn);
    o.st[1].push_back(med(v));
    o.st[2].push_back(std::sqrt(sdev(v, mn) / (dN - 1)));
    o.st[3].push_back(qt7(v, a));
    o.st[4].push_back(qt7(v, 1 - a));
    o.st[5].push_back(rhat(v, S, C));
    o.st[6].push_back(ess(v, S, C));
  }
  o.vc.assign(P * P, 0.0);
  Vec t(N);
  for (std::size_t u = 0; u < P; ++u) {
    for (std::size_t w = 0; w <= u; ++w) {
      for (std::size_t s = 0; s < N; ++s) t[s] = (o.dr[s + N * u] - o.st[0][u]) * (o.dr[s + N * w] - o.st[0][w]);
      o.vc[u + P * w] = rs(t) / (dN - 1);
      o.vc[w + P * u] = o.vc[u + P * w];
    }
  }
}

}  // namespace lan

#endif  // CLAB_LAN_H
