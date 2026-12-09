// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The multinomial logit of mnlogt() (R/mnlogt.R) and the logistic
// regression with random intercepts of mlvlgt() (R/mlvlgt.R), on
// std::vector, for the R kernels (rkc.h) and clab_jrun() (cli/jmdl.inc).
// Matrices are column-major. The arithmetic is R's, in R's order: long
// double where R's sum(), rowSums() and colSums() accumulate in it, the
// order of the reference BLAS for %*% and crossprod(), and double sums
// for rowsum().
#ifndef CLAB_MNLV_H
#define CLAB_MNLV_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "dstd.h"
#include "kutil.h"

namespace mnv {

using Vec = std::vector<double>;
using Ix = std::vector<std::size_t>;
using LD = long double;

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
// max(x, 0) and pmax(x, 0) of R: NaN stays NaN.
inline double max0(double x) { return std::isnan(x) || x > 0 ? x : 0.0; }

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
      for (std::size_t i = 0; i < n; ++i) e[(a + 1) * n + i] += f * X[m * n + i];
    }
  }
  Pr r;
  r.p.assign(n * K, 0.0);
  r.lp.assign(n * K, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    double mx = e[i];
    for (std::size_t k = 1; k < K; ++k) mx = e[k * n + i] > mx ? e[k * n + i] : mx;
    LD s = 0.0;
    for (std::size_t k = 0; k < K; ++k) s += std::exp(e[k * n + i] - mx);
    const double ls = std::log(static_cast<double>(s));
    for (std::size_t k = 0; k < K; ++k) {
      r.lp[k * n + i] = e[k * n + i] - mx - ls;
      r.p[k * n + i] = std::exp(r.lp[k * n + i]);
    }
  }
  return r;
}
// .mnlll(): the weighted log-likelihood.
inline double mll(const Pr &r, std::size_t n, const std::vector<int> &yc, const Vec &w) {
  LD s = 0.0;
  for (std::size_t i = 0; i < n; ++i) s += static_cast<long double>(w[i]) * r.lp[static_cast<std::size_t>(yc[i]) * n + i];
  return static_cast<double>(s);
}
// .mnlinf(): the information, category-major.
inline Vec minf(const Vec &X, std::size_t n, std::size_t p, const Vec &P, std::size_t J, const Vec &w) {
  const std::size_t q = p * J;
  Vec A(q * q, 0.0), f(n), h(p * p);
  for (std::size_t a = 0; a < J; ++a) {
    for (std::size_t b = 0; b <= a; ++b) {
      for (std::size_t i = 0; i < n; ++i) {
        f[i] = w[i] * P[(a + 1) * n + i] * ((a == b ? 1.0 : 0.0) - P[(b + 1) * n + i]);
      }
      // h = crossprod(X * f, X)
      for (std::size_t v = 0; v < p; ++v) {
        kutil::intr(static_cast<double>(p));
        for (std::size_t u = 0; u < p; ++u) {
          double s = 0.0;
          for (std::size_t i = 0; i < n; ++i) s += X[u * n + i] * f[i] * X[v * n + i];
          h[v * p + u] = s;
        }
      }
      // A[ia, ib] <- h; A[ib, ia] <- t(h)
      for (std::size_t v = 0; v < p; ++v) {
        kutil::intr(static_cast<double>(p));
        for (std::size_t u = 0; u < p; ++u) A[(b * p + v) * q + a * p + u] = h[v * p + u];
      }
      for (std::size_t v = 0; v < p; ++v) {
        kutil::intr(static_cast<double>(p));
        for (std::size_t u = 0; u < p; ++u) A[(a * p + v) * q + b * p + u] = h[u * p + v];
      }
    }
  }
  return A;
}
// The covariance of the multinomial logit (J equations of the p columns
// of X) at the probabilities P: the inverse of the information, computed on
// the columns centred and scaled (dstd.h) and mapped back, so that it does
// not take on the squared condition number of a shifted or rescaled
// design. False when the information is not positive definite.
inline bool mcov(const Vec &X, std::size_t n, std::size_t p, const Vec &P, std::size_t J, const Vec &w, Vec &v) {
  Vec z, L;
  const dstd::Std sd = dstd::make(X.data(), n, p, false, z);
  const std::size_t q = p * J;
  if (!chol(minf(z, n, p, P, J, w), q, L)) return false;
  v = cinv(L, q);
  dstd::Map m(q);
  for (std::size_t a = 0; a < J; ++a) m.cols(sd, a * p);
  m.cov(v.data());
  return true;
}
// The score crossprod(X, w (1(y = k) - p_k)), category-major.
inline Vec mscore(const Vec &X, std::size_t n, std::size_t p, const Vec &P, std::size_t J, const std::vector<int> &yc,
                  const Vec &w) {
  Vec g(p * J, 0.0);
  for (std::size_t a = 0; a < J; ++a) {
    for (std::size_t m = 0; m < p; ++m) {
      double s = 0.0;
      for (std::size_t i = 0; i < n; ++i) {
        s += X[m * n + i] *
             (w[i] * ((static_cast<std::size_t>(yc[i]) == a + 1 ? 1.0 : 0.0) - P[(a + 1) * n + i]));
      }
      g[a * p + m] = s;
    }
  }
  return g;
}
// .mnlhalf(): the step s from b, halved while it lowers the
// log-likelihood ll; b and ll unchanged when 30 halvings do not help.
inline void mhalf(const Vec &X, std::size_t n, std::size_t p, std::size_t J, const std::vector<int> &yc, const Vec &w,
                  const Vec &s, Vec &b, double &ll) {
  const std::size_t q = p * J;
  double t = 1.0, l1 = 0.0;
  Vec b1(q);
  for (int h = 0; h <= 30; ++h) {
    for (std::size_t u = 0; u < q; ++u) b1[u] = b[u] + t * s[u];
    l1 = mll(mprob(X, n, p, b1, J), n, yc, w);
    if (std::isfinite(l1) && l1 >= ll - 1e-12 * (1 + std::fabs(ll))) {
      b = b1;
      ll = l1;
      return;
    }
    t /= 2;
  }
}

struct Mf {
  Vec b;
  double ll = 0;
  int iter = 0, conv = 0;
  Ix sep;
  bool sing = false;
};
// .mnlfit(): Newton-Raphson with step halving; sep holds the coefficients
// still moving when, twice running, the log-likelihood had stopped rising.
// On X as given; mfit() below is the entry.
inline Mf mfit0(const Vec &X, std::size_t n, std::size_t p, const std::vector<int> &yc, const Vec &w, std::size_t K,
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
    Vec b1 = k.b;
    double l1 = k.ll;
    mhalf(X, n, p, J, yc, w, s, b1, l1);
    // .mnlstop()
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

// .mnlfit(): mfit0() on the columns of X centred and scaled (dstd.h), the
// coefficients of each category mapped back, so that Newton's steps and
// the tests of separation and convergence do not depend on the origin or
// units of a covariate.
inline Mf mfit(const Vec &X, std::size_t n, std::size_t p, const std::vector<int> &yc, const Vec &w, std::size_t K,
               int maxit) {
  Vec z;
  const dstd::Std sd = dstd::make(X.data(), n, p, false, z);
  Mf k = mfit0(z, n, p, yc, w, K, maxit);
  const std::size_t q = p * (K - 1);
  if (k.b.size() == q) {
    dstd::Map m(q);
    for (std::size_t a = 0; a + 1 < K; ++a) m.cols(sd, a * p);
    m.back(k.b.data(), nullptr);
  }
  return k;
}

// .mnlgr(): the gradient of sum_i wt_i P_ik in the coefficients (wt of
// length n, or 1 for a weight 1 throughout).
inline Vec mgr(const Vec &X, std::size_t n, std::size_t p, const Vec &P, std::size_t J, std::size_t k, const Vec &wt) {
  Vec g(p * J, 0.0);
  for (std::size_t l = 0; l < J; ++l) {
    for (std::size_t m = 0; m < p; ++m) {
      LD s = 0.0;
      for (std::size_t i = 0; i < n; ++i) {
        const double wi = wt.size() == 1 ? wt[0] : wt[i];
        s += static_cast<long double>(X[m * n + i]) * (static_cast<long double>(wi) * P[k * n + i] * ((k == l + 1 ? 1.0 : 0.0) - P[(l + 1) * n + i]));
      }
      g[l * p + m] = static_cast<double>(s);
    }
  }
  return g;
}

// .mnlam1(): the average effect of column j on each category (est, K) and
// the gradients (K rows of q); fac and asg of each column of X.
inline void mame1(std::size_t j, const Vec &X, std::size_t n, std::size_t p, const std::vector<char> &fac,
                  const std::vector<int> &asg, const Vec &b, std::size_t J, const Vec &wn, Vec &est,
                  std::vector<Vec> &gr) {
  const std::size_t K = J + 1;
  est.assign(K, 0.0);
  gr.assign(K, Vec());
  bool bin = fac[j] != 0;
  if (!bin) {
    bin = true;
    for (std::size_t i = 0; i < n; ++i) bin = bin && (X[j * n + i] == 0.0 || X[j * n + i] == 1.0);
  }
  if (bin) {
    Vec X0 = X;
    if (fac[j] != 0) {
      for (std::size_t m = 0; m < p; ++m) {
        if (asg[m] == asg[j]) {
          for (std::size_t i = 0; i < n; ++i) X0[m * n + i] = 0.0;
        }
      }
    }
    Vec X1 = X0;
    for (std::size_t i = 0; i < n; ++i) {
      X0[j * n + i] = 0.0;
      X1[j * n + i] = 1.0;
    }
    const Pr p0 = mprob(X0, n, p, b, J), p1 = mprob(X1, n, p, b, J);
    for (std::size_t k = 0; k < K; ++k) {
      LD s = 0.0;
      for (std::size_t i = 0; i < n; ++i) s += static_cast<long double>(wn[i]) * (p1.p[k * n + i] - p0.p[k * n + i]);
      est[k] = static_cast<double>(s);
      const Vec g1 = mgr(X1, n, p, p1.p, J, k, wn), g0 = mgr(X0, n, p, p0.p, J, k, wn);
      gr[k].assign(p * J, 0.0);
      for (std::size_t u = 0; u < p * J; ++u) gr[k][u] = g1[u] - g0[u];
    }
    return;
  }
  const Pr pr = mprob(X, n, p, b, J);
  const Vec &P = pr.p;
  Vec bj(K, 0.0), dv(n * K);
  for (std::size_t l = 0; l < J; ++l) bj[l + 1] = b[l * p + j];
  for (std::size_t i = 0; i < n; ++i) {
    double m = 0.0;
    for (std::size_t k = 0; k < K; ++k) m += bj[k] * P[k * n + i];
    for (std::size_t k = 0; k < K; ++k) dv[k * n + i] = bj[k] - m;
  }
  for (std::size_t k = 0; k < K; ++k) {
    LD s = 0.0;
    for (std::size_t i = 0; i < n; ++i) s += static_cast<long double>(wn[i]) * P[k * n + i] * dv[k * n + i];
    est[k] = static_cast<double>(s);
    gr[k].assign(p * J, 0.0);
    for (std::size_t l = 0; l < J; ++l) {
      std::vector<LD> e(p, 0.0);
      LD ej = 0.0;
      for (std::size_t i = 0; i < n; ++i) {
        const double dl = (k == l + 1 ? 1.0 : 0.0) - P[(l + 1) * n + i];
        const double a = wn[i] * P[k * n + i] * (dl * dv[k * n + i] - P[(l + 1) * n + i] * dv[(l + 1) * n + i]);
        for (std::size_t m = 0; m < p; ++m) e[m] += static_cast<long double>(X[m * n + i]) * a;
        ej += static_cast<long double>(wn[i]) * P[k * n + i] * dl;
      }
      for (std::size_t m = 0; m < p; ++m) gr[k][l * p + m] = static_cast<double>(e[m]);
      gr[k][l * p + j] += static_cast<double>(ej);
    }
  }
}

// ---- mlvlgt() ----

struct Gh {
  Vec z, lw;
};
// plogis() of R.
inline double plogis(double e) { return 1 / (1 + std::exp(-e)); }
// .mlvl1p(): log(1 + exp(e)) without overflow.
inline double l1pexp(double e) { return (e > 0 ? e : 0.0) + std::log1p(std::exp(-std::fabs(e))); }

// The data: n rows, p columns of X, G groups, the group g (0-based) of
// each row.
struct Lvd {
  std::size_t n = 0, p = 0, G = 0;
  Vec y, X, w;
  Ix g;
};
// What .mlvev() gives: the log-likelihood, its gradient, the modes v, the
// scales sh, the nodes vk and the posterior weights om (G x nq).
struct Ev {
  double ll = 0;
  Vec g, v, sh, vk, om;
};
// .mlvmod(): the mode of each group's h(v).
inline Vec lvmode(const Vec &e0, double s, const Lvd &d) {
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
      double st = (s * gr[j] - v[j]) / (-(s * s) * h[j] - 1);
      st = st > 2 ? 2 : (st < -2 ? -2 : st);
      v[j] -= st;
      mx = std::fabs(st) > mx ? std::fabs(st) : mx;
    }
    if (mx < 1e-13) break;
  }
  return v;
}
// .mlvev(): the log-likelihood at par = (beta, log sigma) and, with grad,
// its gradient.
inline Ev lvev(const Vec &par, const Lvd &d, const Gh &q, bool grad) {
  const std::size_t n = d.n, p = d.p, G = d.G, nq = q.z.size();
  const double s = std::exp(par[p]), r2 = std::sqrt(2.0), pi = 3.14159265358979323846;
  Vec e0(n, 0.0);
  for (std::size_t m = 0; m < p; ++m) {
    for (std::size_t i = 0; i < n; ++i) e0[i] += par[m] * d.X[m * n + i];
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
      lk[k * G + j] = lk[k * G + j] - v * v / 2 + q.lw[k];
    }
  }
  const double c = 0.5 * std::log(2 * pi);
  for (double &x : lk) x -= c;
  r.om.assign(G * nq, 0.0);
  LD ll = 0.0;
  for (std::size_t j = 0; j < G; ++j) {
    double m = lk[j];
    for (std::size_t k = 1; k < nq; ++k) m = lk[k * G + j] > m ? lk[k * G + j] : m;
    LD sl = 0.0;
    for (std::size_t k = 0; k < nq; ++k) sl += std::exp(lk[k * G + j] - m);
    const double sm = static_cast<double>(sl);
    for (std::size_t k = 0; k < nq; ++k) r.om[k * G + j] = std::exp(lk[k * G + j] - m) / sm;
    ll += std::log(r2 * r.sh[j]) + m + std::log(sm);
  }
  r.ll = static_cast<double>(ll);
  if (!std::isfinite(r.ll)) r.ll = -1e300;
  if (!grad) return r;
  // the modes and scales move with the parameters th = (beta, tau):
  // dv = -h_vth / h_vv, dsh = sh^3 (h_vvth + h_vvv dv) / 2
  const double s2 = s * s, s3 = std::pow(s, 3);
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
  for (std::size_t j = 0; j < G; ++j) {
    const double hvv = -1 / (r.sh[j] * r.sh[j]), hvvv = -s3 * S3[j], sh3 = 0.5 * std::pow(r.sh[j], 3);
    dvt[j] = r.v[j] * (1 - s2 * S2[j]) / -hvv;
    dst[j] = sh3 * (-2 * s2 * S2[j] - s3 * r.v[j] * S3[j] + hvvv * dvt[j]);
    for (std::size_t m = 0; m < p; ++m) {
      dvb[m * G + j] = (-s * S2x[m * G + j]) / -hvv;
      dsb[m * G + j] = sh3 * (-s2 * S3x[m * G + j] + hvvv * dvb[m * G + j]);
    }
  }
  r.g.assign(p + 1, 0.0);
  for (std::size_t m = 0; m < p; ++m) {
    LD a = 0.0;
    for (std::size_t j = 0; j < G; ++j) a += dsb[m * G + j] / r.sh[j];
    r.g[m] = static_cast<double>(a);
  }
  LD gt = 0.0;
  for (std::size_t j = 0; j < G; ++j) gt += dst[j] / r.sh[j];
  r.g[p] = static_cast<double>(gt);
  Vec S1(G), Sx(G * p);
  for (std::size_t k = 0; k < nq; ++k) {
    std::fill(S1.begin(), S1.end(), 0.0);
    std::fill(Sx.begin(), Sx.end(), 0.0);
    for (std::size_t i = 0; i < n; ++i) {
      const double rr = d.w[i] * (d.y[i] - plogis(e0[i] + s * r.vk[k * G + d.g[i]]));
      S1[d.g[i]] += rr;
      for (std::size_t m = 0; m < p; ++m) Sx[m * G + d.g[i]] += rr * d.X[m * n + i];
    }
    const double zk = r2 * q.z[k];
    for (std::size_t m = 0; m < p; ++m) {
      LD a = 0.0;
      for (std::size_t j = 0; j < G; ++j) {
        const double hv = s * S1[j] - r.vk[k * G + j];
        a += static_cast<long double>(r.om[k * G + j]) * (Sx[m * G + j] + hv * (dvb[m * G + j] + zk * dsb[m * G + j]));
      }
      r.g[m] += static_cast<double>(a);
    }
    LD a = 0.0;
    for (std::size_t j = 0; j < G; ++j) {
      const double hv = s * S1[j] - r.vk[k * G + j];
      a += static_cast<long double>(r.om[k * G + j]) * (s * r.vk[k * G + j] * S1[j] + hv * (dvt[j] + zk * dst[j]));
    }
    r.g[p] += static_cast<double>(a);
  }
  return r;
}
// .mlvhs(): the Hessian by central differences of the gradient with steps
// h (1 + |par|).
inline Vec lvhs1(const Vec &par, const Lvd &d, const Gh &q, double h) {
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
    kutil::intr(static_cast<double>(n));
    for (std::size_t j = 0; j < n; ++j) S[i * n + j] = (H[i * n + j] + H[j * n + i]) / 2;
  }
  return S;
}
// With rich, Richardson's extrapolation from h and h / 2.
inline Vec lvhs(const Vec &par, const Lvd &d, const Gh &q, double h, bool rich) {
  if (!rich) return lvhs1(par, d, q, h);
  const Vec a = lvhs1(par, d, q, h / 2), b = lvhs1(par, d, q, h);
  Vec o(a.size());
  for (std::size_t i = 0; i < a.size(); ++i) o[i] = (4 * a[i] - b[i]) / 3;
  return o;
}
// .mlvstp(): the Newton step for the negative Hessian A and gradient g,
// A's diagonal inflated until it is positive definite; false when no
// inflation does it.
inline bool lvstp(const Vec &A, const Vec &g, Vec &s) {
  const std::size_t n = g.size();
  Vec D(n), L, Al;
  for (std::size_t i = 0; i < n; ++i) {
    const double a = std::fabs(A[i * n + i]);
    D[i] = std::isnan(a) || a > 1e-8 ? a : 1e-8;
  }
  double lam = 0.0;
  for (;;) {
    Al = A;
    for (std::size_t i = 0; i < n; ++i) Al[i * n + i] += lam * D[i];
    if (chol(Al, n, L)) break;
    lam = lam == 0.0 ? 1e-3 : 10 * lam;
    if (!std::isfinite(lam)) return false;
  }
  s = csolve(L, n, g);
  return true;
}
struct Lf {
  // V: the inverse of minus the Hessian (empty when it is not positive
  // definite or at the boundary)
  Vec par, H, V;
  double ll = 0;
  int iter = 0, conv = 0;
  bool bnd = false;
  Ev post;
};
// .mlvfit(): Newton's method on (beta, log sigma) from par; bnd: sigma
// fell below 0.001. On the design as given; lvfit() below is the entry.
inline Lf lvfit0(Vec par, const Lvd &d, const Gh &q) {
  const std::size_t n = par.size();
  Lf k;
  Ev f = lvev(par, d, q, true);
  while (k.iter < 200 && k.conv == 0 && !k.bnd) {
    ++k.iter;
    Vec A = lvhs(par, d, q, 1e-5, false), s;
    for (double &x : A) x = -x;
    if (!lvstp(A, f.g, s)) break;
    // .mlvhlf()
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

// .mlvfit(): lvfit0() on the columns of X centred and scaled (dstd.h), the
// start par mapped onto them and the estimate and its Hessian mapped back,
// so that Newton's steps, their damping and the test of convergence do not
// depend on the origin or the units of a covariate.
inline Lf lvfit(Vec par, const Lvd &d, const Gh &q) {
  Lvd dz = d;
  const dstd::Std sd = dstd::make(d.X.data(), d.n, d.p, false, dz.X);
  dstd::Map m(par.size());
  m.cols(sd, 0);
  m.fwd(par.data());
  Lf k = lvfit0(par, dz, q);
  m.back(k.par.data(), nullptr);
  if (k.H.size() == m.q * m.q) {
    // the covariance is inverted on the scale of z, then mapped back
    Vec A = k.H, L;
    for (double &e : A) e = -e;
    if (chol(A, m.q, L)) {
      k.V = cinv(L, m.q);
      m.cov(k.V.data());
    }
    m.hback(k.H.data());
  }
  return k;
}

}  // namespace mnv

#endif
