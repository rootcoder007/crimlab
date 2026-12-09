// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// gbtrj() (R/pnl.R): the EM fit of group-based trajectories from each
// start and the covariance of its parameters, shared by the R package
// (src/gbtk.cpp) and clab_jrun() (cli/jpnl.inc), which check the
// arguments and lay out the results. A sum() of R is a long double sum
// here, rowsum() and element-wise arithmetic plain doubles.
#ifndef CLAB_GBT_H
#define CLAB_GBT_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "crimlab.h"
#include "json.h"
#include "kutil.h"

namespace gbt {

// R's sum(): a long double sum, rounded to a double.
inline double rs(const std::vector<double> &x) {
  long double s = 0;
  for (double e : x) s += e;
  return static_cast<double>(s);
}

// The observed periods and the design (.gbdat() in R, gbdat() in
// cli/jpnl.inc).
struct Gb {
  int model = 0;  // poisson, zip, logit, cnorm
  std::vector<double> y, t, tm;
  std::vector<std::vector<double>> X;  // columns: the powers of x
  std::vector<int> pi;                 // the person (from 0) of each period
  std::vector<int> who;                // the persons with a period observed
  int n = 0, q = 1;
  double lo = 0, hi = 0, ce = 0, sc = 1, cst = 0;
};

struct Gpar {
  std::vector<std::vector<double>> b;  // b[j]: the coefficients of group j
  std::vector<double> g, pi;
  double phi = 0;
};

inline std::vector<std::vector<double>> gbx(const std::vector<double> &x, int dg) {
  std::vector<std::vector<double>> X(static_cast<std::size_t>(dg) + 1, std::vector<double>(x.size(), 1.0));
  for (std::size_t p = 1; p < X.size(); ++p) {
    for (std::size_t i = 0; i < x.size(); ++i) X[p][i] = X[p - 1][i] * x[i];
  }
  return X;
}

inline std::vector<double> gbeta(const std::vector<std::vector<double>> &X, const std::vector<double> &b) {
  std::vector<double> e(X[0].size());
  for (std::size_t i = 0; i < e.size(); ++i) e[i] = X[0][i] * b[0];
  for (std::size_t p = 1; p < X.size(); ++p) {
    for (std::size_t i = 0; i < e.size(); ++i) e[i] = e[i] + X[p][i] * b[p];
  }
  return e;
}

inline double gbl1p(double x) { return x > 0 ? x + std::log1p(std::exp(-x)) : std::log1p(std::exp(x)); }

// log(pnorm(u)): R's pnorm(u, log.p = TRUE), by erfc, and far in the
// lower tail by the asymptotic series of the Mills ratio.
inline double gblphi(double u) {
  if (u > -37) return std::log(clab_pnorm(u));
  const double z = 1 / (u * u);
  double s = 1, t = 1;
  for (int k = 1; k <= 12; ++k) {
    t = -t * (2 * k - 1) * z;
    s += t;
  }
  return -0.5 * u * u - 0.918938533204672742 - std::log(-u) + std::log(s);
}

struct Gobs {
  std::vector<double> l, g1, h11, g2, h22, h12;
};

// .gbobs(): each period's log-density and its derivatives.
inline Gobs gbobs(const Gb &m, const std::vector<double> &eta, double z) {
  const std::size_t n = eta.size();
  Gobs o;
  o.l.resize(n);
  o.g1.resize(n);
  o.h11.resize(n);
  if (m.model == 1 || m.model == 3) {
    o.g2.resize(n);
    o.h22.resize(n);
    o.h12.resize(n);
  }
  const double om = 1 / (1 + std::exp(-z)), sg = std::exp(z);
  for (std::size_t i = 0; i < n; ++i) {
    const double y = m.y[i], e = eta[i];
    if (m.model == 0) {
      const double la = std::exp(e);
      o.l[i] = y * e - la;
      o.g1[i] = y - la;
      o.h11[i] = -la;
    } else if (m.model == 2) {
      const double p = 1 / (1 + std::exp(-e));
      o.l[i] = y * e - gbl1p(e);
      o.g1[i] = y - p;
      o.h11[i] = -p * (1 - p);
    } else if (m.model == 1) {
      const double la = std::exp(e), s = z + la, a = 1 / (1 + std::exp(-s)), b = 1 / (1 + std::exp(s));
      if (y == 0) {
        o.l[i] = std::max(z, -la) + std::log1p(std::exp(-std::fabs(s))) - gbl1p(z);
        o.g1[i] = -la * b;
        o.h11[i] = -la * b + la * la * a * b;
        o.g2[i] = a - om;
        o.h22[i] = a * b - om * (1 - om);
        o.h12[i] = la * a * b;
      } else {
        o.l[i] = y * e - la - gbl1p(z);
        o.g1[i] = y - la;
        o.h11[i] = -la;
        o.g2[i] = -om;
        o.h22[i] = -om * (1 - om);
        o.h12[i] = 0;
      }
    } else {
      const double w = (y - e) / sg;
      const bool lt = y <= m.lo, rt = y >= m.hi;
      if (lt || rt) {
        const double u = lt ? (m.lo - e) / sg : (e - m.hi) / sg, lp = gblphi(u);
        const double r = std::exp(-0.5 * u * u - 0.918938533204672742 - lp), sgn = lt ? -1.0 : 1.0;
        o.l[i] = lp;
        o.g1[i] = sgn * r / sg;
        o.h11[i] = -r * (u + r) / (sg * sg);
        o.g2[i] = -u * r;
        o.h22[i] = u * r - u * u * r * (u + r);
        o.h12[i] = sgn * (u * r * (u + r) / sg - r / sg);
      } else {
        o.l[i] = -z - 0.5 * w * w - 0.918938533204672742;
        o.g1[i] = w / sg;
        o.h11[i] = -1 / (sg * sg);
        o.g2[i] = w * w - 1;
        o.h22[i] = -2 * w * w;
        o.h12[i] = -2 * w / sg;
      }
    }
  }
  return o;
}

inline double gbz(const Gb &m, const Gpar &p, std::size_t j) {
  return m.model == 1 ? p.g[j] : (m.model == 3 ? p.phi : 0.0);
}

// Sums of products, as R's sum() of an element-wise product.
inline double gbs(const std::vector<double> &a, const std::vector<double> &b) {
  long double s = 0;
  for (std::size_t i = 0; i < a.size(); ++i) s += static_cast<long double>(a[i]) * b[i];
  return static_cast<double>(s);
}
inline double gbs(const std::vector<double> &a, const std::vector<double> &b, const std::vector<double> &c2) {
  long double s = 0;
  for (std::size_t i = 0; i < a.size(); ++i) s += static_cast<long double>(a[i]) * b[i] * c2[i];
  return static_cast<double>(s);
}
inline double gbs(const std::vector<double> &a, const std::vector<double> &b, const std::vector<double> &c2,
                  const std::vector<double> &d) {
  long double s = 0;
  for (std::size_t i = 0; i < a.size(); ++i) s += static_cast<long double>(a[i]) * b[i] * c2[i] * d[i];
  return static_cast<double>(s);
}

// .gbe(): the posterior probabilities tau (n x k, by person) and the
// log-likelihood without its constant.
inline double gbe(const Gb &m, const Gpar &p, std::vector<std::vector<double>> &tau) {
  const std::size_t k = p.pi.size(), n = static_cast<std::size_t>(m.n);
  std::vector<std::vector<double>> a(k, std::vector<double>(n, 0.0));
  for (std::size_t j = 0; j < k; ++j) {
    const Gobs o = gbobs(m, gbeta(m.X, p.b[j]), gbz(m, p, j));
    std::vector<double> rs(n, 0.0);
    for (std::size_t i = 0; i < o.l.size(); ++i) rs[static_cast<std::size_t>(m.pi[i])] += o.l[i];
    const double lp = std::log(p.pi[j]);
    for (std::size_t i = 0; i < n; ++i) a[j][i] = lp + rs[i];
  }
  tau.assign(k, std::vector<double>(n));
  long double ll = 0;
  for (std::size_t i = 0; i < n; ++i) {
    double mx = a[0][i];
    for (std::size_t j = 1; j < k; ++j) mx = std::fmax(mx, a[j][i]);
    long double s = 0;
    for (std::size_t j = 0; j < k; ++j) {
      tau[j][i] = std::exp(a[j][i] - mx);
      s += tau[j][i];
    }
    const double sd = static_cast<double>(s);
    for (std::size_t j = 0; j < k; ++j) tau[j][i] = tau[j][i] / sd;
    ll += mx + std::log(sd);
  }
  return static_cast<double>(ll);
}

// .gbsolve(): A x = b by Gaussian elimination with partial pivoting.
inline bool gbsolve(std::vector<std::vector<double>> A, std::vector<double> b, std::vector<double> &x) {
  const std::size_t n = b.size();
  for (std::size_t c = 0; c < n; ++c) {
    std::size_t p = c;
    for (std::size_t r = c; r < n; ++r) {
      if (!std::isfinite(A[r][c])) return false;
      if (std::fabs(A[r][c]) > std::fabs(A[p][c])) p = r;
    }
    if (std::fabs(A[p][c]) < 1e-300) return false;
    if (p != c) {
      std::swap(A[c], A[p]);
      std::swap(b[c], b[p]);
    }
    for (std::size_t r = c + 1; r < n; ++r) {
      const double f = A[r][c] / A[c][c];
      for (std::size_t s = c; s < n; ++s) A[r][s] = A[r][s] - f * A[c][s];
      b[r] = b[r] - f * b[c];
    }
  }
  x.assign(n, 0.0);
  for (std::size_t r = n; r-- > 0;) {
    double v = b[r];
    for (std::size_t s = r + 1; s < n; ++s) v = v - A[r][s] * x[s];
    x[r] = v / A[r][r];
  }
  for (double e : x) {
    if (!std::isfinite(e)) return false;
  }
  return true;
}

// The weights of group j on the periods.
inline std::vector<double> gbw(const Gb &m, const std::vector<std::vector<double>> &tau, std::size_t j) {
  std::vector<double> w(m.y.size());
  for (std::size_t i = 0; i < w.size(); ++i) w[i] = tau[j][static_cast<std::size_t>(m.pi[i])];
  return w;
}

// .gbq(): the weighted log-likelihood of group j at th, with gradient g
// and Hessian h when asked.
inline double gbq(const Gb &m, const Gpar &p, std::size_t j, const std::vector<double> &th,
                  const std::vector<double> &w, std::vector<double> *g, std::vector<std::vector<double>> *h,
                  Gobs *keep = nullptr) {
  const std::size_t q = static_cast<std::size_t>(m.q);
  const double z = m.model == 1 ? th[q] : gbz(m, p, j);
  const Gobs o = gbobs(m, gbeta(m.X, std::vector<double>(th.begin(), th.begin() + static_cast<std::ptrdiff_t>(q))), z);
  const double val = gbs(w, o.l);
  if (keep) *keep = o;
  if (!g) return val;
  const bool zp = m.model == 1;
  const std::size_t np = q + (zp ? 1 : 0);
  g->assign(np, 0.0);
  h->assign(np, std::vector<double>(np, 0.0));
  for (std::size_t a = 0; a < q; ++a) {
    (*g)[a] = gbs(w, o.g1, m.X[a]);
    for (std::size_t s = 0; s < q; ++s) (*h)[a][s] = gbs(w, o.h11, m.X[a], m.X[s]);
    if (zp) {
      (*h)[a][np - 1] = gbs(w, o.h12, m.X[a]);
      (*h)[np - 1][a] = (*h)[a][np - 1];
    }
  }
  if (zp) {
    (*g)[np - 1] = gbs(w, o.g2);
    (*h)[np - 1][np - 1] = gbs(w, o.h22);
  }
  return val;
}

// .gbhalf(): th - t st for the largest t of 1, 1/2, ..., 2^-30 whose value
// is not below q0; th when none is.
template <class F>
inline std::vector<double> gbhalf(F f, const std::vector<double> &th, const std::vector<double> *st, double q0) {
  if (!st) return th;
  double t = 1;
  for (int i = 0; i <= 30; ++i) {
    std::vector<double> v(th.size());
    for (std::size_t a = 0; a < v.size(); ++a) v[a] = th[a] - t * (*st)[a];
    const double fv = f(v);
    if (!std::isnan(fv) && fv >= q0) return v;
    t = t / 2;
  }
  return th;
}

// .gbnd(): -h positive definite, its Cholesky factor with positive pivots.
inline bool gbnd(const std::vector<std::vector<double>> &h) {
  const std::size_t n = h.size();
  std::vector<std::vector<double>> L(n, std::vector<double>(n, 0.0));
  for (std::size_t j = 0; j < n; ++j) {
    kutil::intr(static_cast<double>(n));
    for (std::size_t i = j; i < n; ++i) {
      double s = -h[i][j];
      for (std::size_t a = 0; a < j; ++a) s = s - L[i][a] * L[j][a];
      if (i == j) {
        if (!(s > 0)) return false;
        L[j][j] = std::sqrt(s);
      } else {
        L[i][j] = s / L[j][j];
      }
    }
  }
  return true;
}

// .gbstep(): h st = g, with h - c I in place of h for "zip" where -h is
// not positive definite.
inline bool gbstep(std::vector<std::vector<double>> h, const std::vector<double> &g, bool zip,
                   std::vector<double> &st) {
  const std::size_t n = g.size();
  bool fin = true;
  for (const std::vector<double> &r : h) {
    for (double e : r) fin = fin && std::isfinite(e);
  }
  if (zip && fin) {
    double c = 0, dm = 0;
    for (std::size_t a = 0; a < n; ++a) dm = std::fmax(dm, std::fabs(h[a][a]));
    for (int i = 0; i <= 60; ++i) {
      std::vector<std::vector<double>> hc = h;
      for (std::size_t a = 0; a < n; ++a) hc[a][a] = h[a][a] - c;
      if (gbnd(hc)) break;
      c = i == 0 ? 1e-4 * std::fmax(dm, 1.0) : 10 * c;
    }
    for (std::size_t a = 0; a < n; ++a) h[a][a] = h[a][a] - c;
  }
  return gbsolve(h, g, st);
}

// .gbm(): the M-step; true when a group took no step although the step
// promised more than tol.
inline bool gbm(const Gb &m, Gpar &p, const std::vector<std::vector<double>> &tau, double tol, bool half = true) {
  const std::size_t k = tau.size(), q = static_cast<std::size_t>(m.q);
  for (std::size_t j = 0; j < k; ++j) {
    long double s = 0;
    for (double e : tau[j]) s += e;
    p.pi[j] = static_cast<double>(s) / m.n;
  }
  bool stall = false;
  for (std::size_t j = 0; j < k; ++j) {
    const std::vector<double> w = gbw(m, tau, j);
    std::vector<double> th = p.b[j];
    if (m.model == 1) th.push_back(p.g[j]);
    std::vector<double> g, st;
    std::vector<std::vector<double>> h;
    const double q0 = gbq(m, p, j, th, w, &g, &h);
    const bool ok = gbstep(h, g, m.model == 1, st);
    const std::vector<double> v = gbhalf(
        [&](const std::vector<double> &x) { return gbq(m, p, j, x, w, nullptr, nullptr); }, th,
        ok && half ? &st : nullptr, q0);
    if (ok && v == th && -gbs(g, st) > tol * (std::fabs(q0) + tol)) stall = true;
    p.b[j].assign(v.begin(), v.begin() + static_cast<std::ptrdiff_t>(q));
    if (m.model == 1) p.g[j] = v[q];
  }
  if (m.model != 3) return stall;
  // .gbsig(): one Newton step on log sigma
  auto qf = [&](double phi, double *out) {
    out[0] = out[1] = out[2] = 0;
    for (std::size_t j = 0; j < k; ++j) {
      const std::vector<double> w = gbw(m, tau, j);
      const Gobs o = gbobs(m, gbeta(m.X, p.b[j]), phi);
      out[0] = out[0] + gbs(w, o.l);
      out[1] = out[1] + gbs(w, o.g2);
      out[2] = out[2] + gbs(w, o.h22);
    }
  };
  double s[3];
  qf(p.phi, s);
  const std::vector<double> st = {s[1] / s[2]};
  const std::vector<double> v = gbhalf(
      [&](const std::vector<double> &x) {
        double r[3];
        qf(x[0], r);
        return r[0];
      },
      {p.phi}, s[2] < 0 ? &st : nullptr, s[0]);
  p.phi = v[0];
  return stall;
}

// .gbstart(): start s.
inline void gbstart(const Gb &m, int k, int s, Gpar &p, std::vector<std::vector<double>> &tau) {
  const std::size_t n = static_cast<std::size_t>(m.n), K = static_cast<std::size_t>(k);
  std::vector<double> sy(n, 0.0), cnt(n, 0.0), mu(n);
  for (std::size_t i = 0; i < m.y.size(); ++i) {
    sy[static_cast<std::size_t>(m.pi[i])] += m.y[i];
    cnt[static_cast<std::size_t>(m.pi[i])] += 1;
  }
  for (std::size_t i = 0; i < n; ++i) mu[i] = sy[i] / cnt[i];
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return mu[a] < mu[b]; });
  std::vector<double> r(n);
  for (std::size_t i = 0; i < n; ++i) r[o[i]] = static_cast<double>(i + 1);
  static const double ex[] = {1, 2.0 / 3, 3.0 / 2, 1.0 / 2, 2};
  const double e = ex[s - 1];
  std::vector<std::size_t> g(n, 0);
  for (int j = 1; j < k; ++j) {
    const double f = static_cast<double>(j) / k, c = e == 2 ? f * f : std::pow(f, e);
    for (std::size_t i = 0; i < n; ++i) g[i] += (r[i] - 0.5) / static_cast<double>(n) >= c;
  }
  tau.assign(K, std::vector<double>(n, 0.0));
  for (std::size_t i = 0; i < n; ++i) tau[g[i]][i] = 1;
  p = Gpar();
  p.b.assign(K, std::vector<double>(static_cast<std::size_t>(m.q), 0.0));
  const double ny = static_cast<double>(m.y.size()), ally = rs(m.y);
  for (std::size_t j = 0; j < K; ++j) {
    std::vector<double> yy;
    for (std::size_t i = 0; i < m.y.size(); ++i) {
      if (g[static_cast<std::size_t>(m.pi[i])] == j) yy.push_back(m.y[i]);
    }
    const double v = yy.empty() ? ally / ny : rs(yy) / static_cast<double>(yy.size());
    const double cl = std::fmin(std::fmax(v, 0.05), 0.95);
    p.b[j][0] = m.model == 3 ? v : (m.model == 2 ? std::log(cl / (1 - cl)) : std::log(std::fmax(v, 0.05)));
  }
  double sd = 0;
  if (m.y.size() > 1) {
    const double mn = ally / ny;
    std::vector<double> d2;
    for (double y : m.y) d2.push_back((y - mn) * (y - mn));
    sd = std::sqrt(rs(d2) / (ny - 1));
  }
  p.g.assign(K, -2.0);
  p.phi = sd > 0 ? std::log(sd) : 0;
  p.pi.assign(K, 1.0 / k);
}

struct Gbfit {
  Gpar p;
  std::vector<std::vector<double>> tau;
  double ll = 0;
  int iter = 0, conv = 0, start = 0;
  bool stall = false;
};

// .gbem(): the iterations from a start.
inline Gbfit gbem(const Gb &m, int k, int s, int maxit, double tol, bool half = true) {
  Gbfit f;
  gbstart(m, k, s, f.p, f.tau);
  double llo = -HUGE_VAL, ll = 0;
  int it = 1;
  for (; it <= maxit; ++it) {
    f.stall = gbm(m, f.p, f.tau, tol, half);
    ll = gbe(m, f.p, f.tau);
    if (it > 1 && std::fabs(ll - llo) <= tol * (std::fabs(llo) + tol)) {
      f.conv = f.stall ? 0 : 1;
      break;
    }
    llo = ll;
  }
  f.ll = ll;
  f.iter = std::min(it, maxit);
  f.start = s;
  return f;
}

// .gbvec() and .gbunvec().
inline std::vector<double> gbvec(const Gb &m, const Gpar &p) {
  std::vector<double> v;
  for (std::size_t j = 0; j < p.pi.size(); ++j) {
    v.insert(v.end(), p.b[j].begin(), p.b[j].end());
    if (m.model == 1) v.push_back(p.g[j]);
  }
  if (m.model == 3) v.push_back(p.phi);
  for (std::size_t j = 1; j < p.pi.size(); ++j) v.push_back(std::log(p.pi[j] / p.pi[0]));
  return v;
}
inline Gpar gbunvec(const Gb &m, const std::vector<double> &v, Gpar p) {
  const std::size_t k = p.pi.size(), q = static_cast<std::size_t>(m.q);
  std::size_t at = 0;
  for (std::size_t j = 0; j < k; ++j) {
    for (std::size_t a = 0; a < q; ++a) p.b[j][a] = v[at + a];
    at += q;
    if (m.model == 1) p.g[j] = v[at++];
  }
  if (m.model == 3) p.phi = v[at++];
  std::vector<double> ea(k);
  ea[0] = std::exp(0.0);
  for (std::size_t j = 1; j < k; ++j) ea[j] = std::exp(v[at + j - 1]);
  const double s = rs(ea);
  for (std::size_t j = 0; j < k; ++j) p.pi[j] = ea[j] / s;
  return p;
}

// .gbgrad(): the gradient of the log-likelihood at v.
inline std::vector<double> gbgrad(const Gb &m, const Gpar &p0, const std::vector<double> &v) {
  const Gpar p = gbunvec(m, v, p0);
  std::vector<std::vector<double>> tau;
  gbe(m, p, tau);
  const std::size_t k = tau.size(), q = static_cast<std::size_t>(m.q);
  std::vector<double> g;
  double gp = 0;
  for (std::size_t j = 0; j < k; ++j) {
    const std::vector<double> w = gbw(m, tau, j);
    std::vector<double> th = p.b[j];
    if (m.model == 1) th.push_back(p.g[j]);
    Gobs o;
    gbq(m, p, j, th, w, nullptr, nullptr, &o);
    for (std::size_t a = 0; a < q; ++a) g.push_back(gbs(w, o.g1, m.X[a]));
    if (m.model == 1) g.push_back(gbs(w, o.g2));
    if (m.model == 3) gp = gp + gbs(w, o.g2);
  }
  if (m.model == 3) g.push_back(gp);
  for (std::size_t j = 1; j < k; ++j) g.push_back(rs(tau[j]) - m.n * p.pi[j]);
  return g;
}

// .gbvcov(): minus the inverse of the Hessian by central differences.
inline bool gbvcov(const Gb &m, const Gpar &p, std::vector<std::vector<double>> &vc) {
  const std::vector<double> v = gbvec(m, p);
  const std::size_t np = v.size();
  std::vector<std::vector<double>> h(np, std::vector<double>(np, 0.0));  // h[row][col]
  for (std::size_t i = 0; i < np; ++i) {
    const double d = 1e-4 * std::fmax(1.0, std::fabs(v[i]));
    std::vector<double> a = v, b = v;
    a[i] = v[i] + d;
    b[i] = v[i] - d;
    const std::vector<double> ga = gbgrad(m, p, a), gb = gbgrad(m, p, b);
    for (std::size_t r = 0; r < np; ++r) h[r][i] = (ga[r] - gb[r]) / (2 * d);
  }
  std::vector<std::vector<double>> s(np, std::vector<double>(np));
  for (std::size_t r = 0; r < np; ++r) {
    kutil::intr(static_cast<double>(np));
    for (std::size_t c2 = 0; c2 < np; ++c2) s[r][c2] = -((h[r][c2] + h[c2][r]) / 2);
  }
  vc.assign(np, std::vector<double>(np, clabj::NA));  // vc[row][col]
  for (std::size_t i = 0; i < np; ++i) {
    std::vector<double> e(np, 0.0), x;
    e[i] = 1;
    if (!gbsolve(s, e, x)) return false;
    for (std::size_t r = 0; r < np; ++r) vc[r][i] = x[r];
  }
  return true;
}

// crcar() (R/pnl.R): .crc1(), the 13 measures of one person from the times
// t0 (increasing) and offences v0 (NaN missing): nobs, first, last, ever,
// onset, lastoff, career, active, total, lambda, gap, chronic and the
// status (0 never, 1 desisted, 2 active; NaN with no observation).
inline void crc1(const std::vector<double> &t0, const std::vector<double> &v0, double k, double chr, double *m) {
  std::vector<double> t, v, of;
  for (std::size_t i = 0; i < t0.size(); ++i) {
    if (std::isnan(v0[i])) continue;
    t.push_back(t0[i]);
    v.push_back(v0[i]);
  }
  for (int j = 0; j < 13; ++j) m[j] = std::nan("");
  const std::size_t n = t.size();
  m[0] = static_cast<double>(n);
  if (!n) return;
  for (std::size_t i = 0; i < n; ++i) {
    if (v[i] > 0) of.push_back(t[i]);
  }
  const double tot = rs(v);
  m[1] = t[0];
  m[2] = t[n - 1];
  m[8] = tot;
  if (of.empty()) {
    m[3] = 0;
    m[7] = 0;
    m[11] = 0;
    m[12] = 0;
    return;
  }
  const std::size_t na = of.size();
  const double lo = of[na - 1];
  double after = 0;
  for (double e : t) after += e > lo;
  m[3] = 1;
  m[4] = of[0];
  m[5] = lo;
  m[6] = lo - of[0];
  m[7] = static_cast<double>(na);
  m[9] = tot / static_cast<double>(na);
  if (na > 1) {
    double gp = of[1] - of[0];
    for (std::size_t i = 2; i < na; ++i) gp = std::max(gp, of[i] - of[i - 1]);
    m[10] = gp;
  }
  m[11] = tot >= chr ? 1 : 0;
  m[12] = after >= k ? 1 : 2;
}

// .crcpop(): one row per period of the rows p (person), t, y (NaN
// missing; by person, then time): time, n, off, prev, cum, lambda, rate.
struct Cpop {
  std::vector<double> tm, n, off, prev, cum, lam, rate;
};
template <class P>
inline Cpop crcpop(const std::vector<P> &p, const std::vector<double> &t0, const std::vector<double> &y) {
  std::vector<double> t, v;
  std::vector<int> ev;
  bool first = true;
  P last = P();
  int run = 0;
  for (std::size_t i = 0; i < y.size(); ++i) {
    if (std::isnan(y[i])) continue;
    if (first || p[i] != last) run = 0;
    first = false;
    last = p[i];
    run = std::max(run, y[i] > 0 ? 1 : 0);
    t.push_back(t0[i]);
    v.push_back(y[i]);
    ev.push_back(run);
  }
  Cpop c;
  c.tm = t;
  std::sort(c.tm.begin(), c.tm.end());
  c.tm.erase(std::unique(c.tm.begin(), c.tm.end()), c.tm.end());
  const std::size_t G = c.tm.size();
  std::vector<double> sy(G, 0), cu(G, 0);
  c.n.assign(G, 0);
  c.off.assign(G, 0);
  c.prev.resize(G);
  c.cum.resize(G);
  c.lam.resize(G);
  c.rate.resize(G);
  for (std::size_t i = 0; i < t.size(); ++i) {
    const std::size_t g = static_cast<std::size_t>(std::lower_bound(c.tm.begin(), c.tm.end(), t[i]) - c.tm.begin());
    c.n[g] += 1;
    c.off[g] += v[i] > 0;
    sy[g] += v[i];
    cu[g] += ev[i];
  }
  for (std::size_t g = 0; g < G; ++g) {
    c.prev[g] = c.off[g] / c.n[g];
    c.cum[g] = cu[g] / c.n[g];
    c.lam[g] = c.off[g] > 0 ? sy[g] / c.off[g] : std::nan("");
    c.rate[g] = sy[g] / c.n[g];
  }
  return c;
}

// .gbout() of gbtrj(): from the posteriors tau (tau[j][i]), the shares sh
// and the covariance vc of the np parameters (null when there is none):
// each person's group g (from 1, the first largest posterior), the counts,
// the average posterior pp, the odds of correct classification occ (1 - pp
// as the mean posterior of the other groups, summed in R's column order),
// the entropy and the shares' standard errors sse (.gbsese(), delta
// method).
struct Gsum {
  std::vector<int> g;
  std::vector<double> cnt, pp, occ, sse;
  double ent = 0;
};
inline Gsum gbsum(const std::vector<std::vector<double>> &tau, const std::vector<double> &sh,
                  const std::vector<std::vector<double>> *vc, std::size_t np) {
  const double na = std::nan("");
  const std::size_t k = sh.size(), n = k ? tau[0].size() : 0;
  Gsum s;
  s.g.assign(n, 0);
  s.cnt.assign(k, 0.0);
  s.pp.assign(k, na);
  s.occ.assign(k, na);
  s.sse.assign(k, na);
  for (std::size_t i = 0; i < n; ++i) {
    std::size_t b = 0;
    for (std::size_t j = 1; j < k; ++j) {
      if (tau[j][i] > tau[b][i]) b = j;
    }
    s.g[i] = static_cast<int>(b) + 1;
    s.cnt[b] += 1;
  }
  for (std::size_t j = 0; j < k; ++j) {
    std::vector<double> t, u;
    for (std::size_t i = 0; i < n; ++i) {
      if (s.g[i] == static_cast<int>(j) + 1) t.push_back(tau[j][i]);
    }
    for (std::size_t l = 0; l < k; ++l) {
      if (l == j) continue;
      for (std::size_t i = 0; i < n; ++i) {
        if (s.g[i] == static_cast<int>(j) + 1) u.push_back(tau[l][i]);
      }
    }
    double qq = na;
    if (s.cnt[j] > 0) {
      s.pp[j] = rs(t) / s.cnt[j];
      qq = rs(u) / s.cnt[j];
    }
    if (k > 1) s.occ[j] = (s.pp[j] / qq) / (sh[j] / (1 - sh[j]));
  }
  s.ent = na;
  if (k > 1) {
    std::vector<double> tl;
    for (std::size_t j = 0; j < k; ++j) {
      for (double e : tau[j]) {
        if (e > 0) tl.push_back(-e * std::log(e));
      }
    }
    s.ent = 1 - rs(tl) / (static_cast<double>(n) * std::log(static_cast<double>(k)));
  }
  for (std::size_t j = 0; j < k; ++j) {
    if (k == 1) {
      s.sse[j] = 0;
      continue;
    }
    if (!vc) continue;
    double z = 0;
    for (std::size_t l = 0; l + 1 < k; ++l) {
      for (std::size_t r = 0; r + 1 < k; ++r) {
        const double jl = sh[j] * ((j == l + 1 ? 1.0 : 0.0) - sh[l + 1]);
        const double jr = sh[j] * ((j == r + 1 ? 1.0 : 0.0) - sh[r + 1]);
        z = z + jl * (*vc)[np - k + 1 + l][np - k + 1 + r] * jr;
      }
    }
    s.sse[j] = std::isfinite(z) && z > 0 ? std::sqrt(z) : na;
  }
  return s;
}

// .gbfit(): the fitted curve of each group (coefficients b[j], zip's
// gamma g[j]) at each period of m.tm, and the mean outcome of those of the
// group (grp: the group of each person, from 1); the groups one after the
// other.
inline void gbfitc(const Gb &m, const std::vector<std::vector<double>> &b, const std::vector<double> &g,
                   const std::vector<int> &grp, std::vector<double> &ft, std::vector<double> &fg,
                   std::vector<double> &fv, std::vector<double> &fo) {
  std::vector<double> xg;
  for (double t : m.tm) xg.push_back((t - m.ce) / m.sc);
  const std::vector<std::vector<double>> Xg = gbx(xg, m.q - 1);
  for (std::size_t j = 0; j < b.size(); ++j) {
    const std::vector<double> e = gbeta(Xg, b[j]);
    for (std::size_t s = 0; s < m.tm.size(); ++s) {
      double y = e[s];
      if (m.model == 0) y = std::exp(e[s]);
      if (m.model == 1) y = (1 - 1 / (1 + std::exp(-g[j]))) * std::exp(e[s]);
      if (m.model == 2) y = 1 / (1 + std::exp(-e[s]));
      std::vector<double> yy;
      for (std::size_t i = 0; i < m.y.size(); ++i) {
        if (grp[static_cast<std::size_t>(m.pi[i])] == static_cast<int>(j) + 1 && m.t[i] == m.tm[s]) {
          yy.push_back(m.y[i]);
        }
      }
      ft.push_back(m.tm[s]);
      fg.push_back(static_cast<double>(j + 1));
      fv.push_back(y);
      fo.push_back(yy.empty() ? std::nan("") : rs(yy) / static_cast<double>(yy.size()));
    }
  }
}

}  // namespace gbt

#endif  // CLAB_GBT_H
