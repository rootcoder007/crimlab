// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, road safety: the likelihoods, starts, minimisation and
// covariance of zicnt(), cmpreg(), nbmix(), nstlgt(), mxlgt() and
// gpdmle() (rsfk.h), and their kernels in the table of svk.h. The
// formulas are those of the help pages of the R functions of these names.
#include <algorithm>
#include <cmath>
#include <functional>
#include <initializer_list>
#include <string>
#include <vector>

#include "crimlab.h"
#include "dstd.h"
#include "kutil.h"
#include "qn.h"
#include "rsfk.h"
#include "ezk.h"
#include "eszk.h"
#include "svk.h"

namespace rsk {

double gpnl(const std::vector<double> &y, double s, double xi) {
  if (!(s > 0)) return HUGE_VAL;
  const double k = static_cast<double>(y.size());
  double a = 0;
  if (std::fabs(xi) < 1e-6) {
    for (double v : y) a += v;
    return k * std::log(s) + a / s;
  }
  for (double v : y) {
    const double w = 1 + xi * v / s;
    if (w <= 0) return HUGE_VAL;
    a += std::log(w);
  }
  return k * std::log(s) + (1 + 1 / xi) * a;
}

double gvnl(const std::vector<double> &y, double mu, double s, double xi) {
  if (!(s > 0)) return HUGE_VAL;
  const double m = static_cast<double>(y.size());
  double a = 0, b = 0;
  if (std::fabs(xi) < 1e-6) {
    for (double v : y) {
      const double z = (v - mu) / s;
      a += z;
      b += std::exp(-z);
    }
    return m * std::log(s) + a + b;
  }
  for (double v : y) {
    const double w = 1 + xi * (v - mu) / s;
    if (w <= 0) return HUGE_VAL;
    a += std::log(w);
    b += std::pow(w, -1 / xi);
  }
  return m * std::log(s) + (1 + 1 / xi) * a + b;
}

// The gradients of gpnl() in (s, xi) and of gvnl() in (mu, s, xi), for
// |xi| >= 1e-6 inside the support; false outside it.
static bool gpgr(const std::vector<double> &y, const std::vector<double> &p, std::vector<double> &g) {
  const double s = p[0], xi = p[1];
  if (!(s > 0)) return false;
  double sl = 0, sz = 0, sy = 0;
  for (double v : y) {
    const double w = 1 + xi * v / s;
    if (!(w > 0)) return false;
    sl += std::log(w);
    sz += v / (s * w);
    sy += v / w;
  }
  const double k = static_cast<double>(y.size());
  g = {k / s - (xi + 1) * sy / (s * s), -sl / (xi * xi) + (1 + 1 / xi) * sz};
  return true;
}

static bool gvgr(const std::vector<double> &y, const std::vector<double> &p, std::vector<double> &g) {
  const double mu = p[0], s = p[1], xi = p[2];
  if (!(s > 0)) return false;
  g.assign(3, 0.0);
  g[1] = static_cast<double>(y.size()) / s;
  for (double v : y) {
    const double z = (v - mu) / s, w = 1 + xi * z;
    if (!(w > 0)) return false;
    const double lw = std::log(w), t = std::exp(-lw / xi), c = (t - xi - 1) / (s * w);
    g[0] += c;
    g[1] += c * z;
    g[2] += (t - 1) * lw / (xi * xi) + (1 + 1 / xi) * z / w - t * z / (xi * w);
  }
  return true;
}

// The Hessian by central differences of an analytic gradient: rounding
// enters as eps |g| / h, about 1e-11, where second differences of the
// objective carry eps |f| / h^2, about 1e-7, and so differ with the last
// bits of log() and pow() between C libraries.
static bool grhess(const std::function<bool(const std::vector<double> &, std::vector<double> &)> &gr,
                   const std::vector<double> &p, std::vector<double> &h) {
  const std::size_t q = p.size();
  h.assign(q * q, 0.0);
  std::vector<double> a, b;
  for (std::size_t j = 0; j < q; ++j) {
    const double e = 1e-5 * std::max(1.0, std::fabs(p[j]));
    std::vector<double> u = p, d = p;
    u[j] += e;
    d[j] -= e;
    if (!gr(u, a) || !gr(d, b)) return false;
    for (std::size_t i = 0; i < q; ++i) h[i * q + j] = (a[i] - b[i]) / (2 * e);
  }
  for (std::size_t i = 0; i < q; ++i) {
    for (std::size_t j = 0; j < i; ++j) h[i * q + j] = h[j * q + i] = 0.5 * (h[i * q + j] + h[j * q + i]);
  }
  return true;
}

// .gpnm(): Nelder-Mead as in R/gpdmle.R.
static std::vector<double> gpnm(const std::function<double(const std::vector<double> &)> &f, std::vector<double> x0,
                                double &val, bool &conv, int &it) {
  const std::size_t p = x0.size();
  std::vector<std::vector<double>> xs(p + 1, x0);
  for (std::size_t j = 0; j < p; ++j) xs[j + 1][j] += 0.1;
  std::vector<double> fv(p + 1);
  for (std::size_t j = 0; j <= p; ++j) fv[j] = f(xs[j]);
  it = 0;
  conv = false;
  while (it < 4000) {
    std::vector<std::size_t> o(p + 1);
    for (std::size_t j = 0; j <= p; ++j) o[j] = j;
    std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return fv[a] < fv[b]; });
    std::vector<std::vector<double>> x2;
    std::vector<double> f2;
    for (std::size_t j : o) {
      x2.push_back(xs[j]);
      f2.push_back(fv[j]);
    }
    xs = x2;
    fv = f2;
    if (std::isfinite(fv[p]) && fv[p] - fv[0] <= 1e-12 * (1 + std::fabs(fv[0]))) {
      conv = true;
      break;
    }
    ++it;
    std::vector<double> c0(p, 0), xr(p), xe(p), xc(p);
    for (std::size_t j = 0; j < p; ++j) {
      kutil::intr(static_cast<double>(p));
      for (std::size_t q = 0; q < p; ++q) c0[q] += xs[j][q];
    }
    for (double &z : c0) z /= static_cast<double>(p);
    for (std::size_t q = 0; q < p; ++q) xr[q] = c0[q] + (c0[q] - xs[p][q]);
    const double fr = f(xr);
    if (fr < fv[0]) {
      for (std::size_t q = 0; q < p; ++q) xe[q] = c0[q] + 2 * (xr[q] - c0[q]);
      const double fe = f(xe);
      if (fe < fr) {
        xs[p] = xe;
        fv[p] = fe;
      } else {
        xs[p] = xr;
        fv[p] = fr;
      }
    } else if (fr < fv[p - 1]) {
      xs[p] = xr;
      fv[p] = fr;
    } else {
      for (std::size_t q = 0; q < p; ++q) {
        xc[q] = fr < fv[p] ? c0[q] + 0.5 * (xr[q] - c0[q]) : c0[q] + 0.5 * (xs[p][q] - c0[q]);
      }
      const double fc = f(xc);
      if (fc < std::min(fr, fv[p])) {
        xs[p] = xc;
        fv[p] = fc;
      } else {
        for (std::size_t j = 1; j <= p; ++j) {
          for (std::size_t q = 0; q < p; ++q) xs[j][q] = xs[0][q] + 0.5 * (xs[j][q] - xs[0][q]);
          fv[j] = f(xs[j]);
        }
      }
    }
  }
  val = fv[0];
  return xs[0];
}

// .gphess()
static std::vector<double> gphess(const std::function<double(const std::vector<double> &)> &g,
                                  const std::vector<double> &p) {
  const std::size_t q = p.size();
  std::vector<double> e(q), h(q * q);
  for (std::size_t i = 0; i < q; ++i) e[i] = 1e-4 * std::max(1.0, std::fabs(p[i]));
  auto at = [&](std::size_t i, double si, std::size_t j, double sj) {
    std::vector<double> z = p;
    z[i] += si * e[i];
    z[j] += sj * e[j];
    return g(z);
  };
  for (std::size_t i = 0; i < q; ++i) {
    kutil::intr(static_cast<double>(q));
    for (std::size_t j = i; j < q; ++j) {
      double v;
      if (i == j) {
        std::vector<double> a = p, b = p;
        a[i] = p[i] + e[i];
        b[i] = p[i] - e[i];
        v = (g(a) - 2 * g(p) + g(b)) / (e[i] * e[i]);
      } else {
        v = (at(i, 1, j, 1) - at(i, 1, j, -1) - at(i, -1, j, 1) + at(i, -1, j, -1)) / (4 * e[i] * e[j]);
      }
      h[i * q + j] = h[j * q + i] = v;
    }
  }
  return h;
}

// The inverse of a small matrix by Gauss-Jordan with partial pivoting;
// false when singular.
static bool sminv(std::vector<double> a, std::size_t q, std::vector<double> &r) {
  r.assign(q * q, 0);
  for (std::size_t i = 0; i < q; ++i) r[i * q + i] = 1;
  for (std::size_t c = 0; c < q; ++c) {
    std::size_t pv = c;
    for (std::size_t i = c + 1; i < q; ++i) {
      if (std::fabs(a[i * q + c]) > std::fabs(a[pv * q + c])) pv = i;
    }
    if (!(std::fabs(a[pv * q + c]) > 1e-300)) return false;
    for (std::size_t j = 0; j < q; ++j) {
      std::swap(a[c * q + j], a[pv * q + j]);
      std::swap(r[c * q + j], r[pv * q + j]);
    }
    const double d = a[c * q + c];
    for (std::size_t j = 0; j < q; ++j) {
      a[c * q + j] /= d;
      r[c * q + j] /= d;
    }
    for (std::size_t i = 0; i < q; ++i) {
      if (i == c) continue;
      const double f = a[i * q + c];
      for (std::size_t j = 0; j < q; ++j) {
        a[i * q + j] -= f * a[c * q + j];
        r[i * q + j] -= f * r[c * q + j];
      }
    }
  }
  return true;
}

Zcp zicp(double y, double eta, double th) {
  Zcp r;
  r.mu = std::exp(eta);
  const double mu = r.mu;
  if (th <= 0) {
    r.lf = y * eta - mu - std::lgamma(y + 1);
    r.lf0 = -mu;
    r.d = y - mu;
    r.d0 = -mu;
    r.dt = r.dt0 = 0;
    return r;
  }
  // note: as .zicp(): above 1e3 max(y, 1) the series in j / th
  const double lr = -std::log1p(mu / th);
  double sl, si;
  if (th > 1e3 * std::max(y, 1.0)) {
    const double s1 = y * (y - 1) / 2, s2 = (y - 1) * y * (2 * y - 1) / 6, s3 = s1 * s1;
    sl = y * std::log(th) + s1 / th - s2 / (2 * th * th) + s3 / (3 * th * th * th);
    si = y / th - s1 / (th * th) + s2 / (th * th * th) - s3 / (th * th * th * th);
  } else {
    sl = std::lgamma(y + th) - std::lgamma(th);
    si = kutil::digam(y + th) - kutil::digam(th);
  }
  r.lf = sl - std::lgamma(y + 1) + th * lr + y * (eta - std::log(th + mu));
  r.lf0 = th * lr;
  r.d = th * (y - mu) / (th + mu);
  r.d0 = -th * mu / (th + mu);
  r.dt = th * (si + lr + (mu - y) / (th + mu));
  r.dt0 = th * (lr + mu / (th + mu));
  return r;
}

// log(1 + exp(t)) as R's log1pexp() computes it.
double l1pe(double t) {
  if (t <= 18) return std::log1p(std::exp(t));
  if (t > 33.3) return t;
  return t + std::exp(-t);
}

// The negative log-likelihood of zicnt and its score into g (.zill()).
double zinll(const double *t, double *g, void *vp) {
  const Zid &d = *static_cast<const Zid *>(vp);
  const std::vector<double> &y = *d.y, &x = *d.x, &z = *d.z;
  const std::size_t n = y.size(), px = static_cast<std::size_t>(d.px), pz = static_cast<std::size_t>(d.pz);
  const std::size_t q = px + pz + (d.nb ? 1 : 0);
  const double th = d.nb ? std::exp(t[q - 1]) : 0;
  if (d.nb && !(std::fabs(t[q - 1]) < 230)) return HUGE_VAL;
  for (std::size_t j = 0; j < q; ++j) g[j] = 0;
  double l = 0;
  for (std::size_t i = 0; i < n; ++i) {
    double eta = (*d.off)[i], ze = 0;
    for (std::size_t j = 0; j < px; ++j) eta += x[j * n + i] * t[j];
    for (std::size_t j = 0; j < pz; ++j) ze += z[j * n + i] * t[px + j];
    const Zcp cp = zicp(y[i], eta, th);
    const double pi = 1 / (1 + std::exp(-ze)), lq = -l1pe(ze), f0 = std::exp(cp.lf0);
    const bool p = y[i] > 0;
    double li, dz, de, dt;
    if (!d.hu) {
      const double p0 = pi + (1 - pi) * f0;
      li = p ? lq + cp.lf : std::log(p0);
      dz = p ? -pi : pi * (1 - pi) * (1 - f0) / p0;
      de = p ? cp.d : (1 - pi) * f0 * cp.d0 / p0;
      dt = p ? cp.dt : (1 - pi) * f0 * cp.dt0 / p0;
    } else {
      const double r = 1 / std::expm1(-cp.lf0);
      li = p ? -l1pe(-ze) + cp.lf - std::log(-std::expm1(cp.lf0)) : lq;
      dz = (p ? 1 : 0) - pi;
      de = p ? cp.d + r * cp.d0 : 0;
      dt = p ? cp.dt + r * cp.dt0 : 0;
    }
    l += li;
    for (std::size_t j = 0; j < px; ++j) g[j] -= x[j * n + i] * de;
    for (std::size_t j = 0; j < pz; ++j) g[px + j] -= z[j * n + i] * dz;
    if (d.nb) g[q - 1] -= dt;
  }
  bool ok = std::isfinite(l);
  for (std::size_t j = 0; j < q; ++j) ok = ok && std::isfinite(g[j]);
  return ok ? -l : HUGE_VAL;
}

// log Z and E[Y], E[T(Y)], Var(Y) of every unit (.cmz()); false beyond
// 131072 terms.
bool cmz(const std::vector<double> &eta, const std::vector<double> &nu, std::vector<double> &lz,
                std::vector<double> &e1, std::vector<double> &et, std::vector<double> &vr) {
  const std::size_t n = eta.size();
  std::size_t kk = 64;
  std::vector<double> lg, am(n);
  for (;;) {
    lg.resize(kk);
    for (std::size_t k = 0; k < kk; ++k) lg[k] = std::lgamma(static_cast<double>(k) + 1);
    bool ok = true;
    for (std::size_t i = 0; i < n && ok; ++i) {
      double m = -HUGE_VAL;
      for (std::size_t k = 0; k < kk; ++k) m = std::max(m, nu[i] * (static_cast<double>(k) * eta[i] - lg[k]));
      am[i] = m;
      const double last = nu[i] * (static_cast<double>(kk - 1) * eta[i] - lg[kk - 1]);
      ok = static_cast<double>(kk - 1) > std::exp(eta[i]) && last < m - 40;
    }
    if (ok) break;
    kk *= 2;
    if (kk > 131072) return false;
  }
  lz.assign(n, 0);
  e1.assign(n, 0);
  et.assign(n, 0);
  vr.assign(n, 0);
  for (std::size_t i = 0; i < n; ++i) {
    double s = 0, s1 = 0, s2 = 0, sg = 0;
    for (std::size_t k = 0; k < kk; ++k) {
      const double w = std::exp(nu[i] * (static_cast<double>(k) * eta[i] - lg[k]) - am[i]), kd = static_cast<double>(k);
      s += w;
      s1 += w * kd;
      s2 += w * kd * kd;
      sg += w * lg[k];
    }
    lz[i] = am[i] + std::log(s);
    e1[i] = s1 / s;
    et[i] = eta[i] * e1[i] - sg / s;
    vr[i] = s2 / s - e1[i] * e1[i];
  }
  return true;
}

// Linear predictors eta (with offset) and nu at t.
void cmlin(const Zid &d, const double *t, std::vector<double> &eta, std::vector<double> &nu) {
  const std::size_t n = d.y->size(), px = static_cast<std::size_t>(d.px), pz = static_cast<std::size_t>(d.pz);
  eta.assign(n, 0);
  nu.assign(n, 0);
  for (std::size_t i = 0; i < n; ++i) {
    double e = (*d.off)[i], z = 0;
    for (std::size_t j = 0; j < px; ++j) e += (*d.x)[j * n + i] * t[j];
    for (std::size_t j = 0; j < pz; ++j) z += (*d.z)[j * n + i] * t[px + j];
    eta[i] = e;
    nu[i] = std::exp(z);
  }
}

// The negative log-likelihood of cmpreg and its score (.cmll()).
double cmnll(const double *t, double *g, void *vp) {
  const Zid &d = *static_cast<const Zid *>(vp);
  const std::vector<double> &y = *d.y;
  const std::size_t n = y.size(), px = static_cast<std::size_t>(d.px), pz = static_cast<std::size_t>(d.pz);
  std::vector<double> eta, nu, lz, e1, et, vr;
  cmlin(d, t, eta, nu);
  for (std::size_t i = 0; i < n; ++i) {
    if (!std::isfinite(eta[i]) || !std::isfinite(nu[i]) || nu[i] <= 0) return HUGE_VAL;
  }
  if (!cmz(eta, nu, lz, e1, et, vr)) return HUGE_VAL;
  for (std::size_t j = 0; j < px + pz; ++j) g[j] = 0;
  double l = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const double tt = y[i] * eta[i] - std::lgamma(y[i] + 1);
    l += nu[i] * tt - lz[i];
    for (std::size_t j = 0; j < px; ++j) g[j] -= (*d.x)[j * n + i] * nu[i] * (y[i] - e1[i]);
    for (std::size_t j = 0; j < pz; ++j) g[px + j] -= (*d.z)[j * n + i] * nu[i] * (tt - et[i]);
  }
  return std::isfinite(l) ? -l : HUGE_VAL;
}

// Posteriors tau (n x k column-major), means mu, weights w, theta at t;
// the log-likelihood (.nmll()); score into g when g is not null.
double nmll(const Nmd &d, const double *t, double *g, std::vector<double> &tau, std::vector<double> &mu,
                   std::vector<double> &w, std::vector<double> &th) {
  const std::vector<double> &y = *d.y, &x = *d.x;
  const std::size_t n = y.size(), p = static_cast<std::size_t>(d.p), k = static_cast<std::size_t>(d.k);
  th.assign(k, 0);
  w.assign(k, 0);
  std::vector<double> a(k, 0.0);
  for (std::size_t j = 0; j < k; ++j) th[j] = std::exp(t[p * k + j]);
  for (double v : th) {
    if (!(std::isfinite(v) && v >= 1e-100)) return -HUGE_VAL;
  }
  for (std::size_t j = 1; j < k; ++j) a[j] = t[p * k + k + j - 1];
  double am = a[0], sw = 0;
  for (double v : a) am = std::max(am, v);
  for (std::size_t j = 0; j < k; ++j) sw += (w[j] = std::exp(a[j] - am));
  for (double &v : w) v /= sw;
  tau.assign(n * k, 0);
  mu.assign(n * k, 0);
  std::vector<double> de(n * k), dt(n * k);
  double l = 0;
  for (std::size_t i = 0; i < n; ++i) {
    double m = -HUGE_VAL;
    for (std::size_t j = 0; j < k; ++j) {
      double eta = (*d.off)[i];
      for (std::size_t c = 0; c < p; ++c) eta += x[c * n + i] * t[j * p + c];
      const Zcp cp = zicp(y[i], eta, th[j]);
      tau[j * n + i] = std::log(w[j]) + cp.lf;
      mu[j * n + i] = cp.mu;
      de[j * n + i] = cp.d;
      dt[j * n + i] = cp.dt;
      m = std::max(m, tau[j * n + i]);
    }
    double s = 0;
    for (std::size_t j = 0; j < k; ++j) s += std::exp(tau[j * n + i] - m);
    for (std::size_t j = 0; j < k; ++j) tau[j * n + i] = std::exp(tau[j * n + i] - m) / s;
    l += m + std::log(s);
  }
  if (g) {
    const std::size_t q = p * k + 2 * k - 1;
    for (std::size_t j = 0; j < q; ++j) g[j] = 0;
    for (std::size_t j = 0; j < k; ++j) {
      double st = 0;
      for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t c = 0; c < p; ++c) g[j * p + c] -= x[c * n + i] * tau[j * n + i] * de[j * n + i];
        g[p * k + j] -= tau[j * n + i] * dt[j * n + i];
        st += tau[j * n + i];
      }
      if (j > 0) g[p * k + k + j - 1] -= st - static_cast<double>(n) * w[j];
    }
    for (std::size_t j = 0; j < q; ++j) {
      if (!std::isfinite(g[j])) return -HUGE_VAL;
    }
  }
  return std::isfinite(l) ? l : -HUGE_VAL;
}

double nmnll(const double *t, double *g, void *vp) {
  std::vector<double> tau, mu, w, th;
  const double l = nmll(*static_cast<const Nmd *>(vp), t, g, tau, mu, w, th);
  return std::isfinite(l) ? -l : HUGE_VAL;
}

double lse(const std::vector<double> &a) {
  double m = -HUGE_VAL, s = 0;
  for (double v : a) m = std::max(m, v);
  for (double v : a) s += std::exp(v - m);
  return m + std::log(s);
}

// The log-likelihood (.nlll()), score into g (of the negative), and the
// probabilities into pr (n x jj, row-major) when pr is not null.
double nlll(const Nld &d, const double *t, double *g, std::vector<double> *pr) {
  const std::vector<int> &yi = *d.yi;
  const std::vector<double> &x = *d.x;
  const std::size_t n = yi.size(), p = static_cast<std::size_t>(d.p), jj = static_cast<std::size_t>(d.jj), m = static_cast<std::size_t>(d.m);
  const std::size_t pj = p * (jj - 1), q = pj + static_cast<std::size_t>(d.nl);
  std::vector<double> lam(m, 1.0);
  for (std::size_t f = 0; d.nl && f < d.fr.size(); ++f) lam[static_cast<std::size_t>(d.fr[f])] = std::exp(t[pj + static_cast<std::size_t>(d.lid[f])]);
  for (double v : lam) {
    if (!std::isfinite(v) || v < 1e-8) return -HUGE_VAL;
  }
  if (g) {
    for (std::size_t j = 0; j < q; ++j) g[j] = 0;
  }
  if (pr) pr->assign(n * jj, 0.0);
  std::vector<double> vv(jj), u(jj), ii(m), qq(jj), vb(m), lq(m), pb(m), dv(jj), tmp;
  double l = 0;
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0, jb = 0; j < jj; ++j) {
      vv[j] = 0;
      if (static_cast<int>(j) == d.r) continue;
      for (std::size_t c = 0; c < p; ++c) vv[j] += x[c * n + i] * t[jb * p + c];
      ++jb;
    }
    for (std::size_t h = 0; h < m; ++h) {
      tmp.clear();
      for (std::size_t j = 0; j < jj; ++j) {
        if (static_cast<std::size_t>(d.id[j]) == h) tmp.push_back(vv[j] / lam[h]);
      }
      ii[h] = lse(tmp);
      vb[h] = 0;
    }
    for (std::size_t j = 0; j < jj; ++j) {
      const std::size_t h = static_cast<std::size_t>(d.id[j]);
      u[j] = vv[j] / lam[h];
      qq[j] = std::exp(u[j] - ii[h]);
      vb[h] += qq[j] * vv[j];
    }
    for (std::size_t h = 0; h < m; ++h) lq[h] = lam[h] * ii[h];
    const double ld = lse(lq);
    for (std::size_t h = 0; h < m; ++h) pb[h] = std::exp(lq[h] - ld);
    const std::size_t k = static_cast<std::size_t>(yi[i]), mk = static_cast<std::size_t>(d.id[k]);
    l += u[k] - ii[mk] + lq[mk] - ld;
    for (std::size_t j = 0; j < jj; ++j) {
      const double pj1 = qq[j] * pb[static_cast<std::size_t>(d.id[j])];
      if (pr) (*pr)[i * jj + j] = pj1;
      dv[j] = -pj1 + (j == k ? 1 / lam[mk] : 0) +
              (static_cast<std::size_t>(d.id[j]) == mk ? (lam[mk] - 1) / lam[mk] * qq[j] : 0);
    }
    if (!g) continue;
    for (std::size_t j = 0, jb = 0; j < jj; ++j) {
      if (static_cast<int>(j) == d.r) continue;
      for (std::size_t c = 0; c < p; ++c) g[jb * p + c] -= x[c * n + i] * dv[j];
      ++jb;
    }
    for (std::size_t f = 0; d.nl && f < d.fr.size(); ++f) {
      const std::size_t h = static_cast<std::size_t>(d.fr[f]);
      double dl = -pb[h] * (ii[h] - vb[h] / lam[h]);
      if (h == mk) dl += ii[mk] - (vv[k] + (lam[mk] - 1) * vb[mk]) / (lam[mk] * lam[mk]);
      g[pj + static_cast<std::size_t>(d.lid[f])] -= dl * lam[h];
    }
  }
  bool ok = std::isfinite(l);
  for (std::size_t j = 0; g && j < q; ++j) ok = ok && std::isfinite(g[j]);
  return ok ? l : -HUGE_VAL;
}

double nlnll(const double *t, double *g, void *vp) {
  const double l = nlll(*static_cast<const Nld *>(vp), t, g, nullptr);
  return std::isfinite(l) ? -l : HUGE_VAL;
}

// The radical inverse of k in base b (.mxhal()).
double mxhal(double k, double b) {
  double h = 0, f = 1 / b;
  while (k > 0) {
    h += f * std::fmod(k, b);
    k = std::floor(k / b);
    f /= b;
  }
  return h;
}

// The simulated log-likelihood (.mxll()); score of the negative into g,
// probabilities (n x jj, row-major) into pr when not null.
double mxll(const Mxd &d, const double *t, double *g, std::vector<double> *pr) {
  const std::size_t n = d.n, p = d.p, jj = d.jj, nr = d.rc.size(), rr = d.rr;
  const std::size_t qb = (jj - 1) * p, q = qb + (jj - 1) * nr;
  const std::vector<double> &x = *d.x;
  if (g) {
    for (std::size_t j = 0; j < q; ++j) g[j] = 0;
  }
  if (pr) pr->assign(n * jj, 0.0);
  std::vector<double> vv(jj), lk(jj), bm(p), a(q), dmv(jj * p), dsv(jj * (nr ? nr : 1));
  double l = 0;
  for (std::size_t i = 0; i < n; ++i) {
    std::fill(a.begin(), a.end(), 0.0);
    double s = 0;
    const std::size_t y = static_cast<std::size_t>((*d.yi)[i]);
    for (std::size_t k = 0; k < rr; ++k) {
      for (std::size_t j = 0, a1 = 0; j < jj; ++j) {
        vv[j] = 0;
        if (static_cast<int>(j) == d.r) continue;
        for (std::size_t c = 0; c < p; ++c) {
          bm[c] = t[a1 * p + c];
          dmv[j * p + c] = x[c * n + i];
        }
        for (std::size_t h = 0; h < nr; ++h) {
          const std::size_t c = d.rc[h], dd = a1 * nr + h;
          const double zz = d.z[(dd * n + i) * rr + k];
          double bi = t[a1 * p + c] + t[qb + dd] * zz;
          if (d.ln[h]) bi = std::exp(bi);
          bm[c] = bi;
          dmv[j * p + c] = x[c * n + i] * (d.ln[h] ? bi : 1.0);
          dsv[j * nr + h] = dmv[j * p + c] * zz;
        }
        for (std::size_t c = 0; c < p; ++c) vv[j] += x[c * n + i] * bm[c];
        ++a1;
      }
      double mx = -HUGE_VAL, se = 0;
      for (double v : vv) mx = std::max(mx, v);
      for (std::size_t j = 0; j < jj; ++j) se += (lk[j] = std::exp(vv[j] - mx));
      for (double &v : lk) v /= se;
      const double ly = lk[y];
      s += ly;
      if (pr) {
        for (std::size_t j = 0; j < jj; ++j) (*pr)[i * jj + j] += lk[j] / static_cast<double>(rr);
      }
      if (!g) continue;
      for (std::size_t j = 0, a1 = 0; j < jj; ++j) {
        if (static_cast<int>(j) == d.r) continue;
        const double w = -lk[j] * ly + (j == y ? ly : 0);
        for (std::size_t c = 0; c < p; ++c) a[a1 * p + c] += w * dmv[j * p + c];
        for (std::size_t h = 0; h < nr; ++h) a[qb + a1 * nr + h] += w * dsv[j * nr + h];
        ++a1;
      }
    }
    l += std::log(s / static_cast<double>(rr));
    if (g) {
      for (std::size_t j = 0; j < q; ++j) g[j] -= a[j] / s;
    }
  }
  bool ok = std::isfinite(l);
  for (std::size_t j = 0; g && j < q; ++j) ok = ok && std::isfinite(g[j]);
  return ok ? l : -HUGE_VAL;
}

double mxnll(const double *t, double *g, void *vp) {
  const double l = mxll(*static_cast<const Mxd *>(vp), t, g, nullptr);
  return std::isfinite(l) ? -l : HUGE_VAL;
}

// ------------------------------------------------------------- the fits

namespace {

// qn::min() from f.t, then the covariance; st 1 when it is not
// positive definite. fw: the work of one evaluation.
void qfit(qn::fn fn, void *d, int maxit, double fw, Fit &f) {
  const std::size_t q = f.t.size();
  std::vector<double> work(q * q + 5 * q), w3(3 * q);
  f.v.assign(q * q, 0.0);
  f.rc = qn::min(static_cast<int>(q), f.t.data(), fn, d, maxit, 1e-8, &f.fv, &f.it, work.data(), fw);
  if (f.rc < 0 || qn::hcov(static_cast<int>(q), f.t.data(), fn, d, f.v.data(), w3.data()) != 0) f.st = 1;
}

// b = (log mean y - mean offset, 0, ...), the rest 0.
void zst(const Zid &d, std::size_t q, Fit &f) {
  const std::size_t n = d.y->size();
  double my = 0, mo = 0;
  for (std::size_t i = 0; i < n; ++i) {
    my += (*d.y)[i];
    mo += (*d.off)[i];
  }
  f.t.assign(q, 0.0);
  f.t[0] = std::log(my / static_cast<double>(n)) - mo / static_cast<double>(n);
}

}  // namespace

namespace {

// zicnt and cmpreg are fitted on their designs centred and scaled
// (dstd.h): x and z of d into xz and zz, with the map of the q
// parameters (x's, then z's, then any others) back to the scale of d.
dstd::Map zstd(const Zid &d0, std::size_t q, std::vector<double> &xz, std::vector<double> &zz, Zid &d) {
  const std::size_t n = d0.y->size(), px = static_cast<std::size_t>(d0.px), pz = static_cast<std::size_t>(d0.pz);
  const dstd::Std sx = dstd::make(d0.x->data(), n, px, false, xz), sz = dstd::make(d0.z->data(), n, pz, false, zz);
  d = d0;
  d.x = &xz;
  d.z = &zz;
  dstd::Map m(q);
  m.cols(sx, 0);
  m.cols(sz, px);
  return m;
}

// The estimate and its covariance of f mapped back by m.
void zback(const dstd::Map &m, Fit &f) {
  if (f.t.size() != m.q) return;
  m.back(f.t.data(), f.v.size() == m.q * m.q ? f.v.data() : nullptr);
}

}  // namespace

void zifit(const Zid &d0, int maxit, Fit &f) {
  const std::size_t n = d0.y->size(), q = static_cast<std::size_t>(d0.px + d0.pz) + (d0.nb ? 1 : 0);
  std::vector<double> xz, zz;
  Zid d = d0;
  const dstd::Map m = zstd(d0, q, xz, zz, d);
  zst(d, q, f);
  qfit(zinll, &d, maxit, static_cast<double>(n * q), f);
  zback(m, f);
}

void cmfit(const Zid &d0, int maxit, Fit &f) {
  const std::size_t n = d0.y->size(), q = static_cast<std::size_t>(d0.px + d0.pz);
  std::vector<double> xz, zz;
  Zid d = d0;
  const dstd::Map m = zstd(d0, q, xz, zz, d);
  zst(d, q, f);
  std::vector<double> work(q * q + 5 * q), w3(3 * q);
  f.v.assign(q * q, 0.0);
  f.rc = qn::min(static_cast<int>(q), f.t.data(), cmnll, &d, maxit, 1e-8, &f.fv, &f.it, work.data(),
                 static_cast<double>(n * q * 64));
  if (f.rc < 0 || !std::isfinite(f.fv)) {
    f.st = 2;
    return;
  }
  if (qn::hcov(static_cast<int>(q), f.t.data(), cmnll, &d, f.v.data(), w3.data()) != 0) f.st = 1;
  zback(m, f);
}

namespace {

// The labels of nbmix in increasing order of the intercepts: t and v
// through the linear map J (q x q, row-major) it defines.
void nmlab(std::size_t p, std::size_t k, Fit &f) {
  const std::size_t q = f.t.size();
  std::vector<std::size_t> pm(k);
  for (std::size_t j = 0; j < k; ++j) pm[j] = j;
  const std::vector<double> &t = f.t;
  std::stable_sort(pm.begin(), pm.end(), [&](std::size_t a, std::size_t b) { return t[a * p] < t[b * p]; });
  std::vector<double> jm(q * q, 0.0), tt(q, 0.0), vv(q * q, 0.0), tmp(q * q, 0.0);
  auto J = [&](std::size_t r, std::size_t cc) -> double & { return jm[r * q + cc]; };
  for (std::size_t j = 0; j < k; ++j) {
    for (std::size_t cc = 0; cc < p; ++cc) J(j * p + cc, pm[j] * p + cc) = 1;
    J(p * k + j, p * k + pm[j]) = 1;
    if (j > 0) {
      if (pm[j] > 0) J(p * k + k + j - 1, p * k + k + pm[j] - 1) = 1;
      if (pm[0] > 0) J(p * k + k + j - 1, p * k + k + pm[0] - 1) = -1;
    }
  }
  for (std::size_t r = 0; r < q; ++r) {
    kutil::intr(static_cast<double>(q));
    for (std::size_t cc = 0; cc < q; ++cc) tt[r] += J(r, cc) * t[cc];
  }
  for (std::size_t r = 0; r < q; ++r) {
    kutil::intr(static_cast<double>(q));
    for (std::size_t cc = 0; cc < q; ++cc) {
      kutil::intr(static_cast<double>(q));
      for (std::size_t m = 0; m < q; ++m) tmp[r * q + cc] += J(r, m) * f.v[m * q + cc];
    }
  }
  for (std::size_t r = 0; r < q; ++r) {
    kutil::intr(static_cast<double>(q));
    for (std::size_t cc = 0; cc < q; ++cc) {
      kutil::intr(static_cast<double>(q));
      for (std::size_t m = 0; m < q; ++m) vv[r * q + cc] += tmp[r * q + m] * J(cc, m);
    }
  }
  f.t = tt;
  f.v = vv;
}

}  // namespace

void nmfit(const Nmd &d0, const std::vector<double> &ex, int nst, int seed, int maxit, Fit &f,
           std::vector<double> &ls) {
  // fitted on the columns of x centred and scaled (dstd.h), mapped back
  // before the components are labelled by their intercepts
  std::vector<double> xz;
  const dstd::Std sd = dstd::make(d0.x->data(), d0.y->size(), static_cast<std::size_t>(d0.p), false, xz);
  Nmd d = d0;
  d.x = &xz;
  const std::vector<double> &y = *d.y;
  const std::size_t n = y.size(), k = static_cast<std::size_t>(d.k), p = static_cast<std::size_t>(d.p);
  const std::size_t q = p * k + 2 * k - 1, ns = static_cast<std::size_t>(nst);
  // start: ranks of y / E (ties first come first) cut into k groups
  std::vector<std::size_t> ord(n);
  for (std::size_t i = 0; i < n; ++i) ord[i] = i;
  std::stable_sort(ord.begin(), ord.end(), [&](std::size_t a, std::size_t b) { return y[a] / ex[a] < y[b] / ex[b]; });
  std::vector<double> sy(k, 0.0), se(k, 0.0), b0(k);
  for (std::size_t r = 0; r < n; ++r) {
    const double gr = std::ceil(static_cast<double>(r + 1) * static_cast<double>(k) / static_cast<double>(n));
    const std::size_t gq = static_cast<std::size_t>(gr) - 1;
    sy[gq] += y[ord[r]];
    se[gq] += ex[ord[r]];
  }
  for (std::size_t j = 0; j < k; ++j) b0[j] = std::log(std::max(0.1, sy[j] / se[j]));
  // then normals drawn start by start, as after set.seed(seed)
  svk::rng rg(seed);
  std::vector<double> z((ns - 1) * (2 * k - 1));
  for (double &u : z) u = rg.norm();
  std::vector<double> work(q * q + 5 * q), w3(3 * q), tc(q), gt(q);
  ls.assign(ns, std::nan(""));
  f.fv = HUGE_VAL;
  f.rc = -1;
  for (std::size_t s0 = 0; s0 < ns; ++s0) {
    std::fill(tc.begin(), tc.end(), 0.0);
    for (std::size_t j = 0; j < k; ++j) tc[j * p] = b0[j] + (s0 > 0 ? z[(s0 - 1) * (2 * k - 1) + j] : 0.0);
    for (std::size_t j = 1; j < k; ++j) tc[p * k + k + j - 1] = s0 > 0 ? 0.5 * z[(s0 - 1) * (2 * k - 1) + k + j - 1] : 0.0;
    if (!std::isfinite(nmnll(tc.data(), gt.data(), &d))) continue;
    double fs = 0;
    int is = 0;
    const int r = qn::min(static_cast<int>(q), tc.data(), nmnll, &d, maxit, 1e-8, &fs, &is,
                          work.data(), static_cast<double>(n * q));
    if (r < 0) continue;
    ls[s0] = -fs;
    if (fs < f.fv) {
      f.fv = fs;
      f.t = tc;
      f.it = is;
      f.rc = r;
    }
  }
  if (f.rc < 0) {
    f.st = 3;
    return;
  }
  // the Poisson boundary: a component whose extra variance mu / theta is
  // below 1e-4 of its mean for every unit has no overdispersion left, and
  // its log(theta) is not identified (the likelihood is flat in it)
  {
    std::vector<double> tau, mu, w, th;
    nmll(d, f.t.data(), nullptr, tau, mu, w, th);
    for (std::size_t j = 0; j < k && mu.size() == n * k; ++j) {
      double mx = 0;
      for (std::size_t i = 0; i < n; ++i) mx = std::max(mx, mu[j * n + i]);
      if (mx / th[j] < 1e-4) {
        f.st = 4;
        return;
      }
    }
  }
  f.v.assign(q * q, 0.0);
  if (qn::hcov(static_cast<int>(q), f.t.data(), nmnll, &d, f.v.data(), w3.data()) != 0) {
    f.st = 1;
    return;
  }
  dstd::Map m(q);
  for (std::size_t j = 0; j < k; ++j) m.cols(sd, j * p);
  m.back(f.t.data(), f.v.data());
  nmlab(p, k, f);
}

void nlfit(const Nld &d1, int maxit, Fit &f) {
  // fitted on the columns of x centred and scaled (dstd.h), mapped back
  std::vector<double> xz;
  const dstd::Std sd = dstd::make(d1.x->data(), d1.yi->size(), static_cast<std::size_t>(d1.p), false, xz);
  Nld d = d1;
  d.x = &xz;
  const std::size_t n = d.yi->size(), qb = static_cast<std::size_t>(d.p * (d.jj - 1));
  const std::size_t q = qb + static_cast<std::size_t>(d.nl);
  Nld d0 = d;
  d0.nl = 0;
  std::vector<double> work(q * q + 5 * q), w3(3 * q);
  f.t.assign(q, 0.0);
  f.v.assign(q * q, 0.0);
  const int rc0 = qn::min(static_cast<int>(qb), f.t.data(), nlnll, &d0, maxit, 1e-8, &f.f0, &f.it, work.data(),
                          static_cast<double>(n * q));
  f.rc = rc0;
  f.fv = f.f0;
  if (d.nl) {
    f.rc = qn::min(static_cast<int>(q), f.t.data(), nlnll, &d, maxit, 1e-8, &f.fv, &f.it,
                   work.data(), static_cast<double>(n * q));
  }
  if (rc0 < 0 || f.rc < 0 || qn::hcov(static_cast<int>(q), f.t.data(), nlnll, &d, f.v.data(), w3.data()) != 0) {
    f.st = 1;
  }
  dstd::Map m(q);
  for (std::size_t j = 0; j + 1 < static_cast<std::size_t>(d.jj); ++j) m.cols(sd, j * static_cast<std::size_t>(d.p));
  m.back(f.t.data(), f.v.data());
}

void mxdraw(Mxd &d) {
  const std::size_t nd = (d.jj - 1) * d.rc.size(), m = d.n * d.rr;
  std::vector<double> pr;
  for (double k = 2; pr.size() < nd; ++k) {
    bool ok = true;
    for (double q0 : pr) ok = ok && std::fmod(k, q0) != 0;
    if (ok) pr.push_back(k);
  }
  d.z.assign(nd * m, 0.0);
  for (std::size_t dd = 0; dd < nd; ++dd) {
    for (std::size_t e = 0; e < m; ++e) d.z[dd * m + e] = clab_qnorm(mxhal(static_cast<double>(11 + e), pr[dd]));
  }
}

void mxfit(const Mxd &d, int maxit, Fit &f) {
  const std::size_t n = d.n, jj = d.jj, qb = (jj - 1) * d.p, q = qb + (jj - 1) * d.rc.size();
  std::vector<int> id0(jj);
  for (std::size_t j = 0; j < jj; ++j) id0[j] = static_cast<int>(j);
  Nld d0{d.yi, d.x, static_cast<int>(d.p), static_cast<int>(jj), d.r, static_cast<int>(jj), 0, id0, {}, {}};
  std::vector<double> work(q * q + 5 * q), w3(3 * q);
  f.t.assign(q, 0.0);
  f.v.assign(q * q, 0.0);
  int it0 = 0;
  const int rc0 = qn::min(static_cast<int>(qb), f.t.data(), nlnll, &d0, maxit, 1e-8, &f.f0, &it0, work.data(),
                          static_cast<double>(n * q));
  for (std::size_t j = qb; j < q; ++j) f.t[j] = 0.1;
  f.rc = qn::min(static_cast<int>(q), f.t.data(), mxnll, const_cast<Mxd *>(&d), maxit, 1e-8, &f.fv, &f.it,
                 work.data(), static_cast<double>(n * q * d.rr));
  if (rc0 < 0 || f.rc < 0 || qn::hcov(static_cast<int>(q), f.t.data(), mxnll, const_cast<Mxd *>(&d), f.v.data(),
                                      w3.data()) != 0) {
    f.st = 1;
  }
}

void gpfit(const std::vector<double> &y, int ty, Fit &f) {
  const double n = static_cast<double>(y.size());
  double val = 0;
  bool conv = false;
  std::function<double(const std::vector<double> &)> g;
  if (ty == 0) {
    double my = 0;
    for (double v : y) my += v;
    my /= n;
    auto fo = [&](const std::vector<double> &t) { return gpnl(y, std::exp(t[0]), t[1]); };
    const std::vector<double> o = gpnm(fo, {std::log(my), 0.1}, val, conv, f.it);
    f.t = {std::exp(o[0]), o[1]};
    g = [&](const std::vector<double> &p) { return gpnl(y, p[0], p[1]); };
  } else {
    double mn = 0, vr = 0;
    for (double v : y) mn += v;
    mn /= n;
    for (double v : y) vr += (v - mn) * (v - mn);
    vr /= n - 1;
    const double s0 = std::sqrt(6 * vr) / 3.14159265358979323846;
    if (!(s0 > 0)) {
      f.st = 4;
      return;
    }
    auto fo = [&](const std::vector<double> &t) { return gvnl(y, t[0], std::exp(t[1]), t[2]); };
    const std::vector<double> o = gpnm(fo, {mn - 0.57722 * s0, std::log(s0), 0.1}, val, conv, f.it);
    f.t = {o[0], std::exp(o[1]), o[2]};
    g = [&](const std::vector<double> &p) { return gvnl(y, p[0], p[1], p[2]); };
  }
  f.fv = val;
  f.rc = conv ? 1 : 0;
  const std::size_t q = f.t.size();
  // Nelder-Mead fixes the minimum only to about the square root of the
  // rounding of the likelihood (1e-8 relative), so the last bits of log()
  // and pow() moved the estimates and the covariance by up to 5e-7 between
  // C libraries. Newton steps on the analytic score then place the
  // estimates to rounding, and the Hessian comes from the score.
  const int iy = ty;
  auto gr = [&](const std::vector<double> &p, std::vector<double> &o) {
    return iy == 0 ? gpgr(y, p, o) : gvgr(y, p, o);
  };
  std::vector<double> hs;
  const std::size_t ix = q - 1;  // the shape
  const bool nw = std::fabs(f.t[ix]) >= 1e-5;
  for (int k = 0; nw && k < 50; ++k) {
    std::vector<double> gv, hv;
    if (!gr(f.t, gv) || !grhess(gr, f.t, hv) || !sminv(hv, q, hs)) break;
    std::vector<double> t1 = f.t;
    double big = 0;
    for (std::size_t i = 0; i < q; ++i) {
      double d = 0;
      for (std::size_t j = 0; j < q; ++j) d += hs[i * q + j] * gv[j];
      t1[i] -= d;
      big = std::max(big, std::fabs(d) / std::max(1.0, std::fabs(f.t[i])));
    }
    // a Newton step that leaves the support, crosses into the limit form
    // of the shape or raises the likelihood by more than rounding is not
    // taken: the Nelder-Mead point stands
    const double v1 = g(t1);
    if (!std::isfinite(v1) || std::fabs(t1[ix]) < 1e-5 ||
        v1 > g(f.t) + 1e-10 * (1 + std::fabs(f.fv))) {
      break;
    }
    f.t = t1;
    f.fv = v1;
    if (big < 1e-13) break;
  }
  std::vector<double> hh;
  bool ok = nw && grhess(gr, f.t, hh) ? sminv(hh, q, f.v) : sminv(gphess(g, f.t), q, f.v);
  for (std::size_t i = 0; ok && i < q; ++i) ok = f.v[i * q + i] > 0;
  if (!ok) f.st = 1;
}

void cure(const std::vector<double> &y, const std::vector<double> &mu, const std::vector<double> &x, double z,
          bool adj, Cure &r) {
  const std::size_t n = y.size();
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return x[a] < x[b]; });
  r = Cure();
  r.x.resize(n);
  r.res.resize(n);
  r.cum.resize(n);
  r.s2.resize(n);
  long double cs = 0, cq = 0;
  for (std::size_t j = 0; j < n; ++j) {
    r.x[j] = x[o[j]];
    r.res[j] = y[o[j]] - mu[o[j]];
    cs += r.res[j];
    cq += static_cast<long double>(r.res[j]) * r.res[j];
    r.cum[j] = static_cast<double>(cs);
    r.s2[j] = static_cast<double>(cq);
  }
  for (std::size_t j = 0; j < n; ++j) r.sd.push_back(std::sqrt(std::max(r.s2[j] * (1 - r.s2[j] / r.s2[n - 1]), 0.0)));
  if (adj) {
    const double s1 = r.cum[0], sn = r.cum[n - 1], x1 = r.x[0], xn = r.x[n - 1];
    for (std::size_t j = 0; j < n; ++j) {
      r.cum[j] = xn > x1 ? r.cum[j] - (s1 + (sn - s1) * (r.x[j] - x1) / (xn - x1)) : r.cum[j] - s1;
    }
  }
  for (std::size_t j = 0; j < n; ++j) {
    r.lo.push_back(-z * r.sd[j]);
    r.hi.push_back(z * r.sd[j]);
    r.out.push_back(r.cum[j] < -z * r.sd[j] || r.cum[j] > z * r.sd[j]);
  }
}

}  // namespace rsk

// ------------------------------------------------------------- the kernels

namespace svk {

namespace {

// par, cov, value, iter, conv and st of a fit.
void fout(const rsk::Fit &f, Node &out) {
  const int q = static_cast<int>(f.t.size());
  Mat v(q, q);
  if (static_cast<int>(f.v.size()) == q * q) v.v = f.v;
  out.add("par", vec(f.t));
  out.add("cov", mnode(v));
  out.add("value", num(f.fv));
  out.add("value0", num(f.f0));
  out.add("iter", ival(f.it));
  out.add("conv", lgl(f.rc == 1));
  out.add("st", ival(f.st));
}

// 1-based codes from R into 0-based ints.
std::vector<int> i0(const std::vector<double> &v) {
  std::vector<int> r(v.size());
  for (std::size_t i = 0; i < v.size(); ++i) r[i] = static_cast<int>(v[i]) - 1;
  return r;
}

// The probabilities pr (n x jj, row-major) as an n x jj matrix.
Node prm(const std::vector<double> &pr, std::size_t n, std::size_t jj) {
  Mat m(static_cast<int>(n), static_cast<int>(jj));
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < jj; ++j) m(static_cast<int>(i), static_cast<int>(j)) = pr[i * jj + j];
  }
  return mnode(m);
}

// n rows of each design and n values of each vector; codes from 1 to hi.
bool dims(std::size_t n, std::initializer_list<int> r, std::initializer_list<std::size_t> v, std::string &err) {
  bool ok = n > 0;
  for (int x : r) ok = ok && static_cast<std::size_t>(x) == n;
  for (std::size_t x : v) ok = ok && x == n;
  if (!ok) err = "the designs and vectors must have one row per unit.";
  return ok;
}
bool codes(const std::vector<double> &v, double hi, const char *nm, std::string &err) {
  for (double x : v) {
    if (!(x >= 1 && x <= hi && x == std::floor(x))) {
      err = msg("`%s` must hold codes from 1 to %g.", nm, hi);
      return false;
    }
  }
  return true;
}

}  // namespace

// zicnt(): y x z off nb hu maxit.
bool k_rszi(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, off;
  Mat x, z;
  bool nb = false, hu = false;
  int mx = 0;
  if (!getv(a, "y", y, err) || !getm(a, "x", x, err) || !getm(a, "z", z, err) || !getv(a, "off", off, err) ||
      !getb(a, "nb", nb, err) || !getb(a, "hu", hu, err) || !geti(a, "maxit", mx, err, 1)) {
    return false;
  }
  if (!dims(y.size(), {x.r, z.r}, {off.size()}, err)) return false;
  rsk::Zid d{&y, &x.v, &z.v, &off, x.c, z.c, nb, hu};
  rsk::Fit f;
  rsk::zifit(d, mx, f);
  fout(f, out);
  return true;
}

// zicnt() at its fit (.ziout(), with .zicp()): y x z off b nb hu; the
// probability of a zero p0 and the mean mu of each unit.
bool k_rszip(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, off, b;
  Mat x, z;
  bool nb = false, hu = false;
  if (!getv(a, "y", y, err) || !getm(a, "x", x, err) || !getm(a, "z", z, err) || !getv(a, "off", off, err) ||
      !getv(a, "b", b, err, true) || !getb(a, "nb", nb, err) || !getb(a, "hu", hu, err)) {
    return false;
  }
  if (!dims(y.size(), {x.r, z.r}, {off.size()}, err)) return false;
  const std::size_t n = y.size(), px = static_cast<std::size_t>(x.c), pz = static_cast<std::size_t>(z.c);
  if (b.size() != px + pz + (nb ? 1 : 0)) {
    err = "`b` must have one value per parameter.";
    return false;
  }
  const double th = nb ? std::exp(b[px + pz]) : 0;
  std::vector<double> p0(n), mu(n);
  for (std::size_t i = 0; i < n; ++i) {
    double s = 0, ze = 0;
    for (std::size_t j = 0; j < px; ++j) s += x.v[j * n + i] * b[j];
    for (std::size_t j = 0; j < pz; ++j) ze += z.v[j * n + i] * b[px + j];
    const rsk::Zcp cp = rsk::zicp(y[i], off[i] + s, th);
    const double pi = 1 / (1 + std::exp(-ze)), f0 = std::exp(cp.lf0);
    if (!hu) {
      p0[i] = pi + (1 - pi) * f0;
      mu[i] = (1 - pi) * cp.mu;
    } else {
      p0[i] = 1 - pi;
      mu[i] = pi * cp.mu / -std::expm1(cp.lf0);
    }
  }
  out = list();
  out.add("p0", vec(p0));
  out.add("mu", vec(mu));
  return true;
}

// cmpreg(): y x z off maxit; with nu, mean and var at the fit.
bool k_rscm(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, off;
  Mat x, z;
  int mx = 0;
  if (!getv(a, "y", y, err) || !getm(a, "x", x, err) || !getm(a, "z", z, err) || !getv(a, "off", off, err) ||
      !geti(a, "maxit", mx, err, 1)) {
    return false;
  }
  if (!dims(y.size(), {x.r, z.r}, {off.size()}, err)) return false;
  rsk::Zid d{&y, &x.v, &z.v, &off, x.c, z.c, false, false};
  rsk::Fit f;
  rsk::cmfit(d, mx, f);
  fout(f, out);
  if (f.st) return true;
  std::vector<double> eta, nu, lz, e1, et, vr;
  rsk::cmlin(d, f.t.data(), eta, nu);
  rsk::cmz(eta, nu, lz, e1, et, vr);
  out.add("nu", vec(nu));
  out.add("mean", vec(e1));
  out.add("var", vec(vr));
  return true;
}

// nbmix(): y x off ex k nstart seed maxit; at the relabelled fit tau and
// mu (n x k), w, th and the log-likelihood ll, and starts.
bool k_rsnm(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, off, ex;
  Mat x;
  int k = 0, ns = 0, sd = 0, mx = 0;
  if (!getv(a, "y", y, err) || !getm(a, "x", x, err) || !getv(a, "off", off, err) || !getv(a, "ex", ex, err) ||
      !geti(a, "k", k, err, 2) || !geti(a, "nstart", ns, err, 1) || !geti(a, "seed", sd, err, 0) ||
      !geti(a, "maxit", mx, err, 1)) {
    return false;
  }
  if (!dims(y.size(), {x.r}, {off.size(), ex.size()}, err)) return false;
  rsk::Nmd d{&y, &x.v, &off, x.c, k};
  rsk::Fit f;
  std::vector<double> ls;
  rsk::nmfit(d, ex, ns, sd, mx, f, ls);
  fout(f, out);
  out.add("starts", vec(ls));
  if (f.st) return true;
  std::vector<double> tau, mu, w, th;
  const double ll = rsk::nmll(d, f.t.data(), nullptr, tau, mu, w, th);
  Mat mt(x.r, k), mm(x.r, k);
  mt.v = tau;
  mm.v = mu;
  out.add("tau", mnode(mt));
  out.add("mu", mnode(mm));
  out.add("w", vec(w));
  out.add("th", vec(th));
  out.add("ll", num(ll));
  return true;
}

// nstlgt(): yi x r id m fr? lid? maxit (codes 1-based); prob (n x jj).
bool k_rsnl(const Node &a, Node &out, std::string &err) {
  std::vector<double> yv, idv, frv, lv;
  Mat x;
  int r = 0, m = 0, mx = 0;
  if (!getv(a, "yi", yv, err) || !getm(a, "x", x, err) || !geti(a, "r", r, err, 1) || !getv(a, "id", idv, err) ||
      !geti(a, "m", m, err, 2) || !getv(a, "fr", frv, err, false, true) || !getv(a, "lid", lv, err, false, true) ||
      !geti(a, "maxit", mx, err, 1)) {
    return false;
  }
  const double nj = static_cast<double>(idv.size());
  if (!dims(yv.size(), {x.r}, {}, err) || !codes(yv, nj, "yi", err) || r > nj || !codes(idv, m, "id", err) ||
      !codes(frv, m, "fr", err) || !codes(lv, nj, "lid", err) || frv.size() != lv.size()) {
    if (err.empty()) err = "`r`, `fr` and `lid` must match the categories and nests.";
    return false;
  }
  const std::vector<int> yi = i0(yv), lid = i0(lv);
  const int nl = lid.empty() ? 0 : *std::max_element(lid.begin(), lid.end()) + 1;
  const int jj = static_cast<int>(idv.size());
  rsk::Nld d{&yi, &x.v, x.c, jj, r - 1, m, nl, i0(idv), i0(frv), lid};
  rsk::Fit f;
  rsk::nlfit(d, mx, f);
  fout(f, out);
  if (f.st) return true;
  std::vector<double> pr;
  rsk::nlll(d, f.t.data(), nullptr, &pr);
  out.add("prob", prm(pr, yi.size(), static_cast<std::size_t>(jj)));
  return true;
}

// mxlgt(): yi x jj r rc ln ndraw maxit (codes 1-based); prob (n x jj).
bool k_rsmx(const Node &a, Node &out, std::string &err) {
  std::vector<double> yv, rcv, lnv;
  Mat x;
  int jj = 0, r = 0, nd = 0, mx = 0;
  if (!getv(a, "yi", yv, err) || !getm(a, "x", x, err) || !geti(a, "jj", jj, err, 2) || !geti(a, "r", r, err, 1) ||
      !getv(a, "rc", rcv, err) || !getv(a, "ln", lnv, err) || !geti(a, "ndraw", nd, err, 1) ||
      !geti(a, "maxit", mx, err, 1)) {
    return false;
  }
  if (!dims(yv.size(), {x.r}, {}, err) || !codes(yv, jj, "yi", err) || !codes(rcv, x.c, "rc", err) || r > jj ||
      lnv.size() != rcv.size()) {
    if (err.empty()) err = "`r` and `ln` must match the categories and `rc`.";
    return false;
  }
  if (!cap(static_cast<double>(jj - 1) * static_cast<double>(rcv.size()) * static_cast<double>(yv.size()) * nd,
           1e9, "the draws", err)) {
    return false;
  }
  const std::vector<int> yi = i0(yv);
  rsk::Mxd d{&yi, &x.v, yi.size(), static_cast<std::size_t>(x.c), static_cast<std::size_t>(jj),
             static_cast<std::size_t>(nd), r - 1, {}, {}, {}};
  for (double v : rcv) d.rc.push_back(static_cast<std::size_t>(v) - 1);
  for (double v : lnv) d.ln.push_back(v != 0);
  rsk::mxdraw(d);
  rsk::Fit f;
  rsk::mxfit(d, mx, f);
  fout(f, out);
  if (f.st) return true;
  std::vector<double> pr;
  rsk::mxll(d, f.t.data(), nullptr, &pr);
  out.add("prob", prm(pr, yi.size(), static_cast<std::size_t>(jj)));
  return true;
}

// gpdmle(): y type (0 GPD, 1 GEV).
bool k_rsgp(const Node &a, Node &out, std::string &err) {
  std::vector<double> y;
  int ty = 0;
  if (!getv(a, "y", y, err) || !geti(a, "type", ty, err, 0)) return false;
  if (y.size() < 2) {
    err = "`y` must have at least 2 values.";
    return false;
  }
  rsk::Fit f;
  rsk::gpfit(y, ty == 1 ? 1 : 0, f);
  fout(f, out);
  return true;
}

// curepl(): y mu x z adj, checked in R; the columns of its table.
bool k_curepl(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, mu, x;
  double z = 0;
  bool adj = false;
  if (!getv(a, "y", y, err) || !getv(a, "mu", mu, err) || !getv(a, "x", x, err) ||
      !getd(a, "z", z, err, 0, HUGE_VAL) || !getb(a, "adj", adj, err)) {
    return false;
  }
  if (mu.size() != y.size() || x.size() != y.size()) {
    err = msg("`mu` and `x` must have one value per value of `y`.");
    return false;
  }
  rsk::Cure r;
  rsk::cure(y, mu, x, z, adj, r);
  std::vector<double> ou(r.out.begin(), r.out.end());
  out = list();
  out.add("x", vec(r.x));
  out.add("res", vec(r.res));
  out.add("cum", vec(r.cum));
  out.add("s2", vec(r.s2));
  out.add("sd", vec(r.sd));
  out.add("lo", vec(r.lo));
  out.add("hi", vec(r.hi));
  Node o = vec(ou);
  o.k = Node::LGL;
  out.add("out", o);
  return true;
}

}  // namespace svk

// spfprd() (R/spfprd.R): the empirical Bayes estimates of HSM Part C,
// A.2.4 and A.2.5 (rsfk.h); shared with the command-line program
// (cli/jrsf.inc).
namespace rsk {

Spf spfeb(const std::vector<double> &np, const std::vector<double> &nb, const std::vector<double> &x,
          const std::vector<double> &k, bool pj) {
  Spf o;
  const std::size_t m = np.size(), nk = k.size();
  double sb = 0;
  for (std::size_t i = 0; i < m; ++i) sb += nb[i];
  if (pj) {
    o.k.resize(m);
    o.a.resize(m);
    o.b.resize(m);
    for (std::size_t i = 0; i < m; ++i) {
      o.k[i] = k[i % nk];
      o.a[i] = o.k[i] * (np[i] * np[i]);
      o.b[i] = std::sqrt(o.k[i] * np[i]);
      o.s0 += o.a[i];
      o.s1 += o.b[i];
      o.sp += np[i];
    }
    o.w0 = 1 / (1 + o.s0 / o.sp);
    o.w1 = 1 / (1 + o.s1 / o.sp);
    o.e0 = o.w0 * o.sp + (1 - o.w0) * x[0];
    o.e1 = o.w1 * o.sp + (1 - o.w1) * x[0];
    o.chat = x[0] / sb;
    return o;
  }
  double sx = 0;
  for (double v : x) sx += v;
  o.chat = sx / sb;
  if (nk == 0) return o;
  o.w.resize(m);
  o.e.resize(m);
  o.v.resize(m);
  for (std::size_t i = 0; i < m; ++i) {
    o.w[i] = 1 / (1 + k[i % nk] * np[i]);
    o.e[i] = o.w[i] * np[i] + (1 - o.w[i]) * x[i];
    o.v[i] = (1 - o.w[i]) * o.e[i];
  }
  return o;
}

}  // namespace rsk

namespace svk {

// np, nb, x, k (NULL: none) and pj: spfeb() as a list.
bool k_spfeb(const Node &a, Node &out, std::string &err) {
  std::vector<double> np, nb, x, k;
  bool pj = false;
  if (!getv(a, "np", np, err) || !getv(a, "nb", nb, err) || !getv(a, "x", x, err) ||
      !getv(a, "k", k, err, false, true) || !getb(a, "pj", pj, err)) {
    return false;
  }
  const rsk::Spf o = rsk::spfeb(np, nb, x, k, pj);
  out = list();
  out.add("chat", num(o.chat));
  if (pj) {
    out.add("k", vec(o.k));
    out.add("nw0", vec(o.a));
    out.add("nw1", vec(o.b));
    out.add("proj", vec({o.sp, x[0], o.s0, o.s1, o.w0, o.e0, o.w1, o.e1, (o.e0 + o.e1) / 2}));
  } else if (!k.empty()) {
    out.add("w", vec(o.w));
    out.add("nexp", vec(o.e));
    out.add("var", vec(o.v));
  }
  return true;
}

}  // namespace svk
