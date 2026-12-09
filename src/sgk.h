// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The weighted generalised linear fit and the design variance of
// svyglr(), svystd() and panatt() (R/svyglr.R), and the replicate
// statistics and variance of svyrep() (R/svyrep.R): the R package's
// kernels sgfit, sginv, sgvar, srth and srvar (svla.cpp) and the
// command-line program
// (cli/jsvyr.inc) both call these. Matrices of rows (X, U) are row-major
// here. Nothing here knows about R.
#ifndef CLAB_SGK_H
#define CLAB_SGK_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <utility>
#include <vector>

#include "dstd.h"
#include "kutil.h"

namespace sgk {

// .srpsu(): the first-stage units of the design (strata, psu): pi, the
// unit of each row in order of appearance; h, the stratum of each unit;
// st, the stratum of each row; nh, the units of each stratum; with
// .sgdsg() the factor fac of each stratum, the degrees of freedom df and
// adj, a stratum of one unit centred at the mean of all units.
struct Srp {
  std::vector<int> pi, h, st;
  std::vector<double> nh, fac;
  double df = 0;
  bool adj = false;
};

// The inverse of the positive definite p by p matrix A (.srchol(),
// .srinv()): false when A is not positive definite to a relative 1e-10
// of its diagonal.
inline bool srinv(const std::vector<double> &A, std::size_t p, std::vector<double> &Ai) {
  std::vector<double> L(p * p, 0.0), Li(p * p, 0.0);
  for (std::size_t j = 0; j < p; ++j) {
    double s = A[j * p + j];
    for (std::size_t k = 0; k < j; ++k) s -= L[j * p + k] * L[j * p + k];
    if (!std::isfinite(s) || s <= 1e-10 * std::fabs(A[j * p + j])) return false;
    L[j * p + j] = std::sqrt(s);
    for (std::size_t i = j + 1; i < p; ++i) {
      double t = A[i * p + j];
      for (std::size_t k = 0; k < j; ++k) t -= L[i * p + k] * L[j * p + k];
      L[i * p + j] = t / L[j * p + j];
    }
  }
  for (std::size_t cc = 0; cc < p; ++cc) {
    kutil::intr(static_cast<double>(p));
    for (std::size_t i = cc; i < p; ++i) {
      double t = i == cc ? 1.0 : 0.0;
      for (std::size_t k = cc; k < i; ++k) t -= L[i * p + k] * Li[k * p + cc];
      Li[i * p + cc] = t / L[i * p + i];
    }
  }
  Ai.assign(p * p, 0.0);
  for (std::size_t a = 0; a < p; ++a) {
    kutil::intr(static_cast<double>(p));
    for (std::size_t b = 0; b < p; ++b) {
      double s = 0;
      for (std::size_t i = std::max(a, b); i < p; ++i) s += Li[i * p + a] * Li[i * p + b];
      Ai[a * p + b] = s;
    }
  }
  return true;
}

// The fit of .srfit(): fam 0 gaussian, 1 binomial, 2 poisson; X is n by p,
// row-major.
struct Srf {
  std::vector<double> b, Ai, mu;
  // the fit on the standardised columns (srfit()): Z (n x p, row-major),
  // Aiz the inverse of Z'WZ, Tm the map b = Tm g (p x p, row-major); a
  // sandwich variance is formed with these and mapped back, T V T'
  std::vector<double> Z, Aiz, Tm;
  bool conv = false, hasAi = false;
  int it = 0;
};

// .srmu(): the linear predictor, the mean and the variance function.
inline void srmu(const std::vector<double> &X, std::size_t n, std::size_t p, const std::vector<double> &b,
                 const double *off, int fam, std::vector<double> &eta, std::vector<double> &mu, std::vector<double> &v) {
  eta.assign(n, 0.0);
  mu.resize(n);
  v.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    double e = 0;
    for (std::size_t j = 0; j < p; ++j) e += X[i * p + j] * b[j];
    e += off[i];
    eta[i] = e;
    if (fam == 0) {
      mu[i] = e;
      v[i] = 1.0;
    } else if (fam == 1) {
      mu[i] = 1 / (1 + std::exp(-e));
      v[i] = mu[i] * (1 - mu[i]);
    } else {
      mu[i] = v[i] = std::exp(e);
    }
  }
}

// .srll(): the weighted log-likelihood (its kernel) at eta.
inline double srll(const double *y, const std::vector<double> &eta, const double *w, int fam) {
  double s = 0;
  for (std::size_t i = 0; i < eta.size(); ++i) {
    const double e = eta[i];
    if (fam == 0) s += w[i] * (y[i] - e) * (y[i] - e);
    else if (fam == 1) s += w[i] * (y[i] * e - (e > 0 ? e + std::log1p(std::exp(-e)) : std::log1p(std::exp(e))));
    else s += w[i] * (y[i] * e - std::exp(e));
  }
  return fam == 0 ? -s / 2 : s;
}

// X' diag(w v) X and its inverse.
inline bool srxtx(const std::vector<double> &X, std::size_t n, std::size_t p, const double *w,
                  const std::vector<double> &v, std::vector<double> &Ai) {
  std::vector<double> A(p * p, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    const double d = w[i] * v[i];
    for (std::size_t a = 0; a < p; ++a) {
      const double xa = X[i * p + a] * d;
      for (std::size_t b = a; b < p; ++b) A[a * p + b] += xa * X[i * p + b];
    }
  }
  for (std::size_t a = 0; a < p; ++a) {
    for (std::size_t b = 0; b < a; ++b) A[a * p + b] = A[b * p + a];
  }
  return srinv(A, p, Ai);
}

// .srfit(): Newton's method from b0 (nullptr: 0, with the Poisson
// intercept at the log of the weighted rate), the step halved while the
// log-likelihood falls. On X as given; srfit() below is the entry.
inline void srfit0(const std::vector<double> &X, std::size_t n, std::size_t p, const double *y, const double *w,
                  const double *off, int fam, double tol, int maxit, const std::vector<double> *b0, Srf &f) {
  f = Srf();
  std::vector<double> b(p, 0.0), eta, mu, v;
  if (b0 != nullptr) {
    b = *b0;
  } else if (fam == 2) {
    double sy = 0, se = 0;
    for (std::size_t i = 0; i < n; ++i) {
      sy += w[i] * y[i];
      se += w[i] * std::exp(off[i]);
    }
    const double r = sy / se;
    if (std::isfinite(r) && r > 0) b[0] = std::log(r);
  }
  srmu(X, n, p, b, off, fam, eta, mu, v);
  double l0 = srll(y, eta, w, fam);
  bool conv = false, has = false;
  int it = 0;
  std::vector<double> Ai;
  while (it < maxit && !conv) {
    ++it;
    srmu(X, n, p, b, off, fam, eta, mu, v);
    has = srxtx(X, n, p, w, v, Ai);
    if (!has) break;
    std::vector<double> g(p, 0.0), s(p, 0.0), bn(p);
    for (std::size_t i = 0; i < n; ++i) {
      const double r = w[i] * (y[i] - mu[i]);
      for (std::size_t j = 0; j < p; ++j) g[j] += X[i * p + j] * r;
    }
    for (std::size_t a = 0; a < p; ++a) {
      kutil::intr(static_cast<double>(p));
      for (std::size_t j = 0; j < p; ++j) s[a] += Ai[a * p + j] * g[j];
    }
    double ln = 0;
    for (;;) {
      double ms = 0;
      for (std::size_t j = 0; j < p; ++j) {
        bn[j] = b[j] + s[j];
        ms = std::max(ms, std::fabs(s[j]));
      }
      std::vector<double> e2, m2, v2;
      srmu(X, n, p, bn, off, fam, e2, m2, v2);
      ln = srll(y, e2, w, fam);
      // a step that is NaN ends the halving too (R: max() is then NA and the
      // condition fails, which stops the fit; here the fit ends unconverged)
      if ((std::isfinite(ln) && ln >= l0 - 1e-10 * (std::fabs(l0) + 1)) || !(ms >= 1e-14)) break;
      for (double &e : s) e /= 2;
    }
    double md = 0, mb = 0;
    for (std::size_t j = 0; j < p; ++j) {
      md = std::max(md, std::fabs(bn[j] - b[j]));
      mb = std::max(mb, std::fabs(bn[j]));
    }
    conv = std::isfinite(ln) && md <= tol * (1 + mb);
    b = bn;
    l0 = ln;
  }
  srmu(X, n, p, b, off, fam, eta, mu, v);
  if (has) has = srxtx(X, n, p, w, v, Ai);
  f.b = b;
  f.mu = mu;
  f.Ai = Ai;
  f.hasAi = has;
  f.conv = conv && has;
  f.it = it;
}

// .srfit(): srfit0() on the columns of X (row-major) centred and scaled
// (dstd.h), the start mapped onto them and the estimate and Ai, the inverse
// of X'WX, mapped back, so that the normal equations of each step never
// take on the squared condition number of a column with a large offset or
// scale.
inline void srfit(const std::vector<double> &X, std::size_t n, std::size_t p, const double *y, const double *w,
                  const double *off, int fam, double tol, int maxit, const std::vector<double> *b0, Srf &f) {
  std::vector<double> xc(n * p), z, zr(n * p);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < p; ++j) xc[j * n + i] = X[i * p + j];
  }
  const dstd::Std sd = dstd::make(xc.data(), n, p, false, z);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < p; ++j) zr[i * p + j] = z[j * n + i];
  }
  dstd::Map m(p);
  m.cols(sd, 0);
  std::vector<double> bz;
  if (b0 != nullptr) {
    bz = *b0;
    m.fwd(bz.data());
  }
  srfit0(zr, n, p, y, w, off, fam, tol, maxit, b0 != nullptr ? &bz : nullptr, f);
  f.Aiz = f.Ai;
  f.Z = zr;
  f.Tm = m.T;
  if (f.b.size() == p) m.back(f.b.data(), f.hasAi && f.Ai.size() == p * p ? f.Ai.data() : nullptr);
}

// .sgvar(): the design variance of the totals of the k columns of U (n
// rows, row-major): k by k.
inline std::vector<double> sgvar(const std::vector<double> &U, std::size_t n, std::size_t k, const Srp &u) {
  const std::size_t P = u.h.size(), H = u.nh.size();
  std::vector<double> Up(P * k, 0.0), Uh(H * k, 0.0), V(k * k, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < k; ++j) Up[static_cast<std::size_t>(u.pi[i]) * k + j] += U[i * k + j];
  }
  for (std::size_t a = 0; a < P; ++a) {
    for (std::size_t j = 0; j < k; ++j) Uh[static_cast<std::size_t>(u.h[a]) * k + j] += Up[a * k + j];
  }
  // a stratum of one unit: centred at the mean of all the units' totals
  std::vector<double> gm(k, 0.0);
  for (std::size_t a = 0; a < P; ++a) {
    for (std::size_t j = 0; j < k; ++j) gm[j] += Up[a * k + j] / static_cast<double>(P);
  }
  for (std::size_t a = 0; a < P; ++a) {
    const std::size_t h = static_cast<std::size_t>(u.h[a]);
    const bool lone = u.adj && u.nh[h] == 1;
    for (std::size_t j = 0; j < k; ++j) Up[a * k + j] -= lone ? gm[j] : Uh[h * k + j] / u.nh[h];
    for (std::size_t i = 0; i < k; ++i) {
      kutil::intr(static_cast<double>(k));
      for (std::size_t j = i; j < k; ++j) V[i * k + j] += u.fac[h] * Up[a * k + i] * Up[a * k + j];
    }
  }
  for (std::size_t i = 0; i < k; ++i) {
    for (std::size_t j = 0; j < i; ++j) V[i * k + j] = V[j * k + i];
  }
  return V;
}

// A B A for symmetric p by p matrices.
inline std::vector<double> srsand(const std::vector<double> &A, const std::vector<double> &B, std::size_t p) {
  std::vector<double> T(p * p, 0.0), V(p * p, 0.0);
  for (std::size_t i = 0; i < p; ++i) {
    kutil::intr(static_cast<double>(p));
    for (std::size_t j = 0; j < p; ++j) {
      kutil::intr(static_cast<double>(p));
      for (std::size_t k = 0; k < p; ++k) T[i * p + j] += A[i * p + k] * B[k * p + j];
    }
  }
  for (std::size_t i = 0; i < p; ++i) {
    kutil::intr(static_cast<double>(p));
    for (std::size_t j = 0; j < p; ++j) {
      kutil::intr(static_cast<double>(p));
      for (std::size_t k = 0; k < p; ++k) V[i * p + j] += T[i * p + k] * A[k * p + j];
    }
  }
  return V;
}

// R's NA_real_ (a NaN whose low word is 1954), which the command-line
// program writes as null.
inline double na() {
  const std::uint64_t u = 0x7ff00000000007a2ULL;
  double d;
  std::memcpy(&d, &u, sizeof d);
  return d;
}

// The replicate design of .srdes(): W, the replicate weights (rows by
// replicates, column-major), the type (boot, brr, fay, jk1, jkn, other),
// the centre ctr (0 the estimate, 1 the mean of the replicates) and the
// factors.
struct Srd {
  std::vector<double> W;
  std::size_t n = 0, R = 0;
  int type = 0, ctr = 0;
  double mean = 1, fay = 0, scale = 1, dfd = 0;
  bool hasdfd = false;
  std::vector<double> rs;
};

// .srq(): the weighted quantile q of the rows idx: the smallest value
// whose share of the weight reaches q (rows of no weight apart); NA
// without weight.
inline double srq(const std::vector<std::size_t> &idx, const double *y, const double *w, double q) {
  std::vector<std::pair<double, double>> v;
  for (std::size_t i : idx) {
    if (w[i] > 0) v.emplace_back(y[i], w[i]);
  }
  if (v.empty()) return na();
  std::stable_sort(v.begin(), v.end(),
                   [](const std::pair<double, double> &a, const std::pair<double, double> &b) { return a.first < b.first; });
  std::vector<double> cw(v.size());
  long double s = 0;
  for (std::size_t i = 0; i < v.size(); ++i) {
    s += v[i].second;
    cw[i] = static_cast<double>(s);
  }
  const double tot = cw.back();
  // a relative margin: an exact tie must not turn on the last bit
  for (std::size_t i = 0; i < v.size(); ++i) {
    if (cw[i] >= q * tot - 1e-12 * tot) return v[i].first;
  }
  return v.back().first;
}

// .srth(): the statistic sk (0 mean, 1 total, 2 prop, 3 ratio, 4
// quantile) of the rows idx with the weights w; NA where it is undefined.
inline double srth(int sk, const std::vector<std::size_t> &idx, const double *y, const double *x, const double *w,
                   double q) {
  if (sk == 4) return srq(idx, y, w, q);
  double sw = 0, swy = 0, swx = 0;
  for (std::size_t i : idx) {
    sw += w[i];
    swy += w[i] * y[i];
    if (sk == 3) swx += w[i] * x[i];
  }
  const double t = sk == 1 ? swy : sk == 3 ? swy / swx : swy / sw;
  return std::isfinite(t) ? t : na();
}

// .srfac(): the factor c of the replicate variance at r replicates.
inline double srfac(const Srd &o, double dr) {
  switch (o.type) {
    case 0: return o.mean / dr;
    case 1: return 1 / dr;
    case 2: return 1 / (dr * (1 - o.fay) * (1 - o.fay));
    case 3: return (dr - 1) / dr;
    case 4: return 1.0;
    default: return o.scale;
  }
}

// .srvar(): the replicate variance of the k estimates th0 from th
// (o.R replicates by estimates, row-major; rows with a missing value are
// left out): v (k by k, NA below two replicates) and r, the replicates
// used.
inline void srvar(const std::vector<double> &th, std::size_t k, const std::vector<double> &th0, const Srd &o,
                  std::vector<double> &v, int &r) {
  const std::size_t R = o.R;
  std::vector<char> ok(R, 1);
  r = 0;
  for (std::size_t i = 0; i < R; ++i) {
    for (std::size_t j = 0; j < k; ++j) {
      if (std::isnan(th[i * k + j])) ok[i] = 0;
    }
    r += ok[i] ? 1 : 0;
  }
  v.assign(k * k, na());
  if (r < 2) return;
  const double dr = r, c0 = srfac(o, dr);
  std::vector<double> ce = th0;
  if (o.ctr == 1) {
    for (std::size_t j = 0; j < k; ++j) {
      double s = 0;
      for (std::size_t i = 0; i < R; ++i) s += ok[i] ? th[i * k + j] : 0.0;
      ce[j] = s / dr;
    }
  }
  for (std::size_t a = 0; a < k; ++a) {
    kutil::intr(static_cast<double>(k));
    for (std::size_t b = a; b < k; ++b) {
      double s = 0;
      for (std::size_t i = 0; i < R; ++i) {
        if (ok[i]) s += o.rs[i] * (th[i * k + a] - ce[a]) * (th[i * k + b] - ce[b]);
      }
      v[a * k + b] = v[b * k + a] = c0 * s;
    }
  }
}

// .ssfit() of svystd(): the cells of the levels (na, the shares sh) by
// the groups (ng), column-major, with the weights w: a and g the level
// and group of each row from 0 (a < 0: a row left out); num, den, rate,
// S, R, cnt; ren, the groups with an empty cell (R NA there when stop);
// hole, the first empty cell, and nocell, the first group with no cell
// (-1 for none). The column sums in long double as colSums().
struct Ssf {
  std::vector<double> num, den, rate, S, R, cnt;
  std::vector<char> ren;
  int hole = -1, nocell = -1;
};

inline void ssfit(const std::vector<int> &a, const std::vector<int> &g, const std::vector<double> &y,
                  const std::vector<double> &x, const double *w, const std::vector<double> &sh, std::size_t ng,
                  bool stop, Ssf &f) {
  const std::size_t na = sh.size(), nc = na * ng;
  f = Ssf();
  f.num.assign(nc, 0.0);
  f.den.assign(nc, 0.0);
  f.cnt.assign(nc, 0.0);
  for (std::size_t i = 0; i < a.size(); ++i) {
    if (a[i] < 0) continue;
    const std::size_t k = static_cast<std::size_t>(g[i]) * na + static_cast<std::size_t>(a[i]);
    f.num[k] += w[i] * y[i];
    f.den[k] += w[i] * x[i];
    f.cnt[k] += 1.0;
  }
  f.S.assign(nc, 0.0);
  f.rate.assign(nc, 0.0);
  f.R.assign(ng, 0.0);
  f.ren.assign(ng, 0);
  for (std::size_t j = 0; j < ng; ++j) {
    long double cs = 0;
    for (std::size_t i = 0; i < na; ++i) {
      const std::size_t k = j * na + i;
      const bool hole = f.den[k] == 0 && sh[i] > 0;
      if (hole && f.hole < 0) f.hole = static_cast<int>(k);
      if (hole) f.ren[j] = 1;
      f.S[k] = hole ? 0.0 : sh[i];
      cs += f.S[k];
    }
    if (cs <= 0 && f.nocell < 0) f.nocell = static_cast<int>(j);
    long double r = 0;
    for (std::size_t i = 0; i < na; ++i) {
      const std::size_t k = j * na + i;
      f.S[k] /= static_cast<double>(cs);
      f.rate[k] = f.den[k] == 0 ? 0.0 : f.num[k] / f.den[k];
      r += static_cast<long double>(f.S[k]) * f.rate[k];
    }
    f.R[j] = stop && f.ren[j] ? sgk::na() : static_cast<double>(r);
  }
}

// .sscmp(): the rates, then the differences from and the ratios to r0;
// fin: NA where not finite (a replicate).
inline std::vector<double> sscmp(const std::vector<double> &R, std::size_t r0, bool fin) {
  std::vector<double> v = R;
  for (std::size_t k = 0; k < R.size(); ++k) {
    if (k != r0) v.push_back(R[k] - R[r0]);
  }
  for (std::size_t k = 0; k < R.size(); ++k) {
    if (k != r0) v.push_back(R[k] / R[r0]);
  }
  if (fin) {
    for (double &e : v) {
      if (!std::isfinite(e)) e = na();
    }
  }
  return v;
}

// .sstay(): the influence values U (n rows by the rates, differences and
// ratios, row-major) of svystd() for the design variance.
inline std::vector<double> ssu(const std::vector<int> &a, const std::vector<int> &g, const std::vector<double> &y,
                               const std::vector<double> &x, const double *w, const Ssf &f, std::size_t na,
                               std::size_t ng, std::size_t r0) {
  const std::size_t n = a.size(), nc = ng - 1, ns = ng + 2 * nc;
  std::vector<double> U(n * ns, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    if (a[i] < 0) continue;
    const std::size_t gi = static_cast<std::size_t>(g[i]), k = gi * na + static_cast<std::size_t>(a[i]);
    U[i * ns + gi] = f.den[k] == 0 ? 0.0 : f.S[k] * w[i] * (y[i] - f.rate[k] * x[i]) / f.den[k];
  }
  for (std::size_t i = 0; i < n; ++i) {
    std::size_t j = 0;
    const double zr = U[i * ns + r0];
    for (std::size_t k = 0; k < ng; ++k) {
      if (k == r0) continue;
      const double zk = U[i * ns + k];
      U[i * ns + ng + j] = zk - zr;
      U[i * ns + ng + nc + j] = (zk - zr * (f.R[k] / f.R[r0])) / f.R[r0];
      ++j;
    }
  }
  return U;
}

}  // namespace sgk

#endif
