// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The columns of a design centred and scaled before a fit, and the fit
// mapped back. A model whose linear predictor is X b (plus, where there is
// one, an intercept outside X) has the same fit after x_j -> m_j + s_j z_j:
// only its parameters change, by the linear map
//
//   g_j = s_j b_j,   g_0 = s_0 b_0 + sum_j m_j b_j
//
// (g_0 the parameter of the intercept, s_0 the value of a constant column
// of X or 1 for an intercept outside it). Fitting on z, which has mean 0
// and mean square 1, keeps the tolerances of the optimisers, the steps of
// numerical Hessians, the pivots of the solvers and the rank test free of
// the units and the origin of x: a year, a timestamp or a budget in dollars
// is fitted as accurately as the same column in standard units. Shared by
// the kernels of hlmfit(), gologt(), zicnt(), cmpreg(), mlvlgt() and
// qntreg() and by the rank test of their designs (the R package's
// .mdlrk() and the command line's md::indep()). Nothing here knows about R.
#ifndef CLAB_DSTD_H
#define CLAB_DSTD_H

#include <cmath>
#include <cstddef>
#include <vector>

#include "kutil.h"

namespace dstd {

// The centre m_j and scale s_j of each of the p columns; i0, the first
// constant column (the intercept), or -1; ext, an intercept outside X.
struct Std {
  std::size_t p = 0;
  long i0 = -1;
  bool ext = false;
  std::vector<double> m, s;
  // flat[j]: column j has no spread about its centre (a constant column
  // besides the intercept, or one of zeros, or one with a value not finite)
  std::vector<char> flat;
};

// The standardised copy z of x (n x p, column-major). A column is centred
// on its mean only when the model has an intercept (a constant column, or
// ext) to absorb the shift; its scale is the root mean square about the
// centre (1 for a column that is 0 there, which the rank test refuses).
inline Std make(const double *x, std::size_t n, std::size_t p, bool ext, std::vector<double> &z) {
  Std d;
  d.p = p;
  d.ext = ext;
  d.m.assign(p, 0.0);
  d.s.assign(p, 1.0);
  d.flat.assign(p, 0);
  z.assign(x, x + n * p);
  if (n == 0) return d;
  for (std::size_t j = 0; j < p && !ext && d.i0 < 0; ++j) {
    const double *c = x + n * j;
    bool k = c[0] != 0.0 && std::isfinite(c[0]);
    for (std::size_t i = 1; i < n && k; ++i) k = c[i] == c[0];
    if (k) d.i0 = static_cast<long>(j);
  }
  const bool ctr = ext || d.i0 >= 0;
  const double dn = static_cast<double>(n);
  for (std::size_t j = 0; j < p; ++j) {
    const double *c = x + n * j;
    if (static_cast<long>(j) == d.i0) {
      d.s[j] = c[0];
    } else {
      double mu = 0.0;
      if (ctr) {
        // two passes: the mean, then the mean of what is left
        double a = 0.0, b = 0.0;
        for (std::size_t i = 0; i < n; ++i) a += c[i];
        a /= dn;
        for (std::size_t i = 0; i < n; ++i) b += c[i] - a;
        mu = a + b / dn;
      }
      double ss = 0.0;
      for (std::size_t i = 0; i < n; ++i) ss += (c[i] - mu) * (c[i] - mu);
      const double sc = std::sqrt(ss / dn);
      if (sc > 0.0 && std::isfinite(sc) && std::isfinite(mu)) {
        d.m[j] = mu;
        d.s[j] = sc;
      } else {
        d.flat[j] = 1;
      }
    }
    for (std::size_t i = 0; i < n; ++i) z[i + n * j] = (c[i] - d.m[j]) / d.s[j];
  }
  return d;
}

// The map between the parameters fitted on z (g) and those of x (b), for
// q parameters: b = T g and g = S b (row-major q x q, identity outside the
// blocks added).
struct Map {
  std::size_t q = 0;
  std::vector<double> T, S;
  explicit Map(std::size_t nq) : q(nq), T(nq * nq, 0.0), S(nq * nq, 0.0) {
    for (std::size_t k = 0; k < nq; ++k) T[k * nq + k] = S[k * nq + k] = 1.0;
  }
  // One linear predictor: a, the parameter of its intercept (that of the
  // constant column i0, or the one outside X; -1 when it has none), and
  // pc[j], the parameter of column j (-1: the column is not in it). A
  // parameter shared by several predictors (a slope held parallel) gets
  // the same entries from each.
  void blk(const Std &d, long a, const long *pc) {
    const double sa = d.i0 >= 0 ? d.s[static_cast<std::size_t>(d.i0)] : 1.0;
    if (a >= 0) {
      const std::size_t ia = static_cast<std::size_t>(a);
      T[ia * q + ia] = 1.0 / sa;
      S[ia * q + ia] = sa;
    }
    for (std::size_t j = 0; j < d.p; ++j) {
      if (pc[j] < 0 || static_cast<long>(j) == d.i0) continue;
      const std::size_t k = static_cast<std::size_t>(pc[j]);
      T[k * q + k] = 1.0 / d.s[j];
      S[k * q + k] = d.s[j];
      if (a >= 0 && d.m[j] != 0.0) {
        const std::size_t ia = static_cast<std::size_t>(a);
        T[ia * q + k] = -d.m[j] / (d.s[j] * sa);
        S[ia * q + k] = d.m[j];
      }
    }
  }
  // The usual case: parameters off .. off + p - 1 are the columns of X, in
  // order, and the intercept is the constant column (or ext at index ia).
  void cols(const Std &d, std::size_t off, long ia = -1) {
    std::vector<long> pc(d.p);
    for (std::size_t j = 0; j < d.p; ++j) pc[j] = static_cast<long>(off + j);
    blk(d, d.i0 >= 0 ? static_cast<long>(off) + d.i0 : ia, pc.data());
  }
  // A t, in place (q values).
  static void mv(const std::vector<double> &A, std::size_t q, double *t) {
    std::vector<double> r(q, 0.0);
    for (std::size_t i = 0; i < q; ++i) {
      kutil::intr(static_cast<double>(q));
      for (std::size_t k = 0; k < q; ++k) r[i] += A[i * q + k] * t[k];
    }
    for (std::size_t i = 0; i < q; ++i) t[i] = r[i];
  }
  // A v B' for the q x q matrix v (column-major or row-major alike when v
  // is symmetric), in place; tr: B' A' instead (S' H S for a Hessian).
  static void sand(const std::vector<double> &A, std::size_t q, double *v, bool tr) {
    std::vector<double> u(q * q, 0.0), r(q * q, 0.0);
    // u = A v (or A' v)
    for (std::size_t i = 0; i < q; ++i) {
      kutil::intr(static_cast<double>(q));
      for (std::size_t k = 0; k < q; ++k) {
        const double a = tr ? A[k * q + i] : A[i * q + k];
        if (a == 0.0) continue;
        for (std::size_t j = 0; j < q; ++j) u[i * q + j] += a * v[k * q + j];
      }
    }
    // r = u A' (or u A)
    for (std::size_t i = 0; i < q; ++i) {
      kutil::intr(static_cast<double>(q));
      for (std::size_t j = 0; j < q; ++j) {
        double s = 0.0;
        for (std::size_t k = 0; k < q; ++k) s += u[i * q + k] * (tr ? A[k * q + j] : A[j * q + k]);
        r[i * q + j] = s;
      }
    }
    for (std::size_t k = 0; k < q * q; ++k) v[k] = r[k];
  }
  // The estimate g (and its covariance, when not null) on the scale of x.
  void back(double *t, double *v) const {
    mv(T, q, t);
    if (v != nullptr) sand(T, q, v, false);
  }
  // A covariance on the scale of z (q x q, symmetric), on that of x: T v T'.
  void cov(double *v) const { sand(T, q, v, false); }
  // A start b on the scale of x, on that of z.
  void fwd(double *t) const { mv(S, q, t); }
  // The Hessian on the scale of z, on that of x: S' H S.
  void hback(double *h) const { sand(S, q, h, true); }
};

// The columns of x (n x p, column-major) that are constant or a
// combination of the columns before them, in order: what remains of a
// column after projecting out those kept before it is below 1e-7 of its
// own length (the tolerance of R's qr()). The columns are first centred
// and scaled as make() does (ext: the model has an intercept outside X,
// tested as a column of ones before the others), so that a shifted or
// rescaled column is judged as the same column in standard units.
inline std::vector<std::size_t> alias(const double *x, std::size_t n, std::size_t p, bool ext) {
  std::vector<double> z;
  const Std d = make(x, n, p, ext, z);
  std::vector<std::size_t> bad;
  std::vector<std::vector<double>> qv;
  if (ext && n > 0) qv.emplace_back(n, 1.0 / std::sqrt(static_cast<double>(n)));
  for (std::size_t j = 0; j < p; ++j) {
    std::vector<double> v(z.begin() + static_cast<std::ptrdiff_t>(j * n),
                          z.begin() + static_cast<std::ptrdiff_t>((j + 1) * n));
    double n0 = 0.0;
    for (double e : v) n0 += e * e;
    n0 = std::sqrt(n0);
    if (d.flat[j]) n0 = 0.0;
    for (int pass = 0; pass < 2; ++pass) {
      for (const std::vector<double> &u : qv) {
        double dd = 0.0;
        for (std::size_t i = 0; i < n; ++i) dd += u[i] * v[i];
        for (std::size_t i = 0; i < n; ++i) v[i] -= dd * u[i];
      }
    }
    double n1 = 0.0;
    for (double e : v) n1 += e * e;
    n1 = std::sqrt(n1);
    if (n0 == 0.0 || !(n1 > 1e-7 * n0) || !std::isfinite(n1)) {
      bad.push_back(j);
      continue;
    }
    for (double &e : v) e /= n1;
    qv.push_back(v);
  }
  return bad;
}

}  // namespace dstd

#endif
