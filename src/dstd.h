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
// is fitted as accurately as the same column in standard units.
//
// Centring and scaling each column alone does not help a column that is
// nearly a combination of the others once they are centred: a covariate
// with a large origin times a dummy, (a + 1e6) d, stays 1e6 d plus a small
// part, so [a + 1e6, d, (a + 1e6) d] keeps a condition number near 1e12 and
// the optimisers give up where glm() fits it. When the part of some column
// not explained by those before it is below 1e-3 of its length (and above
// 1e-11, the tolerance of glm()'s QR, below which the column is left as it
// is for the kernel's own refusal), the
// standardised columns y are also orthogonalised in order, y = z U with U
// upper triangular (Gram-Schmidt, twice), and the map of the parameters
// becomes g = U diag(s) b on the slopes: the same column space, so the same
// fit, on a design whose columns are orthogonal. A design that does not need
// it keeps U = I and the map above exactly. Shared by
// the kernels of hlmfit(), gologt(), zicnt(), cmpreg(), mlvlgt() and
// qntreg() and by the rank test of their designs (the R package's
// .mdlrk() and the command line's md::indep()). Nothing here knows about R.
#ifndef CLAB_DSTD_H
#define CLAB_DSTD_H

#include <algorithm>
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
  // orth: the columns were also orthogonalised, y = z U (U: p x p, upper
  // triangular, column-major; the identity on the intercept, on flat and
  // on aliased columns); Ui its inverse. Empty when orth is false.
  bool orth = false;
  std::vector<double> U, Ui;
};

// The orthogonalisation of make() (see above) on the standardised columns z
// (n x p, in place) when some column is nearly a combination of those before
// it; d.orth tells whether it was done.
inline void ortho(Std &d, std::size_t n, std::vector<double> &z) {
  const std::size_t p = d.p;
  std::vector<double> Q(z), U(p * p, 0.0);
  std::vector<char> kept(p, 0);
  bool need = false;
  const double rn = std::sqrt(static_cast<double>(n));
  for (std::size_t j = 0; j < p; ++j) {
    U[j + p * j] = 1.0;
    if (static_cast<long>(j) == d.i0 || d.flat[j]) continue;
    double *v = Q.data() + n * j;
    double n0 = 0.0;
    for (std::size_t i = 0; i < n; ++i) n0 += v[i] * v[i];
    n0 = std::sqrt(n0);
    std::vector<double> u(p, 0.0);
    for (int pass = 0; pass < 2; ++pass) {
      for (std::size_t k = 0; k < j; ++k) {
        if (!kept[k]) continue;
        const double *q = Q.data() + n * k;
        double dd = 0.0;
        for (std::size_t i = 0; i < n; ++i) dd += q[i] * v[i];
        dd /= static_cast<double>(n);  // the q of a kept column has mean square 1
        for (std::size_t i = 0; i < n; ++i) v[i] -= dd * q[i];
        u[k] += dd;
      }
    }
    double n1 = 0.0;
    for (std::size_t i = 0; i < n; ++i) n1 += v[i] * v[i];
    n1 = std::sqrt(n1);
    if (!(n1 > 1e-11 * n0) || !std::isfinite(n1)) {
      // aliased at glm()'s tolerance: left as it is, for the kernel's own
      // refusal (the rank tests, alias() below, keep lm()'s 1e-7)
      std::copy(z.begin() + static_cast<std::ptrdiff_t>(n * j), z.begin() + static_cast<std::ptrdiff_t>(n * (j + 1)),
                Q.begin() + static_cast<std::ptrdiff_t>(n * j));
      continue;
    }
    if (n1 < 1e-3 * n0) need = true;
    for (std::size_t i = 0; i < n; ++i) v[i] *= rn / n1;
    for (std::size_t k = 0; k < j; ++k) U[k + p * j] = u[k];
    U[j + p * j] = n1 / rn;
    kept[j] = 1;
  }
  if (!need) return;
  // Ui: the inverse of the upper triangle U, column by column
  std::vector<double> Ui(p * p, 0.0);
  for (std::size_t j = 0; j < p; ++j) {
    Ui[j + p * j] = 1.0 / U[j + p * j];
    for (std::size_t r = j; r-- > 0;) {
      double t = 0.0;
      for (std::size_t k = r + 1; k <= j; ++k) t += U[r + p * k] * Ui[k + p * j];
      Ui[r + p * j] = -t / U[r + p * r];
    }
  }
  z.swap(Q);
  d.orth = true;
  d.U.swap(U);
  d.Ui.swap(Ui);
}

// The standardised copy z of x (n x p, column-major). A column is centred
// on its mean only when the model has an intercept (a constant column, or
// ext) to absorb the shift; its scale is the root mean square about the
// centre (1 for a column that is 0 there, which the rank test refuses).
// orth false: the columns centred and scaled only (the rank test, alias()).
inline Std make(const double *x, std::size_t n, std::size_t p, bool ext, std::vector<double> &z,
                bool orth = true) {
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
  if (orth && p > 1) ortho(d, n, z);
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
    if (d.orth) return blko(d, a, pc);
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
  // blk() for orthogonalised columns: on the slopes b = diag(1/s) Ui g and
  // g = U diag(s) b; the intercept g_0 = s_0 b_0 + sum_j m_j b_j as above.
  // Every column but the intercept must have its parameter (pc[j] >= 0),
  // since U mixes the columns.
  void blko(const Std &d, long a, const long *pc) {
    const std::size_t p = d.p;
    const double sa = d.i0 >= 0 ? d.s[static_cast<std::size_t>(d.i0)] : 1.0;
    const std::size_t ia = a >= 0 ? static_cast<std::size_t>(a) : 0;
    if (a >= 0) {
      T[ia * q + ia] = 1.0 / sa;
      S[ia * q + ia] = sa;
    }
    auto skip = [&](std::size_t j) { return pc[j] < 0 || static_cast<long>(j) == d.i0; };
    for (std::size_t k = 0; k < p; ++k) {
      if (skip(k)) continue;
      const std::size_t ck = static_cast<std::size_t>(pc[k]);
      double t0 = 0.0;
      for (std::size_t j = 0; j < p; ++j) {
        if (skip(j)) continue;
        const std::size_t cj = static_cast<std::size_t>(pc[j]);
        // b_j = sum_k Ui[j, k] g_k / s_j;  g_k = sum_j U[k, j] s_j b_j
        const double t = d.Ui[j + p * k] / d.s[j];
        T[cj * q + ck] = t;
        S[ck * q + cj] = d.U[k + p * j] * d.s[j];
        t0 += d.m[j] * t;
      }
      if (a >= 0) {
        T[ia * q + ck] = -t0 / sa;
        S[ia * q + ck] = d.m[k];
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
  const Std d = make(x, n, p, ext, z, false);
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
