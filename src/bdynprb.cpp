// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The fit of dynprb() (R/dynprb.R): the pooled probit by Newton-Raphson,
// then the random-effects dynamic probit by adaptive Gauss-Hermite
// quadrature, and the average partial effect of the lagged outcome. The R
// wrapper builds the rows and columns and assembles the result. Sums run
// in R's order with its accumulators (rowsum() double, sum(), rowSums()
// and colSums() long double); the matrix products and the inverse are
// plain loops and a Cholesky factor in place of R's BLAS and LAPACK, so
// they may differ from R's in the last bits.
#include <R.h>
#include <Rinternals.h>

#include <cmath>
#include <cstddef>
#include <vector>

#include "gla.h"

extern "C" double Rf_pnorm5(double, double, double, int, int);
extern "C" double Rf_dnorm4(double, double, double, int);

namespace bdynprb {

using std::size_t;
using dv = std::vector<double>;
using ld = long double;

struct Dat {
  const double *Z;  // n x nz, column-major
  dv q;             // 2 y - 1
  std::vector<int> p;  // person of each row, from 0
  int nr, nz, n;
};

// log Phi(z), phi(z) / Phi(z) and its curvature, z cut at -35.
void mills(double z0, double &lp, double &lam, double &cc) {
  const double z = std::isnan(z0) ? z0 : (z0 < -35 ? -35 : z0);
  lp = Rf_pnorm5(z, 0.0, 1.0, 1, 1);
  lam = std::exp(Rf_dnorm4(z, 0.0, 1.0, 1) - lp);
  cc = lam * (lam + z);
}

// .evinv(): the inverse of the symmetric a (k x k) by its Cholesky factor,
// or false when a is not finite or not positive definite.
bool evinv(dv a, int k, dv &out) {
  for (double v : a) {
    if (!std::isfinite(v)) return false;
  }
  if (!gla::chol(a.data(), k)) return false;
  out.assign(static_cast<size_t>(k) * static_cast<size_t>(k), 0.0);
  for (int i = 0; i < k; ++i) out[gla::at(i, i, k)] = 1.0;
  gla::fsolve(a.data(), k, out.data(), k);
  // l' z = b: the transpose solve
  for (int j = 0; j < k; ++j)
    for (int i = k - 1; i >= 0; --i) {
      double s = out[gla::at(i, j, k)];
      for (int r = i + 1; r < k; ++r) s -= a[gla::at(r, i, k)] * out[gla::at(r, j, k)];
      out[gla::at(i, j, k)] = s / a[gla::at(i, i, k)];
    }
  for (int j = 0; j < k; ++j)
    for (int i = 0; i < j; ++i) out[gla::at(j, i, k)] = out[gla::at(i, j, k)];
  return true;
}

dv mv(const dv &v, const dv &x, int k) {
  dv o(static_cast<size_t>(k), 0.0);
  for (int j = 0; j < k; ++j)
    for (int i = 0; i < k; ++i) o[static_cast<size_t>(i)] += v[gla::at(i, j, k)] * x[static_cast<size_t>(j)];
  return o;
}

double maxabs(const dv &x) {
  double m = 0;
  for (double v : x) m = std::fabs(v) > m ? std::fabs(v) : m;
  return m;
}

// The linear predictor Z b of the first nz values of b.
dv lin(const Dat &d, const double *b) {
  dv m(static_cast<size_t>(d.nr), 0.0);
  for (int j = 0; j < d.nz; ++j)
    for (int r = 0; r < d.nr; ++r) m[static_cast<size_t>(r)] += d.Z[gla::at(r, j, d.nr)] * b[j];
  return m;
}

// .dppool(): coefficients b, variance v, log-likelihood ll; false without
// a finite maximum.
bool pool(const Dat &d, dv &b, dv &v, double &ll) {
  const int k = d.nz, n = d.nr;
  b.assign(static_cast<size_t>(k), 0.0);
  for (int it = 0; it < 100; ++it) {
    const dv eta = lin(d, b.data());
    dv lp(static_cast<size_t>(n)), lam(lp), cc(lp);
    for (size_t r = 0; r < lp.size(); ++r) {
      mills(d.q[r] * eta[r], lp[r], lam[r], cc[r]);
      lam[r] = d.q[r] * lam[r];
    }
    dv a(static_cast<size_t>(k * k), 0.0), g(static_cast<size_t>(k), 0.0);
    for (int j = 0; j < k; ++j) {
      for (int i = 0; i < k; ++i) {
        double s = 0;
        for (int r = 0; r < n; ++r)
          s += (d.Z[gla::at(r, i, n)] * cc[static_cast<size_t>(r)]) * d.Z[gla::at(r, j, n)];
        a[gla::at(i, j, k)] = s;
      }
      double s = 0;
      for (int r = 0; r < n; ++r) s += d.Z[gla::at(r, j, n)] * lam[static_cast<size_t>(r)];
      g[static_cast<size_t>(j)] = s;
    }
    if (!evinv(a, k, v)) return false;
    const dv st = mv(v, g, k);
    ld s = 0;
    for (double x : lp) s += x;
    ll = static_cast<double>(s);
    if (maxabs(st) < 1e-10) return true;
    for (size_t j = 0; j < b.size(); ++j) b[j] += st[j];
    if (maxabs(b) > 30) return false;
  }
  return false;
}

struct Fit {
  double ll;
  dv G, H;  // n x (nz + 1), (nz + 1) x (nz + 1)
};

// .dpgh(): the Gauss-Hermite rule of m points (Golub-Welsch).
void gh(int m, dv &x, dv &w) {
  const size_t mm = static_cast<size_t>(m);
  dv J(mm * mm, 0.0), val(mm), vec(mm * mm);
  for (int k = 1; k < m; ++k) {
    const double e = std::sqrt(k / 2.0);
    J[gla::at(k - 1, k, m)] = e;
    J[gla::at(k, k - 1, m)] = e;
  }
  gla::jacobi(J.data(), m, val.data(), vec.data());
  x.resize(mm);
  w.resize(mm);
  for (int i = 0; i < m; ++i) {
    const int o = m - 1 - i;  // val is decreasing
    x[static_cast<size_t>(i)] = val[static_cast<size_t>(o)];
    const double v = vec[gla::at(0, o, m)];
    w[static_cast<size_t>(i)] = std::sqrt(3.14159265358979323846) * (v * v);
  }
}

// .dpll(): the log-likelihood, scores and Hessian at par.
Fit dpll(const Dat &d, const dv &par, const dv &gx, const dv &gw) {
  const int nr = d.nr, nz = d.nz, n = d.n, K = static_cast<int>(gx.size());
  const double sg = par[static_cast<size_t>(nz)];
  const dv m = lin(d, par.data());
  const size_t N = static_cast<size_t>(n), NR = static_cast<size_t>(nr);
  // .dpmode()
  dv u(N, 0.0), h(N, 1.0);
  for (int it = 0; it < 50; ++it) {
    dv sl(N, 0.0), sc(N, 0.0);
    for (size_t r = 0; r < NR; ++r) {
      double lp, lam, cc;
      mills(d.q[r] * (m[r] + sg * u[static_cast<size_t>(d.p[r])]), lp, lam, cc);
      sl[static_cast<size_t>(d.p[r])] += d.q[r] * lam;
      sc[static_cast<size_t>(d.p[r])] += cc;
    }
    double mx = 0;
    for (size_t i = 0; i < N; ++i) {
      const double g = sg * sl[i] - u[i];
      h[i] = sg * sg * sc[i] + 1;
      const double st = g / h[i];
      u[i] += st;
      mx = std::fabs(st) > mx ? std::fabs(st) : mx;
    }
    if (mx < 1e-10) break;
  }
  dv s(N);
  for (size_t i = 0; i < N; ++i) s[i] = 1 / std::sqrt(h[i]);
  const size_t KK = static_cast<size_t>(K);
  const double r2 = std::sqrt(2.0);
  dv U(N * KK);
  for (size_t k = 0; k < KK; ++k)
    for (size_t i = 0; i < N; ++i) U[k * N + i] = u[i] + r2 * (s[i] * gx[k]);
  dv lam(NR * KK), cc(NR * KK), rl(N * KK, 0.0);
  for (size_t k = 0; k < KK; ++k)
    for (size_t r = 0; r < NR; ++r) {
      const size_t pr = static_cast<size_t>(d.p[r]);
      double lp, la, c;
      mills(d.q[r] * (m[r] + sg * U[k * N + pr]), lp, la, c);
      lam[k * NR + r] = d.q[r] * la;
      cc[k * NR + r] = c;
      rl[k * N + pr] += lp;
    }
  dv pk(N * KK);
  ld lls = 0;
  {
    const double l2p = std::log(2 * 3.14159265358979323846) / 2;
    dv A(N), B(KK);
    for (size_t i = 0; i < N; ++i) A[i] = std::log(r2 * s[i]) - l2p;
    for (size_t k = 0; k < KK; ++k) B[k] = std::log(gw[k]) + gx[k] * gx[k];
    dv lw(N * KK);
    for (size_t k = 0; k < KK; ++k)
      for (size_t i = 0; i < N; ++i) {
        const double uu = U[k * N + i];
        lw[k * N + i] = (rl[k * N + i] - uu * uu / 2) + (A[i] + B[k]);
      }
    for (size_t i = 0; i < N; ++i) {
      double mx = lw[i];
      for (size_t k = 1; k < KK; ++k) mx = lw[k * N + i] > mx ? lw[k * N + i] : mx;
      ld e = 0;
      for (size_t k = 0; k < KK; ++k) e += std::exp(lw[k * N + i] - mx);
      const double li = mx + std::log(static_cast<double>(e));
      lls += li;
      for (size_t k = 0; k < KK; ++k) pk[k * N + i] = std::exp(lw[k * N + i] - li);
    }
  }
  const size_t P = static_cast<size_t>(nz) + 1;
  // S[i, k, j]: the score of person i at node k
  dv S(N * KK * P, 0.0);
  for (size_t j = 0; j < P; ++j)
    for (size_t k = 0; k < KK; ++k) {
      double *o = &S[(j * KK + k) * N];
      for (size_t r = 0; r < NR; ++r) {
        const double l = lam[k * NR + r];
        o[static_cast<size_t>(d.p[r])] += j + 1 < P ? l * d.Z[j * NR + r] : l;
      }
      if (j + 1 == P)
        for (size_t i = 0; i < N; ++i) o[i] = o[i] * U[k * N + i];
    }
  Fit f;
  f.ll = static_cast<double>(lls);
  f.G.assign(N * P, 0.0);
  for (size_t j = 0; j < P; ++j)
    for (size_t i = 0; i < N; ++i) {
      ld a = 0;
      for (size_t k = 0; k < KK; ++k) a += static_cast<long double>(pk[k * N + i]) * S[(j * KK + k) * N + i];
      f.G[j * N + i] = static_cast<double>(a);
    }
  f.H.assign(P * P, 0.0);
  dv w1(NR), w2(NR);
  ld w3 = 0;
  for (size_t k = 0; k < KK; ++k)
    for (size_t r = 0; r < NR; ++r) {
      const size_t pr = static_cast<size_t>(d.p[r]);
      const double ur = U[k * N + pr];
      w3 += (static_cast<long double>(pk[k * N + pr]) * cc[k * NR + r]) * (static_cast<long double>(ur) * ur);
    }
  for (size_t r = 0; r < NR; ++r) {
    ld a = 0, b = 0;
    const size_t pr = static_cast<size_t>(d.p[r]);
    for (size_t k = 0; k < KK; ++k) {
      const double t = pk[k * N + pr] * cc[k * NR + r];
      a += t;
      b += static_cast<long double>(t) * U[k * N + pr];
    }
    w1[r] = static_cast<double>(a);
    w2[r] = static_cast<double>(b);
  }
  const size_t z = static_cast<size_t>(nz);
  for (size_t j = 0; j < z; ++j) {
    for (size_t i = 0; i < z; ++i) {
      double a = 0;
      for (size_t r = 0; r < NR; ++r) a += (d.Z[i * NR + r] * w1[r]) * d.Z[j * NR + r];
      f.H[j * P + i] = -a;
    }
    ld a = 0;
    for (size_t r = 0; r < NR; ++r) a += static_cast<long double>(d.Z[j * NR + r]) * w2[r];
    f.H[z * P + j] = -static_cast<double>(a);
    f.H[j * P + z] = -static_cast<double>(a);
  }
  f.H[z * P + z] = -static_cast<double>(w3);
  for (size_t j = 0; j < P; ++j)
    for (size_t k = 0; k <= j; ++k) {
      ld a = 0, b = 0;
      for (size_t q = 0; q < KK; ++q)
        for (size_t i = 0; i < N; ++i)
          a += (static_cast<long double>(pk[q * N + i]) * S[(j * KK + q) * N + i]) * S[(k * KK + q) * N + i];
      for (size_t i = 0; i < N; ++i) b += static_cast<long double>(f.G[j * N + i]) * f.G[k * N + i];
      const double v = static_cast<double>(a) - static_cast<double>(b);
      f.H[k * P + j] += v;
      if (k < j) f.H[j * P + k] += v;
    }
  return f;
}

dv colsums(const dv &G, size_t n, size_t p) {
  dv o(p);
  for (size_t j = 0; j < p; ++j) {
    ld a = 0;
    for (size_t i = 0; i < n; ++i) a += G[j * n + i];
    o[j] = static_cast<double>(a);
  }
  return o;
}

SEXP rmat(const dv &x, int r, int c) {
  SEXP o = PROTECT(Rf_allocMatrix(REALSXP, r, c));
  for (size_t i = 0; i < x.size(); ++i) REAL(o)[i] = x[i];
  UNPROTECT(1);
  return o;
}

SEXP rvec(const dv &x) {
  SEXP o = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(x.size())));
  for (size_t i = 0; i < x.size(); ++i) REAL(o)[i] = x[i];
  UNPROTECT(1);
  return o;
}

SEXP flist(const Fit &f, int n, int p) {
  const char *nm[] = {"ll", "G", "H", ""};
  SEXP o = PROTECT(Rf_mkNamed(VECSXP, nm));
  SET_VECTOR_ELT(o, 0, Rf_ScalarReal(f.ll));
  SET_VECTOR_ELT(o, 1, rmat(f.G, n, p));
  SET_VECTOR_ELT(o, 2, rmat(f.H, p, p));
  UNPROTECT(1);
  return o;
}

double mean(const dv &x) {
  ld s = 0;
  for (double v : x) s += v;
  const ld n = static_cast<ld>(x.size());
  s /= n;
  if (std::isfinite(static_cast<double>(s))) {
    ld t = 0;
    for (double v : x) t += v - s;
    s += t / n;
  }
  return static_cast<double>(s);
}

Dat mkdat(SEXP Z, SEXP y, SEXP p, SEXP np) {
  Dat d;
  d.Z = REAL(Z);
  d.nr = Rf_nrows(Z);
  d.nz = Rf_ncols(Z);
  d.n = Rf_isNull(np) ? 0 : Rf_asInteger(np);
  const size_t NR = static_cast<size_t>(d.nr);
  d.q.resize(NR);
  d.p.resize(NR);
  for (size_t r = 0; r < NR; ++r) {
    d.q[r] = 2 * REAL(y)[r] - 1;
    d.p[r] = Rf_isNull(p) ? 0 : INTEGER(p)[r] - 1;
  }
  return d;
}

dv rd(SEXP x) { return dv(REAL(x), REAL(x) + XLENGTH(x)); }

}  // namespace bdynprb

extern "C" {

// .dppool(): list(b, v, ll) of the pooled probit of y on Z, or NULL.
SEXP C_clab_r_dppool(SEXP Z, SEXP y) {
  using namespace bdynprb;
  const Dat d = mkdat(Z, y, R_NilValue, R_NilValue);
  dv b0, v0;
  double ll0 = 0;
  if (!pool(d, b0, v0, ll0)) return R_NilValue;
  const char *pn[] = {"b", "v", "ll", ""};
  SEXP pl = PROTECT(Rf_mkNamed(VECSXP, pn));
  SET_VECTOR_ELT(pl, 0, rvec(b0));
  SET_VECTOR_ELT(pl, 1, rmat(v0, d.nz, d.nz));
  SET_VECTOR_ELT(pl, 2, Rf_ScalarReal(ll0));
  UNPROTECT(1);
  return pl;
}

// .dpgh(): list(x, w), the Gauss-Hermite rule of n points.
SEXP C_clab_r_dpgh(SEXP n) {
  using namespace bdynprb;
  dv x, w;
  gh(Rf_asInteger(n), x, w);
  const char *nm[] = {"x", "w", ""};
  SEXP o = PROTECT(Rf_mkNamed(VECSXP, nm));
  SET_VECTOR_ELT(o, 0, rvec(x));
  SET_VECTOR_ELT(o, 1, rvec(w));
  UNPROTECT(1);
  return o;
}

// .dpll(): list(ll, G, H) at par with the rule (x, w); Z the columns, y
// the outcomes, p the person of each row (from 1, np persons).
SEXP C_clab_r_dpll(SEXP Z, SEXP y, SEXP p, SEXP np, SEXP par, SEXP x, SEXP w) {
  using namespace bdynprb;
  const Dat d = mkdat(Z, y, p, np);
  return flist(dpll(d, rd(par), rd(x), rd(w)), d.n, d.nz + 1);
}

// .dpfit(): list(ll, G, H, par, iter, conv), Newton-Raphson from the
// pooled coefficients b0 with nq nodes.
SEXP C_clab_r_dpfit(SEXP Z, SEXP y, SEXP p, SEXP np, SEXP b, SEXP nq, SEXP maxit,
                    SEXP tol) {
  using namespace bdynprb;
  const Dat d = mkdat(Z, y, p, np);
  const dv b0 = rd(b);
  const int q = Rf_asInteger(nq), mi = Rf_asInteger(maxit), P = d.nz + 1;
  const size_t PP = static_cast<size_t>(P), N = static_cast<size_t>(d.n);
  const double tl = Rf_asReal(tol);
  dv gx, gw;
  gh(q, gx, gw);
  dv par(PP);
  for (int j = 0; j < d.nz; ++j) par[static_cast<size_t>(j)] = b0[static_cast<size_t>(j)] * std::sqrt(1.25);
  par[PP - 1] = 0.5;
  Fit f = dpll(d, par, gx, gw);
  int iter = 0, conv = 0;
  while (iter < mi && conv == 0) {
    ++iter;
    dv v, mh(f.H.size());
    for (size_t i = 0; i < mh.size(); ++i) mh[i] = -f.H[i];
    if (!evinv(mh, P, v)) {
      dv cg(PP * PP);
      for (size_t j = 0; j < PP; ++j)
        for (size_t i = 0; i < PP; ++i) {
          double s = 0;
          for (size_t r = 0; r < N; ++r) s += f.G[i * N + r] * f.G[j * N + r];
          cg[j * PP + i] = s;
        }
      if (!evinv(cg, P, v)) break;
    }
    dv st = mv(v, colsums(f.G, N, PP), P);
    if (maxabs(st) < tl) conv = 1;
    // near the maximum the step is taken whole (.dpstep())
    const bool small = maxabs(st) < 1e-3;
    bool ok = false;
    for (int h = 0; h <= 20; ++h) {
      dv np2(PP);
      for (size_t j = 0; j < PP; ++j) np2[j] = par[j] + st[j];
      Fit g = dpll(d, np2, gx, gw);
      if (std::isfinite(g.ll) && (small || g.ll > f.ll)) {
        par = np2;
        f = g;
        ok = true;
        break;
      }
      for (double &x : st) x = x / 2;
    }
    if (!ok) break;
  }
  // sigma enters as sigma^2 only: the fit at -sigma is the fit at sigma
  const size_t k = PP - 1;
  const double sg = std::isnan(par[k]) ? par[k] : (par[k] < 0 ? -1.0 : 1.0);
  par[k] = sg * par[k];
  for (size_t i = 0; i < N; ++i) f.G[k * N + i] = sg * f.G[k * N + i];
  for (size_t j = 0; j < k; ++j) {
    f.H[j * PP + k] = sg * f.H[j * PP + k];
    f.H[k * PP + j] = sg * f.H[k * PP + j];
  }
  const char *fn[] = {"ll", "G", "H", "par", "iter", "conv", ""};
  SEXP fl = PROTECT(Rf_mkNamed(VECSXP, fn));
  SEXP f0 = PROTECT(flist(f, d.n, P));
  for (int i = 0; i < 3; ++i) SET_VECTOR_ELT(fl, i, VECTOR_ELT(f0, i));
  SET_VECTOR_ELT(fl, 3, rvec(par));
  SET_VECTOR_ELT(fl, 4, Rf_ScalarInteger(iter));
  SET_VECTOR_ELT(fl, 5, Rf_ScalarInteger(conv));
  UNPROTECT(2);
  return fl;
}

// .dpape(): the average partial effect of column 1 of Z at the
// coefficients b and sigma sg: list(est, grad).
SEXP C_clab_r_dpape(SEXP Z, SEXP b, SEXP sg) {
  using namespace bdynprb;
  const int n = Rf_nrows(Z), k = Rf_ncols(Z);
  const size_t N = static_cast<size_t>(n), K = static_cast<size_t>(k);
  const double *z = REAL(Z), *bb = REAL(b), s = Rf_asReal(sg);
  const double sc = 1 / std::sqrt(1 + s * s);
  dv m0(N, 0.0), m1(N), f0(N), f1(N), e(N), g1(N), gg(N);
  for (size_t j = 0; j < K; ++j)
    for (size_t i = 0; i < N; ++i) m0[i] += z[j * N + i] * bb[j];
  for (size_t i = 0; i < N; ++i) {
    m0[i] = m0[i] - bb[0] * z[i];
    m1[i] = m0[i] + bb[0];
    f1[i] = Rf_dnorm4(m1[i] * sc, 0.0, 1.0, 0);
    f0[i] = Rf_dnorm4(m0[i] * sc, 0.0, 1.0, 0);
    e[i] = Rf_pnorm5(m1[i] * sc, 0.0, 1.0, 1, 0) - Rf_pnorm5(m0[i] * sc, 0.0, 1.0, 1, 0);
    g1[i] = f1[i] * sc;
    gg[i] = f1[i] * m1[i] - f0[i] * m0[i];
  }
  SEXP gr = PROTECT(Rf_allocVector(REALSXP, k + 1));
  for (size_t j = 0; j < K; ++j) {
    ld a = 0;
    for (size_t i = 0; i < N; ++i) a += (static_cast<long double>(f1[i] - f0[i]) * sc) * z[j * N + i];
    REAL(gr)[j] = static_cast<double>(a / static_cast<ld>(n));
  }
  REAL(gr)[0] = mean(g1);
  REAL(gr)[k] = mean(gg) * (-s * std::pow(sc, 3.0));
  const char *nm[] = {"est", "grad", ""};
  SEXP o = PROTECT(Rf_mkNamed(VECSXP, nm));
  SET_VECTOR_ELT(o, 0, Rf_ScalarReal(mean(e)));
  SET_VECTOR_ELT(o, 1, gr);
  UNPROTECT(2);
  return o;
}

}  // extern "C"
