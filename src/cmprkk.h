// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// .crone() of R/cmprk.R: the cumulative incidence of each cause in one
// group and its variance, in R's order of operations: rowsum() adding in
// double in the order of the rows, sum(), rowSums(), cumsum() and
// cumprod() in long double, x^3 as pow(). Included from bapx.cpp.
#ifndef CLAB_CMPRKK_H
#define CLAB_CMPRKK_H

#include <R.h>
#include <Rinternals.h>

#include <algorithm>
#include <cmath>
#include <vector>

#include "rchk.h"
#include "kutil.h"

// t the times, k the causes (from 1, 0 censored), nc causes, w the
// weights: list(time, nr, dk, F, V).
extern "C" SEXP C_clab_r_crone(SEXP t_, SEXP k_, SEXP nc_, SEXP w_) {
  const R_xlen_t n = XLENGTH(t_);
  const double *t = REAL(t_), *w = REAL(w_);
  const int *k = INTEGER(k_);
  const int nc = Rf_asInteger(nc_);
  std::vector<double> tm(t, t + n);
  std::sort(tm.begin(), tm.end());
  tm.erase(std::unique(tm.begin(), tm.end()), tm.end());
  const std::size_t J = tm.size(), C = static_cast<std::size_t>(nc);
  std::vector<std::size_t> j(static_cast<std::size_t>(n));
  for (R_xlen_t i = 0; i < n; ++i) j[i] = static_cast<std::size_t>(std::lower_bound(tm.begin(), tm.end(), t[i]) - tm.begin());
  std::vector<double> all(J, 0.0);
  long double W = 0.0;
  for (R_xlen_t i = 0; i < n; ++i) {
    all[j[i]] += w[i];
    W += w[i];
  }
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 5));
  double *tv = REAL(SET_VECTOR_ELT(r, 0, Rf_allocVector(REALSXP, static_cast<R_xlen_t>(J))));
  double *nr = REAL(SET_VECTOR_ELT(r, 1, Rf_allocVector(REALSXP, static_cast<R_xlen_t>(J))));
  double *dk = REAL(SET_VECTOR_ELT(r, 2, Rf_allocMatrix(REALSXP, static_cast<int>(J), nc)));
  double *F = REAL(SET_VECTOR_ELT(r, 3, Rf_allocMatrix(REALSXP, static_cast<int>(J), nc)));
  double *V = REAL(SET_VECTOR_ELT(r, 4, Rf_allocMatrix(REALSXP, static_cast<int>(J), nc)));
  std::copy(tm.begin(), tm.end(), tv);
  long double cs = 0.0;
  for (std::size_t m = 0; m < J; ++m) {
    nr[m] = static_cast<double>(W) - static_cast<double>(cs);
    cs += all[m];
  }
  std::fill(dk, dk + J * C, 0.0);
  for (R_xlen_t i = 0; i < n; ++i) {
    if (k[i] >= 1 && k[i] <= nc) dk[j[i] + static_cast<std::size_t>(k[i] - 1) * J] += w[i];
  }
  std::vector<double> dj(J), Sm(J), a(J);
  for (std::size_t m = 0; m < J; ++m) {
    long double s = 0.0;
    for (std::size_t c = 0; c < C; ++c) s += dk[m + c * J];
    dj[m] = static_cast<double>(s);
  }
  long double S = 1.0;
  for (std::size_t m = 0; m < J; ++m) {
    Sm[m] = static_cast<double>(S);
    S *= 1 - dj[m] / nr[m];
    a[m] = nr[m] > dj[m] ? dj[m] / (nr[m] * (nr[m] - dj[m])) : 0;
  }
  for (std::size_t c = 0; c < C; ++c) {
    const double *d = dk + c * J;
    double *f = F + c * J, *v = V + c * J;
    long double cf = 0.0, ca = 0.0, cfa = 0.0, cf2a = 0.0, cb = 0.0, cfb = 0.0, cc = 0.0;
    for (std::size_t m = 0; m < J; ++m) {
      cf += Sm[m] * d[m] / nr[m];
      f[m] = static_cast<double>(cf);
    }
    for (std::size_t m = 0; m < J; ++m) {
      const double b = Sm[m] * d[m] / (nr[m] * nr[m]);
      ca += a[m];
      cfa += static_cast<long double>(f[m]) * a[m];
      cf2a += static_cast<long double>(f[m]) * f[m] * a[m];
      cb += b;
      cfb += static_cast<long double>(f[m]) * b;
      cc += Sm[m] * Sm[m] * d[m] * (nr[m] - d[m]) / std::pow(nr[m], 3.0);
      const double e = f[m] * f[m] * static_cast<double>(ca) - 2 * f[m] * static_cast<double>(cfa) +
                       static_cast<double>(cf2a) - 2 * f[m] * static_cast<double>(cb) + 2 * static_cast<double>(cfb) +
                       static_cast<double>(cc);
      v[m] = std::isnan(e) ? e : std::max(e, 0.0);
    }
  }
  static const char *const nm[] = {"time", "nr", "dk", "F", "V"};
  clab::nlist(r, nm);
  UNPROTECT(1);
  return r;
}

namespace cmprkk {

// mayHaveNaNOrInf() of R's matprod.c: TRUE also for finite pairs whose
// sum overflows, as R has it.
inline bool nanf(const std::vector<double> &x) {
  const std::size_t n = x.size();
  if ((n & 1) != 0 && !std::isfinite(x[0])) return true;
  for (std::size_t i = n & 1; i < n; i += 2) {
    if (!std::isfinite(x[i] + x[i + 1])) return true;
  }
  return false;
}

// v += crossprod(a, b) of the M x K a and b: the reference BLAS's order
// (a double sum per cell), or R's own long double sum when either holds
// a value that is not finite.
inline void xprod(const std::vector<double> &a, const std::vector<double> &b, std::size_t M, std::size_t K,
                  std::vector<double> &v) {
  const bool ld = nanf(a) || nanf(b);
  for (std::size_t j = 0; j < K; ++j) {
    kutil::intr(static_cast<double>(K));
    for (std::size_t i = 0; i < K; ++i) {
      double c;
      if (ld) {
        long double s = 0.0;
        for (std::size_t m = 0; m < M; ++m) s += static_cast<long double>(a[m + i * M]) * b[m + j * M];
        c = static_cast<double>(s);
      } else {
        double s = 0.0;
        for (std::size_t m = 0; m < M; ++m) s += static_cast<long double>(a[m + i * M]) * b[m + j * M];
        c = s;
      }
      v[i + j * K] = v[i + j * K] + c;
    }
  }
}

inline double pmx(double x, double y) { return std::isnan(x) ? x : (x > y ? x : y); }

}  // namespace cmprkk

// .crgrid() and .crgray() of cause kc (from 1): Gray's test between the
// K groups (codes g from 1) of the times t, causes k and weights w.
// list(z, the K scores; V, the K x K variance), in R's order of
// operations; the statistic is made in R from them.
extern "C" SEXP C_clab_r_crgray(SEXP t_, SEXP k_, SEXP g_, SEXP w_, SEXP K_, SEXP kc_) {
  using cmprkk::pmx;
  const R_xlen_t n = XLENGTH(t_);
  const double *t = REAL(t_), *w = REAL(w_);
  const int *k = INTEGER(k_), *g = INTEGER(g_);
  const int kc = Rf_asInteger(kc_);
  const std::size_t K = static_cast<std::size_t>(Rf_asInteger(K_));
  std::vector<double> tm(t, t + n);
  std::sort(tm.begin(), tm.end());
  tm.erase(std::unique(tm.begin(), tm.end()), tm.end());
  const std::size_t M = tm.size(), MK = M * K;
  std::vector<double> Y(MK), d1(MK, 0.0), d2(MK, 0.0), Sm(MK), Sp(MK), Fm(MK);
  // .crgrid()
  for (std::size_t c = 0; c < K; ++c) {
    std::vector<double> all(M, 0.0);
    long double W = 0.0;
    for (R_xlen_t i = 0; i < n; ++i) {
      if (static_cast<std::size_t>(g[i]) != c + 1) continue;
      const std::size_t j = static_cast<std::size_t>(std::lower_bound(tm.begin(), tm.end(), t[i]) - tm.begin());
      all[j] += w[i];
      W += w[i];
      if (k[i] == kc) {
        d1[j + c * M] += w[i];
      } else if (k[i] > 0) {
        d2[j + c * M] += w[i];
      }
    }
    long double cs = 0.0, S = 1.0, f = 0.0;
    for (std::size_t m = 0; m < M; ++m) {
      const std::size_t i = m + c * M;
      Y[i] = static_cast<double>(W) - (m ? static_cast<double>(cs) : 0.0);
      cs += all[m];
    }
    for (std::size_t m = 0; m < M; ++m) {
      const std::size_t i = m + c * M;
      Sm[i] = m ? Sp[i - 1] : 1.0;
      const double q = Y[i] > 0 ? (d1[i] + d2[i]) / Y[i] : 0.0;
      S *= 1 - q;
      Sp[i] = static_cast<double>(S);
    }
    for (std::size_t m = 0; m < M; ++m) {
      const std::size_t i = m + c * M;
      Fm[i] = m ? static_cast<double>(f) : 0.0;
      f += static_cast<long double>(Sm[i]) * (Y[i] > 0 ? d1[i] / Y[i] : 0.0);
    }
  }
  // .crgray()
  std::vector<char> ok(MK, 0);
  std::vector<double> h(MK), R(MK), tr(M), tq(M), D1(M), dF(M), F0(M), dG(M);
  for (std::size_t i = 0; i < MK; ++i) {
    ok[i] = Y[i] > 0 && Sm[i] > 0;
    h[i] = ok[i] ? Y[i] / Sm[i] : 0.0;
    R[i] = h[i] * (1 - Fm[i]);
  }
  long double cf = 0.0;
  for (std::size_t m = 0; m < M; ++m) {
    long double a = 0.0, b = 0.0, c = 0.0;
    for (std::size_t j = 0; j < K; ++j) {
      a += h[m + j * M];
      b += R[m + j * M];
      c += d1[m + j * M];
    }
    tr[m] = static_cast<double>(a);
    tq[m] = static_cast<double>(b);
    D1[m] = static_cast<double>(c);
    dF[m] = tr[m] > 0 ? D1[m] / tr[m] : 0.0;
    cf += dF[m];
    F0[m] = static_cast<double>(cf);
    dG[m] = dF[m] / (1 - (m ? F0[m - 1] : 0.0));
  }
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 2));
  double *z = REAL(SET_VECTOR_ELT(r, 0, Rf_allocVector(REALSXP, static_cast<R_xlen_t>(K))));
  SEXP Vs = SET_VECTOR_ELT(r, 1, Rf_allocMatrix(REALSXP, static_cast<int>(K), static_cast<int>(K)));
  for (std::size_t j = 0; j < K; ++j) {
    long double s = 0.0;
    for (std::size_t m = 0; m < M; ++m) {
      s += d1[m + j * M] - R[m + j * M] * (tq[m] > 0 ? D1[m] / tq[m] : 0.0);
    }
    z[j] = static_cast<double>(s);
  }
  std::vector<double> V(K * K, 0.0), dl(MK), cl(MK), a1(MK), c1(MK), a2(MK);
  for (std::size_t l = 0; l < K; ++l) {
    const double *hl = &h[l * M];
    for (std::size_t j = 0; j < K; ++j) {
      for (std::size_t m = 0; m < M; ++m) {
        dl[m + j * M] = -h[m + j * M] * hl[m] / (tr[m] > 0 ? tr[m] : 1.0);
      }
    }
    for (std::size_t m = 0; m < M; ++m) dl[m + l * M] = dl[m + l * M] + hl[m];
    // the sum over later times of d dGamma
    for (std::size_t j = 0; j < K; ++j) {
      long double s = 0.0;
      for (std::size_t m = M; m-- > 0;) {
        const double v = dl[m + j * M] * dG[m];
        s += v;
        cl[m + j * M] = static_cast<double>(s) - v;
      }
    }
    // .crgw()
    std::vector<double> b1(M), w1(M), w2(M);
    for (std::size_t m = 0; m < M; ++m) {
      const std::size_t i = m + l * M;
      const double y = Y[i], dd = d1[i] + d2[i], mm = tr[m] * Sm[i];
      double tie = mm > 1 ? pmx(mm - D1[m], 0) / (mm - 1) : 0.0;
      tie = D1[m] > 1 ? tie : 1.0;
      b1[m] = Sp[i] > 0 ? 1 - (1 - F0[m]) / Sp[i] : 0.0;
      w1[m] = (ok[i] ? dF[m] / hl[m] : 0.0) * tie;
      const double u = 1 - F0[m], dv = pmx(y - dd, 1);
      w2[m] = (ok[i] && y > dd ? u * u * d2[i] / (dv * dv) : 0.0) * (y - d2[i]) / pmx(y - 1, 1);
    }
    for (std::size_t j = 0; j < K; ++j) {
      for (std::size_t m = 0; m < M; ++m) {
        const std::size_t i = m + j * M;
        c1[i] = dl[i] + cl[i] * b1[m];
        a1[i] = c1[i] * w1[m];
        a2[i] = cl[i] * w2[m];
      }
    }
    std::vector<double> x1(K * K, 0.0), x2(K * K, 0.0);
    cmprkk::xprod(a1, c1, M, K, x1);
    cmprkk::xprod(a2, cl, M, K, x2);
    for (std::size_t i = 0; i < K * K; ++i) V[i] = V[i] + x1[i] + x2[i];
  }
  std::copy(V.begin(), V.end(), REAL(Vs));
  static const char *const nm[] = {"z", "V"};
  clab::nlist(r, nm);
  UNPROTECT(1);
  return r;
}

#endif
