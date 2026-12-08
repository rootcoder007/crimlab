// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The loops of R/ncv.R: the sums of the victimisations per interview, the
// prevalence weights of Berzofsky, Zimmer and Krebs (2024), and the
// replicates of the half-sample and jackknife standard errors. The R
// wrappers check the arguments and match the keys; the sums are made in the
// order and with the accumulators of R's rowsum() (double) and sum() (long
// double), so the results are those of the R they replace.
#include <R.h>
#include <Rinternals.h>

#include <cstddef>
#include <vector>

#include "kutil.h"

namespace bncv {

using std::size_t;
using dv = std::vector<double>;

// sum(x[k]) of R for the k with sel(k): a long double accumulator.
template <class F>
double lsum(const dv &x, F sel) {
  long double s = 0.0L;
  for (size_t i = 0; i < x.size(); ++i) {
    if (sel(i)) s += x[i];
  }
  return static_cast<double>(s);
}

// .ncvrat(): a / b, or z when b is not positive.
double rat(double a, double b, double z) { return b > 0 ? a / b : z; }

// .ncvper(): the sums of x over the persons u (codes from 0, below k), per
// interview, in the order of rowsum().
dv per(const dv &x, const std::vector<int> &u, size_t k) {
  dv t(k, 0.0), o(x.size());
  for (size_t i = 0; i < x.size(); ++i) t[static_cast<size_t>(u[i])] += x[i];
  for (size_t i = 0; i < x.size(); ++i) o[i] = t[static_cast<size_t>(u[i])];
  return o;
}

dv per(const std::vector<bool> &x, const std::vector<int> &u, size_t k) {
  dv v(x.size());
  for (size_t i = 0; i < x.size(); ++i) v[i] = x[i] ? 1.0 : 0.0;
  return per(v, u, k);
}

// .ncvoia(): the one-interview adjustment and bounding factor of the OIAM.
dv oia(const dv &w, const std::vector<bool> &iv, const std::vector<bool> &vic,
       const std::vector<int> &u, size_t k, const std::vector<bool> &h2,
       const dv &tis) {
  const size_t n = w.size();
  std::vector<bool> nh(n), ivn(n), ivh(n);
  for (size_t i = 0; i < n; ++i) {
    nh[i] = !h2[i];
    ivn[i] = iv[i] && !h2[i];
    ivh[i] = iv[i] && h2[i];
  }
  const dv q1 = per(nh, u, k), q2 = per(h2, u, k), q3 = per(ivn, u, k),
           q4 = per(ivh, u, k);
  std::vector<bool> a1(n), a2(n), v1(n), v2(n), b2(n);
  for (size_t i = 0; i < n; ++i) {
    a1[i] = q1[i] > 0;
    a2[i] = q2[i] > 0;
    v1[i] = q3[i] > 0;
    v2[i] = q4[i] > 0;
    b2[i] = a1[i] && a2[i];
  }
  const double p2 = rat(lsum(w, [&](size_t i) { return b2[i] && !v1[i] && v2[i]; }),
                        lsum(w, [&](size_t i) { return b2[i] && !v1[i]; }), 0);
  const double p8 = rat(lsum(w, [&](size_t i) { return b2[i] && v1[i] && !v2[i]; }),
                        lsum(w, [&](size_t i) { return b2[i] && !v2[i]; }), 0);
  const double t1 = lsum(w, [&](size_t i) { return vic[i]; });
  const double s1 = lsum(w, [&](size_t i) { return a1[i] && !a2[i] && !vic[i]; });
  const double s2 = lsum(w, [&](size_t i) { return a2[i] && !a1[i] && !vic[i]; });
  const double tu = kutil::rd(t1 + kutil::rd(p2 * s1)) + kutil::rd(p8 * s2);
  const double fv = rat(tu, t1, 1);
  dv p0(n);
  for (size_t i = 0; i < n; ++i) p0[i] = w[i] * (vic[i] ? fv : 1.0);
  double r[7];
  for (int t = 1; t <= 7; ++t) {
    const double td = static_cast<double>(t);
    r[t - 1] = rat(lsum(p0, [&](size_t i) { return tis[i] == td && vic[i]; }),
                   lsum(p0, [&](size_t i) { return tis[i] == td; }), NA_REAL);
  }
  long double s = 0.0L;
  int m = 0;
  for (int t = 1; t < 7; ++t) {
    if (!ISNA(r[t]) && !ISNAN(r[t])) {
      s += r[t];
      ++m;
    }
  }
  const double bf = m > 0 && !ISNAN(r[0]) && r[0] > 0
                        ? static_cast<double>(s) / m / r[0]
                        : 1.0;
  for (size_t i = 0; i < n; ++i) {
    if (vic[i] && tis[i] == 1.0) p0[i] = p0[i] * bf;
  }
  return p0;
}

// .ncvpw1(): the prevalence weights of the interviews of one year, m 0 for
// "old", 1 for "ovam", 2 for "oiam"; u the persons (codes from 0, below k).
dv pw1(const dv &w, const dv &wv, const dv &nv, const std::vector<int> &u,
       size_t k, const std::vector<bool> &h2, const dv &tis, int m) {
  if (m == 0) return w;
  const size_t n = w.size();
  std::vector<bool> iv(n), vic(n);
  for (size_t i = 0; i < n; ++i) iv[i] = nv[i] > 0;
  const dv pv = per(iv, u, k);
  for (size_t i = 0; i < n; ++i) vic[i] = pv[i] > 0;
  dv p1(n);
  if (m == 1) {
    dv wi(n);
    for (size_t i = 0; i < n; ++i) wi[i] = wv[i] * (iv[i] ? 1.0 : 0.0);
    const dv pw = per(wi, u, k), pn = per(nv, u, k);
    dv p0(n);
    std::vector<bool> one(n);
    for (size_t i = 0; i < n; ++i) {
      p0[i] = vic[i] ? (iv[i] ? wv[i] : pw[i]) / 2 : w[i];
      one[i] = vic[i] && pn[i] == 1;
    }
    const double f = rat(lsum(wv, [&](size_t i) { return one[i] && iv[i]; }),
                         lsum(p0, [&](size_t i) { return one[i]; }), 1);
    for (size_t i = 0; i < n; ++i) p1[i] = p0[i] * (vic[i] ? f : 1.0);
  } else {
    p1 = oia(w, iv, vic, u, k, h2, tis);
  }
  const double a = lsum(w, [](size_t) { return true; });
  const double b = lsum(p1, [&](size_t i) { return vic[i]; });
  const double f = rat(a - b, lsum(p1, [&](size_t i) { return !vic[i]; }), 1);
  for (size_t i = 0; i < n; ++i) {
    if (!vic[i]) p1[i] = p1[i] * f;
  }
  return p1;
}

dv rvec(SEXP x) {
  const double *p = REAL(x);
  return dv(p, p + XLENGTH(x));
}

}  // namespace bncv

extern "C" {

// The sums of x into the n cells i (from 1; NA: left out), in x's order.
SEXP C_clab_r_ncvacc(SEXP i, SEXP x, SEXP n) {
  const R_xlen_t m = XLENGTH(i);
  SEXP o = PROTECT(Rf_allocVector(REALSXP, Rf_asInteger(n)));
  double *r = REAL(o);
  for (R_xlen_t j = 0; j < XLENGTH(o); ++j) r[j] = 0.0;
  for (R_xlen_t j = 0; j < m; ++j) {
    const int k = INTEGER(i)[j];
    if (k != NA_INTEGER) r[k - 1] += REAL(x)[j];
  }
  UNPROTECT(1);
  return o;
}

// .ncvper(): the sums of x over the persons u (codes from 1), per interview.
SEXP C_clab_r_ncvper(SEXP x, SEXP u) {
  const R_xlen_t n = XLENGTH(x);
  int k = 0;
  for (R_xlen_t j = 0; j < n; ++j) k = INTEGER(u)[j] > k ? INTEGER(u)[j] : k;
  std::vector<double> t(static_cast<std::size_t>(k), 0.0);
  for (R_xlen_t j = 0; j < n; ++j) t[static_cast<std::size_t>(INTEGER(u)[j] - 1)] += REAL(x)[j];
  SEXP o = PROTECT(Rf_allocVector(REALSXP, n));
  for (R_xlen_t j = 0; j < n; ++j) REAL(o)[j] = t[static_cast<std::size_t>(INTEGER(u)[j] - 1)];
  UNPROTECT(1);
  return o;
}

// .ncvpwy(): the prevalence weights of the interviews, each collection year
// yr on its own, the weights w and wv times f; pk the persons (codes from
// 1), tis numeric(0) unless m is 2.
SEXP C_clab_r_ncvpwy(SEXP w, SEXP wv, SEXP nv, SEXP pk, SEXP h2, SEXP tis,
                     SEXP yr, SEXP m, SEXP f) {
  const std::size_t n = static_cast<std::size_t>(XLENGTH(w));
  const int mm = Rf_asInteger(m);
  std::vector<double> ys;
  std::vector<int> g(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double y = REAL(yr)[i];
    std::size_t j = 0;
    while (j < ys.size() && ys[j] != y) ++j;
    if (j == ys.size()) ys.push_back(y);
    g[i] = static_cast<int>(j);
  }
  int kp = 0;
  for (std::size_t i = 0; i < n; ++i) kp = INTEGER(pk)[i] > kp ? INTEGER(pk)[i] : kp;
  SEXP o = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(n)));
  const bool ht = XLENGTH(tis) > 0;
  for (std::size_t j = 0; j < ys.size(); ++j) {
    std::vector<std::size_t> q;
    for (std::size_t i = 0; i < n; ++i) {
      if (g[i] == static_cast<int>(j)) q.push_back(i);
    }
    const std::size_t nq = q.size();
    bncv::dv a(nq), b(nq), c(nq), t(ht ? nq : 0);
    std::vector<int> u(nq);
    std::vector<bool> h(nq);
    for (std::size_t r = 0; r < nq; ++r) {
      const std::size_t i = q[r];
      a[r] = REAL(w)[i] * REAL(f)[i];
      b[r] = REAL(wv)[i] * REAL(f)[i];
      c[r] = REAL(nv)[i];
      u[r] = INTEGER(pk)[i] - 1;
      h[r] = LOGICAL(h2)[i] == TRUE;
      if (ht) t[r] = REAL(tis)[i];
    }
    const bncv::dv p = bncv::pw1(a, b, c, u, static_cast<std::size_t>(kp), h, t, mm);
    for (std::size_t r = 0; r < nq; ++r) REAL(o)[q[r]] = p[r];
  }
  UNPROTECT(1);
  return o;
}

// .ncvrg(): the estimate of the domain s (TRUE, or one flag per interview)
// in each replicate (rows of fr, units in its columns; pi the unit of each
// interview, from 1): the total of num, or its ratio to that of den.
SEXP C_clab_r_ncvrg(SEXP num, SEXP den, SEXP s, SEXP pi, SEXP fr) {
  const R_xlen_t n = XLENGTH(num), ns = XLENGTH(s);
  const int ng = Rf_nrows(fr), np = Rf_ncols(fr);
  const bool hd = !Rf_isNull(den);
  std::vector<double> tn(static_cast<std::size_t>(np), 0.0), td(tn);
  for (R_xlen_t j = 0; j < n; ++j) {
    const int sj = LOGICAL(s)[ns == 1 ? 0 : j];
    const std::size_t k = static_cast<std::size_t>(INTEGER(pi)[j] - 1);
    const double sv = sj == NA_LOGICAL ? NA_REAL : static_cast<double>(sj);
    tn[k] += sj == NA_LOGICAL ? NA_REAL : REAL(num)[j] * sv;
    if (hd) td[k] += sj == NA_LOGICAL ? NA_REAL : REAL(den)[j] * sv;
  }
  SEXP o = PROTECT(Rf_allocVector(REALSXP, ng));
  const double *F = REAL(fr);
  for (int r = 0; r < ng; ++r) {
    long double a = 0.0L, b = 0.0L;
    for (int c = 0; c < np; ++c) {
      const double fv = F[static_cast<R_xlen_t>(c) * ng + r];
      a += kutil::rd(fv * tn[static_cast<std::size_t>(c)]);
      if (hd) b += kutil::rd(fv * td[static_cast<std::size_t>(c)]);
    }
    REAL(o)[r] = hd ? static_cast<double>(a) / static_cast<double>(b)
                    : static_cast<double>(a);
  }
  UNPROTECT(1);
  return o;
}

// .ncvfr(): the factors 2 - fay or fay of the units (strata h, from 1, of
// nh) in each half-sample, by the rows of Sylvester's Hadamard matrix.
SEXP C_clab_r_ncvfr(SEXP h, SEXP nh, SEXP fay) {
  const int k = Rf_asInteger(nh), np = Rf_length(h);
  const double fy = Rf_asReal(fay);
  int ng = 2;
  while (ng < k + 1) ng *= 2;
  std::vector<bool> first(static_cast<std::size_t>(np));
  std::vector<bool> seen(static_cast<std::size_t>(k) + 1);
  for (int c = 0; c < np; ++c) {
    const std::size_t hc = static_cast<std::size_t>(INTEGER(h)[c]);
    first[static_cast<std::size_t>(c)] = !seen[hc];
    seen[hc] = true;
  }
  SEXP o = PROTECT(Rf_allocMatrix(REALSXP, ng, np));
  for (int c = 0; c < np; ++c) {
    for (int r = 0; r < ng; ++r) {
      unsigned v = static_cast<unsigned>(r) & static_cast<unsigned>(INTEGER(h)[c]);
      int b = 0;
      for (; v; v >>= 1) b += static_cast<int>(v & 1u);
      const bool even = b % 2 == 0;
      REAL(o)[static_cast<R_xlen_t>(c) * ng + r] =
          even == first[static_cast<std::size_t>(c)] ? 2 - fy : fy;
    }
  }
  UNPROTECT(1);
  return o;
}

// The jackknife factors of .ncvhs(): unit j left out in replicate j, the
// other units of its stratum (h, from 1; m units per stratum) m / (m - 1).
SEXP C_clab_r_ncvjk(SEXP h, SEXP m) {
  const int np = Rf_length(h);
  SEXP o = PROTECT(Rf_allocMatrix(REALSXP, np, np));
  for (int j = 0; j < np; ++j) {
    for (int i = 0; i < np; ++i) {
      const int hi = INTEGER(h)[i];
      const double mi = static_cast<double>(INTEGER(m)[hi - 1]);
      REAL(o)[static_cast<R_xlen_t>(j) * np + i] =
          i == j ? 0.0 : (hi == INTEGER(h)[j] ? mi / (mi - 1) : 1.0);
    }
  }
  UNPROTECT(1);
  return o;
}

}  // extern "C"
