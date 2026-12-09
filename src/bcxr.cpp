// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// .evdep(), .cxset(), .cxres() with .cxrng(), and .cxkm() of R/coxphr.R:
// the risk sets of the event times, the residuals of the rows and the
// Kaplan-Meier time scale of the test of proportional hazards, in R's
// order of operations (order() is stable, findInterval() counts, rowsum()
// adds in double in row order, cumsum() and sum() in long double).
#include <algorithm>
#include <cmath>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <Rinternals.h>  // R only: CMakeLists.txt leaves out a file that includes R
#include "f3r.h"

namespace cxr {
using std::size_t;
// the rows 0..n-1 in the order of order(a, b): stable
inline std::vector<int> ord2(const int *a, const std::vector<double> &b) {
  std::vector<int> o(b.size());
  for (size_t i = 0; i < o.size(); ++i) o[i] = static_cast<int>(i);
  std::stable_sort(o.begin(), o.end(), [&](int i, int j) {
    const size_t u = static_cast<size_t>(i), v = static_cast<size_t>(j);
    return a[u] != a[v] ? a[u] < a[v] : b[u] < b[v];
  });
  return o;
}
// findInterval(x, v, left.open = TRUE) on sorted v: the count below x
inline int below(const std::vector<double> &v, double x) {
  return static_cast<int>(std::lower_bound(v.begin(), v.end(), x) - v.begin());
}
}  // namespace cxr

extern "C" {

// .evdep(): the first column (from 1) of X that, centred within the groups
// g, is constant or a combination of the columns before it; 0 for none.
SEXP C_clab_r_evdep(SEXP X_, SEXP g_) {
  using std::size_t;
  const size_t n = static_cast<size_t>(Rf_nrows(X_)), p = static_cast<size_t>(Rf_ncols(X_));
  const double *X = REAL(PROTECT(Rf_coerceVector(X_, REALSXP)));
  const int *g = INTEGER(g_);
  std::vector<double> q(n * p);
  std::unordered_map<int, std::vector<size_t>> rows;
  std::vector<int> lev;
  for (size_t i = 0; i < n; ++i) {
    auto &r = rows[g[i]];
    if (r.empty()) lev.push_back(g[i]);
    r.push_back(i);
  }
  std::vector<double> x;
  for (size_t j = 0; j < p; ++j) {
    for (int l : lev) {
      const auto &r = rows[l];
      x.clear();
      for (size_t i : r) x.push_back(X[i + j * n]);
      const double mu = f3r::lmean(x.data(), x.size());
      for (size_t i : r) q[i + j * n] = X[i + j * n] - mu;
    }
  }
  std::vector<double> v(n);
  for (size_t j = 0; j < p; ++j) {
    for (size_t i = 0; i < n; ++i) v[i] = q[i + j * n];
    long double a = 0;
    for (size_t i = 0; i < n; ++i) a += static_cast<long double>(v[i]) * v[i];
    const double tot = static_cast<double>(a);
    for (size_t k = 0; k < j; ++k) {
      long double c = 0;
      for (size_t i = 0; i < n; ++i) c += static_cast<long double>(v[i]) * q[i + k * n];
      const double cd = static_cast<double>(c);
      for (size_t i = 0; i < n; ++i) v[i] = v[i] - cd * q[i + k * n];
    }
    a = 0;
    for (size_t i = 0; i < n; ++i) a += static_cast<long double>(v[i]) * v[i];
    const double s = static_cast<double>(a);
    if (s <= 1e-12 * tot) {
      UNPROTECT(1);
      return Rf_ScalarInteger(static_cast<int>(j) + 1);
    }
    const double r = std::sqrt(s);
    for (size_t i = 0; i < n; ++i) q[i + j * n] = v[i] / r;
  }
  UNPROTECT(1);
  return Rf_ScalarInteger(0);
}

// .cxset(): st the stratum codes (from 1, nlev of them), t1, t0, ev (0/1),
// w, key the .clkey() of stratum and time, efron, p the covariates.
SEXP C_clab_r_cxset(SEXP st_, SEXP t1_, SEXP t0_, SEXP ev_, SEXP w_, SEXP key_, SEXP nlev_, SEXP efron_,
                    SEXP p_) {
  using std::size_t;
  const size_t n = static_cast<size_t>(XLENGTH(t1_));
  const int *st = INTEGER(st_);
  const double *t1 = REAL(t1_), *t0 = REAL(t0_), *ev = REAL(ev_), *w = REAL(w_);
  const int nlev = Rf_asInteger(nlev_), p = Rf_asInteger(p_);
  const bool efron = Rf_asLogical(efron_) == TRUE;
  const auto ky = [&](size_t i) { return std::string(CHAR(STRING_ELT(key_, static_cast<R_xlen_t>(i)))); };
  std::vector<double> m1(n), m0(n);
  for (size_t i = 0; i < n; ++i) {
    m1[i] = -t1[i];
    m0[i] = -t0[i];
  }
  const std::vector<int> o1 = cxr::ord2(st, m1), o0 = cxr::ord2(st, m0);
  std::vector<size_t> evr;
  for (size_t i = 0; i < n; ++i) {
    if (ev[i] == 1) evr.push_back(i);
  }
  std::unordered_map<std::string, size_t> first;
  std::vector<size_t> ue;
  for (size_t i : evr) {
    if (first.emplace(ky(i), i).second) ue.push_back(i);
  }
  std::stable_sort(ue.begin(), ue.end(),
                   [&](size_t u, size_t v) { return st[u] != st[v] ? st[u] < st[v] : t1[u] < t1[v]; });
  const size_t J = ue.size();
  std::unordered_map<std::string, int> pos;
  for (size_t k = 0; k < J; ++k) pos.emplace(ky(ue[k]), static_cast<int>(k) + 1);
  const size_t L = static_cast<size_t>(nlev);
  std::vector<int> ns(L, 0), cum(L + 1, 0);
  std::vector<std::vector<double>> s1(L), s0(L);
  for (size_t i = 0; i < n; ++i) {
    const size_t g = static_cast<size_t>(st[i] - 1);
    ++ns[g];
    s1[g].push_back(t1[i]);
    s0[g].push_back(t0[i]);
  }
  for (size_t g = 0; g < L; ++g) {
    std::sort(s1[g].begin(), s1[g].end());
    std::sort(s0[g].begin(), s0[g].end());
    cum[g + 1] = cum[g] + ns[g];
  }
  f3r::Out o({"o1", "o0", "off", "p1", "p0", "es", "et", "J", "ej", "evr", "dj", "wd", "jj", "fr", "hw", "pa",
              "pb", "nrisk"});
  const R_xlen_t N = static_cast<R_xlen_t>(n), RJ = static_cast<R_xlen_t>(J);
  int *O1 = o.integer(0, N), *O0 = o.integer(1, N);
  for (size_t i = 0; i < n; ++i) {
    O1[i] = o1[i] + 1;
    O0[i] = o0[i] + 1;
  }
  int *off = o.integer(2, RJ), *p1 = o.integer(3, RJ), *p0 = o.integer(4, RJ), *es = o.integer(5, RJ);
  double *et = o.real(6, RJ);
  o.set(7, Rf_ScalarInteger(static_cast<int>(J)));
  int *nr = o.integer(17, RJ);
  for (size_t k = 0; k < J; ++k) {
    const size_t u = ue[k], g = static_cast<size_t>(st[u] - 1);
    es[k] = st[u];
    et[k] = t1[u];
    off[k] = cum[g];
    const int c1 = ns[g] - cxr::below(s1[g], et[k]), c0 = ns[g] - cxr::below(s0[g], et[k]);
    p1[k] = off[k] + c1;
    p0[k] = off[k] + c0;
    nr[k] = c1 - c0;
  }
  int *ej = o.integer(8, N);
  for (size_t i = 0; i < n; ++i) ej[i] = ev[i] == 1 ? pos[ky(i)] : 0;
  int *E = o.integer(9, static_cast<R_xlen_t>(evr.size()));
  std::vector<int> dj(J, 0);
  std::vector<double> wd(J, 0.0);
  for (size_t k = 0; k < evr.size(); ++k) {
    E[k] = static_cast<int>(evr[k]) + 1;
    const size_t j = static_cast<size_t>(ej[evr[k]] - 1);
    ++dj[j];
    wd[j] += w[evr[k]];
  }
  o.set(10, f3r::ivec(dj));
  o.set(11, f3r::dvec(wd));
  size_t T = J;
  if (efron) {
    T = 0;
    for (int d : dj) T += static_cast<size_t>(d);
  }
  const R_xlen_t RT = static_cast<R_xlen_t>(T);
  int *jj = o.integer(12, RT);
  double *fr = o.real(13, RT), *hw = o.real(14, RT);
  size_t t = 0;
  for (size_t j = 0; j < J; ++j) {
    if (!efron) {
      jj[j] = static_cast<int>(j) + 1;
      fr[j] = 0;
      hw[j] = wd[j];
      continue;
    }
    for (int k = 1; k <= dj[j]; ++k, ++t) {
      jj[t] = static_cast<int>(j) + 1;
      fr[t] = (k - 1.0) / dj[j];
      hw[t] = wd[j] / dj[j];
    }
  }
  const R_xlen_t nq = static_cast<R_xlen_t>(p) * (p + 1) / 2;
  int *pa = o.integer(15, nq), *pb = o.integer(16, nq);
  R_xlen_t q = 0;
  for (int b = 1; b <= p; ++b) {
    for (int a = 1; a <= b; ++a, ++q) {
      pa[q] = a;
      pb[q] = b;
    }
  }
  return o.done();
}

// .cxres(): the score residuals L (n x p), the Schoenfeld residuals of the
// events, the baseline hazard increments H and the event times j of the
// events, from the design X, eta, phi and m of .cxev() and the risk sets.
SEXP C_clab_r_cxres(SEXP X_, SEXP eta_, SEXP phi_, SEXP m_, SEXP hw_, SEXP fr_, SEXP jj_, SEXP J_, SEXP evr_,
                    SEXP ej_, SEXP es_, SEXP et_, SEXP st_, SEXP t1_, SEXP t0_) {
  using std::size_t;
  const size_t n = static_cast<size_t>(Rf_nrows(X_)), p = static_cast<size_t>(Rf_ncols(X_));
  const size_t T = static_cast<size_t>(XLENGTH(jj_)), J = static_cast<size_t>(Rf_asInteger(J_));
  const size_t ne = static_cast<size_t>(XLENGTH(evr_)), nj = static_cast<size_t>(XLENGTH(es_));
  const double *X = REAL(X_), *eta = REAL(eta_), *phi = REAL(phi_), *m = REAL(m_), *hw = REAL(hw_);
  const double *fr = REAL(fr_), *et = REAL(et_), *t1 = REAL(t1_), *t0 = REAL(t0_);
  const int *jj = INTEGER(jj_), *evr = INTEGER(evr_), *ej = INTEGER(ej_), *es = INTEGER(es_);
  const int *st = INTEGER(st_);
  std::vector<double> H(J, 0.0), Hd(J, 0.0), M(J * p, 0.0), Md(J * p, 0.0), mb(J * p, 0.0);
  std::vector<int> cnt(J, 0);
  for (size_t t = 0; t < T; ++t) {
    const size_t j = static_cast<size_t>(jj[t] - 1);
    const double h = hw[t] / phi[t], f = 1 - fr[t];
    H[j] += h;
    Hd[j] += f * h;
    ++cnt[j];
    for (size_t k = 0; k < p; ++k) {
      const double hm = h * m[t + k * T];
      M[j + k * J] += hm;
      Md[j + k * J] += f * hm;
      mb[j + k * J] += m[t + k * T];
    }
  }
  for (size_t k = 0; k < p; ++k) {
    for (size_t j = 0; j < J; ++j) mb[j + k * J] = mb[j + k * J] / static_cast<double>(cnt[j]);
  }
  const size_t J1 = J + 1;
  std::vector<double> cH(J1), cM(J1 * p);
  long double a = 0;
  cH[0] = 0;
  for (size_t j = 0; j < J; ++j) cH[j + 1] = static_cast<double>(a += H[j]);
  for (size_t k = 0; k < p; ++k) {
    a = 0;
    cM[k * J1] = 0;
    for (size_t j = 0; j < J; ++j) cM[j + 1 + k * J1] = static_cast<double>(a += M[j + k * J]);
  }
  // .cxrng(): the event times of the row's stratum up to t0 and to t1; a
  // row of a stratum with no event keeps lo = hi = 0
  std::vector<size_t> lo(n, 0), hi(n, 0);
  {
    std::unordered_map<int, std::pair<size_t, size_t>> rg;
    size_t b = 0;
    while (b < nj) {
      size_t e = b;
      while (e < nj && es[e] == es[b]) ++e;
      rg[es[b]] = {b, e};
      b = e;
    }
    for (size_t i = 0; i < n; ++i) {
      const auto it = rg.find(st[i]);
      if (it == rg.end()) continue;
      const double *g0 = et + it->second.first, *g1 = et + it->second.second;
      hi[i] = it->second.first + static_cast<size_t>(std::upper_bound(g0, g1, t1[i]) - g0);
      lo[i] = it->second.first + static_cast<size_t>(std::upper_bound(g0, g1, t0[i]) - g0);
    }
  }
  std::vector<double> ah(n), am(n * p);
  for (size_t i = 0; i < n; ++i) {
    ah[i] = cH[hi[i]] - cH[lo[i]];
    for (size_t k = 0; k < p; ++k) am[i + k * n] = cM[hi[i] + k * J1] - cM[lo[i] + k * J1];
  }
  // an event is at risk at its own time with the falling share of the ties
  for (size_t r = 0; r < ne; ++r) {
    const size_t i = static_cast<size_t>(evr[r] - 1), j = static_cast<size_t>(ej[i] - 1);
    ah[i] = ah[i] - H[j] + Hd[j];
    for (size_t k = 0; k < p; ++k) am[i + k * n] = am[i + k * n] - M[j + k * J] + Md[j + k * J];
  }
  SEXP dn = Rf_getAttrib(X_, R_DimNamesSymbol);
  f3r::Out o({"L", "sch", "H", "j"});
  double *L = o.mat(0, static_cast<R_xlen_t>(n), static_cast<R_xlen_t>(p));
  double *sch = o.mat(1, static_cast<R_xlen_t>(ne), static_cast<R_xlen_t>(p));
  Rf_setAttrib(VECTOR_ELT(o.v, 0), R_DimNamesSymbol, dn);
  Rf_setAttrib(VECTOR_ELT(o.v, 1), R_DimNamesSymbol, dn);
  for (size_t k = 0; k < p; ++k) {
    for (size_t i = 0; i < n; ++i) L[i + k * n] = -std::exp(eta[i]) * (X[i + k * n] * ah[i] - am[i + k * n]);
  }
  int *jo = o.integer(3, static_cast<R_xlen_t>(ne));
  for (size_t r = 0; r < ne; ++r) {
    const size_t i = static_cast<size_t>(evr[r] - 1), j = static_cast<size_t>(ej[i] - 1);
    jo[r] = ej[i];
    for (size_t k = 0; k < p; ++k) {
      sch[r + k * ne] = X[i + k * n] - mb[j + k * J];
      L[i + k * n] = L[i + k * n] + sch[r + k * ne];
    }
  }
  o.set(2, f3r::dvec(H));
  return o.done();
}

// .cxkm(): the Kaplan-Meier failure just before each event time et (with
// dj events), centred on its event-weighted mean.
SEXP C_clab_r_cxkm(SEXP t1_, SEXP t0_, SEXP evr_, SEXP et_, SEXP dj_) {
  using std::size_t;
  const size_t n = static_cast<size_t>(XLENGTH(t1_)), ne = static_cast<size_t>(XLENGTH(evr_));
  const size_t J = static_cast<size_t>(XLENGTH(et_));
  const double *t1 = REAL(t1_), *t0 = REAL(t0_), *et = REAL(et_);
  const int *evr = INTEGER(evr_), *dj = INTEGER(dj_);
  std::vector<double> te(ne), s1(t1, t1 + n), s0(t0, t0 + n);
  for (size_t k = 0; k < ne; ++k) te[k] = t1[evr[k] - 1];
  std::vector<double> tm = te;
  std::sort(tm.begin(), tm.end());
  tm.erase(std::unique(tm.begin(), tm.end()), tm.end());
  std::sort(s1.begin(), s1.end());
  std::sort(s0.begin(), s0.end());
  std::vector<int> dn(tm.size(), 0);
  for (double v : te) ++dn[static_cast<size_t>(cxr::below(tm, v))];
  const int N = static_cast<int>(n);
  // 1 - c(1, cumprod(1 - dn / nr))
  std::vector<double> g0(tm.size() + 1);
  g0[0] = 0;
  long double pr = 1;
  for (size_t k = 0; k < tm.size(); ++k) {
    const int nr = N - cxr::below(s1, tm[k]) - (N - cxr::below(s0, tm[k]));
    pr *= 1 - static_cast<double>(dn[k]) / nr;
    g0[k + 1] = 1 - static_cast<double>(pr);
  }
  std::vector<double> g(J);
  long double sg = 0;
  int sd = 0;
  for (size_t j = 0; j < J; ++j) {
    g[j] = g0[static_cast<size_t>(cxr::below(tm, et[j]))];
    sg += static_cast<long double>(g[j]) * dj[j];
    sd += dj[j];
  }
  const double c = static_cast<double>(sg) / sd;
  SEXP r = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(J)));
  for (size_t j = 0; j < J; ++j) REAL(r)[j] = g[j] - c;
  UNPROTECT(1);
  return r;
}

// The end of .cxconc(): from the n x 3 concordant, discordant and tied
// pair weights m of the rows, Harrell's concordance with its standard
// error (by cluster cl when given) and the three totals.
SEXP C_clab_r_cxcsum(SEXP m_, SEXP w_, SEXP cl_) {
  using std::size_t;
  const size_t n = static_cast<size_t>(Rf_nrows(m_));
  const double *m = REAL(m_), *w = REAL(w_);
  long double a = 0, b = 0, c = 0;
  for (size_t i = 0; i < n; ++i) a += static_cast<long double>(w[i]) * m[i];
  for (size_t i = 0; i < n; ++i) b += static_cast<long double>(w[i]) * m[i + n];
  for (size_t i = 0; i < n; ++i) c += static_cast<long double>(w[i]) * m[i + 2 * n];
  const double con = static_cast<double>(a) / 2, dis = static_cast<double>(b) / 2;
  const double tie = static_cast<double>(c) / 2, np = con + dis + tie;
  static const char *nm[] = {"c", "se", "con", "dis", "tie"};
  double v[5] = {NA_REAL, NA_REAL, 0, 0, 0};
  if (np > 0) {
    const double sd = (con - dis) / np;
    std::vector<double> u(n);
    for (size_t i = 0; i < n; ++i) {
      long double r = 0;
      for (size_t k = 0; k < 3; ++k) r += m[i + k * n];
      u[i] = w[i] * ((m[i] - m[i + n]) - sd * static_cast<double>(r)) / np;
    }
    if (cl_ != R_NilValue) {
      const int *cl = INTEGER(cl_);
      int k = 0;
      for (size_t i = 0; i < n; ++i) k = std::max(k, cl[i]);
      std::vector<double> g(static_cast<size_t>(k), 0.0);
      for (size_t i = 0; i < n; ++i) g[static_cast<size_t>(cl[i] - 1)] += u[i];
      u.swap(g);
    }
    long double q = 0;
    for (double x : u) q += static_cast<long double>(x) * x;
    v[0] = (sd + 1) / 2;
    v[1] = std::sqrt(static_cast<double>(q)) / 2;
    v[2] = con;
    v[3] = dis;
    v[4] = tie;
  }
  SEXP r = PROTECT(Rf_allocVector(REALSXP, 5)), s = PROTECT(Rf_allocVector(STRSXP, 5));
  for (int i = 0; i < 5; ++i) {
    REAL(r)[i] = v[i];
    SET_STRING_ELT(s, i, Rf_mkChar(nm[i]));
  }
  Rf_setAttrib(r, R_NamesSymbol, s);
  UNPROTECT(2);
  return r;
}

}  // extern "C"
