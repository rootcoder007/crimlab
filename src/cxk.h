// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// .cxev(), .cxcon1() and .cxcon0() of R/coxphr.R: the log partial
// likelihood with its score and information, and the concordant,
// discordant and tied pair weights of each row, in R's order of
// operations: %*% as the reference dgemv adds it, cumsum(), sum() and
// colSums() in long double, rowsum() in double in row order, and the
// binary indexed tree of .evbit() merging repeated positions before it
// adds. The CLI twin (cli/jevt.inc) sums in double, so it stays apart.
// Included from bapx.cpp.
#ifndef CLAB_CXK_H
#define CLAB_CXK_H

#include <R.h>
#include <Rinternals.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <map>
#include <vector>

namespace cxk {
// element nm of the list s as integers (protected by the caller's count)
inline SEXP iel(SEXP s, const char *nm, int &np) {
  SEXP n = Rf_getAttrib(s, R_NamesSymbol);
  for (R_xlen_t i = 0; i < XLENGTH(s); ++i) {
    if (std::strcmp(CHAR(STRING_ELT(n, i)), nm) == 0) {
      ++np;
      return PROTECT(Rf_coerceVector(VECTOR_ELT(s, i), INTSXP));
    }
  }
  clab::err("no element %s", nm);
}
inline SEXP rel(SEXP s, const char *nm, int &np) {
  SEXP n = Rf_getAttrib(s, R_NamesSymbol);
  for (R_xlen_t i = 0; i < XLENGTH(s); ++i) {
    if (std::strcmp(CHAR(STRING_ELT(n, i)), nm) == 0) {
      ++np;
      return PROTECT(Rf_coerceVector(VECTOR_ELT(s, i), REALSXP));
    }
  }
  clab::err("no element %s", nm);
}

// .evbit(): add(i, v) merges repeated positions as rowsum() does, then
// adds, level by level; sum(i) the total over positions 1..i.
struct Bit {
  std::vector<double> tr;
  explicit Bit(int m) : tr(static_cast<std::size_t>(m) + 1, 0.0) {}
  void add(std::vector<int> i, std::vector<double> v) {
    const int m = static_cast<int>(tr.size()) - 1;
    while (!i.empty()) {
      std::map<int, double> a;
      bool dup = false;
      for (std::size_t k = 0; k < i.size() && !dup; ++k) dup = a.count(i[k]) > 0, a[i[k]] = 0;
      if (dup) {
        a.clear();
        for (std::size_t k = 0; k < i.size(); ++k) a[i[k]] += v[k];
        i.clear();
        v.clear();
        for (const auto &e : a) {
          i.push_back(e.first);
          v.push_back(e.second);
        }
      }
      std::vector<int> i2;
      std::vector<double> v2;
      for (std::size_t k = 0; k < i.size(); ++k) {
        tr[static_cast<std::size_t>(i[k])] = tr[static_cast<std::size_t>(i[k])] + v[k];
        const int j = i[k] + (i[k] & -i[k]);
        if (j <= m) {
          i2.push_back(j);
          v2.push_back(v[k]);
        }
      }
      i.swap(i2);
      v.swap(v2);
    }
  }
  double sum(int i) const {
    double r = 0;
    while (i > 0) {
      r = r + tr[static_cast<std::size_t>(i)];
      i -= i & -i;
    }
    return r;
  }
};
}  // namespace cxk

// X the n x p centred design, b, w the weights, s the list of .cxset(),
// trunc late entry: list(b, ll, U, I, eta, phi, m, iv) of .cxev().
extern "C" SEXP C_clab_r_cxev(SEXP X_, SEXP b_, SEXP w_, SEXP s_, SEXP trunc_) {
  int np = 0;
  const int n = Rf_nrows(X_), p = Rf_ncols(X_);
  const double *X = REAL(X_), *b = REAL(b_), *w = REAL(w_);
  const bool trunc = Rf_asLogical(trunc_) == TRUE;
  const int *o1 = INTEGER(cxk::iel(s_, "o1", np)), *o0 = INTEGER(cxk::iel(s_, "o0", np));
  const int *off = INTEGER(cxk::iel(s_, "off", np)), *p1 = INTEGER(cxk::iel(s_, "p1", np));
  const int *p0 = INTEGER(cxk::iel(s_, "p0", np));
  SEXP evr_ = cxk::iel(s_, "evr", np), jj_ = cxk::iel(s_, "jj", np), pa_ = cxk::iel(s_, "pa", np);
  const int *evr = INTEGER(evr_), *ej = INTEGER(cxk::iel(s_, "ej", np)), *jj = INTEGER(jj_);
  const int *pa = INTEGER(pa_), *pb = INTEGER(cxk::iel(s_, "pb", np));
  const double *fr = REAL(cxk::rel(s_, "fr", np)), *hw = REAL(cxk::rel(s_, "hw", np));
  const int J = Rf_asInteger(cxk::iel(s_, "J", np));
  const R_xlen_t ne = XLENGTH(evr_), T = XLENGTH(jj_), nq = XLENGTH(pa_);
  const R_xlen_t nv = 1 + p + nq, N = n;
  std::vector<double> eta(N), v(N * nv);
  for (R_xlen_t i = 0; i < N; ++i) {
    double z = 0;
    for (int j = 0; j < p; ++j) z = z + b[j] * X[i + j * N];
    eta[i] = z;
    const double r = w[i] * std::exp(z);
    v[i] = r;
    for (int j = 0; j < p; ++j) v[i + (1 + j) * N] = r * X[i + j * N];
    for (R_xlen_t q = 0; q < nq; ++q) v[i + (1 + p + q) * N] = r * X[i + (pa[q] - 1) * N] * X[i + (pb[q] - 1) * N];
  }
  // .cxsum(): S, one row per event time (the J of .cxset())
  std::vector<double> S(static_cast<std::size_t>(J) * nv), cs(N + 1), D(static_cast<std::size_t>(J) * nv, 0.0);
  for (R_xlen_t c = 0; c < nv; ++c) {
    long double a = 0;
    cs[0] = 0;
    for (R_xlen_t i = 0; i < N; ++i) cs[i + 1] = static_cast<double>(a += v[o1[i] - 1 + c * N]);
    for (int j = 0; j < J; ++j) S[j + c * J] = cs[p1[j]] - cs[off[j]];
    if (!trunc) continue;
    a = 0;
    for (R_xlen_t i = 0; i < N; ++i) cs[i + 1] = static_cast<double>(a += v[o0[i] - 1 + c * N]);
    for (int j = 0; j < J; ++j) S[j + c * J] = S[j + c * J] - (cs[p0[j]] - cs[off[j]]);
  }
  for (R_xlen_t k = 0; k < ne; ++k) {
    const R_xlen_t i = evr[k] - 1;
    for (R_xlen_t c = 0; c < nv; ++c) D[ej[i] - 1 + c * J] += v[i + c * N];
  }
  const char *nm[] = {"b", "ll", "U", "I", "eta", "phi", "m", "iv", ""};
  SEXP r = PROTECT(Rf_mkNamed(VECSXP, nm));
  ++np;
  SET_VECTOR_ELT(r, 0, Rf_duplicate(b_));
  double *U = REAL(SET_VECTOR_ELT(r, 2, Rf_allocVector(REALSXP, p)));
  double *I = REAL(SET_VECTOR_ELT(r, 3, Rf_allocMatrix(REALSXP, p, p)));
  std::copy(eta.begin(), eta.end(), REAL(SET_VECTOR_ELT(r, 4, Rf_allocVector(REALSXP, N))));
  double *phi = REAL(SET_VECTOR_ELT(r, 5, Rf_allocVector(REALSXP, T)));
  double *m = REAL(SET_VECTOR_ELT(r, 6, Rf_allocMatrix(REALSXP, static_cast<int>(T), p)));
  double *iv = REAL(SET_VECTOR_ELT(r, 7, Rf_allocMatrix(REALSXP, static_cast<int>(T), static_cast<int>(nq))));
  for (R_xlen_t t = 0; t < T; ++t) {
    const R_xlen_t j = jj[t] - 1;
    auto A = [&](R_xlen_t c) { return S[j + c * J] - fr[t] * D[j + c * J]; };
    phi[t] = A(0);
    for (int k = 0; k < p; ++k) m[t + k * T] = A(1 + k) / phi[t];
    for (R_xlen_t q = 0; q < nq; ++q) {
      iv[t + q * T] = hw[t] * (A(1 + p + q) / phi[t] - m[t + (pa[q] - 1) * T] * m[t + (pb[q] - 1) * T]);
    }
  }
  std::fill(I, I + static_cast<R_xlen_t>(p) * p, 0.0);
  for (R_xlen_t q = 0; q < nq; ++q) {
    long double z = 0;
    for (R_xlen_t t = 0; t < T; ++t) z += iv[t + q * T];
    I[(pa[q] - 1) + (pb[q] - 1) * p] = I[(pb[q] - 1) + (pa[q] - 1) * p] = static_cast<double>(z);
  }
  long double l1 = 0, l2 = 0;
  for (R_xlen_t k = 0; k < ne; ++k) l1 += static_cast<long double>(w[evr[k] - 1]) * eta[evr[k] - 1];
  for (R_xlen_t t = 0; t < T; ++t) l2 += static_cast<long double>(hw[t]) * std::log(phi[t]);
  SET_VECTOR_ELT(r, 1, Rf_ScalarReal(static_cast<double>(l1) - static_cast<double>(l2)));
  for (int q = 0; q < p; ++q) {
    long double a1 = 0, a2 = 0;
    for (R_xlen_t k = 0; k < ne; ++k) a1 += static_cast<long double>(w[evr[k] - 1]) * X[evr[k] - 1 + q * N];
    for (R_xlen_t t = 0; t < T; ++t) a2 += static_cast<long double>(hw[t]) * m[t + q * T];
    U[q] = static_cast<double>(a1) - static_cast<double>(a2);
  }
  UNPROTECT(np);
  return r;
}

// .cxcon1(): t, e (0/1), eta, w of one stratum without late entry: the
// n x 3 weights of the concordant, discordant and tied pairs.
extern "C" SEXP C_clab_r_cxcon1(SEXP t_, SEXP e_, SEXP eta_, SEXP w_) {
  const R_xlen_t n = XLENGTH(t_);
  const double *t = REAL(t_), *eta = REAL(eta_), *w = REAL(w_);
  const int *e = INTEGER(e_);
  std::vector<double> ue(eta, eta + n), ut(t, t + n);
  std::sort(ue.begin(), ue.end());
  ue.erase(std::unique(ue.begin(), ue.end()), ue.end());
  std::sort(ut.begin(), ut.end());
  ut.erase(std::unique(ut.begin(), ut.end()), ut.end());
  std::vector<int> rk(static_cast<std::size_t>(n));
  std::vector<std::vector<R_xlen_t>> rows(ut.size());
  for (R_xlen_t i = 0; i < n; ++i) {
    rk[i] = static_cast<int>(std::lower_bound(ue.begin(), ue.end(), eta[i]) - ue.begin()) + 1;
    rows[static_cast<std::size_t>(std::lower_bound(ut.begin(), ut.end(), t[i]) - ut.begin())].push_back(i);
  }
  const int mx = static_cast<int>(ue.size());
  SEXP r = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(n), 3));
  double *o = REAL(r);
  std::fill(o, o + 3 * n, 0.0);
  auto ask = [&](const cxk::Bit &bt, double tot, const std::vector<R_xlen_t> &I, bool up) {
    for (R_xlen_t i : I) {
      const double lt = bt.sum(rk[i] - 1), le = bt.sum(rk[i]), hi = tot - le;
      o[i] = o[i] + (up ? hi : lt);
      o[i + n] = o[i + n] + (up ? lt : hi);
      o[i + 2 * n] = o[i + 2 * n] + (le - lt);
    }
  };
  auto add = [&](cxk::Bit &bt, double &tot, const std::vector<R_xlen_t> &I) {
    std::vector<int> pi;
    std::vector<double> pv;
    long double z = 0;
    for (R_xlen_t i : I) {
      pi.push_back(rk[i]);
      pv.push_back(w[i]);
      z += w[i];
    }
    bt.add(pi, pv);
    tot = tot + static_cast<double>(z);
  };
  std::vector<R_xlen_t> ev, ce;
  auto part = [&](const std::vector<R_xlen_t> &I) {
    ev.clear();
    ce.clear();
    for (R_xlen_t i : I) (e[i] == 1 ? ev : ce).push_back(i);
  };
  // falling time: each event against the rows that outlast it
  {
    cxk::Bit bt(mx);
    double tot = 0;
    for (std::size_t k = rows.size(); k-- > 0;) {
      part(rows[k]);
      if (!ce.empty()) add(bt, tot, ce);
      if (!ev.empty()) {
        ask(bt, tot, ev, false);
        add(bt, tot, ev);
      }
    }
  }
  // rising time: each row against the events before it
  {
    cxk::Bit bt(mx);
    double tot = 0;
    for (std::size_t k = 0; k < rows.size(); ++k) {
      part(rows[k]);
      if (!ev.empty()) {
        if (tot > 0) ask(bt, tot, ev, true);
        add(bt, tot, ev);
      }
      if (!ce.empty() && tot > 0) ask(bt, tot, ce, true);
    }
  }
  UNPROTECT(1);
  return r;
}

// .cxcon0(): rows with late entry, every event (evr, from 1) against
// every row of its stratum st at risk.
extern "C" SEXP C_clab_r_cxcon0(SEXP t0_, SEXP t1_, SEXP ev_, SEXP st_, SEXP eta_, SEXP w_, SEXP evr_) {
  const R_xlen_t n = XLENGTH(t1_), ne = XLENGTH(evr_);
  const double *t0 = REAL(t0_), *t1 = REAL(t1_), *eta = REAL(eta_), *w = REAL(w_);
  const int *ev = INTEGER(ev_), *st = INTEGER(st_), *evr = INTEGER(evr_);
  SEXP r = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(n), 3));
  double *o = REAL(r);
  std::fill(o, o + 3 * n, 0.0);
  std::vector<signed char> c(static_cast<std::size_t>(n));
  for (R_xlen_t k = 0; k < ne; ++k) {
    const R_xlen_t i = evr[k] - 1;
    const double ti = t1[i];
    long double sa = 0, sb = 0, se = 0;
    for (R_xlen_t j = 0; j < n; ++j) {
      c[j] = 0;
      if (!(st[j] == st[i] && t0[j] < ti && (t1[j] > ti || (t1[j] == ti && ev[j] == 0)))) continue;
      if (eta[j] < eta[i]) {
        c[j] = 1;
        sa += w[j];
      } else if (eta[j] > eta[i]) {
        c[j] = 2;
        sb += w[j];
      } else if (eta[j] == eta[i]) {
        c[j] = 3;
        se += w[j];
      }
    }
    o[i] = o[i] + static_cast<double>(sa);
    o[i + n] = o[i + n] + static_cast<double>(sb);
    o[i + 2 * n] = o[i + 2 * n] + static_cast<double>(se);
    for (R_xlen_t j = 0; j < n; ++j) {
      if (c[j]) o[j + (c[j] - 1) * n] = o[j + (c[j] - 1) * n] + w[i];
    }
  }
  UNPROTECT(1);
  return r;
}

#endif
