// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry points of betaw() (R/betaw.R): the population and the
// individual estimates of beta from arguments checked in R. The sums are
// those of R's sum(), rowSums(), colSums() and mean(), in long double and
// in R's order, so the values are the ones the R code gave.
#include <R.h>
#include <Rinternals.h>

#include <cmath>
#include <vector>

#include "rchk.h"

namespace bbetaw {

// mean(): the long double sum over n, then R's correction pass.
double rmean(const double *x, R_xlen_t n) {
  long double s = 0.0L;
  for (R_xlen_t i = 0; i < n; ++i) s += x[i];
  s /= static_cast<long double>(n);
  if (std::isfinite(static_cast<double>(s))) {
    long double t = 0.0L;
    for (R_xlen_t i = 0; i < n; ++i) t += x[i] - s;
    s += t / static_cast<long double>(n);
  }
  return static_cast<double>(s);
}

SEXP err2(int err, int at) {
  static const char *const nm[] = {"err", "at"};
  SEXP o = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(o, 0, Rf_ScalarInteger(err));
  SET_VECTOR_ELT(o, 1, Rf_ScalarInteger(at));
  o = clab::nlist(o, nm);
  UNPROTECT(1);
  return o;
}

}  // namespace bbetaw

extern "C" {

// .bwpop(): pc, lc, ac the codes (from 1) of population, marker and allele
// (alleles in their sorted order), n the counts; P, L, A the numbers of
// each. list(b, betaw, mb), or list(err, at): err 1 a population with
// fewer than two alleles at marker at, 2 a marker typed in fewer than two
// populations.
SEXP C_clab_r_bwpop(SEXP pc, SEXP lc, SEXP ac, SEXP n, SEXP P, SEXP L, SEXP A) {
  clab::who = "betaw";
  const R_xlen_t N = XLENGTH(n);
  const int np = Rf_asInteger(P), nl = Rf_asInteger(L), na = Rf_asInteger(A);
  const int *ip = INTEGER(pc), *il = INTEGER(lc), *ia = INTEGER(ac);
  const double *y = REAL(n);
  const std::size_t sp = static_cast<std::size_t>(np), sl = static_cast<std::size_t>(nl);
  std::vector<double> num(sp * sl, NA_REAL), den(sl), mb(sl), tot(sp);
  std::vector<long double> cell;
  std::vector<char> seen;
  std::vector<std::size_t> cols;
  for (std::size_t k = 0; k < sl; ++k) {
    // tapply(n[i], list(pop, allele), sum): the alleles seen at the marker
    cell.assign(sp * static_cast<std::size_t>(na), 0.0L);
    seen.assign(static_cast<std::size_t>(na), 0);
    for (R_xlen_t i = 0; i < N; ++i) {
      if (il[i] != static_cast<int>(k) + 1) continue;
      const std::size_t a = static_cast<std::size_t>(ia[i] - 1);
      seen[a] = 1;
      cell[a * sp + static_cast<std::size_t>(ip[i] - 1)] += y[i];
    }
    cols.clear();
    for (std::size_t a = 0; a < static_cast<std::size_t>(na); ++a) {
      if (seen[a]) cols.push_back(a * sp);
    }
    auto at = [&](std::size_t c, std::size_t j) { return static_cast<double>(cell[c + j]); };
    int r = 0;
    for (std::size_t j = 0; j < sp; ++j) {
      long double s = 0.0L;
      for (std::size_t c : cols) s += at(c, j);
      tot[j] = static_cast<double>(s);
      if (tot[j] > 0) ++r;
    }
    for (std::size_t j = 0; j < sp; ++j) {
      if (tot[j] > 0 && tot[j] < 2) return bbetaw::err2(1, static_cast<int>(k) + 1);
    }
    if (r < 2) return bbetaw::err2(2, static_cast<int>(k) + 1);
    // s = colSums(p), sum(s^2), sum(p^2) (p column by column)
    long double ss = 0.0L, pp = 0.0L;
    for (std::size_t c : cols) {
      long double s = 0.0L;
      for (std::size_t j = 0; j < sp; ++j) {
        if (tot[j] > 0) s += at(c, j) / tot[j];
      }
      const double sd = static_cast<double>(s);
      ss += static_cast<long double>(sd) * sd;
    }
    for (std::size_t c : cols) {
      for (std::size_t j = 0; j < sp; ++j) {
        if (!(tot[j] > 0)) continue;
        const double p = at(c, j) / tot[j];
        pp += static_cast<long double>(p) * p;
      }
    }
    mb[k] = (static_cast<double>(ss) - static_cast<double>(pp)) / static_cast<double>(r * (r - 1));
    for (std::size_t j = 0; j < sp; ++j) {
      if (!(tot[j] > 0)) continue;
      long double w = 0.0L;
      for (std::size_t c : cols) w += static_cast<long double>(at(c, j)) * (at(c, j) - 1);
      num[k * sp + j] = static_cast<double>(w) / (tot[j] * (tot[j] - 1)) - mb[k];
    }
    den[k] = 1 - mb[k];
  }
  SEXP b = PROTECT(Rf_allocVector(REALSXP, np));
  for (std::size_t j = 0; j < sp; ++j) {
    long double a = 0.0L, d = 0.0L;
    for (std::size_t k = 0; k < sl; ++k) {
      if (!ISNA(num[k * sp + j])) a += num[k * sp + j];
    }
    for (std::size_t k = 0; k < sl; ++k) {
      if (!ISNA(num[k * sp + j])) d += den[k];
    }
    REAL(b)[j] = static_cast<double>(a) / static_cast<double>(d);
  }
  SEXP m = PROTECT(Rf_allocVector(REALSXP, nl));
  for (std::size_t k = 0; k < sl; ++k) REAL(m)[k] = mb[k];
  static const char *const nm[] = {"b", "betaw", "mb"};
  SEXP o = PROTECT(Rf_allocVector(VECSXP, 3));
  SET_VECTOR_ELT(o, 0, b);
  SET_VECTOR_ELT(o, 1, Rf_ScalarReal(bbetaw::rmean(REAL(b), np)));
  SET_VECTOR_ELT(o, 2, m);
  o = clab::nlist(o, nm);
  UNPROTECT(3);
  return o;
}

// .bwind(): y the dosages less 1 (n x p doubles, no NA). list(beta, mb),
// beta[i, j] = ((p + y_i . y_j) / 2 - sum(mb)) / sum(1 - mb), NA on the
// diagonal.
SEXP C_clab_r_bwind(SEXP y) {
  clab::who = "betaw";
  const int n = Rf_nrows(y), p = Rf_ncols(y);
  const double *x = REAL(y);
  const std::size_t sn = static_cast<std::size_t>(n);
  SEXP mb = PROTECT(Rf_allocVector(REALSXP, p));
  // n * (n - 1) is an integer product in R
  const double nn = static_cast<double>(n * (n - 1));
  for (int j = 0; j < p; ++j) {
    long double c = 0.0L, c2 = 0.0L;
    const double *col = x + static_cast<std::size_t>(j) * sn;
    for (std::size_t i = 0; i < sn; ++i) c += col[i];
    for (std::size_t i = 0; i < sn; ++i) c2 += static_cast<long double>(col[i]) * col[i];
    const double cs = static_cast<double>(c);
    REAL(mb)[j] = (1 + (cs * cs - static_cast<double>(c2)) / nn) / 2;
  }
  long double smb = 0.0L, s1 = 0.0L;
  for (int j = 0; j < p; ++j) smb += REAL(mb)[j];
  for (int j = 0; j < p; ++j) s1 += 1 - REAL(mb)[j];
  const double a = static_cast<double>(smb), d = static_cast<double>(s1);
  SEXP b = PROTECT(Rf_allocMatrix(REALSXP, n, n));
  double *bb = REAL(b);
  for (std::size_t i = 0; i < sn; ++i) {
    for (std::size_t k = 0; k <= i; ++k) {
      double t = 0;  // a sum of products of -1, 0 and 1: exact in any order
      for (int j = 0; j < p; ++j) {
        const std::size_t o = static_cast<std::size_t>(j) * sn;
        t += x[o + i] * x[o + k];
      }
      const double v = i == k ? NA_REAL : ((p + t) / 2 - a) / d;
      bb[k * sn + i] = v;
      bb[i * sn + k] = v;
    }
  }
  static const char *const nm[] = {"beta", "mb"};
  SEXP o = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(o, 0, b);
  SET_VECTOR_ELT(o, 1, mb);
  o = clab::nlist(o, nm);
  UNPROTECT(3);
  return o;
}

}  // extern "C"
