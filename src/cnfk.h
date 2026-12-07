// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The conformal quantiles of R/cnfprd.R: the k-th smallest score of a
// cell (Inf past the end, -Inf at 0), k from (n + 1) (1 - a) guarded
// against representation error as .cfk() did. Included from bapx.cpp.
#ifndef CLAB_CNFK_H
#define CLAB_CNFK_H

#include <R.h>
#include <Rinternals.h>

#include <algorithm>
#include <cmath>
#include <vector>

namespace cnfk {
inline double kth(std::vector<double> &v, double t, bool up) {
  const double k = up ? std::ceil(t - 1e-9) : std::floor(t + 1e-9);
  if (k > static_cast<double>(v.size())) return R_PosInf;
  if (k < 1) return R_NegInf;
  auto it = v.begin() + static_cast<std::ptrdiff_t>(k) - 1;
  std::nth_element(v.begin(), it, v.end());
  return *it;
}
}  // namespace cnfk

// s the scores, cell the cell of each score (1..nc, else left out), a
// the miscoverage: list(q, n), one per cell.
extern "C" SEXP C_clab_r_cfqg(SEXP s_, SEXP cell_, SEXP nc_, SEXP a_) {
  const R_xlen_t n = XLENGTH(s_);
  const double *s = REAL(s_);
  const int *cell = INTEGER(cell_);
  const int nc = Rf_asInteger(nc_);
  const double a = Rf_asReal(a_);
  std::vector<std::vector<double>> v(static_cast<std::size_t>(nc));
  for (R_xlen_t i = 0; i < n; ++i) {
    if (cell[i] >= 1 && cell[i] <= nc) v[static_cast<std::size_t>(cell[i] - 1)].push_back(s[i]);
  }
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 2));
  double *q = REAL(SET_VECTOR_ELT(r, 0, Rf_allocVector(REALSXP, nc)));
  double *cnt = REAL(SET_VECTOR_ELT(r, 1, Rf_allocVector(REALSXP, nc)));
  for (int c = 0; c < nc; ++c) {
    std::vector<double> &w = v[static_cast<std::size_t>(c)];
    cnt[c] = static_cast<double>(w.size());
    q[c] = cnfk::kth(w, (cnt[c] + 1) * (1 - a), true);
  }
  UNPROTECT(1);
  return r;
}

// CV+: s the scores, fold (from 1) and gc the group of each calibration
// row, gn the group of each new row, pnew the m x K fold forecasts, a the
// miscoverage: list(lo, hi).
extern "C" SEXP C_clab_r_cfcvp(SEXP s_, SEXP fold_, SEXP gc_, SEXP gn_, SEXP pnew_, SEXP a_) {
  const R_xlen_t n = XLENGTH(s_);
  const int m = Rf_nrows(pnew_);
  const double *s = REAL(s_), *p = REAL(pnew_);
  const int *fold = INTEGER(fold_), *gc = INTEGER(gc_), *gn = INTEGER(gn_);
  const double a = Rf_asReal(a_);
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 2));
  double *lo = REAL(SET_VECTOR_ELT(r, 0, Rf_allocVector(REALSXP, m)));
  double *hi = REAL(SET_VECTOR_ELT(r, 1, Rf_allocVector(REALSXP, m)));
  std::vector<double> dn, up;
  for (int j = 0; j < m; ++j) {
    dn.clear();
    up.clear();
    for (R_xlen_t i = 0; i < n; ++i) {
      if (gc[i] != gn[j]) continue;
      const double mu = p[j + static_cast<R_xlen_t>(fold[i] - 1) * m];
      dn.push_back(mu - s[i]);
      up.push_back(mu + s[i]);
    }
    const double nj = static_cast<double>(dn.size());
    lo[j] = cnfk::kth(dn, a * (nj + 1), false);
    hi[j] = cnfk::kth(up, (1 - a) * (nj + 1), true);
  }
  UNPROTECT(1);
  return r;
}

#endif
