// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Small R entry points whose R wrappers check the arguments: the loops of
// ladrbd() (R/ladrbd.R) and of the proximity imputation of rfimp()
// (R/rfprox.R). Sums are R's sum(): long double, in R's order; rounding
// is R's round(), Rmath's fround(), so the values are the ones the R code
// gave.
#ifndef R_NO_REMAP_RMATH
#define R_NO_REMAP_RMATH
#endif
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>

#include <cmath>
#include <vector>

#include "rchk.h"

extern "C" {

// ladrbd(): the released score after each loss (eta checked positive).
SEXP C_clab_r_ladrbd(SEXP loss, SEXP eta) {
  clab::who = "ladrbd";
  const R_xlen_t n = XLENGTH(loss);
  const double e = Rf_asReal(eta), *l = REAL(loss);
  SEXP rel = PROTECT(Rf_allocVector(REALSXP, n));
  double best = R_PosInf;
  for (R_xlen_t t = 0; t < n; ++t) {
    if (l[t] < best - e) best = e * Rf_fround(l[t] / e, 0.0);
    REAL(rel)[t] = best;
  }
  UNPROTECT(1);
  return rel;
}

// .rfi1(): the missing rows mi (from 1) of a column imputed from the
// observed rows ob (from 1) by the proximities P (n x n): the weighted
// mean of the observed values v, or (fac) the level, among the codes v
// (from 1) of k levels, of the largest summed proximity. list(ok, val):
// ok FALSE where the proximities to the observed rows sum to 0 or less.
SEXP C_clab_r_rfi1(SEXP P, SEXP mi, SEXP ob, SEXP v, SEXP fac, SEXP k) {
  clab::who = "rfimp";
  const R_xlen_t n = Rf_nrows(P), m = XLENGTH(mi), no = XLENGTH(ob);
  const double *p = REAL(P);
  const int *im = INTEGER(mi), *io = INTEGER(ob);
  const bool f = Rf_asLogical(fac) == TRUE;
  const int nk = f ? Rf_asInteger(k) : 0;
  SEXP ok = PROTECT(Rf_allocVector(LGLSXP, m));
  SEXP val = PROTECT(Rf_allocVector(REALSXP, m));
  std::vector<long double> s(static_cast<std::size_t>(nk));
  for (R_xlen_t a = 0; a < m; ++a) {
    const R_xlen_t i = im[a] - 1;
    auto pw = [&](R_xlen_t j) { return p[i + (io[j] - 1) * n]; };
    long double sw = 0.0L;
    for (R_xlen_t j = 0; j < no; ++j) sw += pw(j);
    const double tw = static_cast<double>(sw);
    LOGICAL(ok)[a] = tw > 0;
    REAL(val)[a] = NA_REAL;
    if (!(tw > 0)) continue;
    if (!f) {
      const double *x = REAL(v);
      long double sx = 0.0L;
      for (R_xlen_t j = 0; j < no; ++j) sx += static_cast<long double>(pw(j)) * x[j];
      REAL(val)[a] = static_cast<double>(sx) / tw;
      continue;
    }
    // tapply(pw, factor(v, levels), sum), then which.max()
    const int *c = INTEGER(v);
    for (auto &e : s) e = 0.0L;
    for (R_xlen_t j = 0; j < no; ++j) s[static_cast<std::size_t>(c[j] - 1)] += pw(j);
    int best = 0;
    double bv = static_cast<double>(s[0]);
    for (int q = 1; q < nk; ++q) {
      const double d = static_cast<double>(s[static_cast<std::size_t>(q)]);
      if (d > bv) {
        bv = d;
        best = q;
      }
    }
    REAL(val)[a] = best + 1;
  }
  static const char *const nm[] = {"ok", "val"};
  SEXP o = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(o, 0, ok);
  SET_VECTOR_ELT(o, 1, val);
  o = clab::nlist(o, nm);
  UNPROTECT(3);
  return o;
}

}  // extern "C"
