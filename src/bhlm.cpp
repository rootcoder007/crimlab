// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry point of the random intercept (src/hlm.cpp, hlm.h). The R
// wrapper (R/hlm.R) parses the formula and builds the model matrix, which is
// R's work; this hands the numbers to the kernel that clab_jrun() calls too and
// returns them as a list.
#include "bcol.h"
#include "rchk.h"

#include <cmath>
#include <string>
#include <vector>

#include "hlm.h"

extern "C" {

SEXP C_clab_r_hlmfit(SEXP y, SEXP x, SEXP grp, SEXP remlflag) {
  clab::who = "hlmfit";
  const R_xlen_t n = XLENGTH(y);
  if (XLENGTH(grp) != n) {
    clab::fail("`y` and the grouping factor differ in length.");
  }
  SEXP xm = PROTECT(Rf_coerceVector(x, REALSXP));
  const int p = Rf_ncols(xm);
  const R_xlen_t ng = XLENGTH(Rf_getAttrib(grp, R_LevelsSymbol));
  if (p < 1 || ng < 1) {
    clab::fail("the model needs at least one fixed effect and one group.");
  }
  std::vector<int> g(static_cast<std::size_t>(n));
  for (R_xlen_t i = 0; i < n; ++i) {
    const int v = INTEGER(grp)[i];
    if (v == NA_INTEGER) clab::fail("the grouping factor has a missing value.");
    g[static_cast<std::size_t>(i)] = v - 1;
  }
  const bool reml = Rf_asLogical(remlflag) == TRUE;
  const hlm::fit f = hlm::reml(REAL(y), REAL(xm), static_cast<std::size_t>(n),
                               static_cast<std::size_t>(p), g.data(),
                               static_cast<std::size_t>(ng), reml);
  if (!f.ok) {
    if (f.why == 1) {
      SEXP dn = Rf_getAttrib(xm, R_DimNamesSymbol);
      SEXP cn0 = Rf_isNull(dn) ? R_NilValue : VECTOR_ELT(dn, 1);
      std::string s;
      for (std::size_t j : f.alias) {
        if (!s.empty()) s += ", ";
        s += Rf_isNull(cn0) ? "x" + std::to_string(j + 1)
                            : std::string(Rf_translateCharUTF8(STRING_ELT(cn0, static_cast<R_xlen_t>(j))));
      }
      if (s.empty()) s = "(all)";
      clab::fail("column(s) %s of the design: constant, or a combination of "
                 "the others.", s.c_str());
    }
    if (f.why == 5) {
      clab::fail("the response and the columns of the design must be finite "
                 "numbers.");
    }
    if (f.why == 2) {
      clab::fail("the grouping needs at least two groups and fewer groups "
                 "than rows: with one row in every group sigma_b and sigma_e "
                 "are not separately identified.");
    }
    if (f.why == 3) {
      clab::fail("the variance ratio sigma_b^2 / sigma_e^2 is above 1e40: "
                 "the groups leave no variation within them to estimate.");
    }
    clab::fail("no variance ratio could be estimated from the design.");
  }

  SEXP b = PROTECT(Rf_allocVector(REALSXP, p));
  SEXP s = PROTECT(Rf_allocVector(REALSXP, p));
  for (int i = 0; i < p; ++i) {
    REAL(b)[i] = f.beta[static_cast<std::size_t>(i)];
    REAL(s)[i] = f.se[static_cast<std::size_t>(i)];
  }
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 6));
  SET_VECTOR_ELT(out, 0, b);
  SET_VECTOR_ELT(out, 1, s);
  SET_VECTOR_ELT(out, 2, Rf_ScalarReal(f.lambda));
  SET_VECTOR_ELT(out, 3, Rf_ScalarReal(f.sigma2));
  SET_VECTOR_ELT(out, 4, Rf_ScalarReal(f.loglik));

  SEXP nm = PROTECT(Rf_allocVector(STRSXP, 5));
  SET_STRING_ELT(nm, 0, Rf_mkChar("coefficients"));
  SET_STRING_ELT(nm, 1, Rf_mkChar("se"));
  SET_STRING_ELT(nm, 2, Rf_mkChar("lambda"));
  SET_STRING_ELT(nm, 3, Rf_mkChar("sigma2"));
  SET_STRING_ELT(nm, 4, Rf_mkChar("logLik"));
  Rf_setAttrib(out, R_NamesSymbol, nm);

  SEXP cn = PROTECT(Rf_allocVector(STRSXP, p));
  SEXP cm = Rf_getAttrib(xm, R_DimNamesSymbol);
  if (!Rf_isNull(cm)) {
    SEXP c2 = VECTOR_ELT(cm, 1);
    if (!Rf_isNull(c2)) {
      for (int i = 0; i < p; ++i) SET_STRING_ELT(cn, i, STRING_ELT(c2, i));
      Rf_setAttrib(b, R_NamesSymbol, cn);
      Rf_setAttrib(s, R_NamesSymbol, cn);
    }
  }

  UNPROTECT(6);
  return out;
}

} // extern "C"
