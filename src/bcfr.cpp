// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry points of the causal forest kernel (cfr.cpp) behind
// cfrst(): R/cfrst.R checks the arguments in its own words; these check
// the shapes again and never call back into the R evaluator.
#include <R.h>
#include <Rinternals.h>

#include <cmath>
#include <cstdint>
#include <vector>

#include "cfr.h"
#include "pqh.h"

// named, not anonymous: the unity build (src/Makevars) puts this file in
// one unit with others
namespace bcfr {

const char *const names[] = {"p", "off", "var", "thr", "lc", "rc", "st", "imp", "reg"};

SEXP ivec(const std::vector<int> &v) {
  SEXP s = PROTECT(Rf_allocVector(INTSXP, static_cast<R_xlen_t>(v.size())));
  for (std::size_t i = 0; i < v.size(); ++i) INTEGER(s)[i] = v[i];
  UNPROTECT(1);
  return s;
}

SEXP dvec(const std::vector<double> &v) {
  SEXP s = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(v.size())));
  for (std::size_t i = 0; i < v.size(); ++i) REAL(s)[i] = v[i];
  UNPROTECT(1);
  return s;
}

// The forest of an R list made by C_clab_r_cfrfit; false when it is not.
bool unlist(SEXP l, cfr::forest &f) {
  if (TYPEOF(l) != VECSXP || Rf_length(l) != 9) return false;
  const int ty[8] = {INTSXP, INTSXP, INTSXP, REALSXP, INTSXP, INTSXP, REALSXP, REALSXP};
  for (int i = 0; i < 8; ++i) {
    if (TYPEOF(VECTOR_ELT(l, i)) != ty[i]) return false;
  }
  if (TYPEOF(VECTOR_ELT(l, 8)) != INTSXP || Rf_length(VECTOR_ELT(l, 8)) != 1) return false;
  if (Rf_length(VECTOR_ELT(l, 0)) != 1) return false;
  f.reg = INTEGER(VECTOR_ELT(l, 8))[0] != 0;
  f.p = INTEGER(VECTOR_ELT(l, 0))[0];
  auto iv = [l](int i) {
    SEXP s = VECTOR_ELT(l, i);
    return std::vector<int>(INTEGER(s), INTEGER(s) + Rf_xlength(s));
  };
  auto dv = [l](int i) {
    SEXP s = VECTOR_ELT(l, i);
    return std::vector<double>(REAL(s), REAL(s) + Rf_xlength(s));
  };
  f.off = iv(1);
  f.var = iv(2);
  f.thr = dv(3);
  f.lc = iv(4);
  f.rc = iv(5);
  f.st = dv(6);
  f.imp = dv(7);
  // the list is the one C_clab_r_cfrfit made in the same cfrst() call
  f.ntree = static_cast<int>(f.off.size()) - 1;
  return true;
}

}  // namespace bcfr

extern "C" {

// x a numeric matrix, y numeric with one value per row, w the same or
// NULL (a regression forest of y), par the numbers ntree, mtry, minnode,
// frac, hon, imb, seed. NULL on bad shapes.
SEXP C_clab_r_cfrfit(SEXP x, SEXP y, SEXP w, SEXP par) {
  const bool reg = Rf_isNull(w);
  if (TYPEOF(x) != REALSXP || !Rf_isMatrix(x) || TYPEOF(y) != REALSXP ||
      (!reg && TYPEOF(w) != REALSXP) || TYPEOF(par) != REALSXP || Rf_length(par) != 7) {
    return R_NilValue;
  }
  const int n = Rf_nrows(x), p = Rf_ncols(x);
  if (Rf_xlength(y) != n || (!reg && Rf_xlength(w) != n)) return R_NilValue;
  const double *q = REAL(par);
  SEXP out = R_NilValue;
  int np = 0;
  {
    cfr::forest f;
    if (cfr::fit(REAL(x), n, p, REAL(y), reg ? nullptr : REAL(w), static_cast<int>(q[0]),
                 static_cast<int>(q[1]), static_cast<int>(q[2]), q[3], q[4] != 0.0, q[5],
                 static_cast<std::uint64_t>(q[6]), reg, f) != 0) {
      return R_NilValue;
    }
    out = PROTECT(Rf_allocVector(VECSXP, 9));
    ++np;
    SET_VECTOR_ELT(out, 0, Rf_ScalarInteger(f.p));
    SET_VECTOR_ELT(out, 1, bcfr::ivec(f.off));
    SET_VECTOR_ELT(out, 2, bcfr::ivec(f.var));
    SET_VECTOR_ELT(out, 3, bcfr::dvec(f.thr));
    SET_VECTOR_ELT(out, 4, bcfr::ivec(f.lc));
    SET_VECTOR_ELT(out, 5, bcfr::ivec(f.rc));
    SET_VECTOR_ELT(out, 6, bcfr::dvec(f.st));
    SET_VECTOR_ELT(out, 7, bcfr::dvec(f.imp));
    SET_VECTOR_ELT(out, 8, Rf_ScalarInteger(f.reg));
  }
  SEXP nm = PROTECT(Rf_allocVector(STRSXP, 9));
  ++np;
  for (int i = 0; i < 9; ++i) SET_STRING_ELT(nm, i, Rf_mkChar(bcfr::names[i]));
  Rf_setAttrib(out, R_NamesSymbol, nm);
  UNPROTECT(np);
  return out;
}

// The effects and variances at the rows of x: an m x 2 matrix; NULL when
// the list is not a forest or x has other columns.
SEXP C_clab_r_cfrprd(SEXP fit, SEXP x) {
  if (TYPEOF(x) != REALSXP || !Rf_isMatrix(x)) return R_NilValue;
  const int m = Rf_nrows(x);
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, m, 2));
  bool ok = false;
  {
    cfr::forest f;
    ok = bcfr::unlist(fit, f) && f.p == Rf_ncols(x);
    if (ok) cfr::predict(f, REAL(x), m, REAL(out), REAL(out) + m);
  }
  UNPROTECT(1);
  return ok ? out : R_NilValue;
}

// .pqhgrow() of ctrhon(): the scores g, the n-row x (double), the
// training rows i (from 1), depth, minnode, the weight cc and N_tr:
// list(node, col, cut, left, right, n, gain) of the tree.
SEXP C_clab_r_pqhgrow(SEXP g, SEXP x, SEXP i, SEXP dep, SEXP mn, SEXP cc, SEXP nt) {
  const int nx = Rf_nrows(x), p = Rf_ncols(x);
  const std::vector<double> gv(REAL(g), REAL(g) + XLENGTH(g)), xv(REAL(x), REAL(x) + XLENGTH(x));
  std::vector<int> ix(INTEGER(i), INTEGER(i) + XLENGTH(i));
  for (int &e : ix) --e;
  pqh::Ht t;
  pqh::hgrow(gv, xv, nx, p, ix, Rf_asInteger(dep), Rf_asInteger(mn), Rf_asReal(cc), Rf_asReal(nt), t);
  const R_xlen_t m = static_cast<R_xlen_t>(t.col.size());
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 7));
  // node, col, left, right and n integer, cut and gain double, as rbind()
  // of the R nodes gave them
  const std::vector<double> *v[] = {nullptr, &t.col, &t.cut, &t.left, &t.right, &t.n, &t.gain};
  const bool in[] = {true, true, false, true, true, true, false};
  for (int k = 0; k < 7; ++k) {
    SEXP s = Rf_allocVector(in[k] ? INTSXP : REALSXP, m);
    SET_VECTOR_ELT(out, k, s);
    for (R_xlen_t r = 0; r < m; ++r) {
      const double e = k == 0 ? static_cast<double>(r + 1) : (*v[k])[static_cast<std::size_t>(r)];
      if (in[k]) {
        INTEGER(s)[r] = std::isnan(e) ? NA_INTEGER : static_cast<int>(e);
      } else {
        REAL(s)[r] = std::isnan(e) ? NA_REAL : e;
      }
    }
  }
  SEXP nm = PROTECT(Rf_allocVector(STRSXP, 7));
  const char *const nms[] = {"node", "col", "cut", "left", "right", "n", "gain"};
  for (int k = 0; k < 7; ++k) SET_STRING_ELT(nm, k, Rf_mkChar(nms[k]));
  Rf_setAttrib(out, R_NamesSymbol, nm);
  UNPROTECT(2);
  return out;
}

// .pqhleaf() of ctrhon(): the node (from 1) each row of the double
// matrix x reaches in the tree columns col, cut, left and right (double);
// NA where a missing value stops it.
SEXP C_clab_r_pqhleaf(SEXP col, SEXP cut, SEXP left, SEXP right, SEXP x) {
  const int nx = Rf_nrows(x);
  SEXP out = PROTECT(Rf_allocVector(INTSXP, nx));
  for (int i = 0; i < nx; ++i) {
    const int a = pqh::hleaf(REAL(col), REAL(cut), REAL(left), REAL(right), REAL(x), nx, i);
    INTEGER(out)[i] = a > 0 ? a : NA_INTEGER;
  }
  UNPROTECT(1);
  return out;
}

}  // extern "C"
