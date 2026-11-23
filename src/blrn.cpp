// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// The R entry points of the learners of lrn.h. The R wrappers (R/lrn*.R)
// have checked every argument and coded the classes 0..K-1; each entry
// here calls one kernel and builds the R result. The result of a kernel
// lives in an object owned by an external pointer, so that R frees it when
// an allocation of the R result fails and R jumps.
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

#include "crimlab.h"
#include "kutil.h"
#include "lrn.h"
#include "rchk.h"

namespace blrn {

template <class T>
void fin(SEXP e) {
  delete static_cast<T *>(R_ExternalPtrAddr(e));
  R_ClearExternalPtr(e);
}
// A T that R owns: protected (np counts it) and freed by its finalizer.
template <class T>
T *held(int *np) {
  SEXP e = PROTECT(R_MakeExternalPtr(nullptr, R_NilValue, R_NilValue));
  ++*np;
  R_RegisterCFinalizerEx(e, fin<T>, TRUE);
  T *p = new T();
  R_SetExternalPtrAddr(e, p);
  return p;
}

SEXP dv(const std::vector<double> &v, int *np) {
  SEXP r = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(v.size())));
  ++*np;
  if (!v.empty()) std::memcpy(REAL(r), v.data(), v.size() * sizeof(double));
  return r;
}
// add: 1 to turn indices from 0 into indices from 1
SEXP iv(const std::vector<int> &v, int add, int *np) {
  SEXP r = PROTECT(Rf_allocVector(INTSXP, static_cast<R_xlen_t>(v.size())));
  ++*np;
  for (std::size_t i = 0; i < v.size(); ++i) INTEGER(r)[i] = v[i] + add;
  return r;
}
SEXP dm(const std::vector<double> &v, int nr, int nc, int *np) {
  SEXP r = PROTECT(Rf_allocMatrix(REALSXP, nr, nc));
  ++*np;
  if (!v.empty()) std::memcpy(REAL(r), v.data(), v.size() * sizeof(double));
  return r;
}
SEXP lst(int n, const char *const *nm, int *np) {
  SEXP r = PROTECT(Rf_allocVector(VECSXP, n));
  SEXP k = PROTECT(Rf_allocVector(STRSXP, n));
  *np += 2;
  for (int i = 0; i < n; ++i) SET_STRING_ELT(k, i, Rf_mkChar(nm[i]));
  Rf_setAttrib(r, R_NamesSymbol, k);
  return r;
}
inline int i1(SEXP x) { return Rf_asInteger(x); }
inline double d1(SEXP x) { return Rf_asReal(x); }
inline const double *dp(SEXP x) { return Rf_isNull(x) ? nullptr : REAL_RO(x); }
inline const int *ip(SEXP x) { return Rf_isNull(x) ? nullptr : INTEGER_RO(x); }
inline int nr(SEXP x) { return Rf_nrows(x); }
inline int nc(SEXP x) { return Rf_ncols(x); }
// a vector of indices from 1 as indices from 0
inline std::vector<int> z0(SEXP x) {
  std::vector<int> v(static_cast<std::size_t>(XLENGTH(x)));
  for (std::size_t i = 0; i < v.size(); ++i) v[i] = INTEGER_RO(x)[i] - 1;
  return v;
}

}  // namespace blrn

extern "C" {

// x: double matrix; ncat: the levels of each column; reg: flag; y: the
// classes 0..K-1 (integer) or the outcome (double); ctl: minsplit, minb,
// maxdepth, maxcat; fold: NULL or integers 0..nf-1
SEXP C_clab_r_cartr(SEXP x, SEXP ncat, SEXP reg, SEXP y, SEXP K, SEXP w, SEXP prior, SEXP loss, SEXP crit, SEXP ctl,
                    SEXP cp, SEXP fold, SEXP nf) {
  using namespace blrn;
  clab::who = "cartr";
  int np = 0;
  const int rg = i1(reg);
  const int *c = INTEGER_RO(ctl);
  const lrx::CartIn in = {REAL_RO(x), nr(x), nc(x), INTEGER_RO(ncat), rg, i1(K), rg ? nullptr : INTEGER_RO(y),
                          rg ? REAL_RO(y) : nullptr, REAL_RO(w), dp(prior), dp(loss), i1(crit), c[0], c[1], c[2], c[3],
                          d1(cp), i1(nf), ip(fold)};
  lrx::CartOut *o = held<lrx::CartOut>(&np);
  clab::kchk(lrx::cart(in, *o), nullptr);
  static const char *const nm[] = {"id", "var", "cut", "rgt", "n", "wt", "risk", "cmpl", "gain", "yval", "cnt",
                                   "cp", "nsplit", "rel", "xerr", "xstd", "cat", "cs"};
  SEXP r = lst(18, nm, &np);
  const int nn = static_cast<int>(o->id.size()), S = rg ? 3 : in.K;
  // cnt: one row per node (the kernel keeps the sums of a node together)
  std::vector<double> ct(o->cnt.size());
  for (int i = 0; i < nn; ++i) {
    for (int k = 0; k < S; ++k) ct[static_cast<std::size_t>(k) * nn + i] = o->cnt[static_cast<std::size_t>(i) * S + k];
  }
  SET_VECTOR_ELT(r, 0, dv(o->id, &np));
  SET_VECTOR_ELT(r, 1, iv(o->var, 1, &np));
  SET_VECTOR_ELT(r, 2, dv(o->cut, &np));
  SET_VECTOR_ELT(r, 3, iv(o->rgt, 1, &np));
  SET_VECTOR_ELT(r, 4, iv(o->n, 0, &np));
  SET_VECTOR_ELT(r, 5, dv(o->wt, &np));
  SET_VECTOR_ELT(r, 6, dv(o->risk, &np));
  SET_VECTOR_ELT(r, 7, dv(o->cmpl, &np));
  SET_VECTOR_ELT(r, 8, dv(o->gain, &np));
  SET_VECTOR_ELT(r, 9, dv(o->yval, &np));
  SET_VECTOR_ELT(r, 10, dm(ct, nn, S, &np));
  SET_VECTOR_ELT(r, 11, dv(o->cp, &np));
  SET_VECTOR_ELT(r, 12, iv(o->nsplit, 0, &np));
  SET_VECTOR_ELT(r, 13, dv(o->rel, &np));
  SET_VECTOR_ELT(r, 14, dv(o->xerr, &np));
  SET_VECTOR_ELT(r, 15, dv(o->xstd, &np));
  SET_VECTOR_ELT(r, 16, iv(o->cat, 1, &np));
  SET_VECTOR_ELT(r, 17, iv(o->cs, 0, &np));
  UNPROTECT(np);
  return r;
}

// The node (from 1) each row of x reaches: var from 1 (0: a leaf), cat
// from 1 (0: a numeric split), rgt from 1.
SEXP C_clab_r_cartp(SEXP x, SEXP ncat, SEXP var, SEXP cut, SEXP cat, SEXP cs, SEXP rgt, SEXP cmpl, SEXP cp) {
  clab::who = "cartr";
  const int n = Rf_nrows(x), nn = static_cast<int>(XLENGTH(var));
  const std::vector<int> v = blrn::z0(var), r = blrn::z0(rgt), c = blrn::z0(cat);
  std::vector<int> at(static_cast<std::size_t>(n));
  lrx::cartrun(REAL_RO(x), n, INTEGER_RO(ncat), nn, v.data(), REAL_RO(cut), c.data(), INTEGER_RO(cs), r.data(),
               REAL_RO(cmpl), Rf_asReal(cp), at.data());
  int np = 0;
  SEXP o = blrn::iv(at, 1, &np);
  UNPROTECT(np);
  return o;
}

}  // extern "C"

extern "C" {

// n rows dealt into k folds from seed, as suplrn() deals them
// (clab_kfold()): the fold of each row, from 0.
SEXP C_clab_r_lrnfold(SEXP n, SEXP k, SEXP seed) {
  clab::who = "cartr";
  const int nn = Rf_asInteger(n);
  SEXP f = PROTECT(Rf_allocVector(INTSXP, nn));
  int *iw = reinterpret_cast<int *>(R_alloc(static_cast<std::size_t>(nn) + 1, sizeof(int)));
  clab::kchk(clab_kfold(nn, Rf_asInteger(k), static_cast<unsigned int>(std::fmod(Rf_asReal(seed), 4294967296.0)),
                        INTEGER(f), iw),
             nullptr);
  UNPROTECT(1);
  return f;
}

}  // extern "C"
