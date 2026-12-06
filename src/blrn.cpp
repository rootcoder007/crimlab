// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry points of the learners of lrn.h. The R wrappers (R/lrn*.R)
// have checked every argument and coded the classes 0..K-1; each entry
// here calls one kernel and builds the R result. The result of a kernel
// lives in an object owned by an external pointer, so that R frees it when
// an allocation of the R result fails and R jumps.
#include <algorithm>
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

// .bartcr(): the class probabilities of bartfx(fam = "multinom") from the
// K - 1 continuation-ratio draws q (matrices of one shape): class j is q[j]
// times what the classes before it left, the last class what is left.
// Each result keeps the attributes of its draw matrix (the last those of
// q[K - 1]); names are lev.
SEXP C_clab_r_bartcr(SEXP q, SEXP lev) {
  const R_xlen_t K = XLENGTH(lev), n = XLENGTH(VECTOR_ELT(q, 0));
  SEXP p = PROTECT(Rf_allocVector(VECSXP, K));
  std::vector<double> rest(static_cast<std::size_t>(n), 1.0);
  for (R_xlen_t j = 0; j + 1 < K; ++j) {
    SEXP qj = VECTOR_ELT(q, j);
    SEXP pj = Rf_duplicate(qj);
    SET_VECTOR_ELT(p, j, pj);
    const double *a = REAL(qj);
    double *b = REAL(pj);
    for (R_xlen_t i = 0; i < n; ++i) {
      b[i] = a[i] * rest[static_cast<std::size_t>(i)];
      rest[static_cast<std::size_t>(i)] = rest[static_cast<std::size_t>(i)] * (1 - a[i]);
    }
  }
  SEXP pk = Rf_duplicate(VECTOR_ELT(q, K - 2));
  SET_VECTOR_ELT(p, K - 1, pk);
  std::copy(rest.begin(), rest.end(), REAL(pk));
  Rf_setAttrib(p, R_NamesSymbol, lev);
  UNPROTECT(1);
  return p;
}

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
  lrx::CartIn in = {REAL_RO(x), nr(x), nc(x), INTEGER_RO(ncat), rg, i1(K), rg ? nullptr : INTEGER_RO(y),
                    rg ? REAL_RO(y) : nullptr, REAL_RO(w), dp(prior), dp(loss), i1(crit), c[0], c[1], c[2], c[3],
                    d1(cp), i1(nf), ip(fold)};
  if (Rf_length(ctl) >= 5) in.sur = c[4];  // ctl[4]: the surrogates per split
  lrx::CartOut *o = held<lrx::CartOut>(&np);
  clab::kchk(lrx::cart(in, *o), nullptr);
  static const char *const nm[] = {"id", "var", "cut", "rgt", "n", "wt", "risk", "cmpl", "gain", "yval", "cnt",
                                   "cp", "nsplit", "rel", "xerr", "xstd", "cat", "cs",
                                   "soff", "svar", "scut", "sdir", "sagr", "maj", "scat", "scs"};
  SEXP r = lst(in.sur > 0 ? 26 : 18, nm, &np);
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
  if (in.sur > 0) {
    // surrogates as the kernel keeps them: indices from 0
    SET_VECTOR_ELT(r, 18, iv(o->soff, 0, &np));
    SET_VECTOR_ELT(r, 19, iv(o->svar, 0, &np));
    SET_VECTOR_ELT(r, 20, dv(o->scut, &np));
    SET_VECTOR_ELT(r, 21, iv(o->sdir, 0, &np));
    SET_VECTOR_ELT(r, 22, dv(o->sagr, &np));
    SET_VECTOR_ELT(r, 23, iv(o->maj, 0, &np));
    SET_VECTOR_ELT(r, 24, iv(o->scat, 0, &np));
    SET_VECTOR_ELT(r, 25, iv(o->scs, 0, &np));
  }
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

// cartrun() with surrogates for missing values: s a list of soff, svar,
// scut, sdir, maj, scat, scs (indices from 0)
SEXP C_clab_r_cartps(SEXP x, SEXP ncat, SEXP var, SEXP cut, SEXP cat, SEXP cs, SEXP rgt, SEXP cmpl, SEXP cp, SEXP s) {
  clab::who = "cartr";
  const int n = Rf_nrows(x), nn = static_cast<int>(XLENGTH(var));
  const std::vector<int> v = blrn::z0(var), r = blrn::z0(rgt), c = blrn::z0(cat);
  std::vector<int> at(static_cast<std::size_t>(n));
  lrx::cartruns(REAL_RO(x), n, INTEGER_RO(ncat), nn, v.data(), REAL_RO(cut), c.data(), INTEGER_RO(cs), r.data(),
                REAL_RO(cmpl), Rf_asReal(cp), INTEGER_RO(VECTOR_ELT(s, 0)), INTEGER_RO(VECTOR_ELT(s, 1)),
                REAL_RO(VECTOR_ELT(s, 2)), INTEGER_RO(VECTOR_ELT(s, 3)), INTEGER_RO(VECTOR_ELT(s, 4)),
                INTEGER_RO(VECTOR_ELT(s, 5)), INTEGER_RO(VECTOR_ELT(s, 6)), at.data());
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

extern "C" {

// rfcls(): y the classes 0..K-1; w NULL or the chances; nbag one size per
// class (strat) or one size; ctl: repl, ntree, mtry, minnode, maxcat, imp,
// keep; xt NULL or the rows to forecast. The model keeps the kernel's
// indices (from 0).
SEXP C_clab_r_rfcls(SEXP x, SEXP ncat, SEXP y, SEXP K, SEXP w, SEXP strat, SEXP nbag, SEXP ctl, SEXP seed, SEXP xt) {
  using namespace blrn;
  clab::who = "rfcls";
  int np = 0;
  const int *c = INTEGER_RO(ctl);
  const int n = nr(x), p = nc(x), k = i1(K), nt = Rf_isNull(xt) ? 0 : nr(xt);
  const lrx::RfIn in = {REAL_RO(x), n, p, INTEGER_RO(ncat), k, INTEGER_RO(y), dp(w), i1(strat), INTEGER_RO(nbag),
                        c[0], c[1], c[2], c[3], c[4], c[5], c[6],
                        static_cast<unsigned int>(std::fmod(d1(seed), 4294967296.0)), dp(xt), nt};
  lrx::RfOut *o = held<lrx::RfOut>(&np);
  clab::kchk(lrx::rfcls(in, *o), nullptr);
  static const char *const nm[] = {"vote", "noob", "pvote", "imp", "mdl", "inb"};
  SEXP r = lst(6, nm, &np);
  if (c[6]) SET_VECTOR_ELT(r, 5, iv(o->inb, 0, &np));
  SET_VECTOR_ELT(r, 0, dm(o->vote, n, k, &np));
  SET_VECTOR_ELT(r, 1, iv(o->noob, 0, &np));
  SET_VECTOR_ELT(r, 2, dm(o->pvote, nt, k, &np));
  if (c[5]) SET_VECTOR_ELT(r, 3, dm(o->imp, p, k + 1, &np));
  if (c[6]) {
    static const char *const mn[] = {"off", "var", "cut", "cat", "cs", "rgt", "lc"};
    SEXP m = lst(7, mn, &np);
    SET_VECTOR_ELT(m, 0, iv(o->m.off, 0, &np));
    SET_VECTOR_ELT(m, 1, iv(o->m.var, 0, &np));
    SET_VECTOR_ELT(m, 2, dv(o->m.cut, &np));
    SET_VECTOR_ELT(m, 3, iv(o->m.cat, 0, &np));
    SET_VECTOR_ELT(m, 4, iv(o->m.cs, 0, &np));
    SET_VECTOR_ELT(m, 5, iv(o->m.rgt, 0, &np));
    SET_VECTOR_ELT(m, 6, iv(o->m.lc, 0, &np));
    SET_VECTOR_ELT(r, 4, m);
  }
  UNPROTECT(np);
  return r;
}

// The vote shares of a stored forest at the rows of x.
SEXP C_clab_r_rfclp(SEXP x, SEXP ncat, SEXP K, SEXP off, SEXP var, SEXP cut, SEXP cat, SEXP cs, SEXP rgt, SEXP lc) {
  clab::who = "rfcls";
  const int n = Rf_nrows(x), k = Rf_asInteger(K);
  SEXP v = PROTECT(Rf_allocMatrix(REALSXP, n, k));
  lrx::rfrun(REAL_RO(x), n, INTEGER_RO(ncat), k, static_cast<int>(XLENGTH(off)) - 1, INTEGER_RO(off), INTEGER_RO(var),
             REAL_RO(cut), INTEGER_RO(cat), INTEGER_RO(cs), INTEGER_RO(rgt), INTEGER_RO(lc), REAL(v));
  UNPROTECT(1);
  return v;
}

}  // extern "C"

extern "C" {

// sgbst(): dist 0..5; y double (0/1 for the classes); w the case weights;
// ctl: ntree, nsplit, minnode, maxcat; fold NULL or 0..nf-1. With nf > 0
// only the cross-validated path `cv`.
SEXP C_clab_r_sgbst(SEXP x, SEXP ncat, SEXP dist, SEXP alpha, SEXP y, SEXP w, SEXP ctl, SEXP shr, SEXP bag, SEXP seed,
                    SEXP fold, SEXP nf) {
  using namespace blrn;
  clab::who = "sgbst";
  int np = 0;
  const int *c = INTEGER_RO(ctl);
  const int n = nr(x), p = nc(x);
  lrx::BstIn in = {REAL_RO(x), n, p, INTEGER_RO(ncat), i1(dist), d1(alpha), REAL_RO(y), REAL_RO(w), c[0], c[1], c[2],
                   c[3], d1(shr), d1(bag), static_cast<unsigned int>(std::fmod(d1(seed), 4294967296.0)), i1(nf),
                   ip(fold)};
  // dist 6: y the class codes 0..K-1, K one more than the largest
  for (int i = 0; in.dist == 6 && i < n; ++i) in.K = std::max(in.K, static_cast<int>(in.y[i]) + 1);
  lrx::BstOut *o = held<lrx::BstOut>(&np);
  clab::kchk(lrx::sgbst(in, *o), nullptr);
  static const char *const nm[] = {"f0", "fit", "dev", "cv", "infl", "mdl"};
  SEXP r = lst(6, nm, &np);
  SET_VECTOR_ELT(r, 0, in.dist == 6 ? dv(o->f0k, &np) : Rf_ScalarReal(o->f0));
  SET_VECTOR_ELT(r, 1, dv(o->fit, &np));
  SET_VECTOR_ELT(r, 2, dv(o->dev, &np));
  SET_VECTOR_ELT(r, 3, dv(o->cv, &np));
  SET_VECTOR_ELT(r, 4, dv(o->infl, &np));
  static const char *const mn[] = {"off", "var", "cut", "cat", "cs", "lft", "rgt", "val"};
  SEXP m = lst(8, mn, &np);
  SET_VECTOR_ELT(m, 0, iv(o->m.off, 0, &np));
  SET_VECTOR_ELT(m, 1, iv(o->m.var, 0, &np));
  SET_VECTOR_ELT(m, 2, dv(o->m.cut, &np));
  SET_VECTOR_ELT(m, 3, iv(o->m.cat, 0, &np));
  SET_VECTOR_ELT(m, 4, iv(o->m.cs, 0, &np));
  SET_VECTOR_ELT(m, 5, iv(o->m.lft, 0, &np));
  SET_VECTOR_ELT(m, 6, iv(o->m.rgt, 0, &np));
  SET_VECTOR_ELT(m, 7, dv(o->m.val, &np));
  SET_VECTOR_ELT(r, 5, m);
  UNPROTECT(np);
  return r;
}

// F at the rows of x from the first ntree trees of a stored ensemble.
SEXP C_clab_r_sgbsp(SEXP x, SEXP ncat, SEXP f0, SEXP ntree, SEXP off, SEXP var, SEXP cut, SEXP cat, SEXP cs, SEXP lft,
                    SEXP rgt, SEXP val) {
  clab::who = "sgbst";
  const int n = Rf_nrows(x);
  SEXP f = PROTECT(Rf_allocVector(REALSXP, n));
  lrx::bstrun(REAL_RO(x), n, INTEGER_RO(ncat), Rf_asReal(f0), Rf_asInteger(ntree), INTEGER_RO(off), INTEGER_RO(var),
              REAL_RO(cut), INTEGER_RO(cat), INTEGER_RO(cs), INTEGER_RO(lft), INTEGER_RO(rgt), REAL_RO(val), REAL(f));
  UNPROTECT(1);
  return f;
}

}  // extern "C"

extern "C" {

// svmfit(): y -1/1 (integer), c the bound of each row; ctl: maxit
SEXP C_clab_r_svmfit(SEXP x, SEXP y, SEXP c, SEXP gamma, SEXP eps, SEXP maxit) {
  using namespace blrn;
  clab::who = "svmfit";
  int np = 0;
  const lrx::SvmIn in = {REAL_RO(x), nr(x), nc(x), INTEGER_RO(y), REAL_RO(c), d1(gamma), d1(eps), i1(maxit)};
  lrx::SvmOut *o = held<lrx::SvmOut>(&np);
  clab::kchk(lrx::svmfit(in, *o), nullptr);
  static const char *const nm[] = {"rho", "obj", "iter", "conv", "sv", "coef", "dec"};
  SEXP r = lst(7, nm, &np);
  SET_VECTOR_ELT(r, 0, Rf_ScalarReal(o->rho));
  SET_VECTOR_ELT(r, 1, Rf_ScalarReal(o->obj));
  SET_VECTOR_ELT(r, 2, Rf_ScalarInteger(o->iter));
  SET_VECTOR_ELT(r, 3, Rf_ScalarLogical(o->conv));
  SET_VECTOR_ELT(r, 4, iv(o->sv, 1, &np));
  SET_VECTOR_ELT(r, 5, dv(o->coef, &np));
  SET_VECTOR_ELT(r, 6, dv(o->dec, &np));
  UNPROTECT(np);
  return r;
}

// the decision values at z; sv from 1
SEXP C_clab_r_svmp(SEXP x, SEXP sv, SEXP coef, SEXP rho, SEXP gamma, SEXP z) {
  clab::who = "svmfit";
  const std::vector<int> s = blrn::z0(sv);
  SEXP d = PROTECT(Rf_allocVector(REALSXP, Rf_nrows(z)));
  lrx::svmrun(REAL_RO(x), Rf_nrows(x), Rf_ncols(x), s.data(), static_cast<int>(s.size()), REAL_RO(coef), Rf_asReal(rho),
              Rf_asReal(gamma), REAL_RO(z), Rf_nrows(z), REAL(d));
  UNPROTECT(1);
  return d;
}

// mlpfit(): ctl: h, ent, maxit; tol: abstol, reltol
SEXP C_clab_r_mlpfit(SEXP x, SEXP y, SEXP w, SEXP w0, SEXP ctl, SEXP decay, SEXP tol) {
  using namespace blrn;
  clab::who = "mlpfit";
  int np = 0;
  const int *c = INTEGER_RO(ctl);
  const lrx::MlpIn in = {REAL_RO(x), nr(x), nc(x), c[0], c[1], REAL_RO(y), REAL_RO(w), REAL_RO(w0), d1(decay), c[2],
                         REAL_RO(tol)[0], REAL_RO(tol)[1], c[3]};
  lrx::MlpOut *o = held<lrx::MlpOut>(&np);
  clab::kchk(lrx::mlpfit(in, *o), nullptr);
  static const char *const nm[] = {"wts", "fit", "value", "iter", "conv", "fin", "note"};
  SEXP r = lst(7, nm, &np);
  SET_VECTOR_ELT(r, 0, dv(o->wts, &np));
  SET_VECTOR_ELT(r, 1, dv(o->fit, &np));
  SET_VECTOR_ELT(r, 2, Rf_ScalarReal(o->value));
  SET_VECTOR_ELT(r, 3, Rf_ScalarInteger(o->iter));
  SET_VECTOR_ELT(r, 4, Rf_ScalarLogical(o->conv));
  SET_VECTOR_ELT(r, 5, Rf_ScalarInteger(o->fin));
  SET_VECTOR_ELT(r, 6, o->note ? Rf_mkString(o->note) : Rf_allocVector(STRSXP, 0));
  UNPROTECT(np);
  return r;
}

SEXP C_clab_r_mlpp(SEXP p, SEXP h, SEXP ent, SEXP w, SEXP z) {
  clab::who = "mlpfit";
  SEXP f = PROTECT(Rf_allocVector(REALSXP, Rf_nrows(z)));
  lrx::mlprun(Rf_asInteger(p), Rf_asInteger(h), Rf_asInteger(ent), REAL_RO(w), REAL_RO(z), Rf_nrows(z), REAL(f));
  UNPROTECT(1);
  return f;
}

// bartfx(): ctl: bin, ntree, ndpost, nskip, numcut; par: base, power, k,
// nu, q, sigest; xt NULL or the rows to forecast
SEXP C_clab_r_bartfx(SEXP x, SEXP y, SEXP w, SEXP ctl, SEXP par, SEXP seed, SEXP xt) {
  using namespace blrn;
  clab::who = "bartfx";
  int np = 0;
  const int *c = INTEGER_RO(ctl);
  const double *a = REAL_RO(par);
  const int n = nr(x), nt = Rf_isNull(xt) ? 0 : nr(xt);
  lrx::BartIn in = {REAL_RO(x), n, nc(x), REAL_RO(y), REAL_RO(w), c[0], c[1], c[2], c[3], c[4], a[0], a[1], a[2],
                    a[3], a[4], a[5], static_cast<unsigned int>(std::fmod(d1(seed), 4294967296.0)), dp(xt), nt};
  // par[6], par[7] when given: the probabilities of a change and a swap
  if (Rf_length(par) >= 8) {
    in.pchg = a[6];
    in.pswp = a[7];
  }
  lrx::BartOut *o = held<lrx::BartOut>(&np);
  clab::kchk(lrx::bartfx(in, *o), nullptr);
  static const char *const nm[] = {"ftr", "fte", "sig", "off", "acc", "vcnt"};
  SEXP r = lst(6, nm, &np);
  // draws as ndpost x n matrices (the kernel keeps them draw by draw)
  std::vector<double> a1(o->ftr.size()), a2(o->fte.size());
  const int nd = c[2];
  for (int d = 0; d < nd; ++d) {
    for (int i = 0; i < n; ++i) a1[static_cast<std::size_t>(i) * nd + d] = o->ftr[static_cast<std::size_t>(d) * n + i];
    for (int i = 0; i < nt; ++i) a2[static_cast<std::size_t>(i) * nd + d] = o->fte[static_cast<std::size_t>(d) * nt + i];
  }
  SET_VECTOR_ELT(r, 0, dm(a1, nd, n, &np));
  SET_VECTOR_ELT(r, 1, dm(a2, nd, nt, &np));
  SET_VECTOR_ELT(r, 2, dv(o->sig, &np));
  SET_VECTOR_ELT(r, 3, Rf_ScalarReal(o->off));
  SET_VECTOR_ELT(r, 4, Rf_ScalarReal(static_cast<double>(o->acc)));
  {
    const int p = nc(x);
    std::vector<double> a3(o->vcnt.size());
    for (int d = 0; d < nd; ++d) {
      for (int j = 0; j < p; ++j) a3[static_cast<std::size_t>(j) * nd + d] = o->vcnt[static_cast<std::size_t>(d) * p + j];
    }
    SET_VECTOR_ELT(r, 5, dm(a3, nd, p, &np));
  }
  UNPROTECT(np);
  return r;
}

}  // extern "C"

extern "C" {

// n uniform draws on [0, 1) of the package's generator from seed
SEXP C_clab_r_lrnunif(SEXP n, SEXP seed) {
  const int m = Rf_asInteger(n);
  SEXP u = PROTECT(Rf_allocVector(REALSXP, m));
  kutil::rng g(static_cast<std::uint64_t>(std::fmod(Rf_asReal(seed), 4294967296.0)) * 1000003ULL + 29ULL);
  for (int i = 0; i < m; ++i) REAL(u)[i] = g.unif();
  UNPROTECT(1);
  return u;
}

}  // extern "C"
