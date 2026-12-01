// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry point of the internal benchmarking of officers (ibench,
// src/ibn.cpp): it checks the arguments, calls the kernel and builds the
// R result. Nothing calls back into the R evaluator.
#include <string>
#include <vector>

#include "bcol.h"
#include "rchk.h"

using clab::fail;

namespace {

// The stops' circumstances: NULL, a numeric matrix, a data frame or list
// of numeric columns, or one numeric vector; n rows, finite.
int xcols(SEXP x, int n, std::vector<double> &v) {
  v.clear();
  if (Rf_isNull(x)) return 0;
  if (Rf_isMatrix(x)) {
    if (!clab::isnum(x) || Rf_nrows(x) != n) fail("`x` must be a numeric matrix with one row per stop, %d.", n);
    SEXP xd = PROTECT(clab::dbl(x));
    v.assign(REAL(xd), REAL(xd) + XLENGTH(xd));
    UNPROTECT(1);
    for (double e : v) {
      if (!std::isfinite(e)) fail("`x` must hold finite numbers with no missing values.");
    }
    return Rf_ncols(x);
  }
  std::vector<SEXP> cs;
  if (TYPEOF(x) == VECSXP) {
    for (R_xlen_t j = 0; j < XLENGTH(x); ++j) cs.push_back(VECTOR_ELT(x, j));
  } else {
    cs.push_back(x);
  }
  for (SEXP c : cs) {
    SEXP cv = PROTECT(clab::num(c, "x", n));
    v.insert(v.end(), REAL(cv), REAL(cv) + n);
    UNPROTECT(1);
  }
  return static_cast<int>(cs.size());
}

}  // namespace

extern "C" {

SEXP C_clab_r_ibench(SEXP y, SEXP off, SEXP x, SEXP minn, SEXP fdr, SEXP dr, SEXP local) {
  clab::who = "ibench";
  int np = 0;
  SEXP yv = PROTECT(csp::bin01(y, "y", clab::xlen(y, "y")));
  ++np;
  const int n = bj::len(yv, "y");
  if (n < 2) fail("`y` must hold two stops at least.");
  csp::lab o = bj::labs(off, "off", n);
  np += 2;
  if (o.g < 2) fail("`off` must hold at least two officers.");
  std::vector<double> xv;
  const int p = xcols(x, n, xv);
  if (p > 8190) fail("`x` must have at most 8190 columns.");
  const int mn = clab::whole(minn, "minn", 1);
  const double fd = clab::one(fdr, "fdr", 0.0, 1.0);
  const bool udr = csp::flag(dr, "dr"), ulf = csp::flag(local, "local");
  std::vector<double> yd(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) yd[static_cast<std::size_t>(i)] = INTEGER(yv)[i];
  const int no = o.g;
  std::vector<double> res(8 * static_cast<std::size_t>(no)), nul(3);
  std::vector<int> ok(static_cast<std::size_t>(no));
  const int rc = clab_ibench(yd.data(), INTEGER(o.code), p ? xv.data() : nullptr, n, p, no, mn, udr, ulf, res.data(),
                             ok.data(), nul.data());
  clab::ichk(rc);
  bj::kc(rc, ulf ? "the local false discovery rate could not be estimated: the null could not be fitted to the "
                   "middle of the officers' z statistics."
                 : "the kernel refused the input.");
  int nr = 0, nf = 0;
  for (int j = 0; j < no; ++j) {
    const int k = ok[static_cast<std::size_t>(j)];
    const double s = res[static_cast<std::size_t>(j)];
    if (k == 2) ++nr;
    if (k == 0 && s >= mn && s < n) ++nf;
  }
  if (nr) {
    clab::warn(nullptr, "%s: %d officer(s) have stops that the circumstances separate (places or hours they never "
               "work): their propensities were fitted with a ridge penalty of 1e-6 on the slopes, which "
               "gives the other officers' stops in those circumstances a weight of 0 to within 1e-6.", clab::who, nr);
  }
  if (nf) {
    clab::warn(nullptr, "%s: %d officer(s) with `minn` stops or more were not tested: the propensity or outcome "
               "regression did not converge.", clab::who, nf);
  }
  bj::cols t(11, no);
  t.put("off", o.lev);
  static const char *const cn[] = {"n", "rate", "bench", "ess", "z", "p", "q", "lfdr"};
  for (int k = 0; k < (ulf ? 8 : 7); ++k) {
    double *c = t.dbl(cn[k]);
    for (int j = 0; j < no; ++j) c[j] = bj::na(res[static_cast<std::size_t>(k) * no + j]);
  }
  int *fl = t.lgl("flag");
  for (int j = 0; j < no; ++j) {
    const double q = res[(ulf ? 7 : 6) * static_cast<std::size_t>(no) + j];
    fl[j] = std::isnan(q) ? NA_LOGICAL : q < fd;
  }
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 6));
  ++np;
  SET_VECTOR_ELT(out, 0, t.done());
  SET_VECTOR_ELT(out, 1, Rf_ScalarReal(fd));
  SET_VECTOR_ELT(out, 2, Rf_ScalarInteger(mn));
  SET_VECTOR_ELT(out, 3, Rf_ScalarInteger(p));
  SET_VECTOR_ELT(out, 4, Rf_ScalarLogical(udr));
  static const char *const nn[] = {"delta", "sigma", "p0"};
  if (ulf) SET_VECTOR_ELT(out, 5, clab::nvec(3, nn, nul.data()));
  static const char *const on[] = {"tab", "fdr", "minn", "nx", "dr", "null"};
  bj::named(out, on);
  Rf_classgets(out, PROTECT(Rf_mkString("ibench")));
  UNPROTECT(np + 2);
  return out;
}

}  // extern "C"
