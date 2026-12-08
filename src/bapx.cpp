// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry points of the exposure-and-crime family (src/apx.cpp and
// clab_ppmlfe, clab_fesep of src/cnt.cpp). The R wrappers (R/apx.R) check
// the arguments and pass codes from 0, numeric matrices (with no columns
// for none) and NULL for what is left out; these call the kernels and
// build the results. Scratch comes from R_alloc, so an error leaks
// nothing. Nothing calls back into the R evaluator.
#include <algorithm>
#include <cmath>
#include <vector>

#include "axk.h"
#include "bcol.h"
#include "cbk.h"
#include "kutil.h"
#include "rchk.h"
#include "svk.h"
#include "bdqk.h"
#include "catgk.h"
#include "cfairk.h"
#include "cgbak.h"
#include "cjpk.h"
#include "cmck.h"
#include "crstk.h"
#include "cmprkk.h"
#include "cnfk.h"
#include "cntmk.h"
#include "cntrk.h"
#include "cxk.h"
#include "pqck.h"

namespace {

int n32(SEXP x) { return clab::ilen(static_cast<double>(XLENGTH(x)), nullptr); }

const char *const absorbed =
    "the fit failed: a regressor or an instrument does not vary within the fixed effects (they "
    "absorb it), or the columns are collinear";

void kc(int rc) {
  clab::ichk(rc);
  if (rc == CLAB_EDOM) clab::fail("%s.", absorbed);
  if (rc != CLAB_OK) clab::fail("%s", clab_strerror(rc));
}

const int *icodes(SEXP x) { return Rf_isNull(x) ? nullptr : INTEGER(x); }
const double *dnul(SEXP x) { return Rf_isNull(x) ? nullptr : REAL(x); }

SEXP named(SEXP v, const char *const *nm, int k) {
  SEXP s = PROTECT(Rf_allocVector(STRSXP, k));
  for (int j = 0; j < k; ++j) SET_STRING_ELT(s, j, Rf_mkChar(nm[j]));
  Rf_setAttrib(v, R_NamesSymbol, s);
  UNPROTECT(1);
  return v;
}

}  // namespace

extern "C" {

// .axnwlag() (dk FALSE: the units u, codes from 0) and .axdklag() (dk
// TRUE) of the n x p scores sco and the days tv: axk::nwlag(), dklag().
SEXP C_clab_r_axlag(SEXP sco, SEXP n, SEXP u, SEXP tv, SEXP dk) {
  const std::size_t nr = static_cast<std::size_t>(Rf_asInteger(n));
  const int p = nr ? static_cast<int>(XLENGTH(sco) / static_cast<R_xlen_t>(nr)) : 0;
  const std::vector<double> s(REAL(sco), REAL(sco) + XLENGTH(sco)), t(REAL(tv), REAL(tv) + XLENGTH(tv));
  if (Rf_asLogical(dk) == 1) return Rf_ScalarReal(axk::dklag(s, nr, p, t));
  const std::vector<int> uc(INTEGER(u), INTEGER(u) + XLENGTH(u));
  const int ng = uc.empty() ? 0 : *std::max_element(uc.begin(), uc.end()) + 1;
  return Rf_ScalarReal(axk::nwlag(s, nr, p, uc, ng, t));
}

// .axsec(): axk::sec() of each direction; NA for a missing one on the
// paper's edges (ifelse() of R).
SEXP C_clab_r_axsec(SEXP dir, SEXP width, SEXP start, SEXP paper) {
  const R_xlen_t n = XLENGTH(dir);
  const double w = Rf_asReal(width), s0 = Rf_asReal(start);
  const bool pp = Rf_asLogical(paper) == 1;
  SEXP r = PROTECT(Rf_allocVector(REALSXP, n));
  for (R_xlen_t i = 0; i < n; ++i) {
    const double v = axk::sec(REAL(dir)[i], w, s0, pp);
    REAL(r)[i] = pp && ISNAN(v) ? NA_REAL : v;
  }
  UNPROTECT(1);
  return r;
}

// .axdraw1(): b draws of tabulate(sample.int(g, g, replace = TRUE), g)
// from R's generator in state st (.cbst()): list(m, the g x b counts; st,
// the state after, NULL when st was a seed).
SEXP C_clab_r_axdraw(SEXP g, SEXP b, SEXP st) {
  const int ng = Rf_asInteger(g), nb = Rf_asInteger(b);
  const bool on = TYPEOF(st) == INTSXP && XLENGTH(st) == 626;
  svk::rng q(0);
  if (on) {
    q.mti = INTEGER(st)[1];
    for (int j = 0; j < 624; ++j) q.mt[j] = static_cast<std::uint32_t>(INTEGER(st)[j + 2]);
  } else {
    cbk::seed(q, Rf_asReal(st));
  }
  SEXP m = PROTECT(Rf_allocMatrix(INTSXP, ng, nb));
  int *mv = INTEGER(m);
  std::fill(mv, mv + static_cast<R_xlen_t>(ng) * nb, 0);
  for (R_xlen_t j = 0; j < nb; ++j) {
    for (int i = 0; i < ng; ++i) ++mv[j * ng + static_cast<R_xlen_t>(q.index(ng))];
  }
  SEXP ns = R_NilValue;
  if (on) {
    ns = Rf_allocVector(INTSXP, 626);
    INTEGER(ns)[0] = INTEGER(st)[0];
    INTEGER(ns)[1] = q.mti;
    for (int j = 0; j < 624; ++j) INTEGER(ns)[j + 2] = static_cast<int>(q.mt[j]);
  }
  PROTECT(ns);
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, m);
  SET_VECTOR_ELT(out, 1, ns);
  static const char *const nm[] = {"m", "st"};
  named(out, nm, 2);
  UNPROTECT(3);
  return out;
}

// .axvark(): axk::vark() of the effects' codes fc (a list), their levels
// nl and the clusters' codes cc (a list).
SEXP C_clab_r_axvark(SEXP p, SEXP fc, SEXP nl, SEXP cc) {
  const auto iv = [](SEXP l) {
    std::vector<std::vector<int>> r;
    for (R_xlen_t j = 0; j < XLENGTH(l); ++j) {
      SEXP e = VECTOR_ELT(l, j);
      r.emplace_back(INTEGER(e), INTEGER(e) + XLENGTH(e));
    }
    return r;
  };
  SEXP l = PROTECT(Rf_coerceVector(nl, REALSXP));
  const std::vector<double> nv(REAL(l), REAL(l) + XLENGTH(l));
  UNPROTECT(1);
  return Rf_ScalarReal(axk::vark(Rf_asInteger(p), iv(fc), nv, iv(cc)));
}

// .axvar() but quasi: axk::vc() of the scores sco and bread brd.
SEXP C_clab_r_axvc(SEXP sco, SEXP brd, SEXP kind, SEXP ssc, SEXP each, SEXP eig, SEXP c1, SEXP n1, SEXP c2,
                   SEXP n2, SEXP tv, SEXP lag, SEXP k, SEXP gm) {
  clab::who = "vcx";
  const int n = Rf_nrows(sco), p = Rf_ncols(sco);
  std::vector<double> v;
  const int rc = axk::vc(REAL(sco), n, p, REAL(brd), Rf_asInteger(kind), Rf_asInteger(ssc),
                         Rf_asLogical(each) == 1, Rf_asLogical(eig) == 1, icodes(c1),
                         Rf_isNull(c1) ? 0 : Rf_asInteger(n1), icodes(c2), Rf_isNull(c2) ? 0 : Rf_asInteger(n2),
                         dnul(tv), Rf_asInteger(lag), Rf_asReal(k), Rf_asReal(gm), v);
  clab::ichk(rc);
  if (rc == CLAB_EDOM) clab::fail("the time column has a value that is not finite.");
  if (rc != CLAB_OK) clab::fail("%s", clab_strerror(rc));
  SEXP r = PROTECT(Rf_allocMatrix(REALSXP, p, p));
  std::copy(v.begin(), v.end(), REAL(r));
  UNPROTECT(1);
  return r;
}

namespace {
SEXP dgl(const axk::Dg &g) {
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 4));
  SET_VECTOR_ELT(r, 0, Rf_ScalarInteger(g.n));
  SET_VECTOR_ELT(r, 1, Rf_ScalarReal(g.n ? g.zero : NA_REAL));
  SET_VECTOR_ELT(r, 2, Rf_ScalarReal(g.n ? g.min : NA_REAL));
  SET_VECTOR_ELT(r, 3, Rf_ScalarReal(g.n ? g.max : NA_REAL));
  static const char *const nm[] = {"n", "zero", "min", "max"};
  named(r, nm, 4);
  UNPROTECT(1);
  return r;
}
}  // namespace

// .axindg(): axk::indg() of the finite readings up, those at or below 0
// and the differences dv: list(n, zero, min, max).
SEXP C_clab_r_axindg(SEXP up, SEXP dv) {
  const R_xlen_t n = XLENGTH(up);
  std::vector<int> ok(static_cast<std::size_t>(n)), z(static_cast<std::size_t>(n));
  for (R_xlen_t i = 0; i < n; ++i) {
    ok[i] = std::isfinite(REAL(up)[i]);
    z[i] = REAL(up)[i] <= 0;
  }
  return dgl(axk::indg(ok, z, std::vector<double>(REAL(dv), REAL(dv) + XLENGTH(dv))));
}

// .axinby(): axk::inby() of the groups k (codes from 1, ng of them) of up:
// list(n, diff, inv, dg the "diag" over the groups with a reading).
SEXP C_clab_r_axinby(SEXP k, SEXP up, SEXP ng, SEXP sg, SEXP rule) {
  std::vector<int> kc(INTEGER(k), INTEGER(k) + XLENGTH(k)), nn, inv;
  for (int &v : kc) --v;
  std::vector<double> df;
  const int g = Rf_asInteger(ng);
  axk::inby(kc, std::vector<double>(REAL(up), REAL(up) + XLENGTH(up)), g, Rf_asInteger(sg), Rf_asInteger(rule), nn,
            df, inv);
  std::vector<int> h(nn.size()), z(nn.size());
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 4));
  SEXP a = SET_VECTOR_ELT(r, 0, Rf_allocVector(INTSXP, g));
  SEXP b = SET_VECTOR_ELT(r, 1, Rf_allocVector(REALSXP, g));
  SEXP c = SET_VECTOR_ELT(r, 2, Rf_allocVector(INTSXP, g));
  for (std::size_t j = 0; j < nn.size(); ++j) {
    INTEGER(a)[j] = nn[j];
    REAL(b)[j] = std::isnan(df[j]) ? NA_REAL : df[j];
    INTEGER(c)[j] = inv[j] < 0 ? NA_INTEGER : inv[j];
    h[j] = nn[j] > 0;
    z[j] = inv[j] == 0;
  }
  SET_VECTOR_ELT(r, 3, dgl(axk::indg(h, z, df)));
  static const char *const nm[] = {"n", "diff", "inv", "dg"};
  named(r, nm, 4);
  UNPROTECT(1);
  return r;
}

// .axwdshr(): the shares of each group's hours (codes gc from 0, ng of
// them; ok the rows counted) in the sectors of the n x nb indicators full
// (NA as 0; rowsum() adds in double, in row order), each group's row in
// the block of its area ai (codes from 1 of na areas; NULL for none).
SEXP C_clab_r_axwdshr(SEXP full, SEXP n, SEXP gc, SEXP ok, SEXP ng, SEXP ai, SEXP na) {
  const R_xlen_t nr = Rf_asInteger(n), g = Rf_asInteger(ng);
  const R_xlen_t nb = nr ? XLENGTH(full) / nr : 0, nl = Rf_isNull(ai) ? 1 : Rf_asInteger(na);
  std::vector<double> s(static_cast<std::size_t>(g * nb), 0.0), t(static_cast<std::size_t>(g), 0.0);
  for (R_xlen_t i = 0; i < nr; ++i) {
    const R_xlen_t q = INTEGER(gc)[i];
    if (LOGICAL(ok)[i] == 1) ++t[q];
    for (R_xlen_t j = 0; j < nb; ++j) {
      const double x = REAL(full)[j * nr + i];
      s[j * g + q] += ISNAN(x) ? 0 : x;
    }
  }
  SEXP r = PROTECT(Rf_allocMatrix(REALSXP, g, nb * nl));
  std::fill(REAL(r), REAL(r) + g * nb * nl, 0.0);
  for (R_xlen_t q = 0; q < g; ++q) {
    const R_xlen_t o = Rf_isNull(ai) ? 0 : (INTEGER(ai)[q] - 1) * nb;
    for (R_xlen_t j = 0; j < nb; ++j) REAL(r)[(o + j) * g + q] = s[j * g + q] / t[q];
  }
  UNPROTECT(1);
  return r;
}

// stats::cov(x, use = "complete.obs") of the matrix x: axk::rcov() over
// the rows without a missing value.
SEXP C_clab_r_axcov(SEXP x) {
  const std::size_t n = static_cast<std::size_t>(Rf_nrows(x));
  const int p = Rf_ncols(x);
  const std::vector<double> v(REAL(x), REAL(x) + XLENGTH(x));
  std::vector<char> ok(n, 1);
  bool any = false;
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = 0; j < static_cast<std::size_t>(p); ++j) ok[i] = ok[i] && !std::isnan(v[j * n + i]);
    any = any || ok[i];
  }
  if (!any) clab::err("no complete element pairs");
  const std::vector<double> c = axk::rcov(v, n, p, ok);
  SEXP r = PROTECT(Rf_allocMatrix(REALSXP, p, p));
  std::copy(c.begin(), c.end(), REAL(r));
  UNPROTECT(1);
  return r;
}

// .axccma(): axk::ccma() of the n x m columns x (codes u, days t) over k.
SEXP C_clab_r_axccma(SEXP u, SEXP t, SEXP x, SEXP k) {
  clab::who = "plcday";
  const std::size_t n = static_cast<std::size_t>(n32(t));
  std::vector<double> v(REAL(x), REAL(x) + XLENGTH(x));
  const int rc = axk::ccma(std::vector<int>(INTEGER(u), INTEGER(u) + n), std::vector<double>(REAL(t), REAL(t) + n), v,
                           n ? v.size() / n : 0, Rf_asInteger(k));
  clab::ichk(rc);
  if (rc == CLAB_EDOM) clab::fail("a unit has two rows on one day: give one row per unit and day.");
  if (rc != CLAB_OK) clab::fail("%s", clab_strerror(rc));
  SEXP r = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(n), n ? static_cast<int>(v.size() / n) : 0));
  for (std::size_t i = 0; i < v.size(); ++i) REAL(r)[i] = std::isnan(v[i]) ? NA_REAL : v[i];
  UNPROTECT(1);
  return r;
}

// .axsmpm(): axk::smst() of the places and seasons g (codes from 0, ng of
// them): list(nc, mu, md, hi).
SEXP C_clab_r_axsmst(SEXP g, SEXP ng, SEXP pv, SEXP pl, SEXP z) {
  const R_xlen_t n = XLENGTH(pv);
  std::vector<int> nc, hi;
  std::vector<double> mu, md;
  axk::smst(std::vector<int>(INTEGER(g), INTEGER(g) + n), Rf_asInteger(ng), std::vector<double>(REAL(pv), REAL(pv) + n),
            std::vector<double>(REAL(pl), REAL(pl) + n), Rf_asReal(z), nc, mu, md, hi);
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 4));
  SEXP a = SET_VECTOR_ELT(r, 0, Rf_allocVector(INTSXP, static_cast<R_xlen_t>(nc.size())));
  std::copy(nc.begin(), nc.end(), INTEGER(a));
  SEXP b = SET_VECTOR_ELT(r, 1, Rf_allocVector(REALSXP, n));
  SEXP c = SET_VECTOR_ELT(r, 2, Rf_allocVector(REALSXP, n));
  SEXP h = SET_VECTOR_ELT(r, 3, Rf_allocVector(LGLSXP, n));
  for (R_xlen_t i = 0; i < n; ++i) {
    REAL(b)[i] = mu[i];
    REAL(c)[i] = std::isnan(md[i]) ? NA_REAL : md[i];
    LOGICAL(h)[i] = hi[i] < 0 ? NA_LOGICAL : hi[i];
  }
  static const char *const nm[] = {"nc", "mu", "md", "hi"};
  named(r, nm, 4);
  UNPROTECT(1);
  return r;
}

// .axchilds(): axk::childs() of the places and months g (codes from 0, ng
// of them) and the years yr; NA without a background.
SEXP C_clab_r_axchilds(SEXP g, SEXP ng, SEXP yr, SEXP pv, SEXP pl) {
  const R_xlen_t n = XLENGTH(pv);
  std::vector<int> y(INTEGER(yr), INTEGER(yr) + n);
  const std::vector<double> bg =
      axk::childs(std::vector<int>(INTEGER(g), INTEGER(g) + n), Rf_asInteger(ng), y,
                  std::vector<double>(REAL(pv), REAL(pv) + n), std::vector<double>(REAL(pl), REAL(pl) + n));
  SEXP r = PROTECT(Rf_allocVector(REALSXP, n));
  for (R_xlen_t i = 0; i < n; ++i) REAL(r)[i] = std::isnan(bg[i]) ? NA_REAL : bg[i];
  UNPROTECT(1);
  return r;
}

// .axsmby(): per group (codes g from 0, ng of them) the mean (mn TRUE) or
// the sum of each column of the n x m x, both in long double as mean() and
// sum() add: ng x m.
SEXP C_clab_r_axsmby(SEXP g, SEXP ng, SEXP x, SEXP mn) {
  const std::size_t n = static_cast<std::size_t>(Rf_nrows(x)), m = static_cast<std::size_t>(Rf_ncols(x));
  const std::size_t k = static_cast<std::size_t>(Rf_asInteger(ng));
  SEXP r = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(k), static_cast<int>(m)));
  for (std::size_t j = 0; j < m; ++j) {
    std::vector<std::vector<double>> s(k);
    for (std::size_t i = 0; i < n; ++i) s[static_cast<std::size_t>(INTEGER(g)[i])].push_back(REAL(x)[j * n + i]);
    for (std::size_t q = 0; q < k; ++q) {
      long double t = 0.0;
      for (double v : s[q]) t += v;
      REAL(r)[j * k + q] = LOGICAL(mn)[j] == 1 ? axk::lmean(s[q]) : static_cast<double>(t);
    }
  }
  UNPROTECT(1);
  return r;
}

// .axrcs() with 3 knots or more: the n x (k - 1) basis of axk::rcs().
SEXP C_clab_r_axrcs(SEXP x, SEXP t) {
  int nc = 0;
  const std::vector<double> m = axk::rcs(std::vector<double>(REAL(x), REAL(x) + XLENGTH(x)),
                                         std::vector<double>(REAL(t), REAL(t) + XLENGTH(t)), nc);
  SEXP r = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(XLENGTH(x)), nc));
  std::copy(m.begin(), m.end(), REAL(r));
  UNPROTECT(1);
  return r;
}

SEXP C_clab_r_fesep(SEXP y, SEXP f1, SEXP n1, SEXP f2, SEXP n2) {
  clab::who = "ppmlfe";
  const int n = n32(y), a = Rf_asInteger(n1), b = Rf_isNull(f2) ? 0 : Rf_asInteger(n2);
  SEXP k = PROTECT(Rf_allocVector(LGLSXP, n));
  double *w = reinterpret_cast<double *>(R_alloc(static_cast<size_t>(a + b + 1), sizeof(double)));
  if (clab_fesep(REAL(y), n, INTEGER(f1), a, icodes(f2), b, LOGICAL(k), w) < 0) {
    clab::fail("%s", clab_strerror(CLAB_EARG));
  }
  UNPROTECT(1);
  return k;
}

// The effects after the second: NULL or an n x mx integer matrix of codes
// and their counts.
int nxs(SEXP fx) { return Rf_isNull(fx) ? 0 : Rf_ncols(fx); }
int nsum(SEXP nx) {
  int g = 0;
  if (!Rf_isNull(nx)) {
    for (R_xlen_t j = 0; j < XLENGTH(nx); ++j) g += INTEGER(nx)[j];
  }
  return g;
}

SEXP C_clab_r_ppmlfe(SEXP y, SEXP x, SEXP off, SEXP w, SEXP f1, SEXP n1, SEXP f2, SEXP n2,
                     SEXP fx, SEXP nx, SEXP cl, SEXP ncl, SEXP cl2, SEXP ncl2, SEXP tol,
                     SEXP maxit) {
  clab::who = "ppmlfe";
  const int n = n32(y), p = Rf_ncols(x), a = Rf_asInteger(n1);
  const int b = Rf_isNull(f2) ? 0 : Rf_asInteger(n2);
  const int g1 = Rf_isNull(cl) ? 0 : Rf_asInteger(ncl), g2 = Rf_isNull(cl2) ? 0 : Rf_asInteger(ncl2);
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 5));
  SET_VECTOR_ELT(r, 0, Rf_allocVector(REALSXP, p));
  SET_VECTOR_ELT(r, 1, Rf_allocMatrix(REALSXP, p, p));
  SET_VECTOR_ELT(r, 2, Rf_allocVector(REALSXP, 7));
  SET_VECTOR_ELT(r, 3, Rf_allocMatrix(REALSXP, n, p));
  SET_VECTOR_ELT(r, 4, Rf_allocMatrix(REALSXP, p, p));
  for (std::size_t q = 0; q < static_cast<std::size_t>(p) * static_cast<std::size_t>(p); ++q) REAL(VECTOR_ELT(r, 1))[q] = NA_REAL;
  const size_t sn = static_cast<size_t>(n), sp = static_cast<size_t>(p);
  double *wk = reinterpret_cast<double *>(
      R_alloc(sn * (2 * sp + 8) + 3 * sp * sp + sp + 4 * static_cast<size_t>(a + b + nsum(nx)),
              sizeof(double)));
  int *iw = reinterpret_cast<int *>(
      R_alloc(sn + static_cast<size_t>(g1) * static_cast<size_t>(g2) + 1, sizeof(int)));
  kc(clab_ppmlfek(REAL(y), REAL(x), n, p, dnul(off), dnul(w), INTEGER(f1), a, icodes(f2), b,
                 icodes(fx), icodes(nx), nxs(fx), icodes(cl), g1, icodes(cl2), g2, Rf_asInteger(maxit), 1e-10, Rf_asReal(tol),
                 REAL(VECTOR_ELT(r, 0)), REAL(VECTOR_ELT(r, 1)), REAL(VECTOR_ELT(r, 3)),
                 REAL(VECTOR_ELT(r, 4)), REAL(VECTOR_ELT(r, 2)), wk, iw));
  static const char *const nm[] = {"beta", "vc", "st", "sco", "brd"};
  named(r, nm, 5);
  UNPROTECT(1);
  return r;
}

SEXP C_clab_r_ivfe(SEXP y, SEXP xe, SEXP xx, SEXP zi, SEXP w, SEXP f1, SEXP n1, SEXP f2, SEXP n2,
                   SEXP fx, SEXP nx, SEXP cl, SEXP ncl, SEXP cl2, SEXP ncl2, SEXP tol) {
  clab::who = "ivfe";
  const int n = n32(y), pe = Rf_ncols(xe), px = Rf_ncols(xx), q = Rf_ncols(zi), p = pe + px;
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 8));
  SET_VECTOR_ELT(r, 0, Rf_allocVector(REALSXP, p));
  SET_VECTOR_ELT(r, 1, Rf_allocMatrix(REALSXP, p, p));
  SET_VECTOR_ELT(r, 2, Rf_allocMatrix(REALSXP, pe, 4));
  SET_VECTOR_ELT(r, 3, Rf_allocVector(REALSXP, 3));
  SET_VECTOR_ELT(r, 4, Rf_allocVector(REALSXP, n));
  SET_VECTOR_ELT(r, 5, Rf_allocMatrix(REALSXP, n, pe));
  SET_VECTOR_ELT(r, 6, Rf_allocMatrix(REALSXP, n, p));
  SET_VECTOR_ELT(r, 7, Rf_allocMatrix(REALSXP, p, p));
  for (std::size_t a = 0; a < static_cast<std::size_t>(p) * static_cast<std::size_t>(p); ++a) REAL(VECTOR_ELT(r, 1))[a] = NA_REAL;
  for (int a = 0; a < 4 * pe; ++a) REAL(VECTOR_ELT(r, 2))[a] = NA_REAL;
  kc(clab_ivfek(REAL(y), REAL(xe), pe, REAL(xx), px, REAL(zi), q, n, dnul(w), INTEGER(f1),
               Rf_asInteger(n1), icodes(f2), Rf_isNull(f2) ? 0 : Rf_asInteger(n2), icodes(fx),
               icodes(nx), nxs(fx), icodes(cl),
               Rf_isNull(cl) ? 0 : Rf_asInteger(ncl), icodes(cl2),
               Rf_isNull(cl2) ? 0 : Rf_asInteger(ncl2), Rf_asReal(tol), REAL(VECTOR_ELT(r, 0)),
               REAL(VECTOR_ELT(r, 1)), REAL(VECTOR_ELT(r, 2)), REAL(VECTOR_ELT(r, 5)),
               REAL(VECTOR_ELT(r, 4)), REAL(VECTOR_ELT(r, 6)), REAL(VECTOR_ELT(r, 7)),
               REAL(VECTOR_ELT(r, 3))));
  static const char *const nm[] = {"beta", "vc", "fst", "st", "res", "fres", "sco", "brd"};
  named(r, nm, 8);
  UNPROTECT(1);
  return r;
}

SEXP C_clab_r_ppmlcf(SEXP y, SEXP xe, SEXP xx, SEXP zi, SEXP off, SEXP f1, SEXP n1, SEXP f2,
                     SEXP n2, SEXP cl, SEXP ncl, SEXP bm, SEXP how, SEXP tol, SEXP maxit) {
  clab::who = "ppmlcf";
  const int n = n32(y), pe = Rf_ncols(xe), px = Rf_ncols(xx), q = Rf_ncols(zi);
  const int hw = Rf_asInteger(how);
  const int k = (hw == 1 ? 1 : 2) * pe + px, nb = Rf_ncols(bm);
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 4));
  SET_VECTOR_ELT(r, 0, Rf_allocVector(REALSXP, k));
  SET_VECTOR_ELT(r, 1, Rf_allocMatrix(REALSXP, pe, 4));
  SET_VECTOR_ELT(r, 2, Rf_allocMatrix(REALSXP, nb, k));
  SET_VECTOR_ELT(r, 3, Rf_allocVector(REALSXP, 3));
  kc(clab_ppmlcf(REAL(y), REAL(xe), pe, REAL(xx), px, REAL(zi), q, n, dnul(off), INTEGER(f1),
                 Rf_asInteger(n1), icodes(f2), Rf_isNull(f2) ? 0 : Rf_asInteger(n2), INTEGER(cl),
                 Rf_asInteger(ncl), INTEGER(bm), nb, hw, Rf_asInteger(maxit), 1e-10, Rf_asReal(tol),
                 REAL(VECTOR_ELT(r, 0)), REAL(VECTOR_ELT(r, 1)), REAL(VECTOR_ELT(r, 2)),
                 REAL(VECTOR_ELT(r, 3))));
  static const char *const nm[] = {"beta", "fst", "draw", "st"};
  named(r, nm, 4);
  UNPROTECT(1);
  return r;
}

SEXP C_clab_r_demean(SEXP v, SEXP f1, SEXP n1, SEXP f2, SEXP n2, SEXP fx, SEXP nx, SEXP tol) {
  clab::who = "ppmlfe";
  const int n = Rf_nrows(v), k = Rf_ncols(v), a = Rf_asInteger(n1);
  const int b = Rf_isNull(f2) ? 0 : Rf_asInteger(n2);
  SEXP r = PROTECT(Rf_duplicate(v));
  double *w = reinterpret_cast<double *>(
      R_alloc(4 * static_cast<size_t>(a + b + nsum(nx)) + 1, sizeof(double)));
  const int rc = clab_demean(REAL(r), n, k, INTEGER(f1), a, icodes(f2), b, icodes(fx), icodes(nx),
                             nxs(fx), Rf_asReal(tol), w);
  clab::ichk(rc);
  if (rc != CLAB_OK) clab::fail("%s", clab_strerror(rc));
  UNPROTECT(1);
  return r;
}

SEXP C_clab_r_expgmm(SEXP y, SEXP x, SEXP z, SEXP off, SEXP f1, SEXP n1, SEXP f2, SEXP n2,
                     SEXP cl, SEXP ncl, SEXP err, SEXP step, SEXP maxit, SEXP tol) {
  clab::who = "expgmm";
  const int n = n32(y), px = Rf_ncols(x), pz = Rf_ncols(z);
  const int a = Rf_isNull(f1) ? 0 : Rf_asInteger(n1), c = Rf_isNull(f2) ? 0 : Rf_asInteger(n2);
  const int k = px + (Rf_isNull(f1) ? 1 : a + (Rf_isNull(f2) ? 0 : c - 1));
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 3));
  SET_VECTOR_ELT(r, 0, Rf_allocVector(REALSXP, k));
  SET_VECTOR_ELT(r, 1, Rf_allocMatrix(REALSXP, k, k));
  SET_VECTOR_ELT(r, 2, Rf_allocVector(REALSXP, 6));
  const int rc = clab_expgmmd(REAL(y), REAL(x), px, REAL(z), pz, n, icodes(f1), a, icodes(f2), c,
                              dnul(off), INTEGER(cl), Rf_asInteger(ncl), Rf_asInteger(err),
                              Rf_asInteger(step), Rf_asInteger(maxit), Rf_asReal(tol),
                              REAL(VECTOR_ELT(r, 0)), REAL(VECTOR_ELT(r, 1)),
                              REAL(VECTOR_ELT(r, 2)));
  clab::ichk(rc);
  if (rc == CLAB_EDOM) {
    clab::fail("the fit failed: the instruments or the regressors are collinear, there are no "
               "more clusters than moment conditions (the weight matrix is singular), or the "
               "mean overflows from the start values.");
  }
  if (rc != CLAB_OK) clab::fail("%s", clab_strerror(rc));
  static const char *const nm[] = {"beta", "vc", "st"};
  named(r, nm, 3);
  UNPROTECT(1);
  return r;
}

SEXP C_clab_r_ivoid(SEXP y, SEXP xe, SEXP xx, SEXP zi, SEXP f1, SEXP n1, SEXP f2, SEXP n2,
                    SEXP fx, SEXP nx, SEXP cl, SEXP ncl, SEXP cl2, SEXP ncl2, SEXP tol) {
  clab::who = "ivfe";
  const int n = n32(y), pe = Rf_ncols(xe), px = Rf_ncols(xx), q = Rf_ncols(zi);
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(r, 0, Rf_allocVector(REALSXP, pe + px));
  SET_VECTOR_ELT(r, 1, Rf_allocVector(REALSXP, 3));
  kc(clab_ivoid(REAL(y), REAL(xe), pe, REAL(xx), px, REAL(zi), q, n, INTEGER(f1),
                Rf_asInteger(n1), icodes(f2), Rf_isNull(f2) ? 0 : Rf_asInteger(n2), icodes(fx),
                icodes(nx), nxs(fx), INTEGER(cl), Rf_asInteger(ncl), icodes(cl2), Rf_isNull(cl2) ? 0 : Rf_asInteger(ncl2),
                Rf_asReal(tol), REAL(VECTOR_ELT(r, 0)), REAL(VECTOR_ELT(r, 1))));
  static const char *const nm[] = {"beta", "st"};
  named(r, nm, 2);
  UNPROTECT(1);
  return r;
}

SEXP C_clab_r_rdck(SEXP kern) {
  clab::who = "rdloc";
  return Rf_ScalarReal(clab_rdck(Rf_asInteger(kern)));
}

SEXP C_clab_r_ikbw(SEXP y, SEXP x, SEXP c, SEXP kern) {
  clab::who = "rdloc";
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(r, 0, Rf_allocVector(REALSXP, 1));
  SET_VECTOR_ELT(r, 1, Rf_allocVector(REALSXP, 10));
  const int rc = clab_ikbw(REAL(y), REAL(x), n32(y), Rf_asReal(c), Rf_asInteger(kern),
                           REAL(VECTOR_ELT(r, 0)), REAL(VECTOR_ELT(r, 1)));
  clab::ichk(rc);
  if (rc == CLAB_EDOM) {
    clab::fail("the bandwidth of Imbens and Kalyanaraman cannot be computed: too few rows near "
               "the cutoff or a third derivative of 0; give `h` with `bw = \"user\"`.");
  }
  if (rc != CLAB_OK) clab::fail("%s", clab_strerror(rc));
  static const char *const nm[] = {"h", "st"};
  named(r, nm, 2);
  UNPROTECT(1);
  return r;
}

SEXP C_clab_r_mccr(SEXP r, SEXP c, SEXP b, SEXP h) {
  clab::who = "rddens";
  SEXP s = PROTECT(Rf_allocVector(REALSXP, 7));
  const int rc = clab_mccr(REAL(r), n32(r), Rf_asReal(c), Rf_asReal(b), Rf_asReal(h), REAL(s));
  clab::ichk(rc);
  if (rc == CLAB_EDOM) {
    clab::fail("the density cannot be estimated: the cutoff is outside the data, or a side has "
               "too few bins (give `b` or `h`).");
  }
  if (rc != CLAB_OK) clab::fail("%s", clab_strerror(rc));
  UNPROTECT(1);
  return s;
}

SEXP C_clab_r_rdfit(SEXP y, SEXP r, SEXP t, SEXP h, SEXP kern, SEXP p, SEXP cl, SEXP ssc) {
  clab::who = "rdloc";
  SEXP s = PROTECT(Rf_allocVector(REALSXP, 7));
  const int rc = clab_rdfit(REAL(y), REAL(r), dnul(t), n32(y), Rf_asReal(h), Rf_asInteger(kern),
                            Rf_asInteger(p), icodes(cl), Rf_asInteger(ssc), REAL(s));
  clab::ichk(rc);
  // rdloc() has no fixed effects: a failed local fit is a treatment that
  // does not change, or too few distinct values of the running variable
  if (rc == CLAB_EDOM) {
    clab::fail("the local fit failed: %sthe running variable has too few distinct values within the "
               "bandwidth.", Rf_isNull(t) ? "" : "the treatment does not vary within the bandwidth, or ");
  }
  if (rc != CLAB_OK) clab::fail("%s", clab_strerror(rc));
  UNPROTECT(1);
  return s;
}

SEXP C_clab_r_windbin(SEXP dir, SEXP width, SEXP start, SEXP area, SEXP na, SEXP base,
                      SEXP edge) {
  clab::who = "windiv";
  const int n = n32(dir), a = Rf_asInteger(na);
  const double nbd = std::nearbyint(360 / Rf_asReal(width));
  if (nbd > kutil::maxcell) clab::fail("`width` must divide 360 into at most %.0f sectors.", kutil::maxcell);
  if (static_cast<double>(a) * (nbd - 1) > 2147483647.0) clab::fail("the areas times the sectors of `width` must be at most 2147483647 columns.");
  const int nb = static_cast<int>(nbd);
  SEXP r = PROTECT(Rf_allocMatrix(REALSXP, n, a * (nb - 1)));
  kc(clab_windbin(REAL(dir), n, Rf_asReal(width), Rf_asReal(start), icodes(area), a,
                  Rf_asInteger(base), Rf_asInteger(edge), REAL(r)));
  UNPROTECT(1);
  return r;
}

// The negative binomial regression of clab_cntreg() (theta by maximum
// likelihood) for ppmlcf(family = "nb"): y, the design x (n x p), NULL or
// the offsets, NULL or cluster codes; list(beta, vb, vc, st).
SEXP C_clab_r_nbfit(SEXP y, SEXP x, SEXP off, SEXP cl, SEXP ncl, SEXP maxit, SEXP eps) {
  clab::who = "ppmlcf";
  const int n = n32(y), p = Rf_ncols(x), nc = Rf_isNull(cl) ? 0 : Rf_asInteger(ncl);
  if (static_cast<double>(n) * p + 6.0 * n + p + static_cast<double>(p) * p + 2.0 * nc * p >
      kutil::maxcell) {
    clab::fail("the design is too large for the negative binomial fit.");
  }
  const size_t nw = static_cast<size_t>(n) * static_cast<size_t>(p) + 6 * static_cast<size_t>(n) +
                    static_cast<size_t>(p) + static_cast<size_t>(p) * static_cast<size_t>(p) +
                    2 * static_cast<size_t>(nc) * static_cast<size_t>(p);
  double *work = reinterpret_cast<double *>(R_alloc(nw, sizeof(double)));
  int *iwork = reinterpret_cast<int *>(R_alloc(static_cast<size_t>(p), sizeof(int)));
  int *alias = reinterpret_cast<int *>(R_alloc(static_cast<size_t>(p), sizeof(int)));
  SEXP b = PROTECT(Rf_allocVector(REALSXP, p));
  SEXP vb = PROTECT(Rf_allocMatrix(REALSXP, p, p));
  SEXP vc = PROTECT(Rf_allocMatrix(REALSXP, p, p));
  SEXP st = PROTECT(Rf_allocVector(REALSXP, 8));
  const int rc = clab_cntreg(REAL(y), REAL(x), n, p, dnul(off), icodes(cl), nc, 1,
                             Rf_asInteger(maxit), Rf_asReal(eps), REAL(b), REAL(vb), REAL(vc),
                             REAL(st), alias, work, iwork);
  clab::ichk(rc);
  if (rc == CLAB_EDOM) {
    clab::fail("the negative binomial fit failed: theta has no finite estimate (the counts show no "
               "overdispersion); use family = \"poisson\".");
  }
  if (rc != CLAB_OK) clab::fail("the negative binomial fit failed: %s.", clab_strerror(rc));
  for (int j = 0; j < p; ++j) {
    if (alias[j]) clab::fail("a regressor of the negative binomial fit is collinear with the others.");
  }
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 4));
  SET_VECTOR_ELT(out, 0, b);
  SET_VECTOR_ELT(out, 1, vb);
  SET_VECTOR_ELT(out, 2, vc);
  SET_VECTOR_ELT(out, 3, st);
  UNPROTECT(5);
  return out;
}

SEXP C_clab_r_dshift(SEXP u, SEXP t, SEXP k) {
  clab::who = "plcday";
  const int n = n32(t);
  SEXP r = PROTECT(Rf_allocVector(INTSXP, n));
  int *ord = reinterpret_cast<int *>(R_alloc(static_cast<size_t>(n), sizeof(int)));
  const int rc = clab_dshift(INTEGER(u), REAL(t), n, Rf_asReal(k), INTEGER(r), ord);
  clab::ichk(rc);
  if (rc == CLAB_EDOM) clab::fail("a unit has two rows on one day: give one row per unit and day.");
  if (rc != CLAB_OK) clab::fail("%s", clab_strerror(rc));
  for (int i = 0; i < n; ++i) INTEGER(r)[i] = INTEGER(r)[i] < 0 ? NA_INTEGER : INTEGER(r)[i] + 1;
  UNPROTECT(1);
  return r;
}

SEXP C_clab_r_updwn(SEXP ax, SEXP ay, SEXP wd, SEXP sx0, SEXP sy0, SEXP sx1, SEXP sy1, SEXP band,
                    SEXP tol, SEXP twin) {
  clab::who = "updwn";
  const int n = n32(ax), ns = n32(sx0);
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 4));
  for (int j = 0; j < 3; ++j) SET_VECTOR_ELT(r, j, Rf_allocVector(INTSXP, n));
  SET_VECTOR_ELT(r, 3, Rf_allocVector(REALSXP, n));
  int *src = INTEGER(VECTOR_ELT(r, 0));
  kc(clab_updwn(REAL(ax), REAL(ay), REAL(wd), n, REAL(sx0), REAL(sy0), REAL(sx1), REAL(sy1), ns,
                Rf_asReal(band), Rf_asReal(tol), Rf_asInteger(twin), src, INTEGER(VECTOR_ELT(r, 1)),
                INTEGER(VECTOR_ELT(r, 2)), REAL(VECTOR_ELT(r, 3))));
  for (int i = 0; i < n; ++i) src[i] = src[i] < 0 ? NA_INTEGER : src[i] + 1;
  static const char *const nm[] = {"src", "side", "dn", "dst"};
  named(r, nm, 4);
  UNPROTECT(1);
  return r;
}

SEXP C_clab_r_vcx(SEXP sco, SEXP brd, SEXP kind, SEXP cl, SEXP ncl, SEXP cl2, SEXP ncl2, SEXP t,
                  SEXP lag, SEXP fac) {
  clab::who = "vcx";
  const int n = Rf_nrows(sco), p = Rf_ncols(sco);
  SEXP v = PROTECT(Rf_allocMatrix(REALSXP, p, p));
  const int rc = clab_vcx(REAL(sco), n, p, REAL(brd), Rf_asInteger(kind), icodes(cl),
                          Rf_isNull(cl) ? 0 : Rf_asInteger(ncl), icodes(cl2),
                          Rf_isNull(cl2) ? 0 : Rf_asInteger(ncl2), dnul(t), Rf_asInteger(lag),
                          Rf_asReal(fac), REAL(v));
  clab::ichk(rc);
  if (rc == CLAB_EDOM) clab::fail("the time column has a value that is not finite.");
  if (rc != CLAB_OK) clab::fail("%s", clab_strerror(rc));
  UNPROTECT(1);
  return v;
}

SEXP C_clab_r_runlen(SEXP u, SEXP t, SEXP e, SEXP step) {
  clab::who = "exprun";
  const int n = n32(t);
  SEXP r = PROTECT(Rf_allocVector(INTSXP, n));
  int *ord = reinterpret_cast<int *>(R_alloc(static_cast<size_t>(n), sizeof(int)));
  const int rc = clab_runlen(INTEGER(u), REAL(t), REAL(e), n, Rf_asReal(step), INTEGER(r), ord);
  clab::ichk(rc);
  if (rc == CLAB_EDOM) clab::fail("a unit has two rows on one day: give one row per unit and day.");
  if (rc != CLAB_OK) clab::fail("%s", clab_strerror(rc));
  for (int i = 0; i < n; ++i) {
    if (INTEGER(r)[i] < 0) INTEGER(r)[i] = NA_INTEGER;
  }
  UNPROTECT(1);
  return r;
}


// .cmrot(): cmk::rot() of the matrix b by t degrees.
SEXP C_clab_r_cmrot(SEXP b, SEXP t) {
  const int nr = Rf_nrows(b), nc = Rf_ncols(b);
  const std::vector<double> o =
      cmk::rot(std::vector<double>(REAL(b), REAL(b) + XLENGTH(b)), nr, nc, Rf_asReal(t), NA_REAL);
  SEXP r = PROTECT(Rf_allocMatrix(REALSXP, nr, nc));
  std::copy(o.begin(), o.end(), REAL(r));
  UNPROTECT(1);
  return r;
}

// cmcnt(): cmk::cells() of a against b rotated by each of ang; the cells
// x 6 matrix, or NULL where var() of one value would stop in R.
SEXP C_clab_r_cmcnt(SEXP a, SEXP b, SEXP cell, SEXP ang, SEXP maxs, SEXP minv) {
  const int nr = Rf_nrows(a), nc = Rf_ncols(a);
  const std::vector<double> bv(REAL(b), REAL(b) + XLENGTH(b)), av(REAL(ang), REAL(ang) + XLENGTH(ang));
  std::vector<std::vector<double>> bs;
  for (double t : av) bs.push_back(cmk::rot(bv, nr, nc, t, NA_REAL));
  std::vector<double> o;
  if (!cmk::cells(std::vector<double>(REAL(a), REAL(a) + XLENGTH(a)), nr, nc, Rf_asInteger(cell), bs, av,
                  Rf_asInteger(maxs), Rf_asReal(minv), NA_REAL, o)) {
    return R_NilValue;
  }
  const int k = static_cast<int>(o.size() / 6);
  SEXP r = PROTECT(Rf_allocMatrix(REALSXP, k, 6));
  for (int i = 0; i < k; ++i) {
    for (int j = 0; j < 6; ++j) REAL(r)[i + j * k] = o[static_cast<std::size_t>(i) * 6 + j];
  }
  UNPROTECT(1);
  return r;
}

// crstn(): crk::run() of y (a count above 0 in it), type 0 croston, 1
// sba, 2 tsb: list(fit, z, p, d, fc).
SEXP C_clab_r_crstn(SEXP y, SEXP type, SEXP a, SEXP b) {
  const std::size_t n = static_cast<std::size_t>(XLENGTH(y));
  const double *yv = REAL(y);
  std::size_t k = 0;
  while (k < n && !(yv[k] > 0)) ++k;
  const crk::Res o = crk::run(yv, n, k, Rf_asInteger(type), Rf_asReal(a), Rf_asReal(b), NA_REAL);
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 5));
  std::copy(o.fit.begin(), o.fit.end(), REAL(SET_VECTOR_ELT(r, 0, Rf_allocVector(REALSXP, XLENGTH(y)))));
  SET_VECTOR_ELT(r, 1, Rf_ScalarReal(o.z));
  SET_VECTOR_ELT(r, 2, Rf_ScalarReal(o.p));
  SET_VECTOR_ELT(r, 3, Rf_ScalarReal(o.d));
  SET_VECTOR_ELT(r, 4, Rf_ScalarReal(o.fc));
  UNPROTECT(1);
  return r;
}

// .axwdby(): per group (codes from 0, ng of them) of the rows with ok the
// mean wind vector's direction (vdir; NA where the mean vector is shorter
// than 1e-9 of the mean speed) and the mean direction (mdir), each mean
// mean() of R; NaN for a group without a row. dir is double
// (.axwdck()).
SEXP C_clab_r_axwdmv(SEXP dir, SEXP wv, SEXP ok, SEXP code, SEXP ng) {
  const std::size_t n = static_cast<std::size_t>(XLENGTH(ok));
  const std::size_t g = static_cast<std::size_t>(Rf_asInteger(ng));
  std::vector<std::vector<double>> s(g), c(g), w(g), d(g);
  for (std::size_t i = 0; i < n; ++i) {
    if (LOGICAL(ok)[i] != 1) continue;
    const std::size_t k = static_cast<std::size_t>(INTEGER(code)[i]);
    const double di = REAL(dir)[i];
    const double rd = di * 3.14159265358979323846 / 180, wi = REAL(wv)[i];
    s[k].push_back(std::sin(rd) * wi);
    c[k].push_back(std::cos(rd) * wi);
    w[k].push_back(wi);
    d[k].push_back(di);
  }
  SEXP vd = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(g)));
  SEXP md = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(g)));
  for (std::size_t k = 0; k < g; ++k) {
    const double ms = axk::lmean(s[k]), mc = axk::lmean(c[k]);
    double v = axk::rmod(std::atan2(ms, mc) * 180 / 3.14159265358979323846, 360);
    if (std::sqrt(ms * ms + mc * mc) <= 1e-9 * axk::lmean(w[k])) v = NA_REAL;
    REAL(vd)[k] = v;
    REAL(md)[k] = axk::lmean(d[k]);
  }
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, vd);
  SET_VECTOR_ELT(out, 1, md);
  static const char *const nm[] = {"vdir", "mdir"};
  named(out, nm, 2);
  UNPROTECT(3);
  return out;
}

}  // extern "C"
