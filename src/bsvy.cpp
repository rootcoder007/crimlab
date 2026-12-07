// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry points of design-based survey estimates (svymx): checks the
// design and the analysis variable, forms each domain's estimate and its
// influence values, and takes their linearisation variance (svy.cpp); and
// of the sampling designs, smoother and splines of R/estb.R, which checks
// their arguments first (estk.h). Nothing calls back into the R evaluator.
#include <algorithm>
#include <cmath>
#include <vector>

#include "bcol.h"
#include "ebk.h"
#include "edk.h"
#include "estk.h"
#include "pev.h"
#include "pevr.h"
#include "rchk.h"
#include "spin.h"

extern "C" double Rf_qt(double, double, int, int);
extern "C" double Rf_pt(double, double, int, int);

using clab::fail;
using pevr::cols;
using pevr::z;

extern "C" {

//' @srrstats {G2.6} svymx() reads the analysis variable, weights, strata,
//'   first-stage units, population counts and domains as plain vectors of
//'   one length.
//' @noRd
SEXP C_clab_r_svymx(SEXP y, SEXP w, SEXP strata, SEXP psu, SEXP fpc, SEXP stat, SEXP den,
                    SEXP by, SEXP ref, SEXP level, SEXP lonely) {
  clab::who = "svymx";
  static const char *const lo[] = {"fail", "certainty", "adjust"};
  const int lon = Rf_isNull(lonely) ? 0 : csp::pick(lonely, "lonely", lo, 3);
  static const char *const so[] = {"mean", "total", "prop", "ratio", "var"};
  const int sk = csp::pick(stat, "stat", so, 5);
  const double lv = clab::one(level, "level", 0.0, 1.0);
  clab::vec(y, "y");
  SEXP yv = PROTECT(clab::num(y, "y"));
  int np = 1;
  const int n = clab::xlen(yv, "y");
  if (n < 2) fail("`y` must have two values at least.");
  const double *yy = REAL(yv);
  if (sk == 2) {
    for (int i = 0; i < n; ++i) {
      if (yy[i] != 0 && yy[i] != 1) fail("`stat = \"prop\"` needs `y` of 0 and 1.");
    }
  }
  std::vector<double> wv(z(n), 1.0), xv;
  if (!Rf_isNull(w)) {
    SEXP wx = PROTECT(clab::num(w, "w", n, 0.0, true));
    ++np;
    wv.assign(REAL(wx), REAL(wx) + n);
  }
  if (sk == 3) {
    if (Rf_isNull(den)) fail("`stat = \"ratio\"` needs `den`.");
    SEXP dx = PROTECT(clab::num(den, "den", n));
    ++np;
    xv.assign(REAL(dx), REAL(dx) + n);
  } else if (!Rf_isNull(den)) {
    fail("`den` is the denominator of `stat = \"ratio\"`.");
  }
  // strata and first-stage units (nested: a unit label counts within its
  // stratum)
  std::vector<int> st(z(n), 0), ps(z(n));
  int nst = 1;
  if (!Rf_isNull(strata)) {
    csp::lab l = csp::codes(strata, "strata", n);
    st.assign(INTEGER(l.code), INTEGER(l.code) + n);
    nst = l.g;
    UNPROTECT(2);
  }
  std::vector<int> pu(z(n));
  int npu = n;
  if (Rf_isNull(psu)) {
    for (int i = 0; i < n; ++i) pu[z(i)] = i;
  } else {
    csp::lab l = csp::codes(psu, "psu", n);
    pu.assign(INTEGER(l.code), INTEGER(l.code) + n);
    npu = l.g;
    UNPROTECT(2);
  }
  std::vector<int> iw(z(nst) * z(npu));
  const int nps = pev::pairs(st.data(), pu.data(), n, nst, npu, ps.data(), iw.data());
  std::vector<double> nh(z(nst), 0.0);
  {
    std::vector<int> sp(z(nps), -1);
    for (int i = 0; i < n; ++i) sp[z(ps[z(i)])] = st[z(i)];
    for (int a : sp) nh[z(a)] += 1.0;
  }
  for (double v : nh) {
    if (v < 2 && lon == 0) fail("a stratum has one first-stage unit: its variance cannot be estimated.");
  }
  std::vector<double> fv;
  if (!Rf_isNull(fpc)) {
    SEXP fx = PROTECT(clab::num(fpc, "fpc", n, 0.0, true));
    ++np;
    fv.assign(z(nst), -1.0);
    for (int i = 0; i < n; ++i) {
      double &f = fv[z(st[z(i)])];
      if (f >= 0 && f != REAL(fx)[i]) fail("`fpc` must be constant within each stratum.");
      f = REAL(fx)[i];
    }
    for (int h = 0; h < nst; ++h) {
      if (fv[z(h)] < nh[z(h)]) fail("`fpc` must be at least the first-stage units sampled in its stratum.");
    }
  }
  // domains
  std::vector<int> dm(z(n), 0);
  int nd = 1;
  SEXP dlev = R_NilValue;
  if (!Rf_isNull(by)) {
    csp::lab l = csp::codes(by, "by", n);
    dm.assign(INTEGER(l.code), INTEGER(l.code) + n);
    nd = l.g;
    dlev = l.lev;
    np += 2;
  }
  const int r0 = Rf_isNull(ref) || Rf_isNull(by) ? 0 : clab::ref(ref, dlev, nd, "ref", "domain") - 1;
  const double df = nps - nst, tq = Rf_qt(0.5 + 0.5 * lv, df, 1, 0);
  std::vector<double> th(z(nd)), u(z(nd) * z(n), 0.0), cnt(z(nd), 0.0);
  for (int d = 0; d < nd; ++d) {
    double sw = 0, swy = 0, swx = 0, k = 0;
    for (int i = 0; i < n; ++i) {
      if (dm[z(i)] != d) continue;
      sw += wv[z(i)];
      swy += wv[z(i)] * yy[i];
      if (sk == 3) swx += wv[z(i)] * xv[z(i)];
      k += 1;
    }
    cnt[z(d)] = k;
    double *ud = u.data() + z(d) * z(n);
    double t;
    if (sk == 1) {
      t = swy;
      for (int i = 0; i < n; ++i) ud[i] = dm[z(i)] == d ? wv[z(i)] * yy[i] : 0.0;
    } else if (sk == 3) {
      if (swx == 0) fail("`den` sums to 0 in a domain: the ratio is undefined.");
      t = swy / swx;
      for (int i = 0; i < n; ++i) ud[i] = dm[z(i)] == d ? wv[z(i)] * (yy[i] - t * xv[z(i)]) / swx : 0.0;
    } else {
      // a mean; the variance is the mean of (y - ybar)^2 k / (k - 1)
      const double m = swy / sw;
      std::vector<double> zz(z(n));
      for (int i = 0; i < n; ++i) zz[z(i)] = sk == 4 ? (yy[i] - m) * (yy[i] - m) * k / (k - 1) : yy[i];
      if (sk == 4 && k < 2) fail("a domain has one unit: its variance is undefined.");
      t = 0;
      for (int i = 0; i < n; ++i) t += dm[z(i)] == d ? wv[z(i)] * zz[z(i)] / sw : 0.0;
      for (int i = 0; i < n; ++i) ud[i] = dm[z(i)] == d ? wv[z(i)] * (zz[z(i)] - t) / sw : 0.0;
    }
    th[z(d)] = t;
  }
  const double *fp = fv.empty() ? nullptr : fv.data();
  cols c(8);
  SEXP cd = c.str("dom", nd);
  double *ce = c.dbl("est", nd), *cs = c.dbl("se", nd), *cl = c.dbl("lo", nd),
         *ch = c.dbl("hi", nd), *cv = c.dbl("cv", nd), *cn = c.dbl("n", nd);
  double *cdf = c.dbl("df", nd);
  for (int d = 0; d < nd; ++d) {
    const double se = std::sqrt(pev::svar(u.data() + z(d) * z(n), n, st.data(), nst, ps.data(), nps, fp, lon));
    SET_STRING_ELT(cd, d, Rf_isNull(dlev) ? Rf_mkChar("all") : STRING_ELT(dlev, d));
    ce[d] = th[z(d)];
    cs[d] = se;
    cl[d] = th[z(d)] - tq * se;
    ch[d] = th[z(d)] + tq * se;
    cv[d] = th[z(d)] != 0 ? 100 * se / std::fabs(th[z(d)]) : NA_REAL;
    cn[d] = cnt[z(d)];
    cdf[d] = df;
  }
  SEXP est = PROTECT(c.frame());
  ++np;
  SEXP cmp = R_NilValue;
  if (nd > 1) {
    cols k(5);
    SEXP kd = k.str("dom", nd - 1);
    double *kf = k.dbl("diff", nd - 1), *ks = k.dbl("se", nd - 1), *kt = k.dbl("stat", nd - 1),
           *kp = k.dbl("p", nd - 1);
    std::vector<double> ud(z(n));
    for (int d = 0, q = 0; d < nd; ++d) {
      if (d == r0) continue;
      for (int i = 0; i < n; ++i) ud[z(i)] = u[z(d) * z(n) + z(i)] - u[z(r0) * z(n) + z(i)];
      const double se = std::sqrt(pev::svar(ud.data(), n, st.data(), nst, ps.data(), nps, fp, lon));
      SET_STRING_ELT(kd, q, STRING_ELT(dlev, d));
      kf[q] = th[z(d)] - th[z(r0)];
      ks[q] = se;
      kt[q] = kf[q] / se;
      kp[q] = 2 * Rf_pt(-std::fabs(kt[q]), df, 1, 0);
      ++q;
    }
    cmp = PROTECT(k.frame());
    ++np;
  }
  // the design: Kish's effective size and design effect of the weights
  double sw = 0, sw2 = 0;
  for (double v : wv) {
    sw += v;
    sw2 += v * v;
  }
  cols g(7);
  double *g1 = g.dbl("n", 1), *g2 = g.dbl("strata", 1), *g3 = g.dbl("psu", 1),
         *g4 = g.dbl("sumw", 1), *g5 = g.dbl("df", 1), *g6 = g.dbl("effn", 1),
         *g7 = g.dbl("deffw", 1);
  g1[0] = n;
  g2[0] = nst;
  g3[0] = nps;
  g4[0] = sw;
  g5[0] = df;
  g6[0] = sw * sw / sw2;
  g7[0] = n * sw2 / (sw * sw);
  SEXP des = PROTECT(g.frame());
  SEXP s1 = PROTECT(Rf_mkString(so[sk])), l1 = PROTECT(Rf_ScalarReal(lv));
  np += 3;
  SEXP out = PROTECT(pevr::nlist({{"est", est}, {"cmp", cmp}, {"des", des}, {"stat", s1},
                                  {"level", l1}}));
  Rf_classgets(out, PROTECT(Rf_mkString("svymx")));
  UNPROTECT(np + 2);
  return out;
}

// kalfl() after the checks of R/estb.R: y (NA where missing), the
// variances var (c(eps, eta, zeta); NULL: estimated), tr, the start
// variance p0 (NA: exact diffuse), h and the normal quantile z:
// list(states, fc, v, ll, w) of estk::kfrun().
SEXP C_clab_r_kalfl(SEXP y, SEXP var, SEXP tr, SEXP p0, SEXP h, SEXP z) {
  clab::who = "kalfl";
  const std::vector<double> yv(REAL(y), REAL(y) + XLENGTH(y));
  double v[3] = {0, 0, 0}, y1 = NA_REAL;
  if (!Rf_isNull(var)) std::copy(REAL(var), REAL(var) + 3, v);
  for (double e : yv) {
    if (!std::isnan(e)) {
      y1 = e;
      break;
    }
  }
  const bool t = Rf_asLogical(tr) == TRUE;
  const int nh = Rf_asInteger(h), n = static_cast<int>(yv.size());
  const estk::Kfo k = estk::kfrun(yv, v, Rf_isNull(var), y1, Rf_asReal(p0), t, static_cast<std::size_t>(nh),
                                  Rf_asReal(z));
  static const char *const sn[] = {"t", "y", "pred", "predse", "resid", "filt", "fse",
                                   "smo", "sse", "slope", "slse", "sslope", "ssse"};
  static const char *const fn[] = {"h", "fc", "se", "lo", "hi"};
  static const char *const on[] = {"states", "fc", "v", "ll", "w"};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 5));
  bj::cols st(13, n), fc(5, nh);
  int *ti = st.itg("t");
  for (int i = 0; i < n; ++i) ti[i] = i + 1;
  for (int j = 1; j < (t ? 13 : 9); ++j) std::copy(k.st[j].begin(), k.st[j].end(), st.dbl(sn[j]));
  ti = fc.itg("h");
  for (int i = 0; i < nh; ++i) ti[i] = i + 1;
  for (int j = 1; j < 5; ++j) std::copy(k.fc[j].begin(), k.fc[j].end(), fc.dbl(fn[j]));
  SET_VECTOR_ELT(out, 0, st.done());
  SET_VECTOR_ELT(out, 1, fc.done());
  SEXP vv = Rf_allocVector(REALSXP, 3);
  SET_VECTOR_ELT(out, 2, vv);
  std::copy(v, v + 3, REAL(vv));
  SET_VECTOR_ELT(out, 3, Rf_ScalarReal(k.ll));
  SET_VECTOR_ELT(out, 4, Rf_ScalarInteger(k.w));
  SEXP r = clab::nlist(out, on);
  UNPROTECT(3);
  return r;
}

// splfit() of type "ns" or "ps" after the checks of R/estb.R: y, x and
// newx (NULL: none); the bases nsx and nsnx of "ns" (NULL for "ps"); ps,
// c(lo, hi, nseg) of "ps" (NULL for "ns"); lambda (NA: by GCV) and level:
// list(fit, pred, coef, edf, s2, lambda, gcv) of estk::esfit().
SEXP C_clab_r_splfit(SEXP y, SEXP x, SEXP newx, SEXP nsx, SEXP nsnx, SEXP ps, SEXP lambda, SEXP level) {
  clab::who = "splfit";
  auto vec = [](SEXP v) { return std::vector<double>(REAL(v), REAL(v) + XLENGTH(v)); };
  auto mat = [](SEXP m) {
    estk::Esm r = estk::esmat(static_cast<std::size_t>(Rf_nrows(m)), static_cast<std::size_t>(Rf_ncols(m)));
    std::copy(REAL(m), REAL(m) + XLENGTH(m), r.v.begin());
    return r;
  };
  const std::vector<double> yv = vec(y);
  const bool bs = !Rf_isNull(ps), hn = !Rf_isNull(newx);
  estk::Esm bx, nb, pen;
  if (bs) {
    const double *q = REAL(ps);
    const int ns = static_cast<int>(q[2]);
    bx = estk::esbsp(vec(x), q[0], q[1], ns);
    pen = estk::espen(static_cast<std::size_t>(ns) + 3);
    if (hn) nb = estk::esbsp(vec(newx), q[0], q[1], ns);
  } else {
    bx = mat(nsx);
    if (hn) nb = mat(nsnx);
  }
  double lam = Rf_asReal(lambda);
  std::vector<double> g[3];
  estk::Esf f;
  if (!estk::esfit(bx, bs ? &pen : nullptr, yv, lam, g, f)) {
    fail("the basis is singular at these `x`: use fewer knots or segments, or a `lambda` above 0.");
  }
  const double tq = Rf_qt(1 - (1 - Rf_asReal(level)) / 2, static_cast<double>(yv.size()) - f.edf, 1, 0);
  static const char *const cn[] = {"fit", "se", "lo", "hi"};
  // the table of x (and y) with the fit, se, lo and hi at the basis rows b
  auto tab = [&](SEXP xs, SEXP ys, const estk::Esm &b) {
    std::vector<double> o[4];
    estk::esci(b, f, tq, o);
    bj::cols t(6, static_cast<int>(b.nr));
    // x recycled to the rows of b, as data.frame() did: the "ns" basis of
    // one newx has the k - 2 rows cbind() makes of it
    double *xc = t.dbl("x");
    for (std::size_t i = 0; i < b.nr; ++i) xc[i] = REAL(xs)[i % static_cast<std::size_t>(XLENGTH(xs))];
    if (ys != R_NilValue) t.put("y", ys);
    for (int j = 0; j < 4; ++j) std::copy(o[j].begin(), o[j].end(), t.dbl(cn[j]));
    SEXP r = t.done();
    UNPROTECT(1);
    return r;
  };
  static const char *const on[] = {"fit", "pred", "coef", "edf", "s2", "lambda", "gcv"};
  static const char *const gn[] = {"lambda", "edf", "gcv"};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 7));
  SET_VECTOR_ELT(out, 0, tab(x, y, bx));
  if (hn) SET_VECTOR_ELT(out, 1, tab(newx, R_NilValue, nb));
  SEXP cf = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(f.beta.size()));
  SET_VECTOR_ELT(out, 2, cf);
  std::copy(f.beta.begin(), f.beta.end(), REAL(cf));
  SET_VECTOR_ELT(out, 3, Rf_ScalarReal(f.edf));
  SET_VECTOR_ELT(out, 4, Rf_ScalarReal(f.s2));
  SET_VECTOR_ELT(out, 5, Rf_ScalarReal(lam));
  if (!g[0].empty()) {
    bj::cols t(3, static_cast<int>(g[0].size()));
    for (int j = 0; j < 3; ++j) std::copy(g[j].begin(), g[j].end(), t.dbl(gn[j]));
    SET_VECTOR_ELT(out, 6, t.done());
    UNPROTECT(1);
  }
  SEXP r = clab::nlist(out, on);
  UNPROTECT(1);
  return r;
}

// strsmp()'s allocation after the checks of R/estb.R: the weights a, the
// stratum sizes big, the least sizes lb and n: list(x, k), the real
// allocation (estk::esalc()) and the whole one (estk::esrnd()).
SEXP C_clab_r_ebalc(SEXP a, SEXP big, SEXP lb, SEXP n) {
  clab::who = "strsmp";
  auto vec = [](SEXP v) {
    std::vector<double> r(static_cast<std::size_t>(XLENGTH(v)));
    for (R_xlen_t i = 0; i < XLENGTH(v); ++i) r[static_cast<std::size_t>(i)] = TYPEOF(v) == INTSXP ? INTEGER(v)[i] : REAL(v)[i];
    return r;
  };
  const std::vector<double> bg = vec(big), x = estk::esalc(vec(a), bg, vec(lb), Rf_asReal(n));
  const std::vector<double> k = estk::esrnd(x, bg, Rf_asReal(n));
  static const char *const nm[] = {"x", "k"};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, Rf_allocVector(REALSXP, static_cast<R_xlen_t>(x.size())));
  SET_VECTOR_ELT(out, 1, Rf_allocVector(REALSXP, static_cast<R_xlen_t>(k.size())));
  std::copy(x.begin(), x.end(), REAL(VECTOR_ELT(out, 0)));
  std::copy(k.begin(), k.end(), REAL(VECTOR_ELT(out, 1)));
  SEXP r = clab::nlist(out, nm);
  UNPROTECT(1);
  return r;
}

// The rows (from 1, in frame order) that strsmp() and clssmp() draw: in
// each stratum of code (from 1) the k[h] units of least uniform u
// (estk::esdraw()).
SEXP C_clab_r_ebdraw(SEXP code, SEXP k, SEXP u) {
  clab::who = "strsmp";
  std::vector<int> c(INTEGER(code), INTEGER(code) + XLENGTH(code));
  for (int &e : c) --e;
  std::vector<double> kv(static_cast<std::size_t>(XLENGTH(k)));
  for (R_xlen_t i = 0; i < XLENGTH(k); ++i) kv[static_cast<std::size_t>(i)] = TYPEOF(k) == INTSXP ? INTEGER(k)[i] : REAL(k)[i];
  const std::vector<std::size_t> o = estk::esdraw(c, kv, REAL(u));
  SEXP r = Rf_allocVector(INTSXP, static_cast<R_xlen_t>(o.size()));
  for (std::size_t i = 0; i < o.size(); ++i) INTEGER(r)[i] = static_cast<int>(o[i]) + 1;
  return r;
}

// jdgdsp()'s counts, statistic and permutation p-value after the checks
// of R/estb.R: the judge and stratum codes (from 1) and their numbers of
// levels, the decisions d (0 or 1), nperm and seed: list(n, o, e, vs, q,
// df, pperm) of estk::jdcmh().
SEXP C_clab_r_jdcmh(SEXP jc, SEXP sc, SEXP d, SEXP nj, SEXP ns, SEXP nperm, SEXP seed) {
  clab::who = "jdgdsp";
  auto ints = [](SEXP v, int sh) {
    std::vector<int> r(INTEGER(v), INTEGER(v) + XLENGTH(v));
    for (int &e : r) e -= sh;
    return r;
  };
  const estk::Jdm m = estk::jdcmh(ints(jc, 1), ints(sc, 1), ints(d, 0), static_cast<std::size_t>(Rf_asInteger(nj)),
                                  static_cast<std::size_t>(Rf_asInteger(ns)), Rf_asInteger(nperm), Rf_asReal(seed));
  static const char *const nm[] = {"n", "o", "e", "vs", "q", "df", "pperm"};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 7));
  const std::vector<double> *v[] = {&m.nr, &m.o, &m.e, &m.vs};
  for (int k = 0; k < 4; ++k) {
    SEXP x = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(v[k]->size()));
    SET_VECTOR_ELT(out, k, x);
    std::copy(v[k]->begin(), v[k]->end(), REAL(x));
  }
  SET_VECTOR_ELT(out, 4, Rf_ScalarReal(m.q));
  // an integer rank, as sum() of the logical pivots kept; 0 as a double
  SET_VECTOR_ELT(out, 5, m.df > 0 ? Rf_ScalarInteger(static_cast<int>(m.df)) : Rf_ScalarReal(0));
  SET_VECTOR_ELT(out, 6, Rf_ScalarReal(m.pp));
  SEXP r = clab::nlist(out, nm);
  UNPROTECT(1);
  return r;
}

// ebsafe()'s estimates after the checks of R/ebsafe.R (ebk::ebsafe()):
// the site codes (from 1) of nl sites, year, after, obs, pred, k (one per
// row) and ba; list(col, err, at, bef, lam, vlam, pi, theta, sd), col
// the 8 or 12 columns of the table, at the site (from 1) of a refusal.
SEXP C_clab_r_ebsafe(SEXP sc, SEXP nl, SEXP yr, SEXP af, SEXP obs, SEXP pred, SEXP k, SEXP ba) {
  const R_xlen_t m = XLENGTH(sc);
  std::vector<int> s(INTEGER(sc), INTEGER(sc) + m);
  for (int &e : s) --e;
  std::vector<char> a(static_cast<std::size_t>(m));
  for (R_xlen_t i = 0; i < m; ++i) a[static_cast<std::size_t>(i)] = LOGICAL(af)[i] == TRUE;
  const auto dv = [](SEXP x) { return std::vector<double>(REAL(x), REAL(x) + XLENGTH(x)); };
  const bool b = Rf_asLogical(ba) == TRUE;
  const ebk::Ebs r = ebk::ebsafe(s, Rf_asInteger(nl), dv(yr), a, dv(obs), dv(pred), dv(k), b);
  const int nc = b ? 12 : 8;
  SEXP cl = PROTECT(Rf_allocVector(VECSXP, nc));
  for (int j = 0; j < nc; ++j) {
    SEXP x = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(r.col[j].size()));
    SET_VECTOR_ELT(cl, j, x);
    std::copy(r.col[j].begin(), r.col[j].end(), REAL(x));
  }
  static const char *const nm[] = {"col", "err", "at", "bef", "lam", "vlam", "pi", "theta", "sd"};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 9));
  SET_VECTOR_ELT(out, 0, cl);
  SET_VECTOR_ELT(out, 1, Rf_ScalarInteger(r.err));
  SET_VECTOR_ELT(out, 2, Rf_ScalarInteger(r.at + 1));
  SET_VECTOR_ELT(out, 3, Rf_ScalarLogical(r.bef));
  const double d[] = {r.lam, r.v, r.pi, r.th, r.sd};
  for (int j = 0; j < 5; ++j) SET_VECTOR_ELT(out, 4 + j, Rf_ScalarReal(d[j]));
  SEXP res = clab::nlist(out, nm);
  UNPROTECT(2);
  return res;
}

// ediv()'s tests after the checks of R/ediv.R (edk::run()): the T x T
// distances d (to the power alpha), minseg, nperm, sig and seed;
// list(cpt, q, p), one entry per test, NA where no split fits.
SEXP C_clab_r_ediv(SEXP d, SEXP ms, SEXP nperm, SEXP sig, SEXP seed) {
  const std::size_t T = static_cast<std::size_t>(Rf_nrows(d));
  const edk::Ed e = edk::run(std::vector<double>(REAL(d), REAL(d) + XLENGTH(d)), T, Rf_asReal(ms),
                             Rf_asReal(nperm), Rf_asReal(sig), Rf_asReal(seed));
  static const char *const nm[] = {"cpt", "q", "p"};
  const std::vector<double> *v[] = {&e.cpt, &e.q, &e.p};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
  for (int k = 0; k < 3; ++k) {
    SEXP x = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(v[k]->size()));
    SET_VECTOR_ELT(out, k, x);
    for (std::size_t i = 0; i < v[k]->size(); ++i) REAL(x)[i] = std::isnan((*v[k])[i]) ? NA_REAL : (*v[k])[i];
  }
  SEXP r = clab::nlist(out, nm);
  UNPROTECT(1);
  return r;
}

// .edbest() of ediv(): the distances d, the segments sg and minseg;
// c(tau, Q), NA and -Inf when no split fits.
SEXP C_clab_r_edbest(SEXP d, SEXP sg, SEXP ms) {
  const std::size_t T = static_cast<std::size_t>(Rf_nrows(d));
  std::vector<std::size_t> id(T);
  for (std::size_t i = 0; i < T; ++i) id[i] = i;
  double bt = NAN, bq = 0;
  edk::best(std::vector<double>(REAL(d), REAL(d) + XLENGTH(d)), T, id,
            std::vector<double>(REAL(sg), REAL(sg) + XLENGTH(sg)), Rf_asReal(ms), bt, bq);
  SEXP r = PROTECT(Rf_allocVector(REALSXP, 2));
  REAL(r)[0] = std::isnan(bt) ? NA_REAL : bt;
  REAL(r)[1] = bq;
  UNPROTECT(1);
  return r;
}

// .edperm() of ediv(): the segments sg and the uniforms u; the
// permutation (from 1) within each segment.
SEXP C_clab_r_edperm(SEXP sg, SEXP u) {
  const std::size_t T = static_cast<std::size_t>(XLENGTH(u));
  const std::vector<std::size_t> pm = edk::perm(std::vector<double>(REAL(sg), REAL(sg) + XLENGTH(sg)), REAL(u), T);
  SEXP r = PROTECT(Rf_allocVector(INTSXP, static_cast<R_xlen_t>(T)));
  for (std::size_t i = 0; i < T; ++i) INTEGER(r)[i] = static_cast<int>(pm[i]) + 1;
  UNPROTECT(1);
  return r;
}

}  // extern "C"
