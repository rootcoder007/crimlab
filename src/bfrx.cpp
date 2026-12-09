// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry points of pedlr(), gmixlr() and cmpsc(): the shapes of the
// arguments are checked here, in the words clab_jrun() uses too; the rest
// of the checks and the arithmetic are frx:: (frx.h) and the kernels.
// Every C++ object is gone before an error is raised: a refusal from frx
// is copied to a buffer and raised once its scope has closed.
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <Rmath.h>
#include <initializer_list>
#include <string>
#include <vector>

#include "crimlab.h"
#include "adhk.h"
#include "frak.h"
#include "frx.h"
#include "rchk.h"

namespace {

char msg[1024];

void say(const std::string &s) { std::snprintf(msg, sizeof msg, "%s", s.c_str()); }

// the column nm of the data frame df, or R_NilValue
SEXP dcol(SEXP df, const char *nm) {
  SEXP n = Rf_getAttrib(df, R_NamesSymbol);
  for (R_xlen_t i = 0; i < Rf_xlength(n); ++i) {
    if (std::strcmp(Rf_translateCharUTF8(STRING_ELT(n, i)), nm) == 0) return VECTOR_ELT(df, i);
  }
  return R_NilValue;
}

bool isdf(SEXP x, std::initializer_list<const char *> cols) {
  if (!Rf_inherits(x, "data.frame")) return false;
  for (const char *c : cols) {
    if (Rf_isNull(dcol(x, c))) return false;
  }
  return true;
}

// as.character() of a column; false (and msg) for dates and times
bool lab(SEXP x, const char *an, frx::Lab &l) {
  SEXP s = PROTECT(clab::labs(x));
  if (Rf_isNull(s) || TYPEOF(s) != STRSXP) {
    UNPROTECT(1);
    say(std::string("`") + an + "` must hold labels: text or numbers.");
    return false;
  }
  const R_xlen_t n = XLENGTH(s);
  l.s.resize(static_cast<std::size_t>(n));
  l.na.resize(static_cast<std::size_t>(n));
  for (R_xlen_t i = 0; i < n; ++i) {
    SEXP e = STRING_ELT(s, i);
    l.na[static_cast<std::size_t>(i)] = e == NA_STRING;
    if (e != NA_STRING) l.s[static_cast<std::size_t>(i)] = Rf_translateCharUTF8(e);
  }
  UNPROTECT(1);
  return true;
}

SEXP strs(const std::vector<std::string> &v) {
  SEXP s = PROTECT(Rf_allocVector(STRSXP, static_cast<R_xlen_t>(v.size())));
  for (std::size_t i = 0; i < v.size(); ++i) {
    SET_STRING_ELT(s, static_cast<R_xlen_t>(i), Rf_mkCharCE(v[i].c_str(), CE_UTF8));
  }
  UNPROTECT(1);
  return s;
}

SEXP reals(const std::vector<double> &v) {
  SEXP s = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(v.size()));
  for (std::size_t i = 0; i < v.size(); ++i) REAL(s)[i] = v[i];
  return s;
}

// a double vector as std::vector
std::vector<double> dv(SEXP x) { return std::vector<double>(REAL(x), REAL(x) + XLENGTH(x)); }

SEXP classed(SEXP x, const char *cl) {
  SEXP c = PROTECT(Rf_mkString(cl));
  Rf_classgets(x, c);
  UNPROTECT(1);
  return x;
}

// pedlr() once its arguments have their shapes: the result, or R_NilValue
// with msg set; code receives the error code
SEXP pedrun(SEXP ped, SEXP geno, SEXP freq, SEXP alt, SEXP mut, SEXP rate, SEXP range, int *code) {
  frx::PedIn in;
  const bool ok = lab(dcol(ped, "id"), "ped", in.id) && lab(dcol(ped, "fid"), "ped", in.fid) &&
                  lab(dcol(ped, "mid"), "ped", in.mid) &&
                  (Rf_isNull(alt) || (lab(dcol(alt, "id"), "alt", in.aid) && lab(dcol(alt, "fid"), "alt", in.afid) &&
                                      lab(dcol(alt, "mid"), "alt", in.amid))) &&
                  lab(dcol(geno, "id"), "geno", in.gid) && lab(dcol(geno, "locus"), "geno", in.gloc) &&
                  lab(dcol(geno, "a1"), "geno", in.ga1) && lab(dcol(geno, "a2"), "geno", in.ga2) &&
                  lab(dcol(freq, "locus"), "freq", in.floc) && lab(dcol(freq, "allele"), "freq", in.fal);
  if (!ok) {
    *code = CLAB_EARG;
    return R_NilValue;
  }
  in.hasalt = !Rf_isNull(alt);
  SEXP fq = PROTECT(Rf_coerceVector(dcol(freq, "freq"), REALSXP));
  in.fq.assign(REAL(fq), REAL(fq) + XLENGTH(fq));
  SEXP rt = PROTECT(Rf_coerceVector(rate, REALSXP));
  in.rate.assign(REAL(rt), REAL(rt) + XLENGTH(rt));
  UNPROTECT(2);
  in.mut = Rf_translateCharUTF8(STRING_ELT(mut, 0));
  in.range = clab::val1(range);
  frx::PedOut o;
  std::string err;
  *code = frx::pedlr(in, o, err);
  if (*code != CLAB_OK) {
    say(err);
    return R_NilValue;
  }
  SEXP loc = PROTECT(Rf_allocVector(VECSXP, 4));
  SET_VECTOR_ELT(loc, 0, strs(o.loc));
  SET_VECTOR_ELT(loc, 1, reals(o.l1));
  SET_VECTOR_ELT(loc, 2, reals(o.l2));
  SET_VECTOR_ELT(loc, 3, reals(o.lr));
  static const char *const ln[] = {"locus", "l1", "l2", "lr"};
  clab::frame(loc, ln);
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 4));
  SET_VECTOR_ELT(out, 0, loc);
  SET_VECTOR_ELT(out, 1, Rf_ScalarReal(o.log10lr));
  SET_VECTOR_ELT(out, 2, Rf_ScalarReal(std::pow(10.0, o.log10lr)));
  SET_VECTOR_ELT(out, 3, Rf_mkString(in.mut.c_str()));
  static const char *const on[] = {"locus", "log10lr", "lr", "mut"};
  clab::nlist(out, on);
  UNPROTECT(2);
  return classed(out, "pedlr");
}

// labels from an atomic vector (NULL: none); false for anything else
bool names(SEXP x, std::vector<std::string> &out) {
  out.clear();
  if (Rf_isNull(x)) return true;
  if (!Rf_isVectorAtomic(x) || !(TYPEOF(x) == STRSXP || clab::isnum(x))) return false;
  frx::Lab l;
  if (!lab(x, "hp", l)) return false;
  for (std::size_t i = 0; i < l.s.size(); ++i) {
    if (l.na[i]) return false;
    out.push_back(l.s[i]);
  }
  return true;
}

SEXP nas(const double *x, int n) {
  SEXP s = Rf_allocVector(REALSXP, n);
  for (int i = 0; i < n; ++i) REAL(s)[i] = std::isnan(x[i]) ? NA_REAL : x[i];
  return s;
}

// gmixlr() once its arguments have their shapes
SEXP gmxrun(SEXP peaks, SEXP freq, SEXP ref, SEXP hp, SEXP nc, SEXP hd, SEXP at, SEXP pc, SEXP lambda,
            SEXP theta, SEXP stut, SEXP deg, SEXP par, int *code) {
  frx::GmxIn in;
  *code = CLAB_EARG;
  if (!names(hp, in.hp)) {
    say("`hp` must be the ids of profiles in `ref`.");
    return R_NilValue;
  }
  if (!names(hd, in.hd)) {
    say("`hd` must be NULL or the ids of profiles in `ref`.");
    return R_NilValue;
  }
  const bool ok = lab(dcol(peaks, "locus"), "peaks", in.ploc) && lab(dcol(peaks, "allele"), "peaks", in.pal) &&
                  lab(dcol(freq, "locus"), "freq", in.floc) && lab(dcol(freq, "allele"), "freq", in.fal) &&
                  (Rf_isNull(ref) || (lab(dcol(ref, "id"), "ref", in.rid) && lab(dcol(ref, "locus"), "ref", in.rloc) &&
                                      lab(dcol(ref, "a1"), "ref", in.ra1) && lab(dcol(ref, "a2"), "ref", in.ra2)));
  if (!ok) return R_NilValue;
  SEXP h = PROTECT(Rf_coerceVector(dcol(peaks, "height"), REALSXP));
  in.ph.assign(REAL(h), REAL(h) + XLENGTH(h));
  SEXP f = PROTECT(Rf_coerceVector(dcol(freq, "freq"), REALSXP));
  in.fq.assign(REAL(f), REAL(f) + XLENGTH(f));
  in.hassz = !Rf_isNull(dcol(freq, "size"));
  if (in.hassz) {
    SEXP z = PROTECT(Rf_coerceVector(dcol(freq, "size"), REALSXP));
    in.fsz.assign(REAL(z), REAL(z) + XLENGTH(z));
    UNPROTECT(1);
  }
  if (!Rf_isNull(par)) {
    SEXP pv = PROTECT(Rf_coerceVector(par, REALSXP));
    SEXP pn = Rf_getAttrib(par, R_NamesSymbol);
    in.haspar = true;
    for (R_xlen_t i = 0; i < XLENGTH(pv); ++i) {
      in.par.push_back(REAL(pv)[i]);
      in.parnm.push_back(Rf_translateCharUTF8(STRING_ELT(pn, i)));
    }
    UNPROTECT(1);
  }
  UNPROTECT(2);
  in.nc = clab::val1(nc);
  in.at = clab::val1(at);
  in.pc = clab::val1(pc);
  in.lambda = clab::val1(lambda);
  in.theta = clab::val1(theta);
  in.stut = Rf_asLogical(stut) == TRUE;
  in.deg = Rf_asLogical(deg) == TRUE;
  frx::GmxOut o;
  std::string err;
  *code = frx::gmixlr(in, o, err);
  if (*code != CLAB_OK) {
    say(err);
    return R_NilValue;
  }
  SEXP fit = PROTECT(Rf_allocVector(VECSXP, 8));
  SET_VECTOR_ELT(fit, 0, strs({"hp", "hd"}));
  SET_VECTOR_ELT(fit, 1, nas(o.loglik, 2));
  SET_VECTOR_ELT(fit, 2, nas(o.mu, 2));
  SET_VECTOR_ELT(fit, 3, nas(o.omega, 2));
  SET_VECTOR_ELT(fit, 4, nas(o.beta, 2));
  SET_VECTOR_ELT(fit, 5, nas(o.xi, 2));
  SEXP cv = Rf_allocVector(LGLSXP, 2);
  SET_VECTOR_ELT(fit, 6, cv);
  SEXP it = Rf_allocVector(REALSXP, 2);
  SET_VECTOR_ELT(fit, 7, it);
  for (int k = 0; k < 2; ++k) {
    LOGICAL(cv)[k] = o.conv[k] < 0 ? NA_LOGICAL : o.conv[k] == 1;
    REAL(it)[k] = o.iter[k];
  }
  static const char *const fn[] = {"hyp", "loglik", "mu", "omega", "beta", "xi", "conv", "iter"};
  clab::frame(fit, fn);
  std::vector<std::string> hy, who;
  std::vector<double> m;
  for (int k = 0; k < 2; ++k) {
    for (std::size_t j = 0; j < o.who[k].size(); ++j) {
      hy.push_back(k ? "hd" : "hp");
      who.push_back(o.who[k][j]);
      m.push_back(o.m[k][j]);
    }
  }
  SEXP mx = PROTECT(Rf_allocVector(VECSXP, 3));
  SET_VECTOR_ELT(mx, 0, strs(hy));
  SET_VECTOR_ELT(mx, 1, strs(who));
  SET_VECTOR_ELT(mx, 2, reals(m));
  static const char *const mn[] = {"hyp", "who", "m"};
  clab::frame(mx, mn);
  SEXP lc = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(lc, 0, strs(o.loc));
  SET_VECTOR_ELT(lc, 1, reals(o.llr));
  static const char *const lnm[] = {"locus", "log10lr"};
  clab::frame(lc, lnm);
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 5));
  SET_VECTOR_ELT(out, 0, Rf_ScalarReal(std::pow(10.0, o.log10lr)));
  SET_VECTOR_ELT(out, 1, Rf_ScalarReal(o.log10lr));
  SET_VECTOR_ELT(out, 2, fit);
  SET_VECTOR_ELT(out, 3, mx);
  SET_VECTOR_ELT(out, 4, lc);
  static const char *const on[] = {"lr", "log10lr", "fit", "mix", "locus"};
  clab::nlist(out, on);
  UNPROTECT(4);
  return classed(out, "gmixlr");
}

}  // namespace

extern "C" {

//' @srrstats {G2.3} The character argument mut (pedlr()) is checked
//'   against none, equal and step, and refused otherwise.
//' @srrstats {G2.3b} mut is matched exactly, case included.
//' @noRd
SEXP C_clab_r_pedlr(SEXP ped, SEXP geno, SEXP freq, SEXP alt, SEXP mut, SEXP rate, SEXP range) {
  clab::who = "pedlr";
  if (!isdf(ped, {"id", "fid", "mid"})) clab::fail("`ped` must be a data frame with columns id, fid and mid.");
  if (!isdf(geno, {"id", "locus", "a1", "a2"})) {
    clab::fail("`geno` must be a data frame with columns id, locus, a1 and a2.");
  }
  if (!isdf(freq, {"locus", "allele", "freq"})) {
    clab::fail("`freq` must be a data frame with columns locus, allele and freq.");
  }
  if (!clab::isnum(dcol(freq, "freq"))) clab::fail("`freq$freq` must be numbers.");
  if (!Rf_isNull(alt) && !isdf(alt, {"id", "fid", "mid"})) {
    clab::fail("`alt` must be NULL or a data frame with columns id, fid and mid.");
  }
  if (TYPEOF(mut) != STRSXP || clab::xlen(mut, "mut") != 1 || STRING_ELT(mut, 0) == NA_STRING) {
    clab::fail("`mut` must be one of none, equal, step.");
  }
  if (!clab::isnum(rate)) clab::fail("`rate` must be one or two numbers from 0 to 1.");
  msg[0] = '\0';
  int code = CLAB_OK;
  SEXP out = pedrun(ped, geno, freq, alt, mut, rate, range, &code);
  clab::ichk(code);
  if (msg[0] != '\0') clab::fail("%s", msg);
  return out;
}

SEXP C_clab_r_gmixlr(SEXP peaks, SEXP freq, SEXP ref, SEXP hp, SEXP nc, SEXP hd, SEXP at, SEXP pc,
                     SEXP lambda, SEXP theta, SEXP stut, SEXP deg, SEXP par) {
  clab::who = "gmixlr";
  if (!isdf(peaks, {"locus", "allele", "height"})) {
    clab::fail("`peaks` must be a data frame with columns locus, allele and height.");
  }
  if (!clab::isnum(dcol(peaks, "height"))) clab::fail("`peaks$height` must be numbers.");
  if (!isdf(freq, {"locus", "allele", "freq"})) {
    clab::fail("`freq` must be a data frame with columns locus, allele and freq.");
  }
  if (!clab::isnum(dcol(freq, "freq"))) clab::fail("`freq$freq` must be numbers.");
  if (!Rf_isNull(dcol(freq, "size")) && !clab::isnum(dcol(freq, "size"))) clab::fail("`freq$size` must be numbers.");
  if (!Rf_isNull(ref) && !isdf(ref, {"id", "locus", "a1", "a2"})) {
    clab::fail("`ref` must be NULL or a data frame with columns id, locus, a1 and a2.");
  }
  for (SEXP b : {stut, deg}) {
    if (TYPEOF(b) != LGLSXP || XLENGTH(b) != 1 || LOGICAL(b)[0] == NA_LOGICAL) {
      clab::fail("`%s` must be TRUE or FALSE.", b == stut ? "stut" : "deg");
    }
  }
  if (!Rf_isNull(par) && (!clab::isnum(par) || Rf_isNull(Rf_getAttrib(par, R_NamesSymbol)))) {
    clab::fail("`par` must be NULL or named numbers.");
  }
  msg[0] = '\0';
  int code = CLAB_OK;
  SEXP out = gmxrun(peaks, freq, ref, hp, nc, hd, at, pc, lambda, theta, stut, deg, par, &code);
  clab::ichk(code);
  if (msg[0] != '\0') clab::fail("%s", msg);
  return out;
}

SEXP C_clab_r_cmpsc(SEXP a, SEXP b, SEXP len, SEXP npeaks, SEXP tx, SEXP full) {
  clab::who = "cmpsc";
  for (SEXP x : {a, b}) {
    const char *an = x == a ? "a" : "b";
    clab::unlab(x, an);
    bool lna = TYPEOF(x) == LGLSXP;
    for (R_xlen_t i = 0; lna && i < clab::xlen(x, an); ++i) lna = LOGICAL(x)[i] == NA_LOGICAL;
    if (!(clab::isnum(x) || lna) || clab::xlen(x, an) < 1) {
      clab::fail("`%s` must be numbers (NA for a missing point), not infinite.", an);
    }
    clab::vec(x, an);
  }
  SEXP av = PROTECT(Rf_coerceVector(a, REALSXP)), bv = PROTECT(Rf_coerceVector(b, REALSXP));
  for (SEXP x : {av, bv}) {
    for (R_xlen_t i = 0; i < XLENGTH(x); ++i) {
      if (std::isinf(REAL(x)[i])) clab::fail("`%s` must be numbers (NA for a missing point), not infinite.", x == av ? "a" : "b");
    }
  }
  const int na = clab::xlen(av, "a"), nb = clab::xlen(bv, "b");
  const int ln = clab::whole(len, "len", 2);
  int f0 = 0, f1 = na - 1;
  while (f0 < na && ISNAN(REAL(av)[f0])) ++f0;
  while (f1 >= f0 && ISNAN(REAL(av)[f1])) --f1;
  if (f1 - f0 + 1 < ln) clab::fail("`a` must hold at least `len` points from its first value to its last.");
  if (!clab::isnum(npeaks) || clab::xlen(npeaks, "npeaks") < 1 || clab::xlen(npeaks, "npeaks") > 8) {
    clab::fail("`npeaks` must be one to eight whole numbers from 1.");
  }
  SEXP pv = PROTECT(Rf_coerceVector(npeaks, REALSXP));
  int pk[8];
  for (R_xlen_t i = 0; i < XLENGTH(pv); ++i) {
    const double v = REAL(pv)[i];
    if (!(v >= 1 && v <= INT_MAX && v == std::floor(v))) clab::fail("`npeaks` must be one to eight whole numbers from 1.");
    pk[i] = static_cast<int>(v);
  }
  const int t = clab::whole(tx, "tx", 0);
  if (TYPEOF(full) != LGLSXP || clab::xlen(full, "full") != 1 || LOGICAL(full)[0] == NA_LOGICAL) {
    clab::fail("`full` must be TRUE or FALSE.");
  }
  const int ns = (f1 - f0 + 1) / ln;
  SEXP cc = PROTECT(Rf_allocVector(REALSXP, ns)), cm = PROTECT(Rf_allocVector(LGLSXP, ns));
  int off = 0, nseg = 0, sc = 0;
  double pos = 0;
  const int rc = clab_cmpsc(REAL(av), na, REAL(bv), nb, ln, pk, static_cast<int>(XLENGTH(pv)), t, LOGICAL(full)[0],
                            &off, &nseg, &sc, &pos, REAL(cc), LOGICAL(cm));
  clab::ichk(rc);
  if (rc == CLAB_EARG) clab::fail("`b` is shorter than a widened segment; give a longer reference or `full = TRUE`.");
  clab::kchk(rc, "cmpsc(a, b, len, npeaks, tx, full)");
  SEXP sg = PROTECT(Rf_allocVector(INTSXP, ns)), st = PROTECT(Rf_allocVector(INTSXP, ns));
  for (int s = 0; s < ns; ++s) {
    INTEGER(sg)[s] = s + 1;
    INTEGER(st)[s] = off + s * ln + 1;
    if (ISNAN(REAL(cc)[s])) REAL(cc)[s] = NA_REAL;
  }
  SEXP segs = PROTECT(Rf_allocVector(VECSXP, 4));
  SET_VECTOR_ELT(segs, 0, sg);
  SET_VECTOR_ELT(segs, 1, st);
  SET_VECTOR_ELT(segs, 2, cc);
  SET_VECTOR_ELT(segs, 3, cm);
  static const char *const sn[] = {"seg", "start", "ccp", "cmps"};
  clab::frame(segs, sn);
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 5));
  SET_VECTOR_ELT(out, 0, Rf_ScalarInteger(sc));
  SET_VECTOR_ELT(out, 1, Rf_ScalarInteger(nseg));
  SET_VECTOR_ELT(out, 2, Rf_ScalarReal(nseg > 0 ? static_cast<double>(sc) / nseg : NA_REAL));
  SET_VECTOR_ELT(out, 3, Rf_ScalarReal(ISNAN(pos) ? NA_REAL : pos));
  SET_VECTOR_ELT(out, 4, segs);
  static const char *const on[] = {"score", "nseg", "scaled", "pos", "segs"};
  clab::nlist(out, on);
  UNPROTECT(9);
  return classed(out, "cmpsc");
}

// adhpmi(method = "adh") after the checks of R/adhpmi.R: list(a, st) of
// adhk::adh().
SEXP C_clab_r_adh(SEXP tp, SEXP dt, SEXP ldt, SEXP udt, SEXP req) {
  const adhk::Adh r = adhk::adh(dv(tp), Rf_asReal(dt), Rf_asReal(ldt), Rf_asReal(udt), dv(req));
  static const char *const nm[] = {"a", "st"};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, reals(r.a));
  SET_VECTOR_ELT(out, 1, reals(r.st));
  SEXP x = clab::nlist(out, nm);
  UNPROTECT(1);
  return x;
}

// adhpmi(method = "curve") after the checks of R/adhpmi.R: list(len, fl,
// crit, ok, st, ln) of adhk::curve(); post is -1 for NA.
SEXP C_clab_r_adcrv(SEXP tp, SEXP dt, SEXP cv, SEXP tc, SEXP tg, SEXP y, SEXP post, SEXP nm) {
  const adhk::Crv r = adhk::curve(dv(tp), Rf_asReal(dt), dv(cv), dv(tc), dv(tg), dv(y), Rf_asInteger(post),
                                  static_cast<std::size_t>(Rf_asInteger(nm)));
  static const char *const nms[] = {"len", "fl", "crit", "ok", "st", "ln"};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 6));
  SET_VECTOR_ELT(out, 0, reals(r.len));
  SET_VECTOR_ELT(out, 2, reals(r.crit));
  const std::vector<char> *b[] = {&r.fl, &r.ok};
  for (int k = 0; k < 2; ++k) {
    SEXP l = Rf_allocVector(LGLSXP, static_cast<R_xlen_t>(b[k]->size()));
    SET_VECTOR_ELT(out, k == 0 ? 1 : 3, l);
    for (std::size_t i = 0; i < b[k]->size(); ++i) LOGICAL(l)[i] = (*b[k])[i] ? 1 : 0;
  }
  SET_VECTOR_ELT(out, 4, Rf_ScalarReal(r.st));
  SET_VECTOR_ELT(out, 5, Rf_ScalarReal(r.ln));
  SEXP x = clab::nlist(out, nms);
  UNPROTECT(1);
  return x;
}

// .adrate() of R/adhpmi.R: list(r, f) of adhk::rate() on curve cv, grid
// tg, length l and phase f.
SEXP C_clab_r_adrate(SEXP cv, SEXP tg, SEXP l, SEXP f) {
  bool ph = Rf_asLogical(f) == 1;
  const double r = adhk::rate(dv(cv), dv(tg), Rf_asReal(l), ph);
  static const char *const nm[] = {"r", "f"};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, Rf_ScalarReal(r));
  SET_VECTOR_ELT(out, 1, Rf_ScalarLogical(ph ? 1 : 0));
  SEXP x = clab::nlist(out, nm);
  UNPROTECT(1);
  return x;
}

// alfreq() after the checks of R/alfreq.R: by marker the Dirichlet
// parameters al, the frequencies p and hom; the uniforms of cunif(), nsim,
// theta and q: list(pt, lm, lu, mp, mean, up) of frak::alfreq(), with R's
// qgamma().
SEXP C_clab_r_alfreq(SEXP al, SEXP p, SEXP hom, SEXP u, SEXP nsim, SEXP th, SEXP q) {
  std::vector<frak::Afc> cats(static_cast<std::size_t>(XLENGTH(al)));
  for (R_xlen_t j = 0; j < XLENGTH(al); ++j) {
    frak::Afc &z = cats[static_cast<std::size_t>(j)];
    z.al = dv(VECTOR_ELT(al, j));
    z.p = dv(VECTOR_ELT(p, j));
    z.hom = LOGICAL(hom)[j] == 1;
  }
  const frak::Afr r = frak::alfreq(cats, dv(u), static_cast<std::size_t>(Rf_asInteger(nsim)), Rf_asReal(th),
                                   Rf_asReal(q), [](double x, double a) { return Rf_qgamma(x, a, 1, 1, 0); });
  static const char *const nm[] = {"pt", "lm", "lu", "mp", "mean", "up"};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 6));
  SET_VECTOR_ELT(out, 0, reals(r.pt));
  SET_VECTOR_ELT(out, 1, reals(r.lm));
  SET_VECTOR_ELT(out, 2, reals(r.lu));
  SET_VECTOR_ELT(out, 3, Rf_ScalarReal(r.mp));
  SET_VECTOR_ELT(out, 4, Rf_ScalarReal(r.mean));
  SET_VECTOR_ELT(out, 5, Rf_ScalarReal(r.up));
  SEXP x = clab::nlist(out, nm);
  UNPROTECT(1);
  return x;
}

// .bbypost() of bbxbay(): the counts y of n by examiner, the grid size m
// and level: c(est, mean, lo, hi) of frak::bbpost(), with R's lbeta().
SEXP C_clab_r_bbypost(SEXP y, SEXP n, SEXP m, SEXP level) {
  static const char *const nm[] = {"est", "mean", "lo", "hi"};
  double o[4];
  frak::bbpost(dv(y), dv(n), Rf_asInteger(m), Rf_asReal(level), [](double a, double b) { return Rf_lbeta(a, b); }, o);
  SEXP r = PROTECT(Rf_allocVector(REALSXP, 4));
  SEXP s = PROTECT(Rf_allocVector(STRSXP, 4));
  for (int k = 0; k < 4; ++k) {
    REAL(r)[k] = o[k];
    SET_STRING_ELT(s, k, Rf_mkChar(nm[k]));
  }
  Rf_setAttrib(r, R_NamesSymbol, s);
  UNPROTECT(2);
  return r;
}

// .bbboot() of bbxerr(): truth (1 mated), the call coded 1 (pos), 2 (neg)
// or 0, the examiner codes (from 1, of k sorted examiners), the uniforms
// of cunif(), nboot, al and inc (0 exclude, 1 include, 2 error): the 2 by
// 2 matrix (fpr, fnr by lower, upper) of frak::bbboot().
SEXP C_clab_r_bbboot(SEXP t, SEXP cd, SEXP ex, SEXP k, SEXP u, SEXP nboot, SEXP al, SEXP inc) {
  std::vector<std::vector<std::size_t>> rows(static_cast<std::size_t>(Rf_asInteger(k)));
  for (R_xlen_t i = 0; i < XLENGTH(ex); ++i) rows[static_cast<std::size_t>(INTEGER(ex)[i] - 1)].push_back(static_cast<std::size_t>(i));
  double o[4];
  frak::bbboot(std::vector<int>(INTEGER(t), INTEGER(t) + XLENGTH(t)), std::vector<int>(INTEGER(cd), INTEGER(cd) + XLENGTH(cd)),
               rows, dv(u), static_cast<std::size_t>(Rf_asInteger(nboot)), Rf_asReal(al), Rf_asInteger(inc), o);
  SEXP r = PROTECT(Rf_allocMatrix(REALSXP, 2, 2));
  std::copy(o, o + 4, REAL(r));
  UNPROTECT(1);
  return r;
}

// .blsig() of blfeat(): the signatures a and b and the largest shift L:
// the 3 by 2L + 1 matrix of correlation, pairs and root mean squared
// difference by shift of frak::blsig().
SEXP C_clab_r_blsig(SEXP a, SEXP b, SEXP L) {
  const frak::Bls o = frak::blsig(dv(a), dv(b), Rf_asInteger(L));
  if (o.intr) clab::ichk(CLAB_EINTR);
  const int nl = static_cast<int>(o.r.size());
  SEXP r = PROTECT(Rf_allocMatrix(REALSXP, 3, nl));
  for (int k = 0; k < nl; ++k) {
    const std::size_t z = static_cast<std::size_t>(k);
    REAL(r)[3 * k] = o.r[z], REAL(r)[3 * k + 1] = o.n[z], REAL(r)[3 * k + 2] = o.d[z];
  }
  UNPROTECT(1);
  return r;
}

// .blsam() of blfeat(): the p by p scores (as doubles): frak::blsam().
SEXP C_clab_r_blsam(SEXP s, SEXP p) { return reals(frak::blsam(dv(s), static_cast<std::size_t>(Rf_asInteger(p)))); }

// bnet() after the checks of R/bnet.R: the numbers of states ns by node,
// each node's table (its states first, then its parents', column-major)
// with the nodes (from 1) of its dimensions, and the state (from 1) each
// node is observed in (0 when not). The
// joint table is enumerated with the first node varying fastest, each cell
// the product of the tables in node order; list(marg, pe) gives the
// marginals over the cells that fit the evidence and P(evidence) (1
// without evidence), each sum in long double as sum() of R.
SEXP C_clab_r_bnet(SEXP ns, SEXP tab, SEXP dims, SEXP es, SEXP hasev) {
  const R_xlen_t nn = XLENGTH(ns);
  const int *k = INTEGER(ns), *e = INTEGER(es);
  std::size_t n = 1;
  for (R_xlen_t v = 0; v < nn; ++v) n *= static_cast<std::size_t>(k[v]);
  std::vector<int> st(static_cast<std::size_t>(nn));
  std::vector<long double> mg;
  std::vector<std::size_t> off(static_cast<std::size_t>(nn));
  for (R_xlen_t v = 0; v < nn; ++v) {
    off[static_cast<std::size_t>(v)] = mg.size();
    mg.resize(mg.size() + static_cast<std::size_t>(k[v]), 0.0L);
  }
  long double pe = 0;
  for (std::size_t r = 0; r < n; ++r) {
    std::size_t q = r;
    bool keep = true;
    for (R_xlen_t v = 0; v < nn; ++v) {
      st[static_cast<std::size_t>(v)] = static_cast<int>(q % static_cast<std::size_t>(k[v]));
      q /= static_cast<std::size_t>(k[v]);
      if (e[v] != 0 && st[static_cast<std::size_t>(v)] + 1 != e[v]) keep = false;
    }
    if (!keep) continue;
    double p = 1;
    for (R_xlen_t v = 0; v < nn; ++v) {
      const int *d = INTEGER(VECTOR_ELT(dims, v));
      std::size_t li = 0, mul = 1;
      for (R_xlen_t j = 0; j < XLENGTH(VECTOR_ELT(dims, v)); ++j) {
        li += static_cast<std::size_t>(st[static_cast<std::size_t>(d[j] - 1)]) * mul;
        mul *= static_cast<std::size_t>(k[d[j] - 1]);
      }
      p = p * REAL(VECTOR_ELT(tab, v))[li];
    }
    pe += p;
    for (R_xlen_t v = 0; v < nn; ++v) mg[off[static_cast<std::size_t>(v)] + static_cast<std::size_t>(st[static_cast<std::size_t>(v)])] += p;
  }
  const double pv = Rf_asLogical(hasev) == 1 ? static_cast<double>(pe) : 1.0;
  SEXP m = PROTECT(Rf_allocVector(VECSXP, nn));
  for (R_xlen_t v = 0; v < nn; ++v) {
    SEXP x = Rf_allocVector(REALSXP, k[v]);
    SET_VECTOR_ELT(m, v, x);
    for (int s2 = 0; s2 < k[v]; ++s2) REAL(x)[s2] = static_cast<double>(mg[off[static_cast<std::size_t>(v)] + static_cast<std::size_t>(s2)]) / pv;
  }
  static const char *const nm[] = {"marg", "pe"};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, m);
  SET_VECTOR_ELT(out, 1, Rf_ScalarReal(pv));
  SEXP r = clab::nlist(out, nm);
  UNPROTECT(2);
  return r;
}

// cnsamp() after the checks of R/cnsamp.R: z, n, thr, a, b, nc (-1 for
// NULL) and prob: c(p0, p1, nreq), the prior and posterior P(theta > thr)
// and the required sample of frak::cnh2() and frak::cnreq(), with R's
// pbeta(), lchoose() and lbeta().
SEXP C_clab_r_cnsamp(SEXP z, SEXP n, SEXP thr, SEXP a, SEXP b, SEXP nc, SEXP prob) {
  static const frak::Cnf F = {[](double x, double p, double q) { return Rf_pbeta(x, p, q, 0, 0); },
                              [](double m, double k) { return Rf_lchoose(m, k); },
                              [](double p, double q) { return Rf_lbeta(p, q); }};
  const double t = Rf_asReal(thr), al = Rf_asReal(a), be = Rf_asReal(b), c = Rf_asReal(nc);
  SEXP r = PROTECT(Rf_allocVector(REALSXP, 3));
  REAL(r)[0] = frak::cnh2(0, 0, t, al, be, c, F);
  REAL(r)[1] = frak::cnh2(Rf_asReal(z), Rf_asReal(n), t, al, be, c, F);
  REAL(r)[2] = frak::cnreq(t, al, be, c, Rf_asReal(prob), F);
  UNPROTECT(1);
  return r;
}

// detcrv() after its checks (frx::detc()): the finite scores same and
// diff; list(thr, pfa, pmiss, prec, rec, hpfa, hpmiss, eer).
SEXP C_clab_r_detcrv(SEXP same, SEXP diff) {
  const frx::Det r = frx::detc(std::vector<double>(REAL(same), REAL(same) + XLENGTH(same)),
                               std::vector<double>(REAL(diff), REAL(diff) + XLENGTH(diff)));
  const std::vector<double> *v[] = {&r.thr, &r.pf, &r.pm, &r.pr, &r.rc, &r.hx, &r.hy};
  static const char *const nm[] = {"thr", "pfa", "pmiss", "prec", "rec", "hpfa", "hpmiss", "eer"};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 8));
  SEXP nms = PROTECT(Rf_allocVector(STRSXP, 8));
  for (int k = 0; k < 8; ++k) {
    SET_STRING_ELT(nms, k, Rf_mkChar(nm[k]));
    if (k == 7) {
      SET_VECTOR_ELT(out, k, Rf_ScalarReal(std::isnan(r.eer) ? NA_REAL : r.eer));
      continue;
    }
    SEXP x = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(v[k]->size()));
    SET_VECTOR_ELT(out, k, x);
    for (std::size_t i = 0; i < v[k]->size(); ++i) {
      const double e = (*v[k])[i];
      REAL(x)[i] = k == 3 && std::isnan(e) ? NA_REAL : e;
    }
  }
  Rf_setAttrib(out, R_NamesSymbol, nms);
  UNPROTECT(2);
  return out;
}

}  // extern "C"
