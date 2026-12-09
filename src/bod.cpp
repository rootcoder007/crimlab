// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The readers of odls() and odtab(): the JSON reader of the core (src/json.h,
// the one the command-line program reads its arguments with) for the
// manifest, and a CSV reader (RFC 4180) for the tables.
//
// JSON:
// An array is a list, an object a named list (an empty one has empty
// names, as jsonlite gives it), a string a character value in UTF-8, a number a double, true
// and false logicals, null NULL. Strings must be valid UTF-8 without NUL.
// The containers being read are kept in one protected list, two slots a
// level (items and keys), grown by doubling, so the work and the memory
// are linear in the text and its depth is limited only by maxd.
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "json.h"
#include "csvrd.h"
#include "gunz.h"
#include "rchk.h"

namespace {

bool utf8ok(const std::string &s) { return clab::u8ok(s.data(), s.size()); }

class RB {
 public:
  RB(SEXP stk, int maxd) : stk_(stk), top_(2 * (maxd + 1)) {}
  SEXP root() const { return VECTOR_ELT(stk_, top_); }
  bool open(bool obj) {
    const std::size_t l = len_.size();
    SET_VECTOR_ELT(stk_, 2 * l, Rf_allocVector(VECSXP, 4));
    SET_VECTOR_ELT(stk_, 2 * l + 1, obj ? Rf_allocVector(STRSXP, 4) : R_NilValue);
    len_.push_back(0);
    obj_.push_back(obj);
    return true;
  }
  bool close() {
    const std::size_t l = len_.size() - 1;
    const R_xlen_t n = len_[l];
    SEXP it = VECTOR_ELT(stk_, 2 * l), ks = VECTOR_ELT(stk_, 2 * l + 1);
    SEXP v = PROTECT(Rf_allocVector(VECSXP, n));
    for (R_xlen_t i = 0; i < n; ++i) SET_VECTOR_ELT(v, i, VECTOR_ELT(it, i));
    if (obj_[l]) {
      SEXP nm = PROTECT(Rf_allocVector(STRSXP, n));
      for (R_xlen_t i = 0; i < n; ++i) SET_STRING_ELT(nm, i, STRING_ELT(ks, i));
      Rf_setAttrib(v, R_NamesSymbol, nm);
      UNPROTECT(1);
    }
    SET_VECTOR_ELT(stk_, 2 * l, R_NilValue);
    SET_VECTOR_ELT(stk_, 2 * l + 1, R_NilValue);
    len_.pop_back();
    obj_.pop_back();
    add(v);
    UNPROTECT(1);
    return true;
  }
  bool key(std::string k) {
    if (!utf8ok(k)) return false;
    grow();
    const std::size_t l = len_.size() - 1;
    SET_STRING_ELT(VECTOR_ELT(stk_, 2 * l + 1), len_[l],
                   Rf_mkCharLenCE(k.data(), static_cast<int>(k.size()), CE_UTF8));
    return true;
  }
  bool str(std::string s) {
    if (!utf8ok(s) || s.size() > static_cast<std::size_t>(INT_MAX)) return false;
    SEXP v = PROTECT(Rf_ScalarString(Rf_mkCharLenCE(s.data(), static_cast<int>(s.size()), CE_UTF8)));
    add(v);
    UNPROTECT(1);
    return true;
  }
  bool num(double d) { return put(Rf_ScalarReal(d)); }
  bool boolean(bool b) { return put(Rf_ScalarLogical(b ? 1 : 0)); }
  bool null() {
    add(R_NilValue);
    return true;
  }

 private:
  SEXP stk_;
  R_xlen_t top_;
  std::vector<R_xlen_t> len_;
  std::vector<bool> obj_;
  bool put(SEXP v) {
    PROTECT(v);
    add(v);
    UNPROTECT(1);
    return true;
  }
  // room for one more item (and its key) at the top level
  void grow() {
    const std::size_t l = len_.size() - 1;
    SEXP it = VECTOR_ELT(stk_, 2 * l);
    const R_xlen_t n = XLENGTH(it);
    if (len_[l] < n) return;
    SEXP ni = PROTECT(Rf_allocVector(VECSXP, 2 * n));
    for (R_xlen_t i = 0; i < n; ++i) SET_VECTOR_ELT(ni, i, VECTOR_ELT(it, i));
    SET_VECTOR_ELT(stk_, 2 * l, ni);
    UNPROTECT(1);
    if (obj_[l]) {
      SEXP ks = VECTOR_ELT(stk_, 2 * l + 1), nk = PROTECT(Rf_allocVector(STRSXP, 2 * n));
      for (R_xlen_t i = 0; i < n; ++i) SET_STRING_ELT(nk, i, STRING_ELT(ks, i));
      SET_VECTOR_ELT(stk_, 2 * l + 1, nk);
      UNPROTECT(1);
    }
  }
  void add(SEXP v) {
    if (len_.empty()) {
      SET_VECTOR_ELT(stk_, top_, v);
      return;
    }
    const std::size_t l = len_.size() - 1;
    // an object's key has made room for its value already
    if (!obj_[l]) grow();
    SET_VECTOR_ELT(VECTOR_ELT(stk_, 2 * l), len_[l]++, v);
  }
};


// the CSV reader, shared with the network clients (csvrd.h)
using clab_csv::Csv;
using clab_csv::csv;

}  // namespace

extern "C" {

//' @noRd
SEXP C_clab_r_json(SEXP txt) {
  if (TYPEOF(txt) != RAWSXP) clab::fail("the text must be raw bytes.");
  const int maxd = 10000;
  SEXP stk = PROTECT(Rf_allocVector(VECSXP, 2 * (maxd + 1) + 1));
  RB b(stk, maxd);
  clabj::Parser p(reinterpret_cast<const char *>(RAW(txt)), static_cast<std::size_t>(XLENGTH(txt)));
  const bool ok = p.run(b, maxd);
  SEXP r = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(r, 0, Rf_ScalarLogical(ok ? 1 : 0));
  if (ok) SET_VECTOR_ELT(r, 1, b.root());
  UNPROTECT(2);
  return r;
}

// The shortest text of each double that reads back as it (dfmt.h): the
// numbers of the models of lrmdl() and frmdl(), the same bytes whatever
// the C library's printf.
//' @noRd
SEXP C_clab_r_dfmt(SEXP x) {
  if (TYPEOF(x) != REALSXP) clab::fail("the numbers must be doubles.");
  const R_xlen_t n = XLENGTH(x);
  SEXP o = PROTECT(Rf_allocVector(STRSXP, n));
  char b[32];
  for (R_xlen_t i = 0; i < n; ++i) {
    const int k = dfmt::put(REAL(x)[i], b);
    SET_STRING_ELT(o, i, Rf_mkCharLen(b, k));
  }
  UNPROTECT(1);
  return o;
}

}  // extern "C"

extern "C" {

//' @noRd
SEXP C_clab_r_csv(SEXP txt, SEXP maxrows) {
  if (TYPEOF(txt) != RAWSXP) clab::fail("the text must be raw bytes.");
  Csv r;
  const char *p = reinterpret_cast<const char *>(RAW(txt));
  const double mr = Rf_asReal(maxrows);
  csv(p, p + XLENGTH(txt), r, std::isfinite(mr) && mr >= 0 && mr < 9e18 ? static_cast<long>(mr) : -1);
  SEXP o = PROTECT(Rf_allocVector(VECSXP, 4));
  SEXP st = PROTECT(Rf_allocVector(REALSXP, 4));
  REAL(st)[0] = r.code;
  REAL(st)[1] = static_cast<double>(r.line);
  REAL(st)[2] = static_cast<double>(r.nf);
  REAL(st)[3] = static_cast<double>(r.nh);
  SET_VECTOR_ELT(o, 0, st);
  UNPROTECT(1);
  if (r.code == 0) {
    const R_xlen_t nc = static_cast<R_xlen_t>(r.col.size());
    SEXP nm = PROTECT(Rf_allocVector(STRSXP, nc)), cl = PROTECT(Rf_allocVector(VECSXP, nc));
    for (R_xlen_t j = 0; j < nc; ++j) {
      const std::vector<std::string> &c = r.col[static_cast<std::size_t>(j)];
      SET_STRING_ELT(nm, j, Rf_mkCharLenCE(c[0].data(), static_cast<int>(c[0].size()), CE_UTF8));
      SEXP v = PROTECT(Rf_allocVector(STRSXP, static_cast<R_xlen_t>(c.size()) - 1));
      for (std::size_t i = 1; i < c.size(); ++i) {
        SET_STRING_ELT(v, static_cast<R_xlen_t>(i) - 1,
                       r.na[static_cast<std::size_t>(j)][i]
                           ? NA_STRING
                           : Rf_mkCharLenCE(c[i].data(), static_cast<int>(c[i].size()), CE_UTF8));
      }
      SET_VECTOR_ELT(cl, j, v);
      UNPROTECT(1);
    }
    SET_VECTOR_ELT(o, 1, nm);
    SET_VECTOR_ELT(o, 2, cl);
    UNPROTECT(2);
  }
  UNPROTECT(1);
  return o;
}

//' The data of the gzip bytes b, capped at gunz::gzcap() of their length
//' (src/gunz.h, the command line's copy), or the code of the refusal as an
//' integer: 1 not a gzip file, 2 truncated or damaged, 3 more than the cap.
//' @noRd
SEXP C_clab_r_gunz(SEXP b) {
  if (TYPEOF(b) != RAWSXP) clab::fail("the file must be raw bytes.");
  const std::size_t n = static_cast<std::size_t>(XLENGTH(b));
  std::string o;
  const int rc = gunz::gunzip(RAW(b), n, gunz::gzcap(n), o);
  if (rc != 0) return Rf_ScalarInteger(rc);
  SEXP r = PROTECT(Rf_allocVector(RAWSXP, static_cast<R_xlen_t>(o.size())));
  if (!o.empty()) std::memcpy(RAW(r), o.data(), o.size());
  UNPROTECT(1);
  return r;
}

}  // extern "C"
