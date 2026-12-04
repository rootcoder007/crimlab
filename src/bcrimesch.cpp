// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry point of the incident table's schema (src/crimesch.cpp,
// crimesch.h). The R wrapper (R/crimesch.R) checks what only R knows - that
// d is a data frame, that date_single holds dates - and hands the frame over;
// this takes its columns apart, calls the work that clab_jrun() calls too, and
// gives the internal data frame back, the caller's other columns carried
// through unchanged at its end.
#include "bcol.h"
#include "rchk.h"

#include <cmath>
#include <string>
#include <vector>

#include "crimesch.h"

namespace {

// The values of one column of the frame as the kernel reads a column: for
// each row the number it holds (NaN when it holds none), the text
// as.character() writes for it, and whether it holds nothing at all.
void readcol(SEXP c, crimesch::Col &k) {
  const R_xlen_t n = XLENGTH(c);
  const std::size_t m = static_cast<std::size_t>(n);
  k.x.assign(m, kutil::nan());
  k.s.assign(m, std::string());
  k.m.assign(m, 0);
  const SEXPTYPE ty = TYPEOF(c);
  const bool fac = Rf_inherits(c, "factor");
  const bool num = !fac && (ty == REALSXP || ty == INTSXP || ty == LGLSXP);
  if (ty != STRSXP && !fac && !num) {
    // a list column: nothing one of the eleven can be, and the kernel names
    // it if it is one of them
    for (std::size_t i = 0; i < m; ++i) k.m[i] = 1;
    return;
  }
  // the text of the column as as.character() writes it: the label of a
  // factor, the number of a numeric column, the string of a text one
  SEXP ch;
  if (fac) {
    const SEXP lev = Rf_getAttrib(c, R_LevelsSymbol);
    ch = PROTECT(Rf_allocVector(STRSXP, n));
    for (R_xlen_t i = 0; i < n; ++i) {
      const int code = INTEGER(c)[i];
      SET_STRING_ELT(ch, i, code == NA_INTEGER ? NA_STRING : STRING_ELT(lev, code - 1));
    }
  } else {
    ch = PROTECT(Rf_coerceVector(c, STRSXP));
  }
  for (R_xlen_t i = 0; i < n; ++i) {
    const std::size_t at = static_cast<std::size_t>(i);
    if (STRING_ELT(ch, i) == NA_STRING) {
      k.m[at] = 1;
      continue;
    }
    k.s[at] = Rf_translateCharUTF8(STRING_ELT(ch, i));
    if (!num) continue;
    const double v = ty == REALSXP ? REAL(c)[i]
                     : ty == INTSXP ? static_cast<double>(INTEGER(c)[i])
                                    : static_cast<double>(LOGICAL(c)[i]);
    if (!ISNAN(v)) k.x[at] = v;
  }
  UNPROTECT(1);
}

}  // namespace

extern "C" {

SEXP C_clab_r_crimesch(SEXP d) {
  const SEXP nms = Rf_getAttrib(d, R_NamesSymbol);
  const R_xlen_t p = XLENGTH(d);
  std::vector<crimesch::Col> in(static_cast<std::size_t>(p));
  for (R_xlen_t j = 0; j < p; ++j) {
    in[static_cast<std::size_t>(j)].nm = Rf_translateCharUTF8(STRING_ELT(nms, j));
    readcol(VECTOR_ELT(d, j), in[static_cast<std::size_t>(j)]);
  }
  crimesch::Frame f;
  std::string err;
  if (!crimesch::build(in, f, err)) clab::fail("%s", err.c_str());
  // the twelve columns of the internal form, then the caller's own columns in
  // their order, unchanged
  std::vector<int> extra;
  std::vector<const char *> nm;
  for (R_xlen_t j = 0; j < p; ++j) {
    const std::string s = Rf_translateCharUTF8(STRING_ELT(nms, j));
    bool isneed = false;
    for (const char *e : crimesch::need) isneed = isneed || s == e;
    if (!isneed) extra.push_back(static_cast<int>(j));
  }
  SEXP w = PROTECT(Rf_allocVector(VECSXP, 12 + static_cast<R_xlen_t>(extra.size())));
  for (std::size_t j = 0; j < 12; ++j) {
    const crimesch::Col &c = f.col[j];
    SEXP v;
    if (crimesch::Frame::istext(j)) {
      v = Rf_allocVector(STRSXP, static_cast<R_xlen_t>(f.n));
      for (std::size_t i = 0; i < f.n; ++i) {
        SET_STRING_ELT(v, static_cast<R_xlen_t>(i), c.m[i] ? NA_STRING : Rf_mkCharCE(c.s[i].c_str(), CE_UTF8));
      }
    } else if (j >= 2 && j <= 4) {
      // the three counts of the calendar are integers in the internal form
      v = Rf_allocVector(INTSXP, static_cast<R_xlen_t>(f.n));
      for (std::size_t i = 0; i < f.n; ++i) {
        const double x = c.x[i];
        INTEGER(v)[i] = std::isnan(x) ? NA_INTEGER : static_cast<int>(x);
      }
    } else {
      v = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(f.n));
      for (std::size_t i = 0; i < f.n; ++i) REAL(v)[i] = std::isnan(c.x[i]) ? NA_REAL : c.x[i];
    }
    SET_VECTOR_ELT(w, static_cast<R_xlen_t>(j), v);
    nm.push_back(c.nm.c_str());
  }
  for (std::size_t t = 0; t < extra.size(); ++t) {
    SET_VECTOR_ELT(w, 12 + static_cast<R_xlen_t>(t), VECTOR_ELT(d, extra[t]));
    nm.push_back(Rf_translateCharUTF8(STRING_ELT(nms, extra[t])));
  }
  // a column added after the frame is built leaves its attributes in the
  // order $<- leaves them: names, row names, class
  SEXP out = clab::frame(w, nm.data(), !extra.empty());
  UNPROTECT(1);
  return out;
}

}  // extern "C"
