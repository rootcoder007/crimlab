// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The R entry point of the person-year summaries of clprep() (R/clprep.R):
// per group of rows the most, the total or the number of distinct values
// of integer columns, as max(), sum() and length(unique()) give them.
#include <algorithm>
#include <cstdint>
#include <vector>

#include "rchk.h"

extern "C" {

// gid: the group of each row (from 1, ng groups); x: an integer vector,
// or for op 2 an integer matrix whose columns are pooled; op 0 max(),
// 1 sum(), 2 length(unique()). NA for a group with NA (max, sum); the
// distinct count takes NA as one more value. An integer vector of ng.
SEXP C_clab_r_grpred(SEXP gid, SEXP x, SEXP ng_, SEXP op_) {
  const R_xlen_t n = XLENGTH(gid);
  const int ng = Rf_asInteger(ng_), op = Rf_asInteger(op_);
  const int *g = INTEGER(gid), *v = INTEGER(x);
  const R_xlen_t m = n ? XLENGTH(x) / n : 0;
  SEXP r = PROTECT(Rf_allocVector(INTSXP, ng));
  int *o = INTEGER(r);
  const std::size_t sg = static_cast<std::size_t>(ng);
  if (op == 2) {
    std::vector<std::vector<int>> s(sg);
    for (R_xlen_t j = 0; j < m; ++j) {
      for (R_xlen_t i = 0; i < n; ++i) s[static_cast<std::size_t>(g[i] - 1)].push_back(v[j * n + i]);
    }
    for (std::size_t k = 0; k < sg; ++k) {
      std::sort(s[k].begin(), s[k].end());
      o[k] = static_cast<int>(std::unique(s[k].begin(), s[k].end()) - s[k].begin());
    }
  } else {
    std::vector<std::int64_t> a(sg, op == 0 ? INT64_MIN : 0);
    std::vector<char> na(sg, 0);
    for (R_xlen_t i = 0; i < n; ++i) {
      const std::size_t k = static_cast<std::size_t>(g[i] - 1);
      if (v[i] == NA_INTEGER) {
        na[k] = 1;
      } else if (op == 0) {
        a[k] = std::max<std::int64_t>(a[k], v[i]);
      } else {
        a[k] += v[i];
      }
    }
    for (std::size_t k = 0; k < sg; ++k) {
      // ponytail: NA past INT_MAX as sum() gives it, without its warning
      // (the counts summed here are 0 to 2 per row)
      const bool big = a[k] > INT32_MAX || a[k] < -INT32_MAX;
      o[k] = na[k] || big ? NA_INTEGER : static_cast<int>(a[k]);
    }
  }
  UNPROTECT(1);
  return r;
}

}  // extern "C"
