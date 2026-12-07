// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// .mrgperm() of R/catg.R: the first relabelling of the observed counts,
// in the order R's recursive enumeration visits the permutations (the
// lexicographic order of the indices), under which they match the
// published ones within tol. Included from bapx.cpp.
#ifndef CLAB_CATGK_H
#define CLAB_CATGK_H

#include <R.h>
#include <Rinternals.h>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

// obs, pub: the k counts; id: for each label the 1-based index of its
// first occurrence among the labels (equal labels share it). The 1-based
// permutation s (labels[s] the relabelling), or NULL.
extern "C" SEXP C_clab_r_mrgperm(SEXP obs, SEXP pub, SEXP id, SEXP tol) {
  const int k = Rf_length(obs);
  const double t = Rf_asReal(tol);
  const double *o = REAL(obs), *pb = REAL(pub);
  const int *d = INTEGER(id);
  std::vector<int> s(static_cast<std::size_t>(k));
  std::iota(s.begin(), s.end(), 0);
  do {
    bool same = true;
    for (int i = 0; i < k && same; ++i) same = d[s[i]] == d[i];
    if (same) continue;
    bool ok = true;
    for (int j = 0; j < k && ok; ++j) {
      // setNames(obs, labels[s])[labels[j]]: the first i whose label is labels[j]
      int i = 0;
      while (d[s[i]] != d[j]) ++i;
      ok = std::fabs(o[i] - pb[j]) <= t;
    }
    if (ok) {
      SEXP r = PROTECT(Rf_allocVector(INTSXP, k));
      for (int i = 0; i < k; ++i) INTEGER(r)[i] = s[i] + 1;
      UNPROTECT(1);
      return r;
    }
  } while (std::next_permutation(s.begin(), s.end()));
  return R_NilValue;
}

#endif
