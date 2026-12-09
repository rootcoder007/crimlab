// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The test every two-way table passes before its statistics (ctabx(),
// cramerv(); the kernel clab_ctabx(), the R binding src/bstat.cpp and the
// command line cli/jrat.inc): each expected count, a row total times a
// column total over n, must be a finite number no smaller than the least
// normal double. Counts near 1e300 overflow it (V came out 0 with an
// interval 1 to 1) and counts near 1e-200 underflow it to 0 (chi-square
// and G2 infinite, p 0, a spurious association).
#ifndef CLAB_TABOK_H
#define CLAB_TABOK_H

#include <cfloat>
#include <cmath>
#include <cstddef>
#include <vector>

namespace tabk {

// x: r x c (column-major), non-negative and finite; rows and columns whose
// totals are 0 are left out, as the statistics leave them.
inline bool eok(const double *x, int r, int c) {
  const std::size_t sr = static_cast<std::size_t>(r), sc = static_cast<std::size_t>(c);
  std::vector<double> ri(sr, 0.0), cj(sc, 0.0);
  double n = 0.0;
  for (std::size_t j = 0; j < sc; ++j) {
    for (std::size_t i = 0; i < sr; ++i) {
      ri[i] += x[j * sr + i];
      cj[j] += x[j * sr + i];
      n += x[j * sr + i];
    }
  }
  if (!(n > 0.0) || !std::isfinite(n)) return false;
  for (double a : ri) {
    if (!(a > 0.0)) continue;
    for (double b : cj) {
      if (!(b > 0.0)) continue;
      const double e = a * b / n;
      if (!std::isfinite(e) || !(e >= DBL_MIN)) return false;
    }
  }
  return true;
}

// The refusal of a table that fails eok().
inline const char *emsg() {
  return "the counts are too large or too small: an expected count (row total times column total over n) "
         "is not a finite number above 0.";
}

}  // namespace tabk

#endif
