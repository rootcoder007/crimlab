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
//
// The statistics are computed on the table times 2^-k, k even, which puts
// n in [1, 4) (pw2()): scaling by a power of two is exact, so every result
// is the one of the table as given, bit for bit, wherever that one does not
// overflow or underflow on the way (a product of four margins for phi, a
// row total times a column total), and the counts and chi-squares are
// scaled back by 2^k at the end. So phi, V and the rest do not depend on
// the unit of the counts, and only a result that is itself past the range
// of a double is refused.
#ifndef CLAB_TABOK_H
#define CLAB_TABOK_H

#include <cfloat>
#include <cmath>
#include <cstddef>
#include <vector>

#include "crimlab.h"

namespace tabk {

// The even k with n 2^-k in [1, 4) (0 for n not finite or not above 0).
inline int pw2(double n) {
  if (!(n > 0.0) || !std::isfinite(n)) return 0;
  int e = 0;
  static_cast<void>(std::frexp(n, &e));  // n = m 2^e, m in [1/2, 1)
  const int k = e - 1;                   // n in [2^k, 2^(k + 1))
  return k >= 0 ? k / 2 * 2 : -((-k + 1) / 2 * 2);
}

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
  // on the scale of n in [1, 4) (pw2()), then back: an expected count is
  // refused only when it is itself past the range, not a * b on the way
  const int k = pw2(n);
  const double ns = std::ldexp(n, -k);
  for (double a : ri) {
    if (!(a > 0.0)) continue;
    for (double b : cj) {
      if (!(b > 0.0)) continue;
      const double e = std::ldexp(std::ldexp(a, -k) * std::ldexp(b, -k) / ns, k);
      if (!std::isfinite(e) || !(e >= DBL_MIN)) return false;
    }
  }
  return true;
}

// Cramer's V's noncentral chi-square interval (DescTools): sqrt(ncp / (n
// (k - 1))) at the quantiles of the chi-square chu on df; NaN for both ends
// when the interval does not hold v itself (counts below about one in
// all, where the noncentral quantiles are 0 and the interval would read 0
// to 0 around a V of 0.8). One copy for the R binding and the command line.
inline void vci(double chu, double df, double n, int kk, double conf, double v, double &lo, double &hi) {
  lo = std::fmin(1.0, std::sqrt(clab_ncpq(chu, df, 1 - (1 - conf) / 2) / (n * (kk - 1))));
  hi = std::fmin(1.0, std::sqrt(clab_ncpq(chu, df, (1 - conf) / 2) / (n * (kk - 1))));
  if (!(lo <= v && v <= hi)) lo = hi = std::nan("");
}

// The refusal of a table that fails eok().
inline const char *emsg() {
  return "the counts are too large or too small: an expected count (row total times column total over n) "
         "is not a finite number above 0.";
}

}  // namespace tabk

#endif
