// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The arithmetic of the exposure designs of R/apx2.R shared by the R
// package (src/bapx.cpp) and clab_jrun() (cli/jax2.inc, cli/jestb.inc),
// in R's order of operations. Header only.
#ifndef CLAB_AXK_H
#define CLAB_AXK_H

#include <cmath>
#include <cstddef>
#include <vector>

namespace axk {

// .axrcs(): x and the k - 2 cubic terms of the restricted cubic spline at
// the knots t, column-major n x (k - 1); x alone for fewer than 3 knots.
inline std::vector<double> rcs(const std::vector<double> &x, const std::vector<double> &t, int &nc) {
  const std::size_t n = x.size(), k = t.size();
  nc = k < 3 ? 1 : static_cast<int>(k) - 1;
  std::vector<double> m(n * static_cast<std::size_t>(nc));
  for (std::size_t i = 0; i < n; ++i) m[i] = x[i];
  if (k < 3) return m;
  // pmax(u, 0)^3 as a product (u^3 is pow(), or powl() on x86-64, which
  // differ in the last bit); NA stays NA
  const auto p = [](double u) {
    const double v = std::isnan(u) || u > 0 ? u : 0.0;
    return v * v * v;
  };
  const double tk = t[k - 1], tk1 = t[k - 2], d = tk - t[0], d2 = d * d;
  for (std::size_t j = 0; j + 2 < k; ++j) {
    for (std::size_t i = 0; i < n; ++i) {
      m[(j + 1) * n + i] = (p(x[i] - t[j]) - p(x[i] - tk1) * (tk - t[j]) / (tk - tk1) +
                            p(x[i] - tk) * (tk1 - t[j]) / (tk - tk1)) /
                           d2;
    }
  }
  return m;
}

}  // namespace axk

#endif
