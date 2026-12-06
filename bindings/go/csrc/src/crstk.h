// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// crstn() of R/crstn.R, shared by src/bapx.cpp and cli/jw6a.inc: the
// Croston, SBA and TSB recursions over an intermittent series. Header
// only.
#ifndef CLAB_CRSTK_H
#define CLAB_CRSTK_H

#include <cstddef>
#include <vector>

namespace crk {

struct Res {
  std::vector<double> fit;  // na before the first period after k
  double z = 0, p = 0, d = 0, fc = 0;
};

// y[0..n), k the first count above 0 (from 0), type 0 croston, 1 sba,
// 2 tsb, a and b the smoothing constants.
inline Res run(const double *y, std::size_t n, std::size_t k, int type, double a, double b, double na) {
  Res r;
  double z = y[k], p = static_cast<double>(k + 1), d = 1 / p, q = 0;
  auto fq = [&]() { return type == 2 ? d * z : (type == 1 ? 1 - a / 2 : 1.0) * z / p; };
  r.fit.assign(n, na);
  for (std::size_t t = k + 1; t < n; ++t) {
    r.fit[t] = fq();
    q = q + 1;
    if (type == 2) d = d + b * ((y[t] > 0 ? 1.0 : 0.0) - d);
    if (y[t] > 0) {
      z = z + a * (y[t] - z);
      if (type != 2) p = p + a * (q - p);
      q = 0;
    }
  }
  r.z = z;
  r.p = p;
  r.d = d;
  r.fc = fq();
  return r;
}

}  // namespace crk

#endif
