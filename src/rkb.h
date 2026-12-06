// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// More kernels of R functions for .Call(C_clab_r_svk), read into rk.cpp:
// the R front ends check the arguments and keep R's words; the arithmetic
// is R's, in R's order. NA comes in and goes out as NaN.
#ifndef CLAB_RKB_H
#define CLAB_RKB_H

#include <cmath>
#include <string>
#include <vector>

#include "svk.h"

namespace svk {

// lrverb(): the grade of each ratio lr on scale sc (.lvenf(), .lvnor()
// and .lvjef() of R/lrverb.R, findInterval() counts of the bands).
bool k_lvgrd(const Node &a, Node &out, std::string &) {
  const std::vector<double> &lr = a.at("lr")->d;
  const std::string sc = a.at("sc")->s[0];
  std::vector<double> g(lr.size());
  for (std::size_t i = 0; i < lr.size(); ++i) {
    const double x = lr[i];
    if (std::isnan(x)) {
      g[i] = NAN;
      continue;
    }
    int k = 0;
    if (sc == "enfsi") {
      const double l = std::log10(x), b = std::fabs(l);
      for (double v : {0.0, 1.0, 2.0, 3.0, 4.0, 6.0}) k += v < b;
      if (l < 0) k = -k;
    } else if (sc == "nordgaard") {
      for (double v : {1.0 / 6, 6.0, 100.0, 6000.0, 1e6}) k += v <= x;
      k -= 1;
      if (x < 1.0 / 6) {
        int j = 0;
        for (double v : {-(1.0 / 100), -(1.0 / 6000), -1e-6}) j += v <= -x;
        k = -1 - j;
      }
    } else {
      for (double e : {0.0, 1.0, 2.0, 3.0, 4.0}) k += std::pow(10.0, e / 2) < x;
    }
    g[i] = k;
  }
  out = ivec(g);
  return true;
}

}  // namespace svk

#endif
