// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Kernels of the reports and small helpers (svk.h), included once from
// svla.cpp: tabrpt() (R/tabrpt.R). Nothing here knows about R.
#ifndef CLAB_SK3_H
#define CLAB_SK3_H

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "svk.h"

namespace svk {

// .tbtrnd(): the totals of x (and of pv when given) by period p within
// each group g (from 1, in order of first appearance): the group k, the
// sorted distinct periods t and the sums y and e, summed in row order in
// long double as sum().
bool k_tbtr(const Node &a, Node &out, std::string &err) {
  std::vector<double> x, p, g, pv;
  if (!getv(a, "x", x, err) || !getv(a, "p", p, err) || !getv(a, "g", g, err) ||
      !getv(a, "pv", pv, err, false, true)) {
    return false;
  }
  const std::size_t n = x.size();
  const bool hp = has(a, "pv");
  if (p.size() != n || g.size() != n || (hp && pv.size() != n)) {
    err = "`p`, `g` and `pv` must have one value per value of `x`.";
    return false;
  }
  int ng = 0;
  for (double v : g) ng = std::max(ng, static_cast<int>(v));
  std::vector<double> ok, ot, oy, oe;
  for (int k = 1; k <= ng; ++k) {
    std::vector<double> t;
    for (std::size_t i = 0; i < n; ++i) {
      if (g[i] == k) t.push_back(p[i]);
    }
    std::sort(t.begin(), t.end());
    t.erase(std::unique(t.begin(), t.end()), t.end());
    for (double s : t) {
      long double sy = 0, se = 0;
      for (std::size_t i = 0; i < n; ++i) {
        if (g[i] == k && p[i] == s) {
          sy += x[i];
          if (hp) se += pv[i];
        }
      }
      ok.push_back(k);
      ot.push_back(s);
      oy.push_back(static_cast<double>(sy));
      oe.push_back(static_cast<double>(se));
    }
  }
  out = list();
  out.add("k", ivec(ok));
  out.add("t", vec(ot));
  out.add("y", vec(oy));
  out.add("e", vec(oe));
  return true;
}

}  // namespace svk

#endif
