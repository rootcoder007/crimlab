// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// lrdec() (R/lrdec.R): posteriors, expected utilities and decisions from
// likelihood ratios, shared by the R package (src/rk.cpp) and the command
// line (cli/jfra.inc).
#ifndef CLAB_LRD_H
#define CLAB_LRD_H

#include <cmath>
#include <cstddef>
#include <vector>

namespace lrd {

using Dvec = std::vector<double>;

// lr the ratios, pr the priors (one, or one per ratio), a alpha, s astar,
// rl the action threshold (NaN for none). dec 0 inc, 1 excl, 2 id (ties
// in that order); cut lo, hi, mid with NaN for missing.
struct Dc {
  Dvec p, po, e1, e2, e3, lm;
  std::vector<int> dec, act;
  Dvec cut;
};
inline Dc dec(const Dvec &lr, const Dvec &pr, double a, double s, double rl) {
  const std::size_t n = lr.size();
  Dc r;
  r.p.resize(n);
  r.po.resize(n);
  r.e1.resize(n);
  r.e2.resize(n);
  r.e3.resize(n);
  r.dec.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double p = pr[pr.size() == 1 ? 0 : i];
    const double po = std::isinf(lr[i]) ? 1 : p * lr[i] / (p * lr[i] + 1 - p);
    r.p[i] = p;
    r.po[i] = po;
    r.e1[i] = po;
    r.e2[i] = 1 - a;
    r.e3[i] = (1 - s) * po + 1 - po;
    r.dec[i] = (r.e2[i] >= r.e3[i] && r.e2[i] >= r.e1[i]) ? 0 : r.e3[i] >= r.e1[i] ? 1 : 2;
  }
  if (!std::isnan(rl)) {
    r.lm.resize(n);
    r.act.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
      r.lm[i] = rl * (1 - r.p[i]) / r.p[i];
      r.act[i] = r.p[i] / (1 - r.p[i]) * lr[i] > rl;
    }
  }
  const double lo = a / s;
  r.cut = lo <= 1 - a ? Dvec{lo, 1 - a, NAN} : Dvec{NAN, NAN, 1 / (1 + s)};
  return r;
}

}  // namespace lrd

#endif
