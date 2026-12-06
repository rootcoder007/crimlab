// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Kernels (svk.h) of ttcpet() (R/ttcpet.R) and its neighbours, included
// once from svla.cpp. Nothing here knows about R.
#ifndef CLAB_SK4_H
#define CLAB_SK4_H

#include <cmath>
#include <string>
#include <vector>

#include "svk.h"

namespace svk {

// ttcpet(): the time to collision ttc of each step from the gap d and the
// speeds vf and vl (Inf when the follower is not faster), its minimum,
// the time exposed tet and the time integrated tit below thr, steps dt;
// tit summed in long double as sum().
bool k_ttcpk(const Node &a, Node &out, std::string &err) {
  std::vector<double> d, f, l;
  double dt = 0, thr = 0;
  if (!getv(a, "d", d, err) || !getv(a, "vf", f, err) || !getv(a, "vl", l, err) ||
      !getd(a, "dt", dt, err, 0, HUGE_VAL) || !getd(a, "thr", thr, err, 0, HUGE_VAL)) {
    return false;
  }
  const std::size_t n = d.size();
  if (f.size() != n || l.size() != n) {
    err = "`vf` and `vl` must have one value per value of `d`.";
    return false;
  }
  std::vector<double> tt(n);
  double mn = HUGE_VAL;
  long double ti = 0;
  int nb = 0;
  for (std::size_t i = 0; i < n; ++i) {
    tt[i] = f[i] > l[i] ? d[i] / (f[i] - l[i]) : HUGE_VAL;
    if (tt[i] < mn) mn = tt[i];
    if (tt[i] <= thr) {
      ++nb;
      ti += thr - tt[i];
    }
  }
  out = list();
  out.add("ttc", vec(tt));
  out.add("min", num(mn));
  out.add("tet", num(static_cast<double>(nb) * dt));
  out.add("tit", num(static_cast<double>(ti) * dt));
  return true;
}

}  // namespace svk

#endif  // CLAB_SK4_H
