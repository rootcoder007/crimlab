// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The steady-state Erlang queues of R/erlq.R, R/erlpri.R, R/erlcost.R and
// R/mgq.R (.w6erc): no R headers, so the svk kernels (ezk.h) and the JSON
// entry (cli/jops.inc, cli/jw6a.inc) both call them. Sums and cumulative
// sums in long double as R takes them.
#ifndef CLAB_ERK_H
#define CLAB_ERK_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace erk {

// Erlang C probability of waiting, C(c, r), from the Erlang B recursion.
inline double w6erc(double r, double cc) {
  double b = 1;
  for (double k = 1; k <= cc; ++k) b = r * b / (k + r * b);
  return b / (1 - r / cc * (1 - b));
}

// erlcost(): servers c0 = floor(r) + 1 to cmax, their l, lq and cost
// (on lq when onq), and the first least cost at i.
struct Cost {
  std::vector<double> c, l, lq, cost;
  std::size_t i = 0;
};
inline Cost erlcost(double r, double cmax, double cs, double cw, bool onq) {
  Cost o;
  for (double k = std::floor(r) + 1; k <= cmax; ++k) {
    const double q = w6erc(r, k) * (r / k) / (1 - r / k);
    o.c.push_back(k);
    o.lq.push_back(q);
    o.l.push_back(q + r);
    o.cost.push_back(k * cs + cw * (onq ? q : q + r));
  }
  for (std::size_t j = 1; j < o.cost.size(); ++j) {
    if (o.cost[j] < o.cost[o.i] || std::isnan(o.cost[o.i])) o.i = j;
  }
  return o;
}

}  // namespace erk

#endif
