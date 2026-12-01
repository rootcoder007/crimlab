// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Small helpers shared by the spatial kernels of spc4.cpp, kd2.cpp,
// clgt.cpp, grv.cpp, lnn.cpp, plc.cpp, mgw.cpp and grf.cpp (svk.h
// kernels: one tree of named nodes in, one out). Nothing here knows R.
#ifndef CLAB_SP4_H
#define CLAB_SP4_H
#include <cmath>
#include <string>
#include <vector>

#include "svk.h"

namespace svk {
namespace sp4 {

inline std::size_t z(int i) { return static_cast<std::size_t>(i); }

// One string argument among the choices ch (space separated); false with
// err set otherwise.
inline bool getsx(const Node &a, const char *nm, const char *ch, std::string &v, std::string &err) {
  const Node *n = a.at(nm);
  if (n && n->k == Node::STR && n->s.size() == 1) {
    v = n->s[0];
    const std::string all = std::string(" ") + ch + " ";
    if (all.find(" " + v + " ") != std::string::npos) return true;
  }
  err = msg("`%s` must be one of: %s.", nm, ch);
  return false;
}

// Coordinates x, y: equal lengths, finite, at least lo points.
inline bool getxy(const Node &a, std::vector<double> &x, std::vector<double> &y, int lo, std::string &err) {
  if (!getv(a, "x", x, err) || !getv(a, "y", y, err)) return false;
  if (x.size() != y.size()) {
    err = msg("`x` and `y` must have the same length, %d and %d.", static_cast<int>(x.size()),
              static_cast<int>(y.size()));
    return false;
  }
  if (static_cast<int>(x.size()) < lo) {
    err = msg("at least %d points are needed, got %d.", lo, static_cast<int>(x.size()));
    return false;
  }
  return true;
}

// A permutation as R draws sample.int(n) after set.seed(): out[i] is the
// 0-based index of the value placed at position i.
inline void perm(rng &r, int n, std::vector<int> &out) {
  std::vector<int> x(z(n));
  for (int i = 0; i < n; ++i) x[z(i)] = i;
  out.assign(z(n), 0);
  int m = n;
  for (int i = 0; i < n; ++i) {
    const int j = static_cast<int>(r.index(m));
    out[z(i)] = x[z(j)];
    x[z(j)] = x[z(--m)];
  }
}

}  // namespace sp4
}  // namespace svk
#endif
