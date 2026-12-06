// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// More kernels of R functions for .Call(C_clab_r_svk), read into rk.cpp
// after rkb.h: the R front ends check the arguments and keep R's words;
// the arithmetic is R's, in R's order. NA comes in and goes out as NaN.
#ifndef CLAB_RKC_H
#define CLAB_RKC_H

#include <algorithm>
#include <cmath>
#include <set>
#include <string>
#include <vector>

#include "crimlab.h"
#include "svk.h"

namespace svk {

// plcvol(): per group k (1..G) the records n, the moves within (a != b)
// and the moves across (consecutive records of a group in different
// regions a, the records in the given order, or sorted by region when rg:
// then the distinct regions less one).
bool k_pvcnt(const Node &a, Node &out, std::string &) {
  const std::vector<double> &k = a.at("k")->d;
  const std::vector<std::string> &ra = a.at("a")->s, &rb = a.at("b")->s;
  const bool rg = a.at("rg")->d[0] != 0;
  std::size_t g = 0;
  for (double v : k) g = std::max(g, static_cast<std::size_t>(v));
  std::vector<double> n(g, 0), w(g, 0), x(g, 0);
  std::vector<std::set<std::string>> seen(g);
  std::vector<const std::string *> last(g, nullptr);
  for (std::size_t i = 0; i < k.size(); ++i) {
    const std::size_t j = static_cast<std::size_t>(k[i]) - 1;
    n[j] += 1;
    w[j] += ra[i] != rb[i];
    if (rg) {
      seen[j].insert(ra[i]);
    } else {
      if (last[j] && *last[j] != ra[i]) x[j] += 1;
      last[j] = &ra[i];
    }
  }
  if (rg) {
    for (std::size_t j = 0; j < g; ++j) x[j] = seen[j].empty() ? 0 : static_cast<double>(seen[j].size() - 1);
  }
  out.add("n", ivec(n));
  out.add("within", ivec(w));
  out.add("across", ivec(x));
  return true;
}

// alrtcx(): per group k the records n, the distinct configurations ac
// (rows of the 0/1 flags f, only the codes in keep when given) and anyal
// (some record has a flag 1).
bool k_acnt(const Node &a, Node &out, std::string &) {
  const Node *fn = a.at("f");
  const std::vector<double> &f = fn->d, &k = a.at("k")->d;
  const Node *kp = a.at("keep");
  const std::size_t r = k.size(), c = r ? f.size() / r : 0;
  std::set<std::string> keep;
  if (kp) keep.insert(kp->s.begin(), kp->s.end());
  std::size_t g = 0;
  for (double v : k) g = std::max(g, static_cast<std::size_t>(v));
  std::vector<double> n(g, 0), ac(g, 0), any(g, 0);
  std::vector<std::set<std::string>> seen(g);
  for (std::size_t i = 0; i < r; ++i) {
    const std::size_t j = static_cast<std::size_t>(k[i]) - 1;
    std::string code;
    double s = 0;
    for (std::size_t l = 0; l < c; ++l) {
      code += f[l * r + i] != 0 ? '1' : '0';
      s += f[l * r + i];
    }
    n[j] += 1;
    if (s > 0) any[j] = 1;
    if (!kp || keep.count(code)) seen[j].insert(code);
  }
  for (std::size_t j = 0; j < g; ++j) ac[j] = static_cast<double>(seen[j].size());
  out.add("n", ivec(n));
  out.add("ac", ivec(ac));
  out.add("anyal", ivec(any));
  return true;
}

}  // namespace svk

#endif
