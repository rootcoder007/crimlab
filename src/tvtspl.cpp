// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, learning: tvtspl(), the split of n rows into training,
// evaluation and test sets (Berk 2016, sec. 1.6.2), within strata when
// given. Each stratum (in increasing order of its code) is permuted as
// R's sample.int(m) permutes m rows after set.seed(seed), through
// svk::rng; its first round(f1 m) rows go to training, the next
// round((f1 + f2) m) - round(f1 m) to evaluation, the rest to test, with
// round(v) = floor(v + 1/2).
#include <cmath>
#include <map>
#include <string>
#include <vector>

#include "svk.h"

namespace svk {

bool k_tvtspl(const Node &a, Node &out, std::string &err) {
  int n = 0, seed = 0;
  std::vector<double> f, s;
  if (!geti(a, "n", n, err, 3) || !getv(a, "frac", f, err) || !getv(a, "strata", s, err, false, true) ||
      !geti(a, "seed", seed, err, 0)) {
    return false;
  }
  if (f.size() != 3 || !(f[0] > 0) || f[1] < 0 || f[2] < 0) {
    err = "`frac` must be three shares, the first positive, none negative.";
    return false;
  }
  const double tot = f[0] + f[1] + f[2];
  for (double &e : f) e /= tot;
  if (!s.empty() && static_cast<int>(s.size()) != n) {
    err = msg("`strata` must have one value per row, %d.", n);
    return false;
  }
  if (!cap(n, 1e9, "`n`", err)) return false;
  std::map<double, std::vector<int>> g;
  for (int i = 0; i < n; ++i) g[s.empty() ? 0.0 : s[static_cast<std::size_t>(i)]].push_back(i);
  rng r(seed);
  std::vector<double> set(static_cast<std::size_t>(n), 0.0), cnt(3, 0.0);
  for (auto &kv : g) {
    std::vector<int> x = kv.second, y;
    int m = static_cast<int>(x.size());
    const int m0 = m;
    // R's do_sample() without replacement: x[j] drawn, the last into its place
    for (int i = 0; i < m0; ++i) {
      const int j = static_cast<int>(r.index(m));
      y.push_back(x[static_cast<std::size_t>(j)]);
      x[static_cast<std::size_t>(j)] = x[static_cast<std::size_t>(--m)];
    }
    const int c1 = static_cast<int>(std::floor(f[0] * m0 + 0.5));
    const int c2 = static_cast<int>(std::floor((f[0] + f[1]) * m0 + 0.5));
    for (int i = 0; i < m0; ++i) {
      const int k = i < c1 ? 1 : i < c2 ? 2 : 3;
      set[static_cast<std::size_t>(y[static_cast<std::size_t>(i)])] = k;
      cnt[static_cast<std::size_t>(k - 1)] += 1;
    }
  }
  // as R gives them: the set of each row by name, the rows of each set
  // (1-based), the counts by set and the shares scaled to sum 1
  static const char *const lv[] = {"train", "eval", "test"};
  std::vector<std::string> sn;
  std::vector<std::vector<double>> ix(3);
  for (int i = 0; i < n; ++i) {
    const int k = static_cast<int>(set[static_cast<std::size_t>(i)]) - 1;
    sn.push_back(lv[k]);
    ix[static_cast<std::size_t>(k)].push_back(i + 1);
  }
  Node idx = list(), cn = ivec(cnt);
  for (int k = 0; k < 3; ++k) idx.add(lv[k], ivec(ix[static_cast<std::size_t>(k)]));
  cn.nm = {lv[0], lv[1], lv[2]};
  out.add("set", strs(sn));
  out.add("idx", std::move(idx));
  out.add("count", std::move(cn));
  out.add("frac", vec(f));
  return true;
}

}  // namespace svk
