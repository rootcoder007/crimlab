// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The empirical Bayes estimates of ebsafe() (.ebs1() and .ebsafe2() of
// R/ebsafe.R once): sums in long double as R's sum() takes them. No R
// headers: the R glue (bsvy.cpp) and the JSON entry (cli/jops.inc) both
// call it.
#ifndef CLAB_EBK_H
#define CLAB_EBK_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace ebk {

// One row per site: pred, obs, w, eb, var, last, vlast, excess and, with
// ba, pa, xa, lam, vlam (col). A refusal: err 1 when k differs within the
// site, 2 when it lacks rows (bef: before ones), 3 for a year twice in a
// period, at the site (from 0). With ba and no refusal, the index of
// effectiveness th and its sd from lam, vlam (v) and the after
// collisions pi; err 4 when pi is 0.
struct Ebs {
  std::vector<double> col[12];
  int err = 0, at = -1;
  bool bef = false;
  double lam = 0, v = 0, pi = 0, th = NAN, sd = NAN;
};

// sc the site of each row (from 0, nl sites), yr its year, af after
inline Ebs ebsafe(const std::vector<int> &sc, int nl, const std::vector<double> &yr, const std::vector<char> &af,
                  const std::vector<double> &obs, const std::vector<double> &pred, const std::vector<double> &k,
                  bool ba) {
  Ebs r;
  const std::size_t m = sc.size();
  for (int u = 0; u < nl; ++u) {
    std::vector<std::size_t> i, b, a;
    for (std::size_t j = 0; j < m; ++j) {
      if (sc[j] == u) i.push_back(j);
    }
    bool same = true;
    for (std::size_t j : i) same = same && k[j] == k[i[0]];
    if (!same) {
      r.err = 1;
      r.at = u;
      return r;
    }
    for (std::size_t j : i) (af[j] ? a : b).push_back(j);
    if (b.empty() || (ba && a.empty())) {
      r.err = 2;
      r.at = u;
      r.bef = b.empty();
      return r;
    }
    std::stable_sort(b.begin(), b.end(), [&](std::size_t x, std::size_t y) { return yr[x] < yr[y]; });
    for (const auto *v : {&b, &a}) {
      for (std::size_t p = 0; p < v->size(); ++p) {
        for (std::size_t q = 0; q < p; ++q) {
          if (yr[(*v)[p]] == yr[(*v)[q]]) {
            r.err = 3;
            r.at = u;
            return r;
          }
        }
      }
    }
    const double kk = k[i[0]];
    long double lp = 0, lx = 0, lc = 0;
    std::vector<double> cc;
    for (std::size_t j : b) {
      lp += pred[j];
      lx += obs[j];
      cc.push_back(pred[j] / pred[b[0]]);
    }
    for (double e : cc) lc += e;
    const double p = static_cast<double>(lp), x = static_cast<double>(lx), sc1 = static_cast<double>(lc);
    const double w = 1 / (1 + kk * p), eb = w * p + (1 - w) * x;
    const double cy = cc.back();
    const double last = (w * pred[b[0]] + (1 - w) * x / sc1) * cy;
    double row[12] = {p, x, w, eb, (1 - w) * eb, last, last * (1 - w) * cy / sc1, eb - p, 0, 0, 0, 0};
    if (ba) {
      long double la = 0, ly = 0;
      for (std::size_t j : a) {
        la += pred[j];
        ly += obs[j];
      }
      const double pa = static_cast<double>(la), rr = pa / p;
      row[8] = pa;
      row[9] = static_cast<double>(ly);
      row[10] = rr * eb;
      row[11] = rr * eb * rr * (1 - w);
    }
    for (int j = 0; j < (ba ? 12 : 8); ++j) r.col[j].push_back(row[j]);
  }
  if (ba) {
    long double l = 0, v = 0, p = 0;
    for (std::size_t j = 0; j < r.col[10].size(); ++j) {
      l += r.col[10][j];
      v += r.col[11][j];
      p += r.col[9][j];
    }
    r.lam = static_cast<double>(l);
    r.v = static_cast<double>(v);
    r.pi = static_cast<double>(p);
    if (r.pi == 0) {
      r.err = 4;
      return r;
    }
    const double q = 1 + r.v / (r.lam * r.lam), o1 = r.pi / r.lam;
    r.th = o1 / q;
    r.sd = std::sqrt(o1 * o1 * (1 / r.pi + r.v / (r.lam * r.lam))) / q;
  }
  return r;
}

}  // namespace ebk

#endif
