// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The divisive energy change points of ediv() (.edbest(), .edperm() and
// the test loop of R/ediv.R once), in R's order of operations: column
// sums in long double as R's cumsum() takes them, choose(n, 2) rounded
// as R rounds it, and a split's largest Q missing when any Q is. No R
// headers: the R glue (bsvy.cpp) and the JSON entry (cli/jw6a.inc) both
// call it. Uniforms by clab_unif() (crimlab.h), as cunif() draws.
#ifndef CLAB_EDK_H
#define CLAB_EDK_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "crimlab.h"
#include "kutil.h"

namespace edk {

// The best split over the segments (sg[0], sg[1]), (sg[2], sg[3]), ...
// (rows from 1) of the T x T distances d taken in the order pm (from 0):
// bt its last row (NaN for none) and bq its Q.
inline void best(const std::vector<double> &d, std::size_t T, const std::vector<std::size_t> &pm,
                 const std::vector<double> &sg, double ms, double &bt, double &bq) {
  // cs(i, j): the sum of the first i rows of column j (from 0)
  std::vector<double> cs((T + 1) * T, 0.0);
  for (std::size_t j = 0; j < T; ++j) {
    long double s = 0;
    for (std::size_t i = 0; i < T; ++i) {
      s += d[pm[i] + pm[j] * T];
      cs[(i + 1) + j * (T + 1)] = static_cast<double>(s);
    }
  }
  // R's cs[i, j], both from 1
  auto C = [&](double i, double j) {
    return cs[static_cast<std::size_t>(i) - 1 + (static_cast<std::size_t>(j) - 1) * (T + 1)];
  };
  auto ch2 = [](double n) { return std::nearbyint(n * ((n - 1) / 2)); };
  bt = NAN;
  bq = -HUGE_VAL;
  for (std::size_t g = 0; g + 1 < sg.size(); g += 2) {
    const double a = sg[g], b = sg[g + 1];
    if (b - a + 1 < 2 * ms) continue;
    double wx = 0;
    for (double tau = a; tau <= b - ms; ++tau) {
      if (tau > a) wx = wx + C(tau, tau) - C(a, tau);
      const double n = tau - a + 1;
      if (n < ms) continue;
      long double bxy = 0, wy = 0;
      double mx = -HUGE_VAL;
      bool any = false, nan = false;
      for (double kp = tau + 1; kp <= b; ++kp) {
        bxy += C(tau + 1, kp) - C(a, kp);
        wy += C(kp, kp) - C(tau + 1, kp);
        const double m = kp - tau;
        if (m < ms) continue;
        const double q = n * m / (n + m) *
                         (2 * static_cast<double>(bxy) / (n * m) - wx / ch2(n) - static_cast<double>(wy) / ch2(m));
        any = true;
        if (std::isnan(q)) nan = true;
        if (q > mx) mx = q;
      }
      if (any && !nan && mx > bq) {
        bq = mx;
        bt = tau;
      }
    }
  }
}

// .edperm(): a permutation (from 0) of the T rows within each segment
// of sg, in the order of the uniforms u.
inline std::vector<std::size_t> perm(const std::vector<double> &sg, const double *u, std::size_t T) {
  std::vector<std::size_t> pm(T);
  for (std::size_t i = 0; i < T; ++i) pm[i] = i;
  for (std::size_t g = 0; g + 1 < sg.size(); g += 2) {
    std::vector<std::size_t> ix;
    for (std::size_t i = static_cast<std::size_t>(sg[g]) - 1; i < static_cast<std::size_t>(sg[g + 1]); ++i) {
      ix.push_back(i);
    }
    std::vector<std::size_t> o = ix;
    std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t y) { return u[x] < u[y]; });
    for (std::size_t q = 0; q < ix.size(); ++q) pm[ix[q]] = o[q];
  }
  return pm;
}

// The change points found by the test loop of ediv(): per test the row
// cpt (NaN when no split fits), its Q and its permutation p-value, the
// streams of uniforms at seeds seed, seed + 1, ... (mod 2^31 - 1).
struct Ed {
  std::vector<double> cpt, q, p;
};

inline Ed run(const std::vector<double> &d, std::size_t T, double ms, double nperm, double sig, double seed) {
  Ed e;
  std::vector<double> sg{1, static_cast<double>(T)};
  std::vector<std::size_t> id(T);
  for (std::size_t i = 0; i < T; ++i) id[i] = i;
  const std::size_t R = static_cast<std::size_t>(nperm);
  for (double tst = 0;; ++tst) {
    double bt = NAN, bq = 0;
    best(d, T, id, sg, ms, bt, bq);
    if (std::isnan(bt)) {
      e.cpt.push_back(NAN);
      e.q.push_back(NAN);
      e.p.push_back(NAN);
      break;
    }
    const double sd = std::fmod(seed + tst, 2147483647.0);
    std::vector<double> u(T);
    double ge = 0;
    for (std::size_t r = 0; r < R; ++r) {
      kutil::unifs(sd, r * T, T, u.data());  // one permutation's draws at a time
      const std::vector<std::size_t> pm = perm(sg, u.data(), T);
      double pt = NAN, pq = 0;
      best(d, T, pm, sg, ms, pt, pq);
      ge = ge + (pq >= bq);
    }
    const double p = (1 + ge) / (nperm + 1);
    e.cpt.push_back(bt);
    e.q.push_back(bq);
    e.p.push_back(p);
    if (p > sig) break;
    sg.push_back(bt);
    sg.push_back(bt + 1);
    std::sort(sg.begin(), sg.end());
  }
  return e;
}

}  // namespace edk

#endif
