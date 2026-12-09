// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The arithmetic of adhpmi() (R/adhpmi.R), shared by the R package
// (src/bfrx.cpp) and clab_jrun() (cli/jfrb.inc), which check the
// arguments in R's words first. The operations run in the order R ran
// them: cumsum() and sum() of R add in long double, and so do these.
// Header only.
#ifndef CLAB_ADHK_H
#define CLAB_ADHK_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "json.h"

namespace adhk {

// method "adh": the degree hours accumulated backwards from collection (a,
// one per step), and for each required amount in req the time before
// collection at which it is reached (NaN when never).
struct Adh {
  std::vector<double> a, st;
};
inline Adh adh(const std::vector<double> &tp, double dt, double ldt, double udt, const std::vector<double> &req) {
  const std::size_t n = tp.size();
  std::vector<double> gb(n);
  for (std::size_t i = 0; i < n; ++i) gb[i] = std::max(0.0, std::min(tp[n - 1 - i], udt) - ldt);
  Adh r;
  r.a.resize(n);
  long double s = 0;
  for (std::size_t i = 0; i < n; ++i) {
    s += gb[i];
    r.a[i] = static_cast<double>(s) * dt;
  }
  for (double q : req) {
    std::size_t j = 0;
    while (j < n && !(r.a[j] >= q)) ++j;
    if (j == n) {
      r.st.push_back(clabj::NA);
      continue;
    }
    const double a0 = j > 0 ? r.a[j - 1] : 0;
    r.st.push_back(static_cast<double>(j) * dt + (q - a0) / gb[j]);
  }
  return r;
}

// Growth rate on curve cv (grid tg) at length l in phase f (false rising,
// true falling); f is updated.
inline double rate(const std::vector<double> &cv, const std::vector<double> &tg, double l, bool &f) {
  const std::size_t ng = cv.size();
  std::size_t ip = 0;
  double mx = 1;
  for (std::size_t i = 0; i < ng; ++i) {
    if (cv[i] > cv[ip]) ip = i;
    mx = std::max(mx, std::fabs(cv[i]));
  }
  // a length within rounding of the maximum has reached it
  const double tl = 1e-9 * mx;
  auto sl = [&](std::size_t i) { return (cv[i + 1] - cv[i]) / (tg[i + 1] - tg[i]); };
  if (!f && l < cv[ip] - tl) {
    std::size_t i = 0;
    for (std::size_t j = 0; j + 1 < ng; ++j) {
      if (cv[j] <= l && cv[j + 1] > l && j < ip) {
        i = j;
        break;
      }
    }
    return sl(i);
  }
  const bool fall = ip + 1 < ng && cv[ip + 1] < cv[ip];
  // rate 0; the phase stays as it was
  if (!fall) return 0;
  f = true;
  if (l >= cv[ip] - tl) return sl(ip);
  for (std::size_t j = ip; j + 1 < ng; ++j) {
    if (cv[j] >= l - tl && cv[j + 1] < l - tl) return sl(j);
  }
  return 0;
}

// method "curve": cv is the G by K growth curve matrix (column-major, tg
// by tc), tp the temperatures (within tc), post -1 (NA), 0 or 1, nm the
// number of candidate starts. By candidate j (1 to nm steps before
// collection): the length at collection, the phase, the squared distance
// to y and whether post admits it; then the least-squares start (bf) and
// its length, NaN when none is admitted.
struct Crv {
  std::vector<double> len, crit;
  std::vector<char> fl, ok;
  double st = clabj::NA, ln = clabj::NA;
};
inline Crv curve(const std::vector<double> &tp, double dt, const std::vector<double> &cv, const std::vector<double> &tc,
                 const std::vector<double> &tg, const std::vector<double> &y, int post, std::size_t nm) {
  const std::size_t n = tp.size(), K = tc.size(), G = tg.size();
  // the curve of each step: the two neighbouring columns, weighted
  std::vector<std::vector<double>> cs(n, std::vector<double>(G));
  for (std::size_t i = 0; i < n; ++i) {
    std::size_t k1 = 0, k2 = 0;
    double w = 0;
    if (K > 1) {
      std::size_t fi = 0;
      while (fi < K && tc[fi] <= tp[i]) ++fi;  // findInterval(), at least 1 here
      k1 = std::min(fi, K - 1) - 1;
      k2 = k1 + 1;
      w = (tp[i] - tc[k1]) / (tc[k2] - tc[k1]);
    }
    for (std::size_t g = 0; g < G; ++g) cs[i][g] = cv[g + G * k1] * (1 - w) + cv[g + G * k2] * w;
  }
  Crv r;
  r.len.resize(nm), r.crit.resize(nm), r.fl.resize(nm), r.ok.resize(nm);
  double best = 0;
  bool got = false;
  for (std::size_t j = 1; j <= nm; ++j) {
    const std::size_t s = n - j;
    double l = cs[s][0];
    bool f = false;
    for (std::size_t i = s; i < n; ++i) l = l + dt * rate(cs[i], tg, l, f);
    long double q = 0;
    for (double e : y) q += static_cast<long double>(l - e) * (l - e);
    const double c = static_cast<double>(q);
    r.len[j - 1] = l;
    r.fl[j - 1] = f;
    r.crit[j - 1] = c;
    r.ok[j - 1] = post < 0 || f == (post == 1);
    // which.min(): the first smallest, NaN skipped
    if (r.ok[j - 1] && !std::isnan(c) && (!got || c < best)) {
      got = true;
      best = c;
      r.st = static_cast<double>(j) * dt;
      r.ln = l;
    }
  }
  return r;
}

}  // namespace adhk

#endif
