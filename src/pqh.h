// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The honest causal tree of ctrhon() (.pqhsp(), .pqhgrow() and
// .pqhleaf() of R/ctrhon.R once): sums in long double as R's sum(),
// cumsum() and mean() take them. No R headers: the R glue (bcfr.cpp) and
// the JSON entry (cli/jpq.inc) both call it.
#ifndef CLAB_PQH_H
#define CLAB_PQH_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace pqh {

// the tree, one entry per node in the order made, children after their
// parent: col (from 1), cut, left, right (from 1), NaN at a leaf
struct Ht {
  std::vector<double> col, cut, left, right, n, gain;
};

inline std::size_t sz(int i) { return static_cast<std::size_t>(i); }

// R's mean(): the long double sum over n, then the mean residual added
inline double rmean(const std::vector<double> &x) {
  const long double n = static_cast<long double>(x.size());
  long double s = 0;
  for (double v : x) s += v;
  s /= n;
  if (std::isfinite(static_cast<double>(s))) {
    long double t = 0;
    for (double v : x) t += v - s;
    s += t / n;
  }
  return static_cast<double>(s);
}

// .pqhsp(): the best split of the rows ix (from 0) of the n-row column
// major x by the honest criterion; bv the gain over the node as a leaf
// (-Inf when no cut is admissible), bj the column (from 0, -1 for none),
// bc the cut.
inline void hsp(const std::vector<double> &g, const std::vector<double> &x, int nx, int p, const std::vector<int> &ix,
                int mn, double cc, double nt, double &bv, int &bj, double &bc) {
  const int n = static_cast<int>(ix.size());
  std::vector<double> gi;
  for (int i : ix) gi.push_back(g[sz(i)]);
  const double m = rmean(gi);
  for (double &e : gi) e -= m;
  long double l0 = 0, l2 = 0;
  for (double e : gi) {
    l0 += e;
    l2 += static_cast<long double>(e) * e;
  }
  const double s0 = static_cast<double>(l0), sp = static_cast<double>(l2) / (n - 1);
  const double par = s0 * s0 / n / nt - cc * sp;
  bv = -HUGE_VAL;
  bj = -1;
  bc = NAN;
  if (n < 2 * mn) return;
  for (int j = 0; j < p; ++j) {
    const double *xj = x.data() + sz(j) * sz(nx);
    std::vector<int> o(sz(n));
    for (int i = 0; i < n; ++i) o[sz(i)] = i;
    std::stable_sort(o.begin(), o.end(), [&](int a, int b) { return xj[ix[sz(a)]] < xj[ix[sz(b)]]; });
    long double a1 = 0, a2 = 0;
    for (int i = 0; i < n; ++i) {
      const double e = gi[sz(o[sz(i)])];
      a1 += e;
      a2 += static_cast<long double>(e) * e;
    }
    const double tg = static_cast<double>(a1), tg2 = static_cast<double>(a2);
    long double c1 = 0, c2 = 0;
    double vb = -HUGE_VAL;
    int kb = -1;
    for (int k = 1; k < n; ++k) {
      const double e = gi[sz(o[sz(k - 1)])];
      c1 += e;
      c2 += static_cast<long double>(e) * e;
      const double s1 = static_cast<double>(c1), s2 = static_cast<double>(c2);
      const int nr = n - k;
      if (k < mn || nr < mn || !(xj[ix[sz(o[sz(k - 1)])]] < xj[ix[sz(o[sz(k)])]])) continue;
      const double t1 = tg - s1, t2 = tg2 - s2;
      const double v =
          (s1 * s1 / k + t1 * t1 / nr) / nt - cc * ((s2 - s1 * s1 / k) / (k - 1) + (t2 - t1 * t1 / nr) / (nr - 1));
      // which.max(): the first largest, NaN skipped
      if (v > vb || (kb < 0 && !std::isnan(v))) {
        vb = v;
        kb = k;
      }
    }
    if (kb > 0 && vb - par > bv) {
      bv = vb - par;
      bj = j;
      bc = xj[ix[sz(o[sz(kb - 1)])]];
    }
  }
}

// .pqhgrow(): grows t on the rows ix to depth dep; the node's index
inline int hgrow(const std::vector<double> &g, const std::vector<double> &x, int nx, int p,
                 const std::vector<int> &ix, int dep, int mn, double cc, double nt, Ht &t) {
  const int id = static_cast<int>(t.col.size());
  double v = -HUGE_VAL, cut = NAN;
  int j = -1;
  if (dep > 0) hsp(g, x, nx, p, ix, mn, cc, nt, v, j, cut);
  t.col.push_back(NAN);
  t.cut.push_back(NAN);
  t.left.push_back(NAN);
  t.right.push_back(NAN);
  t.n.push_back(static_cast<double>(ix.size()));
  t.gain.push_back(NAN);
  if (v > 0) {
    std::vector<int> lo, hi;
    const double *xj = x.data() + sz(j) * sz(nx);
    for (int i : ix) (xj[i] <= cut ? lo : hi).push_back(i);
    t.col[sz(id)] = j + 1;
    t.cut[sz(id)] = cut;
    t.gain[sz(id)] = v;
    const int l = hgrow(g, x, nx, p, lo, dep - 1, mn, cc, nt, t);
    t.left[sz(id)] = l + 1;
    const int r = hgrow(g, x, nx, p, hi, dep - 1, mn, cc, nt, t);
    t.right[sz(id)] = r + 1;
  }
  return id;
}

// .pqhleaf(): the node (from 1) row i of the nx-row x reaches; 0 when a
// missing value stops it
inline int hleaf(const double *col, const double *cut, const double *left, const double *right, const double *x,
                 int nx, int i) {
  int at = 0;
  while (!std::isnan(col[at])) {
    const double xv = x[sz(static_cast<int>(col[at]) - 1) * sz(nx) + sz(i)];
    if (std::isnan(xv)) return 0;
    at = static_cast<int>(xv <= cut[at] ? left[at] : right[at]) - 1;
  }
  return at + 1;
}

}  // namespace pqh

#endif
