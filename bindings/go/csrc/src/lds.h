// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// ldasrc() (R/ldasrc.R): the loss and disparity of each model, the
// alternative model and the bootstrap of their differences, shared by the
// R package (src/rk.cpp) and the command line (cli/jfml.inc).
#ifndef CLAB_LDS_H
#define CLAB_LDS_H

#include <cmath>
#include <cstddef>
#include <vector>

namespace lds {

using Dvec = std::vector<double>;

// .ldstat(): P the n0 x J predictions (by column), y the outcomes, g the
// groups (0..G-1), b the base group, on the rows i (repeats allowed); lk
// 0 brier, 1 err, 2 cost; dk 0 dfpr, 1 dtpr, 2 dp, 3 di. gaps: J x (G-1)
// by column.
struct St {
  Dvec loss, disp, gaps;
};
inline St stat(const Dvec &P, std::size_t n0, const Dvec &y, const std::vector<int> &g, int G, int b,
               const std::vector<std::size_t> &i, int lk, int dk, double cut, double cfp, double cfn) {
  const std::size_t n = i.size(), J = n0 ? P.size() / n0 : 0, Gn = static_cast<std::size_t>(G);
  St s;
  s.loss.assign(J, 0);
  s.disp.assign(J, 0);
  s.gaps.assign(J * (Gn - 1), 0);
  for (std::size_t j = 0; j < J; ++j) {
    long double L = 0;
    Dvec num(Gn, 0), den(Gn, 0);
    for (std::size_t r = 0; r < n; ++r) {
      const double p = P[j * n0 + i[r]], yy = y[i[r]], dc = p >= cut ? 1.0 : 0.0;
      if (lk == 0) {
        const double d = p - yy;
        L += static_cast<long double>(d) * d;
      } else if (lk == 1) {
        L += dc != yy;
      } else {
        L += cfp * dc * (1 - yy) + cfn * (1 - dc) * yy;
      }
      if (dk == 0 ? yy == 0 : dk == 1 ? yy == 1 : true) {
        const std::size_t k = static_cast<std::size_t>(g[i[r]]);
        num[k] += dc;
        den[k] += 1;
      }
    }
    s.loss[j] = static_cast<double>(L / static_cast<long double>(n));
    const double rb = num[static_cast<std::size_t>(b)] / den[static_cast<std::size_t>(b)];
    double best = -1, val = NAN;
    bool na = false;
    std::size_t q = 0;
    for (std::size_t l = 0; l < Gn; ++l) {
      if (static_cast<int>(l) == b) continue;
      const double rl = num[l] / den[l];
      const double gp = dk == 3 ? rl / rb : rl - rb;
      s.gaps[q++ * J + j] = gp;
      const double key = dk == 3 ? std::fabs(std::log(gp)) : std::fabs(gp);
      if (std::isnan(key)) {
        na = true;
      } else if (key > best) {
        best = key;
        val = gp;
      }
    }
    s.disp[j] = na ? NAN : val;
  }
  return s;
}

// The disparity's size: |log d| for ratios, |d| otherwise.
inline double key(double d, int dk) { return dk == 3 ? std::fabs(std::log(d)) : std::fabs(d); }

// The best model jb (least loss, the first) and .ldalt(): among those
// within eps of the least loss with a finite disparity, the least
// disparity, then the least loss, then the first, values within 1e-12
// relative tying; -1 for none. near marks the models within eps.
inline void pick(const St &s, double eps, int dk, std::vector<int> &near, long &jb, long &ja) {
  const std::size_t J = s.loss.size();
  jb = 0;
  for (std::size_t j = 1; j < J; ++j) {
    if (s.loss[j] < s.loss[static_cast<std::size_t>(jb)]) jb = static_cast<long>(j);
  }
  const double mn = s.loss[static_cast<std::size_t>(jb)];
  near.assign(J, 0);
  std::vector<std::size_t> cand;
  for (std::size_t j = 0; j < J; ++j) {
    near[j] = s.loss[j] <= mn + eps;
    if (near[j] && std::isfinite(key(s.disp[j], dk))) cand.push_back(j);
  }
  ja = -1;
  if (cand.empty()) return;
  double mk = INFINITY;
  for (std::size_t j : cand) mk = std::fmin(mk, key(s.disp[j], dk));
  std::vector<std::size_t> c1;
  double ml = INFINITY;
  for (std::size_t j : cand) {
    if (key(s.disp[j], dk) <= mk * (1 + 1e-12)) {
      c1.push_back(j);
      ml = std::fmin(ml, s.loss[j]);
    }
  }
  for (std::size_t j : c1) {
    if (s.loss[j] <= ml + 1e-12 * std::fabs(ml)) {
      ja = static_cast<long>(j);
      return;
    }
  }
}

}  // namespace lds

#endif
