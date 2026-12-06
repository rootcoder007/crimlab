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

// .psmhd() of R/plotm.R: the density of z in each arm on the breaks br,
// cut(include.lowest = TRUE) bins (R's .bincode()), each bin's weight sum
// over (the arm's weight sum times the bin's width), the treated arm (tr
// TRUE) first; the sums in long double as R's sum().
bool k_smhd(const Node &a, Node &out, std::string &) {
  const std::vector<double> &z = a.at("z")->d, &w = a.at("wj")->d, &tr = a.at("tr")->d, &br = a.at("br")->d;
  const std::size_t nb = br.size() - 1;
  std::vector<double> o;
  for (int arm = 1; arm >= 0; --arm) {
    std::vector<long double> m(nb, 0);
    std::vector<bool> hit(nb, false);
    long double tot = 0;
    for (std::size_t i = 0; i < z.size(); ++i) {
      if ((tr[i] != 0) != (arm == 1)) continue;
      tot += w[i];
      const double x = z[i];
      std::size_t lo = 0, hi = nb;
      if (std::isnan(x) || x < br[lo] || br[hi] < x) continue;
      while (hi - lo >= 2) {
        const std::size_t nw = (hi + lo) / 2;
        if (x > br[nw]) lo = nw;
        else hi = nw;
      }
      m[lo] += w[i];
      hit[lo] = true;
    }
    for (std::size_t k = 0; k < nb; ++k) {
      const double mk = hit[k] ? static_cast<double>(m[k]) : 0.0;
      o.push_back(mk / (static_cast<double>(tot) * (br[k + 1] - br[k])));
    }
  }
  out = vec(o);
  return true;
}

// x^y as R's ^: y == 2 is x * x, 1 for x == 1 or y == 0, else pow().
inline double rkpow(double x, double y) {
  if (y == 2.0) return x * x;
  if (x == 1.0 || y == 0.0) return 1.0;
  return std::pow(x, y);
}

// seq(from, to, length.out = n) as seq.default() makes it.
inline std::vector<double> rkseq(double from, double to, int n) {
  std::vector<double> o;
  if (n == 1) return {from};
  const double by = (to - from) / (n - 1);
  o.push_back(from);
  for (int i = 1; i <= n - 2; ++i) o.push_back(from + i * by);
  if (n > 1) o.push_back(to);
  return o;
}

// plot.shpfit(): the fitted l_p ball (.shball() of R/plotshp.R), k points
// of the unit circle scaled to norm radius, moved to x, divided by w and
// turned by T; a k x 2 matrix.
bool k_shball(const Node &a, Node &out, std::string &) {
  const double p = a.at("p")->d[0], rad = a.at("radius")->d[0];
  const std::vector<double> &x = a.at("x")->d, &w = a.at("w")->d, &T = a.at("T")->d;
  const int k = static_cast<int>(a.at("k")->d[0]);
  const std::vector<double> ag = rkseq(0, 2 * M_PI, k);
  Mat B(k, 2);
  for (int i = 0; i < k; ++i) {
    const double u[2] = {std::cos(ag[i]), std::sin(ag[i])};
    double nr;
    if (std::isinf(p)) {
      nr = std::fmax(std::fabs(u[0]), std::fabs(u[1]));
    } else {
      long double s = 0;
      for (double e : u) s += rkpow(std::fabs(e), p);
      nr = rkpow(static_cast<double>(s), 1 / p);
    }
    double v[2];
    for (int j = 0; j < 2; ++j) v[j] = (rad * u[j] / nr + x[j]) / w[j % w.size()];
    for (int r = 0; r < 2; ++r) B(i, r) = T[r] * v[0] + T[2 + r] * v[1];
  }
  out = mnode(B);
  return true;
}

}  // namespace svk

#endif
