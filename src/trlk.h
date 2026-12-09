// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The numbers of rndtst(), ltnsq(), fct2k(), blndix() and rctanc()
// (R/trl.R): the squares, the studentised range, Yates's algorithm, the
// blinding indices and the Cholesky inverse. The R package's kernels
// (sk3.h) and the command-line program (cli/jtrl.inc) both call these;
// R's sum() adds in long double, which the compensated
// tsum() matches. Nothing here knows
// about R.
#ifndef CLAB_TRLK_H
#define CLAB_TRLK_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "crimlab.h"
#include "kutil.h"

namespace trk {

// Neumaier's compensated sum, left to right (nsum() of rchk.cpp and of
// the command-line program).
inline double tsum(const std::vector<double> &x) {
  double s = 0.0, c = 0.0;
  for (double v : x) {
    const double t = s + v;
    c += std::fabs(s) >= std::fabs(v) ? (s - t) + v : (v - t) + s;
    s = t;
  }
  return std::isfinite(s) ? s + c : s;
}

// .trlgf2(): alpha v in GF(q).
inline int gf2(int v, int q) {
  int w = 2 * v;
  if (q > 2 && w >= q) w ^= q == 4 ? 7 : (q == 8 ? 11 : 19);
  return w;
}

// .trlsq(): the two base squares of order k (codes from 0, column-major).
inline void sq(int k, bool graeco, std::vector<int> &l1, std::vector<int> &l2) {
  int q = 1;
  while (graeco && k % (2 * q) == 0) q = 2 * q;
  const int o = k / q;
  l1.assign(static_cast<std::size_t>(k) * k, 0);
  l2 = l1;
  for (int j = 0; j < k; ++j) {
    kutil::intr(static_cast<double>(k));
    for (int i = 0; i < k; ++i) {
      const int i1 = i / o, i2 = i % o, j1 = j / o, j2 = j % o;
      const std::size_t c = static_cast<std::size_t>(j) * k + i;
      l1[c] = (i1 ^ j1) * o + (i2 + j2) % o;
      l2[c] = (gf2(i1, q) ^ j1) * o + (2 * i2 + j2) % o;
    }
  }
}

// Gauss-Legendre nodes and weights of 16 points (.trlgl()).
inline void gl(double *x, double *w) {
  const int n = 16;
  for (int i = 1; i <= n / 2; ++i) {
    double z = std::cos(3.14159265358979323846 * (i - 0.25) / (n + 0.5)), pp = 0;
    for (int it = 0; it < 100; ++it) {
      double p1 = 1, p2 = 0, p3 = 0;
      for (int j = 1; j <= n; ++j) {
        p3 = p2;
        p2 = p1;
        p1 = ((2.0 * j - 1) * z * p2 - (j - 1.0) * p3) / j;
      }
      pp = n * (z * p1 - p2) / (z * z - 1);
      const double z1 = z;
      z = z1 - p1 / pp;
      if (std::fabs(z - z1) < 1e-15) break;
    }
    x[i - 1] = -z;
    x[n - i] = z;
    w[i - 1] = w[n - i] = 2 / ((1 - z * z) * pp * pp);
  }
}

// .trlptk(): the distribution function of the studentised range.
inline double ptk(double q, double k, double nu) {
  double gx[16], gw[16];
  gl(gx, gw);
  std::vector<double> z(256), wz(256), s(512), ws(512);
  for (int pn = 0; pn < 16; ++pn) {
    kutil::intr(static_cast<double>(16));
    for (int i = 0; i < 16; ++i) {
      const std::size_t j = static_cast<std::size_t>(pn * 16 + i);
      z[j] = (-8.0 + pn) + 0.5 * (gx[i] + 1);
      wz[j] = 0.5 * gw[i] * std::exp(-0.5 * z[j] * z[j]) / std::sqrt(2 * 3.14159265358979323846);
    }
  }
  const double lo = std::max(0.0, 1 - 8 / std::sqrt(nu));
  const double h = (1 + 8 / std::sqrt(nu) - lo) / 32;
  for (int pn = 0; pn < 32; ++pn) {
    for (int i = 0; i < 16; ++i) {
      const std::size_t j = static_cast<std::size_t>(pn * 16 + i);
      s[j] = (lo + h * pn) + 0.5 * h * (gx[i] + 1);
      const double ld = (nu / 2) * std::log(nu) - std::lgamma(nu / 2) - (nu / 2 - 1) * std::log(2.0) +
                        (nu - 1) * std::log(s[j]) - nu * s[j] * s[j] / 2;
      ws[j] = 0.5 * h * gw[i] * std::exp(ld);
    }
  }
  std::vector<double> col(256), tot(512);
  for (std::size_t j = 0; j < 512; ++j) {
    for (std::size_t i = 0; i < 256; ++i) {
      const double r = clab_pnorm(z[i]) - clab_pnorm(z[i] - q * s[j]);
      col[i] = wz[i] * std::pow(r, k - 1);
    }
    tot[j] = ws[j] * k * tsum(col);
  }
  return tsum(tot);
}

// .trlqtk(): the quantile at level: 60 bisections of [0, 1000].
inline double qtk(double level, double k, double nu) {
  double a = 0, b = 1000;
  for (int i = 0; i < 60; ++i) {
    const double m = (a + b) / 2;
    if (ptk(m, k, nu) < level)
      a = m;
    else
      b = m;
  }
  return (a + b) / 2;
}

// .trlwht(): the effects 2 / n sum(x_m y) of the columns m = 1, ...,
// nr - 1 from the totals s of the runs by Yates's algorithm.
inline std::vector<double> wht(std::vector<double> s, double n) {
  const std::size_t nrs = s.size();
  for (std::size_t h = 1; h < nrs; h = 2 * h) {
    for (std::size_t i = 0; i < nrs; ++i) {
      if (i & h) continue;
      const double a = s[i];
      s[i] = a + s[i + h];
      s[i + h] = a - s[i + h];
    }
  }
  std::vector<double> est(nrs ? nrs - 1 : 0);
  for (std::size_t e = 1; e < nrs; ++e) {
    std::size_t b = 0;
    for (std::size_t x = e; x; x >>= 1) b += x & 1;
    est[e - 1] = 2 * (b % 2 ? -1.0 : 1.0) * s[e] / n;
  }
  return est;
}

// .trljm(): James' index je and its standard error js from the 2 x 3
// arms-by-guesses table x (column-major).
inline void jm(const std::vector<double> &x, double &je, double &js) {
  auto X = [&](int a, int g) { return x[static_cast<std::size_t>(a + 2 * g)]; };
  const double n = tsum(x);
  je = 1;
  js = 0;
  if (X(0, 0) == 0 && X(1, 0) == 0 && X(0, 1) == 0 && X(1, 1) == 0) return;
  // p[g][j]: guess g, arm j
  double p[2][2], pg[2], q[2], w[2][2] = {{0, 0.5}, {0.5, 0}};
  for (int g = 0; g < 2; ++g) {
    kutil::intr(static_cast<double>(2));
    for (int j = 0; j < 2; ++j) p[g][j] = X(j, g) / n;
  }
  const double pdk = tsum({X(0, 2), X(1, 2)}) / n;
  for (int g = 0; g < 2; ++g) pg[g] = tsum({p[g][0], p[g][1]});
  for (int j = 0; j < 2; ++j) q[j] = tsum({p[0][j], p[1][j]});
  std::vector<double> te, to, tv;
  for (int j = 0; j < 2; ++j) {
    kutil::intr(static_cast<double>(2));
    for (int g = 0; g < 2; ++g) {
      te.push_back(w[g][j] * (pg[g] * q[j]));
      to.push_back(w[g][j] * p[g][j]);
    }
  }
  const double e = tsum(te), po = tsum(to) / (1 - pdk), pe = e / ((1 - pdk) * (1 - pdk));
  const double kd = (po - pe) / pe;
  double A[2], B[2];
  for (int j = 0; j < 2; ++j) A[j] = tsum({w[0][j] * pg[0], w[1][j] * pg[1]});
  for (int g = 0; g < 2; ++g) B[g] = tsum({w[g][0] * q[0], w[g][1] * q[1]});
  for (int j = 0; j < 2; ++j) {
    kutil::intr(static_cast<double>(2));
    for (int g = 0; g < 2; ++g) {
      const double u = (1 - pdk) * w[g][j] - (1 + kd) * (A[j] + B[g]);
      tv.push_back(p[g][j] * ((1 - pdk) * (1 - pdk)) * (u * u));
    }
  }
  const double v1 = tsum(tv) / (4 * (e * e));
  const double v2 = pdk * (1 - pdk) - (1 - pdk) * (1 + kd) * (pdk + (1 - pdk) * (1 + kd) / 4);
  je = (1 + pdk + (1 - pdk) * kd) / 2;
  js = std::sqrt((v1 + v2) / n);
}

// .trlbng(): Bang's index and its standard error for arm a (0
// treatment, 1 control) of the table x; m the arm's total.
inline void bng(const std::vector<double> &x, int a, double &est, double &se, double &m) {
  auto X = [&](int r, int g) { return x[static_cast<std::size_t>(r + 2 * g)]; };
  m = tsum({X(a, 0), X(a, 1), X(a, 2)});
  const double pc = X(a, a) / m, pw = X(a, 1 - a) / m;
  est = pc - pw;
  se = std::sqrt((pc * (1 - pc) + pw * (1 - pw) + 2 * pc * pw) / m);
}

// .trlchi(): the inverse g of the symmetric q x q matrix a by Cholesky's
// factor; false when a pivot is at most 1e-10 of its diagonal.
inline bool chi(const std::vector<double> &a, std::size_t q, std::vector<double> &g) {
  std::vector<double> l(q * q, 0.0), li(q * q, 0.0);
  for (std::size_t j = 0; j < q; ++j) {
    double s = 0;
    for (std::size_t h = 0; h < j; ++h) s += l[j + q * h] * l[j + q * h];
    s = a[j + q * j] - s;
    if (!(s > 1e-10 * a[j + q * j])) return false;
    l[j + q * j] = std::sqrt(s);
    for (std::size_t i = j + 1; i < q; ++i) {
      double t = 0;
      for (std::size_t h = 0; h < j; ++h) t += l[i + q * h] * l[j + q * h];
      l[i + q * j] = (a[i + q * j] - t) / l[j + q * j];
    }
  }
  // li = l^-1 (lower), g = li' li
  for (std::size_t j = 0; j < q; ++j) {
    li[j + q * j] = 1 / l[j + q * j];
    for (std::size_t i = j + 1; i < q; ++i) {
      double t = 0;
      for (std::size_t h = j; h < i; ++h) t += l[i + q * h] * li[h + q * j];
      li[i + q * j] = -t / l[i + q * i];
    }
  }
  g.assign(q * q, 0.0);
  for (std::size_t i = 0; i < q; ++i) {
    kutil::intr(static_cast<double>(q));
    for (std::size_t j = 0; j < q; ++j) {
      double t = 0;
      for (std::size_t h = std::max(i, j); h < q; ++h) t += li[h + q * i] * li[h + q * j];
      g[i + q * j] = t;
    }
  }
  return true;
}

}  // namespace trk

#endif
