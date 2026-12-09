// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// cmcnt() of R/cmcnt.R, shared by src/bapx.cpp and cli/jwp1.inc: the
// bilinear rotation of a surface (.cmrot()) and the search of each cell
// for the angle and shift of highest correlation (.cmbest()), the
// correlation as R's var() and cor() compute it (cov.c: long double
// means with the mean of the remainders added, long double sums).
#ifndef CLAB_CMCK_H
#define CLAB_CMCK_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "kutil.h"

namespace cmk {

// .cmrot(): b (nr x nc, column-major) rotated by t degrees about its
// centre, bilinear, na outside.
inline std::vector<double> rot(const std::vector<double> &b, int nr, int nc, double t, double na) {
  if (std::fmod(t, 360.0) == 0) return b;
  const double ci = (nr + 1) / 2.0, cj = (nc + 1) / 2.0, th = t * 3.14159265358979323846 / 180;
  std::vector<double> o(b.size());
  auto at = [&](double y, double x) {
    if (x >= 1 && x <= nc && y >= 1 && y <= nr) {
      return b[static_cast<std::size_t>(y - 1) + static_cast<std::size_t>(nr) * static_cast<std::size_t>(x - 1)];
    }
    return na;
  };
  for (int j = 1; j <= nc; ++j) {
    for (int i = 1; i <= nr; ++i) {
      const double ii = i - ci, jj = j - cj;
      const double sx = std::cos(th) * jj + std::sin(th) * ii + cj, sy = -std::sin(th) * jj + std::cos(th) * ii + ci;
      const double x0 = std::floor(sx), y0 = std::floor(sy), fx = sx - x0, fy = sy - y0;
      // a source exactly on the last row or column needs no neighbour beyond it
      const double x1 = fx == 0 ? x0 : x0 + 1, y1 = fy == 0 ? y0 : y0 + 1;
      o[static_cast<std::size_t>(i - 1) + static_cast<std::size_t>(nr) * (j - 1)] =
          (1 - fx) * (1 - fy) * at(y0, x0) + fx * (1 - fy) * at(y0, x1) + (1 - fx) * fy * at(y1, x0) +
          fx * fy * at(y1, x1);
    }
  }
  return o;
}

// The mean of cov.c.
inline double rmean(const std::vector<double> &x) {
  const long double n = static_cast<long double>(x.size());
  long double s = 0.0;
  for (double v : x) s += v;
  long double t = s / n;
  if (std::isfinite(static_cast<double>(t))) {
    s = 0.0;
    for (double v : x) s += v - t;
    t = t + s / n;
  }
  return static_cast<double>(t);
}

// stats::cor(x, y) of two vectors without missing values, n >= 2.
inline double rcor(const std::vector<double> &x, const std::vector<double> &y, double na) {
  const long double n1 = static_cast<long double>(x.size()) - 1;
  const long double xm = rmean(x), ym = rmean(y);
  long double sx = 0.0, sy = 0.0, sxy = 0.0;
  for (std::size_t k = 0; k < x.size(); ++k) {
    sx += (x[k] - xm) * (x[k] - xm);
    sy += (y[k] - ym) * (y[k] - ym);
    sxy += (x[k] - xm) * (y[k] - ym);
  }
  const double xs = static_cast<double>(std::sqrt(sx / n1)), ys = static_cast<double>(std::sqrt(sy / n1));
  if (xs == 0 || ys == 0) return na;
  const double r = static_cast<double>(sxy / n1) / (xs * ys);
  return r >= 1 ? 1 : r <= -1 ? -1 : r;
}

// stats::var(x) == 0, n >= 2: every value at the mean.
inline bool var0(const std::vector<double> &x) {
  const long double m = rmean(x);
  long double s = 0.0;
  for (double v : x) s += (v - m) * (v - m);
  return s == 0;
}

// .cmbest() of every cell of a (nr x nc) against the rotations bs at the
// angles ang, shifts up to maxs: rows (cell row, cell column, ccf, angle,
// dx, dy) in R's order (cell columns outer), na where none. false when
// a correlation would come from one value (R's var() is NA there).
inline bool cells(const std::vector<double> &a, int nr, int nc, int cell, const std::vector<std::vector<double>> &bs,
                  const std::vector<double> &ang, int maxs, double minv, double na, std::vector<double> &out) {
  const int gr = nr / cell, gc = nc / cell, n = cell * cell;
  auto A = [&](int i, int j) { return a[static_cast<std::size_t>(i) + static_cast<std::size_t>(nr) * j]; };
  out.clear();
  std::vector<double> x, y;
  for (int cj = 0; cj < gc; ++cj) {
    for (int ci = 0; ci < gr; ++ci) {
      const int r0 = ci * cell, c0 = cj * cell;
      double best[4] = {na, na, na, na};
      int va = 0;
      for (int j = 0; j < cell; ++j) {
        kutil::intr(static_cast<double>(cell));
        for (int i = 0; i < cell; ++i) va += !std::isnan(A(r0 + i, c0 + j));
      }
      if (!(va < minv * n)) {
        for (std::size_t t = 0; t < bs.size(); ++t) {
          for (int sy = -maxs; sy <= maxs; ++sy) {
            if (r0 + sy < 0 || r0 + sy + cell > nr) continue;
            for (int sx = -maxs; sx <= maxs; ++sx) {
              if (c0 + sx < 0 || c0 + sx + cell > nc) continue;
              x.clear();
              y.clear();
              for (int j = 0; j < cell; ++j) {
                kutil::intr(static_cast<double>(cell));
                for (int i = 0; i < cell; ++i) {
                  const double u = A(r0 + i, c0 + j);
                  const double w =
                      bs[t][static_cast<std::size_t>(r0 + sy + i) + static_cast<std::size_t>(nr) * (c0 + sx + j)];
                  if (std::isnan(u) || std::isnan(w)) continue;
                  x.push_back(u);
                  y.push_back(w);
                }
              }
              if (static_cast<double>(x.size()) < minv * n) continue;
              if (x.size() < 2) return false;
              if (var0(x) || var0(y)) continue;
              const double r = rcor(x, y, na);
              if (std::isnan(best[0]) || r > best[0]) {
                best[0] = r;
                best[1] = ang[t];
                best[2] = sx;
                best[3] = sy;
              }
            }
          }
        }
      }
      const double row[6] = {static_cast<double>(ci + 1), static_cast<double>(cj + 1), best[0], best[1], best[2], best[3]};
      out.insert(out.end(), row, row + 6);
    }
  }
  return true;
}

}  // namespace cmk

#endif
