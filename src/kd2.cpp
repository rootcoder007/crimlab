// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// kdsurf2(): dual kernel density (Levine 2015, CrimeStat IV ch. 10,
// pp. 10.22-10.33): two kernel intensity surfaces of the same bandwidth on
// one grid (clab_kdsurf, the product normal kernel of kdsurf()), combined
// cell by cell as their ratio, log ratio, difference or sum, of the
// intensities or of the relative densities (each surface over its total
// weight).
#include <algorithm>
#include <cmath>
#include <limits>

#include "crimlab.h"
#include "sp4.h"

namespace svk {

namespace {

using sp4::z;
const double NaN = std::numeric_limits<double>::quiet_NaN();

// The normal reference bandwidth of kdsurf(): 1.06 min(sd, IQR / 1.34)
// n^(-1/5), quantiles of type 7.
double nrd(const std::vector<double> &v) {
  const int n = static_cast<int>(v.size());
  const double iqr = (quant(v, 0.75) - quant(v, 0.25)) / 1.34;
  const double s = sdv(v.data(), n);
  return 1.06 * std::min(s, iqr) * std::pow(static_cast<double>(n), -0.2);
}

bool wts(const Node &a, const char *nm, std::size_t n, std::vector<double> &w, std::string &err) {
  if (!getv(a, nm, w, err, false, true)) return false;
  if (w.empty()) {
    w.assign(n, 1.0);
    return true;
  }
  if (w.size() != n) {
    err = msg("`%s` must have one weight per point, %d.", nm, static_cast<int>(n));
    return false;
  }
  double s = 0;
  for (double e : w) {
    if (e < 0) {
      err = msg("`%s` must hold weights from 0.", nm);
      return false;
    }
    s += e;
  }
  if (!(s > 0)) {
    err = msg("`%s` must have a positive total.", nm);
    return false;
  }
  return true;
}

}  // namespace

bool k_kdsurf2(const Node &a, Node &out, std::string &err) {
  std::vector<double> x, y, x2, y2, w, w2, h, wn;
  if (!sp4::getxy(a, x, y, 2, err) || !getv(a, "x2", x2, err) || !getv(a, "y2", y2, err)) return false;
  if (x2.size() != y2.size() || x2.size() < 2) {
    err = "`x2` and `y2` must have the same length, at least 2.";
    return false;
  }
  if (!wts(a, "w", x.size(), w, err) || !wts(a, "w2", x2.size(), w2, err) ||
      !getv(a, "h", h, err, false, true) || !getv(a, "win", wn, err, false, true)) {
    return false;
  }
  std::string op, ed;
  int nx = 0, ny = 0;
  bool rel = false;
  if (!sp4::getsx(a, "op", "ratio logratio diff sum", op, err) || !sp4::getsx(a, "edge", "none uniform diggle", ed, err) ||
      !getb(a, "rel", rel, err) || !geti(a, "nx", nx, err, 2)) {
    return false;
  }
  if (has(a, "ny")) {
    if (!geti(a, "ny", ny, err, 2)) return false;
  } else {
    ny = nx;
  }
  if (!cap(static_cast<double>(nx) * ny, 1e8, "`nx` times `ny`", err)) return false;
  double hx, hy;
  if (h.empty()) {
    hx = nrd(x);
    hy = nrd(y);
    if (!(hx > 0 && hy > 0)) {
      err = "the first points do not spread along both axes: give `h`.";
      return false;
    }
  } else {
    if (h.size() > 2 || !(h[0] > 0) || !(h.back() > 0)) {
      err = "`h` must be one or two positive numbers.";
      return false;
    }
    hx = h[0];
    hy = h.back();
  }
  const int e = ed == "none" ? 0 : (ed == "uniform" ? 1 : 2);
  if (!wn.empty() && (wn.size() != 4 || !(wn[1] > wn[0]) || !(wn[3] > wn[2]))) {
    err = "`win` must be c(xmin, xmax, ymin, ymax) with xmin < xmax and ymin < ymax.";
    return false;
  }
  if (e > 0 && wn.empty()) {
    err = "an edge correction needs `win`.";
    return false;
  }
  double b[4];
  if (!wn.empty()) {
    std::copy(wn.begin(), wn.end(), b);
  } else {
    b[0] = std::min(*std::min_element(x.begin(), x.end()), *std::min_element(x2.begin(), x2.end())) - 3 * hx;
    b[1] = std::max(*std::max_element(x.begin(), x.end()), *std::max_element(x2.begin(), x2.end())) + 3 * hx;
    b[2] = std::min(*std::min_element(y.begin(), y.end()), *std::min_element(y2.begin(), y2.end())) - 3 * hy;
    b[3] = std::max(*std::max_element(y.begin(), y.end()), *std::max_element(y2.begin(), y2.end())) + 3 * hy;
  }
  std::vector<double> gx(z(nx)), gy(z(ny));
  for (int i = 0; i < nx; ++i) gx[z(i)] = b[0] + (b[1] - b[0]) * i / (nx - 1);
  for (int j = 0; j < ny; ++j) gy[z(j)] = b[2] + (b[3] - b[2]) * j / (ny - 1);
  const std::size_t m = z(nx) * z(ny);
  std::vector<double> z1(m), z2(m), zc(m);
  const double *pw = wn.empty() ? nullptr : wn.data();
  if (clab_kdsurf(x.data(), y.data(), w.data(), static_cast<int>(x.size()), hx, hy, gx.data(), nx, gy.data(), ny, 1,
                  pw, e, 0, z1.data()) != CLAB_OK ||
      clab_kdsurf(x2.data(), y2.data(), w2.data(), static_cast<int>(x2.size()), hx, hy, gx.data(), nx, gy.data(), ny,
                  1, pw, e, 0, z2.data()) != CLAB_OK) {
    err = "a point lies where the window holds none of its kernel.";
    return false;
  }
  double s1 = 0, s2 = 0;
  for (double t : w) s1 += t;
  for (double t : w2) s2 += t;
  for (std::size_t q = 0; q < m; ++q) {
    if (rel) {
      z1[q] /= s1;
      z2[q] /= s2;
    }
    const double u = z1[q], v = z2[q];
    if (op == "diff") {
      zc[q] = u - v;
    } else if (op == "sum") {
      zc[q] = u + v;
    } else if (!(v > 0) || std::isnan(u)) {
      zc[q] = NaN;
    } else {
      zc[q] = op == "ratio" ? u / v : (u > 0 ? std::log(u / v) : NaN);
    }
  }
  out.add("x", vec(gx));
  out.add("y", vec(gy));
  Node zn = vec(zc);
  zn.dim = {nx, ny};
  out.add("z", std::move(zn));
  Node n1 = vec(z1), n2 = vec(z2);
  n1.dim = {nx, ny};
  n2.dim = {nx, ny};
  out.add("z1", std::move(n1));
  out.add("z2", std::move(n2));
  out.add("h", vec({hx, hy}));
  out.add("op", str(op));
  out.add("rel", lgl(rel));
  return true;
}

}  // namespace svk
