// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, drawing geometry for surfaces: a surface sz(x, y) on a grid
// seen from the angles theta (azimuth) and phi (elevation), as projected
// facets in back-to-front order (painter's algorithm) with a Lambert shade
// each, the box, its back-wall grid, tick marks and labels, the contours
// of z (marching squares) on the floor below the surface and marked
// points on the floor (srf3d()). Every binding draws these same polygons,
// segments and labels. The surfaces drawn come from the kernels below:
// smoothed stress as one point moves (smxsrf(), Groenen, Heiser and
// Meulman 1999, Figures 1, 2, 4, 5), the smoothers of |t| (smxcrv(),
// their Figure 3), the variance of the distances over the centre and its
// quadratic majoriser (shpsrf(), Van Deun and Groenen 2005, Figures 2, 3).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

#include "svk.h"
#include "kutil.h"

namespace svk {

namespace srf {

const double PI = 3.14159265358979323846;
std::size_t sz(int i) { return static_cast<std::size_t>(i); }

// The view: box coordinates in [-1, 1] x [-1, 1] x [-ez, ez], turned by
// theta about the vertical axis and tilted by phi; (sx, sy) on the page,
// dp the depth (larger = nearer the viewer).
struct View {
  double ct, st, cp, sp, x0, x1, y0, y1, z0, z1, ez;
  void put(double x, double y, double zz, double &sx, double &sy, double &dp) const {
    const double u = 2 * (x - x0) / (x1 - x0) - 1, v = 2 * (y - y0) / (y1 - y0) - 1;
    const double w = ez * (2 * (zz - z0) / (z1 - z0) - 1);
    const double a = u * ct - v * st, b = u * st + v * ct;
    sx = a;
    sy = w * cp + b * sp;
    dp = -b * cp + w * sp;
  }
};

// Ticks at 1, 2 or 5 times a power of 10, about n of them, in [lo, hi].
void ticks(double lo, double hi, int n, std::vector<double> &at, std::vector<std::string> &lab) {
  const double raw = (hi - lo) / n;
  if (!(raw > 0)) return;
  // the power of 10 built exactly (a product of tens, or one division by
  // it), and each tick a multiple of the step: a tick that is a whole
  // number lands on it exactly, whatever the last bit of pow()
  const int ex = static_cast<int>(std::floor(std::log10(raw)));
  double p10 = 1;
  for (int k = 0; k < std::abs(ex); ++k) p10 *= 10;
  double st = ex >= 0 ? p10 : 1 / p10;
  const double e = raw / st;
  st *= e >= 7.5 ? 10 : e >= 3.5 ? 5 : e >= 1.5 ? 2 : 1;
  const int dec = std::max(0, static_cast<int>(-std::floor(std::log10(st) + 1e-9)));
  const double k0 = std::ceil(lo / st - 1e-9);
  for (int i = 0;; ++i) {
    const double v = (k0 + i) * st;
    if (!(v <= hi + st * 1e-9)) break;
    const double t = std::fabs(v) < st * 1e-9 ? 0.0 : v;
    char b[64];
    std::snprintf(b, sizeof b, "%.*f", dec, t);
    std::string s = b;
    for (char &ch : s) {
      if (ch == ',') ch = '.';
    }
    if (s == "-0") s = "0";
    at.push_back(t);
    lab.push_back(s);
  }
}

// Marching squares: the segments where z = lev on the grid x by y (z
// column-major, nx rows), into sx, sy (pairs of points) and sl (level).
void msq(const std::vector<double> &x, const std::vector<double> &y, const Mat &Z, double lev,
         std::vector<double> &sx, std::vector<double> &sy, std::vector<double> &sl) {
  const int nx = Z.r, ny = Z.c;
  for (int i = 0; i + 1 < nx; ++i) {
    for (int j = 0; j + 1 < ny; ++j) {
      const double c[4] = {Z(i, j), Z(i + 1, j), Z(i + 1, j + 1), Z(i, j + 1)};
      const double px[4] = {x[sz(i)], x[sz(i + 1)], x[sz(i + 1)], x[sz(i)]};
      const double py[4] = {y[sz(j)], y[sz(j)], y[sz(j + 1)], y[sz(j + 1)]};
      bool ok = true;
      for (double v : c) ok = ok && std::isfinite(v);
      if (!ok) continue;
      // the crossings on the four edges, in order round the cell
      double ex[4], ey[4];
      int ne = 0;
      for (int k = 0; k < 4; ++k) {
        const int l = (k + 1) % 4;
        const bool a = c[k] >= lev, b = c[l] >= lev;
        if (a == b) continue;
        const double t = (lev - c[k]) / (c[l] - c[k]);
        ex[ne] = px[k] + t * (px[l] - px[k]);
        ey[ne] = py[k] + t * (py[l] - py[k]);
        ++ne;
      }
      // two crossings: one segment; four (a saddle): pair them by the
      // value at the centre of the cell
      if (ne == 2 || ne == 4) {
        int pr[4] = {0, 1, 2, 3};
        if (ne == 4 && ((c[0] + c[1] + c[2] + c[3]) / 4 >= lev) != (c[0] >= lev)) {
          pr[0] = 0; pr[1] = 3; pr[2] = 1; pr[3] = 2;
        }
        for (int q = 0; q < ne; q += 2) {
          sx.push_back(ex[pr[q]]); sx.push_back(ex[pr[q + 1]]);
          sy.push_back(ey[pr[q]]); sy.push_back(ey[pr[q + 1]]);
          sl.push_back(lev);
        }
      }
    }
  }
}

// The levels of z: given, else about n round values within its range.
std::vector<double> levs(const Node &a, double lo, double hi, int n) {
  std::vector<double> v, at;
  std::string e;
  if (has(a, "levels") && a.at("levels")->k != Node::NUL && getv(a, "levels", v, e)) return v;
  std::vector<std::string> lb;
  ticks(lo, hi, n, at, lb);
  for (double t : at) {
    if (t > lo && t < hi) v.push_back(t);
  }
  return v;
}

// The finite range of the values of m.
void frng(const Mat &m, double &lo, double &hi) {
  for (double e : m.v) {
    if (!std::isfinite(e)) continue;
    lo = std::min(lo, e);
    hi = std::max(hi, e);
  }
}

// One facet: its projected corners, depth, shade and surface.
struct Fc {
  double x[4], y[4], dp, s;
  int k;
};

void facets(const View &V, const std::vector<double> &x, const std::vector<double> &y, const Mat &Z, int k,
            const double *L, bool sh, double zlo, double zhi, std::vector<Fc> &out) {
  for (int i = 0; i + 1 < Z.r; ++i) {
    for (int j = 0; j + 1 < Z.c; ++j) {
      const int ii[4] = {i, i + 1, i + 1, i}, jj[4] = {j, j, j + 1, j + 1};
      Fc f;
      f.k = k;
      f.dp = 0;
      bool ok = true;
      double P[4][3];
      for (int q = 0; q < 4; ++q) {
        const double zz = Z(ii[q], jj[q]);
        // a cell outside zlim is left out (cut at the top of the box)
        ok = ok && std::isfinite(zz) && zz >= zlo && zz <= zhi;
        double d;
        V.put(x[sz(ii[q])], y[sz(jj[q])], zz, f.x[q], f.y[q], d);
        f.dp += d / 4;
        P[q][0] = 2 * (x[sz(ii[q])] - V.x0) / (V.x1 - V.x0);
        P[q][1] = 2 * (y[sz(jj[q])] - V.y0) / (V.y1 - V.y0);
        P[q][2] = V.ez * 2 * (zz - V.z0) / (V.z1 - V.z0);
      }
      if (!ok) continue;
      // the normal from the two diagonals; shade ((1 + cos) / 2)^0.75
      const double a[3] = {P[2][0] - P[0][0], P[2][1] - P[0][1], P[2][2] - P[0][2]};
      const double b[3] = {P[3][0] - P[1][0], P[3][1] - P[1][1], P[3][2] - P[1][2]};
      double n[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
      const double nn = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
      double c = nn > 0 ? (n[0] * L[0] + n[1] * L[1] + n[2] * L[2]) / nn : 1;
      f.s = sh ? 0.2 + 0.8 * std::fabs(c) : 1;
      out.push_back(f);
    }
  }
}

}  // namespace srf

namespace srf {

void seg(const View &V, double xa, double ya, double za, double xb, double yb, double zb, std::vector<double> &sx,
         std::vector<double> &sy) {
  double u, v, d;
  V.put(xa, ya, za, u, v, d);
  sx.push_back(u);
  sy.push_back(v);
  V.put(xb, yb, zb, u, v, d);
  sx.push_back(u);
  sy.push_back(v);
}

// One axis along the floor edge from (xa, ya) to (xb, yb) at the values t
// (along x when ax is 0, y when 1), ticks pointing out by (ox, oy).
void axis(const View &V, int ax, double fix, double ox, double oy, const std::vector<double> &t,
          std::vector<double> &tx, std::vector<double> &ty, std::vector<double> &lx, std::vector<double> &ly) {
  for (double v : t) {
    const double xa = ax == 0 ? v : fix, ya = ax == 0 ? fix : v;
    seg(V, xa, ya, V.z0, xa + ox * 0.04, ya + oy * 0.04, V.z0, tx, ty);
    double u, w, d;
    V.put(xa + ox * 0.12, ya + oy * 0.12, V.z0, u, w, d);
    lx.push_back(u);
    ly.push_back(w - 0.03);
  }
}

bool srfax(const View &V, const Node &a, const std::vector<double> &x, const std::vector<double> &y, const Mat &Z,
           const std::vector<double> &px, const std::vector<double> &py, int nl, double lo, double hi, int ci,
           int cj, const std::vector<double> &xt, const std::vector<double> &yt, const std::vector<double> &zt,
           std::vector<std::string> xl, const std::vector<std::string> &yl, const std::vector<std::string> &zl,
           Node &out) {
  const double X[2] = {V.x0, V.x1}, Y[2] = {V.y0, V.y1};
  const double wx = V.x1 - V.x0, wy = V.y1 - V.y0;
  std::vector<double> tx, ty, lx, ly, la, ttx, tty;
  const double sy = cj == 1 ? 1 : -1, sx = ci == 1 ? 1 : -1;
  axis(V, 0, Y[cj], 0, sy * wy, xt, tx, ty, lx, ly);
  axis(V, 1, X[ci], sx * wx, 0, yt, tx, ty, lx, ly);
  la.assign(lx.size(), 1);
  double u, w, d;
  V.put((V.x0 + V.x1) / 2, Y[cj] + sy * wy * 0.3, V.z0, u, w, d);
  ttx.push_back(u);
  tty.push_back(w - 0.03);
  V.put(X[ci] + sx * wx * 0.3, (V.y0 + V.y1) / 2, V.z0, u, w, d);
  ttx.push_back(u);
  tty.push_back(w - 0.03);
  // the vertical axis on the edge furthest left on the page
  double bu = HUGE_VAL;
  int zi = 0, zj = 0;
  for (int i = 0; i < 2; ++i) {
    kutil::intr(static_cast<double>(2));
    for (int j = 0; j < 2; ++j) {
      V.put(X[i], Y[j], V.z0, u, w, d);
      if (u < bu) { bu = u; zi = i; zj = j; }
    }
  }
  for (double t : zt) {
    V.put(X[zi], Y[zj], t, u, w, d);
    tx.push_back(u); ty.push_back(w);
    tx.push_back(u - 0.04); ty.push_back(w);
    lx.push_back(u - 0.06); ly.push_back(w);
    la.push_back(2);
  }
  double zu0, zw0, zw1;
  V.put(X[zi], Y[zj], V.z0, zu0, zw0, d);
  V.put(X[zi], Y[zj], V.z1, u, zw1, d);
  ttx.push_back(zu0 - 0.3);
  tty.push_back((zw0 + zw1) / 2);
  xl.insert(xl.end(), yl.begin(), yl.end());
  xl.insert(xl.end(), zl.begin(), zl.end());
  out.add("tx", vec(tx));
  out.add("ty", vec(ty));
  out.add("lx", vec(lx));
  out.add("ly", vec(ly));
  Node ls;
  ls.k = Node::STR;
  ls.s = xl;
  out.add("lab", ls);
  out.add("lanc", ivec(la));
  out.add("ttx", vec(ttx));
  out.add("tty", vec(tty));
  // the contours of z on the floor
  double zlo = HUGE_VAL, zhi = -HUGE_VAL;
  frng(Z, zlo, zhi);
  (void)lo;
  (void)hi;
  std::vector<double> cx, cy, cl, ux, uy, mx, my;
  for (double lv : levs(a, zlo, zhi, nl)) msq(x, y, Z, lv, cx, cy, cl);
  for (std::size_t i = 0; i < cx.size(); ++i) {
    V.put(cx[i], cy[i], V.z0, u, w, d);
    ux.push_back(u);
    uy.push_back(w);
  }
  for (std::size_t i = 0; i < px.size(); ++i) {
    // marks outside the grid are not drawn
    if (px[i] < V.x0 || px[i] > V.x1 || py[i] < V.y0 || py[i] > V.y1) continue;
    V.put(px[i], py[i], V.z0, u, w, d);
    mx.push_back(u);
    my.push_back(w);
  }
  out.add("cx", vec(cx));
  out.add("cy", vec(cy));
  out.add("cl", vec(cl));
  out.add("ux", vec(ux));
  out.add("uy", vec(uy));
  out.add("mx", vec(mx));
  out.add("my", vec(my));
  return true;
}

// The box (12 edges, `bf` 1 for the three at the nearest top corner, drawn
// over the surface), the back-wall grid, the ticks and labels of the
// three axes, the floor contours and the marked points.
bool srfbox(const View &V, const Node &a, const std::vector<double> &x, const std::vector<double> &y, const Mat &Z,
            const std::vector<double> &px, const std::vector<double> &py, int nl, bool gd, double lo, double hi,
            Node &out, std::string &err) {
  (void)err;
  const double X[2] = {V.x0, V.x1}, Y[2] = {V.y0, V.y1}, H[2] = {V.z0, V.z1};
  // the nearest corner of the floor: the largest depth
  int ci = 0, cj = 0;
  double best = -HUGE_VAL;
  for (int i = 0; i < 2; ++i) {
    kutil::intr(static_cast<double>(2));
    for (int j = 0; j < 2; ++j) {
      double u, v, d;
      V.put(X[i], Y[j], V.z0, u, v, d);
      if (d > best) { best = d; ci = i; cj = j; }
    }
  }
  std::vector<double> bx, by, bf;
  std::vector<char> bz;
  for (int i = 0; i < 2; ++i) {
    kutil::intr(static_cast<double>(2));
    for (int j = 0; j < 2; ++j) {
      seg(V, X[i], Y[j], H[0], X[i], Y[j], H[1], bx, by);
      bf.push_back(i == ci && j == cj);
      bz.push_back(0);
      for (int k = 0; k < 2; ++k) {
        if (i == 0) {
          seg(V, X[0], Y[j], H[k], X[1], Y[j], H[k], bx, by);
          bf.push_back(k == 1 && j == cj);
          bz.push_back(k == 1);
        }
        if (j == 0) {
          seg(V, X[i], Y[0], H[k], X[i], Y[1], H[k], bx, by);
          bf.push_back(k == 1 && i == ci);
          bz.push_back(k == 1);
        }
      }
    }
  }
  // box = FALSE: the floor and the three far verticals only
  bool bo = true;
  std::string e2;
  if (has(a, "box") && getb(a, "box", bo, e2) && !bo) {
    std::vector<double> kx, ky, kf;
    for (std::size_t e = 0; e < bf.size(); ++e) {
      const bool top = by.size() > 2 * e + 1 && bz[e];
      if (top || bf[e] == 1) continue;
      kx.insert(kx.end(), {bx[2 * e], bx[2 * e + 1]});
      ky.insert(ky.end(), {by[2 * e], by[2 * e + 1]});
      kf.push_back(0);
    }
    bx = kx;
    by = ky;
    bf = kf;
  }
  out.add("bx", vec(bx));
  out.add("by", vec(by));
  out.add("bf", ivec(bf));
  std::vector<double> xt, yt, zt;
  std::vector<std::string> xl, yl, zlb;
  ticks(V.x0, V.x1, 5, xt, xl);
  ticks(V.y0, V.y1, 5, yt, yl);
  ticks(V.z0, V.z1, 5, zt, zlb);
  // the back walls: x = X[1 - ci] and y = Y[1 - cj]
  std::vector<double> gx, gy;
  if (gd) {
    const double xb = X[1 - ci], yb = Y[1 - cj];
    for (double t : zt) {
      seg(V, xb, Y[0], t, xb, Y[1], t, gx, gy);
      seg(V, X[0], yb, t, X[1], yb, t, gx, gy);
    }
    for (double t : xt) {
      seg(V, t, yb, H[0], t, yb, H[1], gx, gy);
      seg(V, t, Y[0], H[0], t, Y[1], H[0], gx, gy);
    }
    for (double t : yt) {
      seg(V, xb, t, H[0], xb, t, H[1], gx, gy);
      seg(V, X[0], t, H[0], X[1], t, H[0], gx, gy);
    }
  }
  out.add("gx", vec(gx));
  out.add("gy", vec(gy));
  return srfax(V, a, x, y, Z, px, py, nl, lo, hi, ci, cj, xt, yt, zt, xl, yl, zlb, out);
}

}  // namespace srf

// srf3d(): the drawing of the surface z over the grid x by y (and z2 over
// the same grid), seen from theta and phi (degrees).
bool k_srf3d(const Node &a, Node &out, std::string &err) {
  using namespace srf;
  std::vector<double> x, y, zl, px, py;
  Mat Z, Z2;
  double th, ph, lt, lp, ex, fl;
  int nl;
  bool sh, gd, bxo;
  if (!getb(a, "box", bxo, err) || !getv(a, "x", x, err) || !getv(a, "y", y, err) || !getm(a, "z", Z, err, true) ||
      !getm(a, "z2", Z2, err, true, true) || !getd(a, "theta", th, err, -360, 360) ||
      !getd(a, "phi", ph, err, 0, 90) || !getb(a, "shade", sh, err) || !getd(a, "ltheta", lt, err, -360, 360) ||
      !getd(a, "lphi", lp, err, -90, 90) || !getd(a, "expand", ex, err, 0.05, 5) || !geti(a, "nlev", nl, err, 1) ||
      !getd(a, "floor", fl, err, 0, 10) || !getb(a, "grid", gd, err) || !getv(a, "px", px, err, false, true) ||
      !getv(a, "py", py, err, false, true) || !getv(a, "zlim", zl, err, false, true)) {
    return false;
  }
  const int nx = static_cast<int>(x.size()), ny = static_cast<int>(y.size());
  if (nx < 2 || ny < 2 || Z.r != nx || Z.c != ny || (Z2.r > 0 && (Z2.r != nx || Z2.c != ny))) {
    err = "`z` (and `z2`) must have length(x) rows and length(y) columns, two of each at least.";
    return false;
  }
  if (px.size() != py.size()) {
    err = "`px` and `py` must have one length.";
    return false;
  }
  for (int i = 1; i < nx; ++i) {
    if (!(x[sz(i)] > x[sz(i - 1)])) { err = "`x` must increase."; return false; }
  }
  for (int j = 1; j < ny; ++j) {
    if (!(y[sz(j)] > y[sz(j - 1)])) { err = "`y` must increase."; return false; }
  }
  double lo = HUGE_VAL, hi = -HUGE_VAL;
  frng(Z, lo, hi);
  if (Z2.r > 0) frng(Z2, lo, hi);
  if (zl.size() == 2 && zl[1] > zl[0]) {
    lo = zl[0];
    hi = zl[1];
  } else if (!zl.empty()) {
    err = "`zlim` must be two increasing numbers.";
    return false;
  }
  if (!(lo <= hi)) {
    err = "`z` must hold a finite value.";
    return false;
  }
  if (hi == lo) { lo -= 0.5; hi += 0.5; }
  const double r = PI / 180;
  View V{std::cos(th * r), std::sin(th * r), std::cos(ph * r), std::sin(ph * r), x.front(), x.back(),
         y.front(), y.back(), lo - fl * (hi - lo), hi, ex};
  // the light: from the viewer turned by ltheta and raised by lphi
  const double Lt = (th + lt) * r, Lp = (ph + lp) * r;
  const double L[3] = {-std::sin(Lt) * std::cos(Lp), -std::cos(Lt) * std::cos(Lp), std::sin(Lp)};
  std::vector<Fc> F;
  const double clo = zl.empty() ? -HUGE_VAL : lo, chi = zl.empty() ? HUGE_VAL : hi;
  facets(V, x, y, Z, 1, L, sh, clo, chi, F);
  if (Z2.r > 0) facets(V, x, y, Z2, 2, L, sh, clo, chi, F);
  std::stable_sort(F.begin(), F.end(), [](const Fc &p, const Fc &q) { return p.dp < q.dp; });
  std::vector<double> fx, fy, fs, fk;
  for (const Fc &f : F) {
    fx.insert(fx.end(), f.x, f.x + 4);
    fy.insert(fy.end(), f.y, f.y + 4);
    fs.push_back(f.s);
    fk.push_back(f.k);
  }
  out.add("fx", vec(fx));
  out.add("fy", vec(fy));
  out.add("fs", vec(fs));
  out.add("fk", ivec(fk));
  if (!srfbox(V, a, x, y, Z, px, py, nl, gd, lo, hi, out, err)) return false;
  // the extent of everything drawn, for the frame
  double l[4] = {HUGE_VAL, -HUGE_VAL, HUGE_VAL, -HUGE_VAL};
  const char *const px2[4] = {"fx", "bx", "lx", "ttx"}, *const py2[4] = {"fy", "by", "ly", "tty"};
  for (int q = 0; q < 4; ++q) {
    const Node *n = out.at(px2[q]), *m = out.at(py2[q]);
    for (std::size_t i = 0; i < n->d.size(); ++i) {
      l[0] = std::min(l[0], n->d[i]);
      l[1] = std::max(l[1], n->d[i]);
      l[2] = std::min(l[2], m->d[i]);
      l[3] = std::max(l[3], m->d[i]);
    }
  }
  out.add("lim", vec({l[0], l[1], l[2], l[3]}));
  return true;
}

namespace smx {
double hs(double t, double e);
void shcoef(const std::vector<double> &u, double p, double r0, double ep, std::vector<double> &a,
            std::vector<double> &b);
double lpn(const std::vector<double> &u, double p);
}  // namespace smx

namespace srf {

// A grid of ng values over lim (two numbers) or, when lim is absent, over
// the range r widened by f of its width on each side.
bool grid(const Node &a, const char *nm, double lo, double hi, double f, int ng, std::vector<double> &g,
          std::string &err) {
  std::vector<double> l;
  if (!getv(a, nm, l, err, false, true)) return false;
  if (!l.empty()) {
    if (l.size() != 2 || !(l[1] > l[0])) {
      err = msg("`%s` must be two increasing numbers.", nm);
      return false;
    }
    lo = l[0];
    hi = l[1];
  } else {
    if (hi == lo) { lo -= 0.5; hi += 0.5; }
    const double w = hi - lo;
    lo -= f * w;
    hi += f * w;
  }
  g.resize(sz(ng));
  for (int i = 0; i < ng; ++i) g[sz(i)] = lo + (hi - lo) * i / (ng - 1);
  return true;
}

// The smoothed distance (eq. 7) of the rows i and j of X.
double sd(const Mat &X, int i, int j, double p, double e) {
  double s = 0;
  for (int c = 0; c < X.c; ++c) {
    const double h = smx::hs(X(i, c) - X(j, c), e);
    s = std::isinf(p) ? std::max(s, h) : s + std::pow(h, p);
  }
  return std::isinf(p) ? s : std::pow(s, 1.0 / p);
}

}  // namespace srf

// smxsrf(): the (smoothed) stress as point k moves over a grid, the other
// points of X fixed: the terms of pairs (k, j) (full = FALSE: the part
// that varies, or only the pair (k, j) when j is given) or all pairs.
bool k_smxsrf(const Node &a, Node &out, std::string &err) {
  using namespace srf;
  Mat X, D;
  std::vector<double> ep;
  double p;
  int k, j = 0, ng;
  bool full, rt;
  if (!getm(a, "X", X, err) || !getm(a, "D", D, err) || !geti(a, "k", k, err, 1) || !getv(a, "eps", ep, err) ||
      !getd(a, "p", p, err, 1, HUGE_VAL) || !geti(a, "ngrid", ng, err, 2) || !getb(a, "full", full, err) ||
      !getb(a, "root", rt, err)) {
    return false;
  }
  if (has(a, "j") && a.at("j")->k != Node::NUL && !geti(a, "j", j, err, 1)) return false;
  const int n = X.r;
  if (X.c != 2 || n < 2 || D.r != n || D.c != n) {
    err = "`X` must have two columns and `D` be its n by n dissimilarities.";
    return false;
  }
  if (k > n || j > n || j == k) {
    err = "`k` and `j` must be two different rows of `X`.";
    return false;
  }
  if (ep.empty() || ng > 401) {
    err = "`eps` must be given and `ngrid` at most 401.";
    return false;
  }
  for (double e : ep) {
    if (!(e >= 0) || !std::isfinite(e)) { err = "`eps` must be finite and >= 0."; return false; }
  }
  double lo = HUGE_VAL, hi = -HUGE_VAL;
  frng(X, lo, hi);
  std::vector<double> gx, gy;
  if (!grid(a, "xlim", lo, hi, 0.5, ng, gx, err) || !grid(a, "ylim", lo, hi, 0.5, ng, gy, err)) return false;
  const int ne = static_cast<int>(ep.size());
  std::vector<double> S(sz(ng) * sz(ng) * sz(ne));
  Mat Y = X;
  --k;
  for (int m = 0; m < ne; ++m) {
    for (int b = 0; b < ng; ++b) {
      kutil::intr(static_cast<double>(ng));
      for (int c = 0; c < ng; ++c) {
        Y(k, 0) = gx[sz(b)];
        Y(k, 1) = gy[sz(c)];
        double s = 0;
        for (int i = 0; i < n; ++i) {
          kutil::intr(static_cast<double>(n - i));
          for (int l = i + 1; l < n; ++l) {
            if (!full && i != k && l != k) continue;
            if (j > 0 && !(i == j - 1 || l == j - 1)) continue;
            const double r = D(i, l) - sd(Y, i, l, p, ep[sz(m)]);
            s += r * r;
          }
        }
        S[sz(b) + sz(ng) * (sz(c) + sz(ng) * sz(m))] = rt ? std::sqrt(s) : s;
      }
    }
  }
  out.add("x", vec(gx));
  out.add("y", vec(gy));
  out.add("z", anode(S, ng, ng, ne));
  out.add("eps", vec(ep));
  return true;
}

// smxcrv(): |t|, Pliner's g_e (eq. 3), Huber's h_e (eq. 5) and h at
// gamma * e on t in [-lim e, lim e] (Groenen, Heiser and Meulman 1999,
// Figure 3); gamma = .692258 minimises their eq. 6.
bool k_smxcrv(const Node &a, Node &out, std::string &err) {
  double e, g, lim;
  int n;
  if (!getd(a, "eps", e, err, 1e-300, HUGE_VAL) || !getd(a, "gamma", g, err, 1e-6, 10) ||
      !geti(a, "n", n, err, 3) || !getd(a, "lim", lim, err, 1.000001, 100)) {
    return false;
  }
  if (n > 100001) {
    err = "`n` must be at most 100001.";
    return false;
  }
  std::vector<double> t(srf::sz(n)), ab(t), gp(t), h(t), hg(t);
  for (int i = 0; i < n; ++i) {
    const double v = lim * e * (2.0 * i / (n - 1) - 1), av = std::fabs(v);
    t[srf::sz(i)] = v;
    ab[srf::sz(i)] = av;
    gp[srf::sz(i)] = av < e ? v * v * (3 * e - av) / (3 * e * e) + e / 3 : av;
    h[srf::sz(i)] = smx::hs(v, e);
    hg[srf::sz(i)] = smx::hs(v, g * e);
  }
  out.add("t", vec(t));
  out.add("abs", vec(ab));
  out.add("g", vec(gp));
  out.add("h", vec(h));
  out.add("hg", vec(hg));
  out.add("eps", num(e));
  out.add("gamma", num(g * e));
  // the labels of the curves with arrows (shaft and two barbs of 25
  // degrees), placed in units of e: panel, text, its anchor, arrow tip
  struct Lb {
    int pan, anc, crv;
    double tx, ty, at;
    const char *s;
  };
  const Lb lb[6] = {{1, 2, 0, -0.3, 1.0, -0.6, "g[epsilon](t)"}, {1, 0, 1, 0.3, 1.0, 0.6, "h[epsilon](t)"},
                    {1, 2, 2, -0.55, 0.1, -0.3, "|t|"},          {2, 2, 0, -0.3, 1.0, -0.6, "g[epsilon](t)"},
                    {2, 0, 3, 0.3, 1.0, 0.6, "h[gamma](t)"},     {2, 2, 2, -0.55, 0.1, -0.3, "|t|"}};
  Node ls;
  ls.k = Node::STR;
  std::vector<double> lp, lx, ly, la, sx, sy;
  for (const Lb &l : lb) {
    const double t = l.at * e, av = std::fabs(t);
    const double v = l.crv == 0 ? (av < e ? t * t * (3 * e - av) / (3 * e * e) + e / 3 : av)
                     : l.crv == 1 ? smx::hs(t, e) : l.crv == 3 ? smx::hs(t, g * e) : av;
    ls.s.push_back(l.s);
    lp.push_back(l.pan);
    la.push_back(l.anc);
    lx.push_back(l.tx * e);
    ly.push_back(l.ty * e);
    // the shaft starts just off the text, towards the tip
    const double x0 = l.tx * e + (l.anc == 2 ? 0.03 : -0.03) * e, y0 = l.ty * e - 0.06 * e;
    const double dx = t - x0, dy = v - y0, d = std::hypot(dx, dy), h = 0.09 * e;
    sx.insert(sx.end(), {x0, t});
    sy.insert(sy.end(), {y0, v});
    for (double sg : {-1.0, 1.0}) {
      const double c = std::cos(sg * 0.436), sn = std::sin(sg * 0.436);
      sx.insert(sx.end(), {t, t - h * (c * dx - sn * dy) / d});
      sy.insert(sy.end(), {v, v - h * (sn * dx + c * dy) / d});
    }
  }
  out.add("ltxt", ls);
  out.add("lpan", ivec(lp));
  out.add("lx", vec(lx));
  out.add("ly", vec(ly));
  out.add("lanc", ivec(la));
  out.add("sx", vec(sx));
  out.add("sy", vec(sy));
  return true;
}

// shpsrf(): the variance of the l_p distances, L(x) / n (Van Deun and
// Groenen 2005, eq. 4), over a grid of centres c (in the coordinates of z;
// the distances are taken between v_i = W T'z_i and W T'c), and with x0
// the quadratic majoriser of their eq. 13 at x0, divided by n.
bool k_shpsrf(const Node &a, Node &out, std::string &err) {
  using namespace srf;
  Mat Zp, T;
  std::vector<double> w, x0;
  double p;
  int ng;
  if (!getm(a, "z", Zp, err) || !getd(a, "p", p, err, 1, HUGE_VAL) || !getm(a, "rot", T, err, false, true) ||
      !getv(a, "w", w, err, false, true) || !geti(a, "ngrid", ng, err, 2) || !getv(a, "x0", x0, err, false, true)) {
    return false;
  }
  const int n = Zp.r;
  if (Zp.c != 2 || n < 2) { err = "`z` must have two columns and two rows at least."; return false; }
  if (T.r == 0) T = eye(2);
  if (w.empty()) w.assign(2, 1.0);
  if (T.r != 2 || T.c != 2 || w.size() != 2 || (!x0.empty() && x0.size() != 2) || ng > 401) {
    err = "`rot` must be 2 by 2, `w` and `x0` two numbers, `ngrid` at most 401.";
    return false;
  }
  double lo = HUGE_VAL, hi = -HUGE_VAL;
  frng(Zp, lo, hi);
  std::vector<double> gx, gy;
  if (!grid(a, "xlim", lo, hi, 0.25, ng, gx, err) || !grid(a, "ylim", lo, hi, 0.25, ng, gy, err)) return false;
  // to the weighted, rotated coordinates: W T' c
  auto tw = [&](double c0, double c1, std::vector<double> &v) {
    v.resize(2);
    for (int s = 0; s < 2; ++s) v[sz(s)] = w[sz(s)] * (T(0, s) * c0 + T(1, s) * c1);
  };
  std::vector<std::vector<double>> V(sz(n));
  for (int i = 0; i < n; ++i) tw(Zp(i, 0), Zp(i, 1), V[sz(i)]);
  auto loss = [&](const std::vector<double> &x) {
    double s1 = 0, s2 = 0;
    for (int i = 0; i < n; ++i) {
      const double d = smx::lpn({x[0] - V[sz(i)][0], x[1] - V[sz(i)][1]}, p);
      s1 += d;
      s2 += d * d;
    }
    return s2 - s1 * s1 / n;
  };
  // the majoriser's coefficients at x0 (shpfit()'s, eq. 13), r0 = mean d
  std::vector<double> u0, A(sz(n) * 2), B(sz(n) * 2);
  double k2 = 0;
  if (!x0.empty()) {
    tw(x0[0], x0[1], u0);
    double r0 = 0, sc = 0;
    for (int i = 0; i < n; ++i) r0 += smx::lpn({u0[0] - V[sz(i)][0], u0[1] - V[sz(i)][1]}, p) / n;
    for (double e : Zp.v) sc = std::max(sc, std::fabs(e));
    double g0 = 0;
    for (int i = 0; i < n; ++i) {
      std::vector<double> u = {u0[0] - V[sz(i)][0], u0[1] - V[sz(i)][1]}, ai(2), bi(2);
      smx::shcoef(u, p, r0, 1e-10 * std::max(sc, 1e-300), ai, bi);
      for (int s = 0; s < 2; ++s) {
        A[sz(2 * i + s)] = ai[sz(s)];
        B[sz(2 * i + s)] = bi[sz(s)];
        g0 += ai[sz(s)] * u[sz(s)] * u[sz(s)] - 2 * u[sz(s)] * bi[sz(s)];
      }
    }
    k2 = loss(u0) - g0;
  }
  Mat L(ng, ng), G(ng, ng);
  std::vector<double> c;
  for (int b = 0; b < ng; ++b) {
    kutil::intr(static_cast<double>(ng));
    for (int d = 0; d < ng; ++d) {
      tw(gx[sz(b)], gy[sz(d)], c);
      L(b, d) = loss(c) / n;
      if (x0.empty()) continue;
      double g = k2;
      for (int i = 0; i < n; ++i) {
        for (int s = 0; s < 2; ++s) {
          const double u = c[sz(s)] - V[sz(i)][sz(s)];
          g += A[sz(2 * i + s)] * u * u - 2 * u * B[sz(2 * i + s)];
        }
      }
      G(b, d) = g / n;
    }
  }
  out.add("x", vec(gx));
  out.add("y", vec(gy));
  out.add("z", mnode(L));
  if (!x0.empty()) {
    out.add("z2", mnode(G));
    out.add("x0", vec(x0));
    out.add("L0", num(loss(u0) / n));
  }
  return true;
}

namespace smx {
std::vector<double> avrank(const std::vector<double> &v);
double pcor(const std::vector<double> &a, const std::vector<double> &b);
}  // namespace smx

// losgeo(): the line-of-sight geometry of Rabinowitz (1976, Figures 1-3)
// for ideal points V and objects C in the plane: ratings r_ij = d(V_i, C_j)
// (Euclidean), for the pair (a, b) the line through C_a and C_b over the
// box of all points, |r_ia - r_ib| and r_ia + r_ib per individual (equal to
// d(C_a, C_b) on the line outside and inside the segment), the
// individuals with the largest difference and the smallest sum, and
// losord() of the ratings beside the true distances of the pairs.
bool k_losgeo(const Node &a, Node &out, std::string &err) {
  Mat V, C;
  std::vector<double> pr;
  double ex;
  if (!getm(a, "V", V, err) || !getm(a, "C", C, err) || !getv(a, "pair", pr, err) ||
      !getd(a, "expo", ex, err, 0, 100)) {
    return false;
  }
  const int n = V.r, q = C.r;
  if (V.c != 2 || C.c != 2 || n < 2 || q < 2) {
    err = "`V` and `C` must have two columns, two rows at least.";
    return false;
  }
  if (pr.size() != 2 || pr[0] == pr[1] || pr[0] < 1 || pr[1] < 1 || pr[0] > q || pr[1] > q ||
      pr[0] != std::floor(pr[0]) || pr[1] != std::floor(pr[1])) {
    err = "`pair` must be two different rows of `C`.";
    return false;
  }
  const int ia = static_cast<int>(pr[0]) - 1, ib = static_cast<int>(pr[1]) - 1;
  Mat R(n, q);
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < q; ++j) R(i, j) = std::hypot(V(i, 0) - C(j, 0), V(i, 1) - C(j, 1));
  }
  std::vector<double> df(srf::sz(n)), sm(df);
  int im = 0, is = 0;
  for (int i = 0; i < n; ++i) {
    df[srf::sz(i)] = std::fabs(R(i, ia) - R(i, ib));
    sm[srf::sz(i)] = R(i, ia) + R(i, ib);
    if (df[srf::sz(i)] > df[srf::sz(im)]) im = i;
    if (sm[srf::sz(i)] < sm[srf::sz(is)]) is = i;
  }
  // the line through C_a and C_b clipped to the box of all points
  double lo[2] = {HUGE_VAL, HUGE_VAL}, hi[2] = {-HUGE_VAL, -HUGE_VAL};
  for (const Mat *M : {&V, &C}) {
    for (int i = 0; i < M->r; ++i) {
      for (int s = 0; s < 2; ++s) {
        lo[s] = std::min(lo[s], (*M)(i, s));
        hi[s] = std::max(hi[s], (*M)(i, s));
      }
    }
  }
  const double dx = C(ib, 0) - C(ia, 0), dy = C(ib, 1) - C(ia, 1);
  double t0 = -HUGE_VAL, t1 = HUGE_VAL;
  const double dd[2] = {dx, dy}, c0[2] = {C(ia, 0), C(ia, 1)};
  for (int s = 0; s < 2; ++s) {
    if (dd[s] == 0) continue;
    const double u = (lo[s] - c0[s]) / dd[s], w = (hi[s] - c0[s]) / dd[s];
    t0 = std::max(t0, std::min(u, w));
    t1 = std::min(t1, std::max(u, w));
  }
  if (!std::isfinite(t0) || !std::isfinite(t1)) {
    err = "`C` must not repeat the two objects of `pair`.";
    return false;
  }
  out.add("R", mnode(R));
  out.add("dif", vec(df));
  out.add("sum", vec(sm));
  out.add("dab", num(std::hypot(dx, dy)));
  out.add("imax", ival(im + 1));
  out.add("imin", ival(is + 1));
  out.add("lx", vec({c0[0] + t0 * dx, c0[0] + t1 * dx}));
  out.add("ly", vec({c0[1] + t0 * dy, c0[1] + t1 * dy}));
  // the anchors of the labels of V (Rabinowitz's Figures 2, 3): up and to
  // the right of each point by 3 percent of the box
  Mat LV(n, 2);
  for (int i = 0; i < n; ++i) {
    for (int s = 0; s < 2; ++s) LV(i, s) = V(i, s) + 0.03 * std::max(hi[s] - lo[s], 1e-12);
  }
  out.add("lv", mnode(LV));
  out.add("box", vec({lo[0], hi[0], lo[1], hi[1]}));
  // the pairs: true distances and losord()'s order of the ratings
  std::vector<double> td;
  for (int k = 1; k < q; ++k) {
    for (int j = 0; j < k; ++j) td.push_back(std::hypot(C(j, 0) - C(k, 0), C(j, 1) - C(k, 1)));
  }
  Node la = list(), lr;
  la.add("R", mnode(R));
  la.add("expo", num(ex));
  la.add("rev", lgl(false));
  // losord() needs three objects; with two (his Figure 1) no order
  if (q >= 3 && !run("losord", la, lr, err)) return false;
  out.add("dtrue", vec(td));
  // losord()'s diss is the q by q matrix of bhat: its pairs in the same order
  std::vector<double> bh;
  const Node *dn = lr.at("diss");
  if (dn && dn->d.size() == srf::sz(q) * srf::sz(q)) {
    for (int k = 1; k < q; ++k) {
      for (int j = 0; j < k; ++j) bh.push_back(dn->d[srf::sz(j) + srf::sz(q) * srf::sz(k)]);
    }
  }
  out.add("diss", vec(bh));
  out.add("rho", num(lr.at("rho") ? lr.at("rho")->d[0] : std::numeric_limits<double>::quiet_NaN()));
  // Spearman's correlation of the order found and the true distances
  const std::vector<double> &ds = out.at("diss")->d;
  out.add("rtrue", num(ds.size() == td.size() ? smx::pcor(smx::avrank(ds), smx::avrank(td))
                                              : std::numeric_limits<double>::quiet_NaN()));
  return true;
}

}  // namespace svk
