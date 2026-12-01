// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, smoothing: splss(), the exact cubic smoothing spline, the
// kernel of splfit(type = "ss") (Berk 2016, sec. 2.4). It minimises
//   sum_i w_i (y_i - f(x_i))^2 + lambda int f''(t)^2 dt,
// whose solution is the natural cubic spline with knots at the m distinct
// x (Reinsch 1967). In the value-second-derivative form of Green and
// Silverman (1994, secs. 2.1-2.3, 3.5), with W = diag(sum of weights at
// each knot) and ybar the weighted means there,
//   (R + lambda Q' W^-1 Q) gamma = Q' ybar,  f = ybar - lambda W^-1 Q gamma,
// a pentadiagonal system solved by LDL' in O(m). The trace of the smoother
// comes from the band of (R + lambda Q' W^-1 Q)^-1 by the recursion of
// Hutchinson and de Hoog (1985), also O(m), so GCV is O(m) per lambda.
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "svk.h"

namespace svk {

namespace {

using V = std::vector<double>;
inline std::size_t z(int i) { return static_cast<std::size_t>(i); }

struct Ss {
  V u, wt, yb, h;     // knots, weights, means, spacings
  double within = 0;  // the weighted squares within knots
  double nr = 0;      // the rows
  // the fit at lambda
  V f, g, a;  // values, second derivatives at u (0 at the ends), A_jj
  double df = 0, rss = 0;
};

// Q column c (knot c + 1) has q0 at row c, q1 at c + 1, q2 at c + 2.
inline void qcol(const Ss &s, int c, double &q0, double &q1, double &q2) {
  q0 = 1.0 / s.h[z(c)];
  q2 = 1.0 / s.h[z(c + 1)];
  q1 = -q0 - q2;
}

// The fit at lambda: values, second derivatives, diagonal of the
// smoother, its trace, the weighted residual sum of squares.
void ssfit(Ss &s, double lam) {
  const int m = static_cast<int>(s.u.size()), nb = m - 2;
  V m0(z(nb), 0.0), m1(z(nb), 0.0), m2(z(nb), 0.0), b(z(nb));
  for (int c = 0; c < nb; ++c) {
    double q[3];
    qcol(s, c, q[0], q[1], q[2]);
    m0[z(c)] = (s.h[z(c)] + s.h[z(c + 1)]) / 3.0;
    if (c + 1 < nb) m1[z(c)] = s.h[z(c + 1)] / 6.0;
    b[z(c)] = q[0] * s.yb[z(c)] + q[1] * s.yb[z(c + 1)] + q[2] * s.yb[z(c + 2)];
    for (int r = 0; r < 3; ++r) m0[z(c)] += lam * q[r] * q[r] / s.wt[z(c + r)];
    if (c + 1 < nb) {
      double p[3];
      qcol(s, c + 1, p[0], p[1], p[2]);
      // rows c + 1 and c + 2 are shared by columns c and c + 1
      m1[z(c)] += lam * (q[1] * p[0] / s.wt[z(c + 1)] + q[2] * p[1] / s.wt[z(c + 2)]);
    }
    if (c + 2 < nb) m2[z(c)] = lam * q[2] * (1.0 / s.h[z(c + 2)]) / s.wt[z(c + 2)];
  }
  // LDL': L1[c] = L(c + 1, c), L2[c] = L(c + 2, c)
  V d(z(nb)), l1(z(nb), 0.0), l2(z(nb), 0.0);
  for (int c = 0; c < nb; ++c) {
    double e = m0[z(c)];
    if (c >= 1) e -= l1[z(c - 1)] * l1[z(c - 1)] * d[z(c - 1)];
    if (c >= 2) e -= l2[z(c - 2)] * l2[z(c - 2)] * d[z(c - 2)];
    d[z(c)] = e;
    double o = m1[z(c)];
    if (c >= 1) o -= l1[z(c - 1)] * l2[z(c - 1)] * d[z(c - 1)];
    l1[z(c)] = c + 1 < nb ? o / e : 0.0;
    l2[z(c)] = c + 2 < nb ? m2[z(c)] / e : 0.0;
  }
  V g(z(nb));
  for (int c = 0; c < nb; ++c) {
    g[z(c)] = b[z(c)] - (c >= 1 ? l1[z(c - 1)] * g[z(c - 1)] : 0.0) - (c >= 2 ? l2[z(c - 2)] * g[z(c - 2)] : 0.0);
  }
  for (int c = nb - 1; c >= 0; --c) {
    g[z(c)] = g[z(c)] / d[z(c)] - (c + 1 < nb ? l1[z(c)] * g[z(c + 1)] : 0.0) -
              (c + 2 < nb ? l2[z(c)] * g[z(c + 2)] : 0.0);
  }
  // the band of the inverse: s0 = S(c, c), s1 = S(c + 1, c), s2 = S(c + 2, c)
  V s0(z(nb) + 2, 0.0), s1(z(nb) + 2, 0.0), s2(z(nb) + 2, 0.0);
  for (int c = nb - 1; c >= 0; --c) {
    s2[z(c)] = -l1[z(c)] * s1[z(c + 1)] - l2[z(c)] * s0[z(c + 2)];
    s1[z(c)] = -l1[z(c)] * s0[z(c + 1)] - l2[z(c)] * s1[z(c + 1)];
    s0[z(c)] = 1.0 / d[z(c)] - l1[z(c)] * s1[z(c)] - l2[z(c)] * s2[z(c)];
  }
  auto sig = [&](int i, int j) {
    if (i < j) std::swap(i, j);
    return i - j == 0 ? s0[z(j)] : i - j == 1 ? s1[z(j)] : s2[z(j)];
  };
  s.f.assign(z(m), 0.0);
  s.a.assign(z(m), 0.0);
  s.g.assign(z(m), 0.0);
  s.df = 0.0;
  s.rss = s.within;
  for (int r = 0; r < m; ++r) {
    // the columns c of Q with a value in row r, and that value
    int cs[3], k = 0;
    double qs[3];
    for (int c = std::max(0, r - 2); c <= std::min(nb - 1, r); ++c) {
      double q[3];
      qcol(s, c, q[0], q[1], q[2]);
      cs[k] = c;
      qs[k++] = q[r - c];
    }
    double qg = 0.0, qsq = 0.0;
    for (int i = 0; i < k; ++i) {
      qg += qs[i] * g[z(cs[i])];
      for (int j = 0; j < k; ++j) qsq += qs[i] * qs[j] * sig(cs[i], cs[j]);
    }
    const double e = lam * qg / s.wt[z(r)];
    s.f[z(r)] = s.yb[z(r)] - e;
    s.a[z(r)] = 1.0 - lam * qsq / s.wt[z(r)];
    s.df += s.a[z(r)];
    s.rss += s.wt[z(r)] * e * e;
  }
  for (int c = 0; c < nb; ++c) s.g[z(c + 1)] = g[z(c)];
}

// The natural cubic spline of values f and second derivatives g at u,
// straight beyond the ends (Green and Silverman 1994, sec. 2.1.2).
double sseval(const Ss &s, double x) {
  const int m = static_cast<int>(s.u.size());
  if (x <= s.u[0]) {
    const double h = s.h[0];
    return s.f[0] + (x - s.u[0]) * ((s.f[1] - s.f[0]) / h - h * s.g[1] / 6.0);
  }
  if (x >= s.u[z(m - 1)]) {
    const double h = s.h[z(m - 2)];
    const double sl = (s.f[z(m - 1)] - s.f[z(m - 2)]) / h + h * s.g[z(m - 2)] / 6.0;
    return s.f[z(m - 1)] + (x - s.u[z(m - 1)]) * sl;
  }
  const int j = static_cast<int>(std::upper_bound(s.u.begin(), s.u.end(), x) - s.u.begin()) - 1;
  const double h = s.h[z(j)], a = x - s.u[z(j)], b = s.u[z(j + 1)] - x;
  return (a * s.f[z(j + 1)] + b * s.f[z(j)]) / h -
         a * b / 6.0 * ((1.0 + a / h) * s.g[z(j + 1)] + (1.0 + b / h) * s.g[z(j)]);
}

inline double gcv(const Ss &s) { return s.df < s.nr ? s.nr * s.rss / ((s.nr - s.df) * (s.nr - s.df)) : HUGE_VAL; }

}  // namespace

bool k_splss(const Node &a, Node &out, std::string &err) {
  V x, y, w, nx;
  if (!getv(a, "x", x, err) || !getv(a, "y", y, err) || !getv(a, "w", w, err, false, true) ||
      !getv(a, "newx", nx, err, false, true)) {
    return false;
  }
  const int n = static_cast<int>(x.size());
  if (static_cast<int>(y.size()) != n || (!w.empty() && static_cast<int>(w.size()) != n)) {
    err = msg("`y` (and `w`) must have one value per value of `x`, %d.", n);
    return false;
  }
  if (w.empty()) w.assign(z(n), 1.0);
  for (double e : w) {
    if (!(e > 0)) {
      err = "`w` must be positive.";
      return false;
    }
  }
  std::vector<int> o(z(n));
  for (int i = 0; i < n; ++i) o[z(i)] = i;
  std::stable_sort(o.begin(), o.end(), [&](int i, int j) { return x[z(i)] < x[z(j)]; });
  Ss s;
  s.nr = n;
  std::vector<int> kn(z(n));  // the knot of each row
  for (int i : o) {
    if (s.u.empty() || x[z(i)] != s.u.back()) {
      s.u.push_back(x[z(i)]);
      s.wt.push_back(0.0);
      s.yb.push_back(0.0);
    }
    s.wt.back() += w[z(i)];
    s.yb.back() += w[z(i)] * y[z(i)];
    kn[z(i)] = static_cast<int>(s.u.size()) - 1;
  }
  const int m = static_cast<int>(s.u.size());
  if (m < 3) {
    err = "`x` must have at least three distinct values.";
    return false;
  }
  for (int j = 0; j < m; ++j) s.yb[z(j)] /= s.wt[z(j)];
  for (int j = 0; j + 1 < m; ++j) s.h.push_back(s.u[z(j + 1)] - s.u[z(j)]);
  for (int i = 0; i < n; ++i) {
    const double e = y[z(i)] - s.yb[z(kn[z(i)])];
    s.within += w[z(i)] * e * e;
  }
  double wbar = 0.0;
  for (double e : s.wt) wbar += e / m;
  const double hb = (s.u[z(m - 1)] - s.u[0]) / (m - 1), l0 = wbar * hb * hb * hb;
  double lam = 0.0, tdf = 0.0;
  V gl, gd, gg;  // the GCV grid
  if (has(a, "lambda")) {
    if (!getd(a, "lambda", lam, err, 0.0, HUGE_VAL)) return false;
  } else if (has(a, "df")) {
    if (!getd(a, "df", tdf, err, 2.0, m)) return false;
    // df(lambda) decreases from m to 2: bisection on log10(lambda / l0)
    double lo = -12.0, hi = 12.0;
    ssfit(s, l0 * std::pow(10.0, hi));
    if (tdf <= s.df) {
      err = msg("`df` must be above %.6g, the degrees of freedom at the largest lambda.", s.df);
      return false;
    }
    for (int it = 0; it < 200 && hi - lo > 1e-10; ++it) {
      const double md = 0.5 * (lo + hi);
      ssfit(s, l0 * std::pow(10.0, md));
      (s.df > tdf ? lo : hi) = md;
    }
    lam = l0 * std::pow(10.0, 0.5 * (lo + hi));
  } else {
    int best = 0;
    for (int k = 0; k <= 48; ++k) {
      const double t = -6.0 + 0.25 * k;
      ssfit(s, l0 * std::pow(10.0, t));
      gl.push_back(l0 * std::pow(10.0, t));
      gd.push_back(s.df);
      gg.push_back(gcv(s));
      if (gg.back() < gg[z(best)]) best = k;
    }
    // golden-section search on log10(lambda / l0) next to the grid minimum
    double lo = -6.0 + 0.25 * std::max(best - 1, 0), hi = -6.0 + 0.25 * std::min(best + 1, 48);
    const double r = 0.5 * (std::sqrt(5.0) - 1.0);
    double c = hi - r * (hi - lo), d = lo + r * (hi - lo), fc, fd;
    ssfit(s, l0 * std::pow(10.0, c));
    fc = gcv(s);
    ssfit(s, l0 * std::pow(10.0, d));
    fd = gcv(s);
    while (hi - lo > 1e-6) {
      if (fc <= fd) {
        hi = d, d = c, fd = fc, c = hi - r * (hi - lo);
        ssfit(s, l0 * std::pow(10.0, c));
        fc = gcv(s);
      } else {
        lo = c, c = d, fc = fd, d = lo + r * (hi - lo);
        ssfit(s, l0 * std::pow(10.0, d));
        fd = gcv(s);
      }
    }
    lam = l0 * std::pow(10.0, 0.5 * (lo + hi));
    if (gg[z(best)] < std::min(fc, fd)) lam = gl[z(best)];
  }
  ssfit(s, lam);
  V fr(z(n)), ar(z(n)), pr;
  for (int i = 0; i < n; ++i) fr[z(i)] = s.f[z(kn[z(i)])];
  for (int i = 0; i < n; ++i) ar[z(i)] = s.a[z(kn[z(i)])] / s.wt[z(kn[z(i)])] * w[z(i)];
  for (double e : nx) pr.push_back(sseval(s, e));
  out.add("fit", vec(fr));
  out.add("lev", vec(ar));
  out.add("pred", vec(pr));
  out.add("knots", vec(s.u));
  out.add("f", vec(s.f));
  out.add("f2", vec(s.g));
  out.add("lambda", num(lam));
  out.add("df", num(s.df));
  out.add("rss", num(s.rss));
  out.add("gcv", num(gcv(s)));
  Node gr = list();
  gr.add("lambda", vec(gl));
  gr.add("df", vec(gd));
  gr.add("gcv", vec(gg));
  out.add("grid", gr);
  return true;
}

}  // namespace svk
