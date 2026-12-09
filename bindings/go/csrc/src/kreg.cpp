// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, smoothing: kreg(), the penalised kernel regression of
// kreg.h (thin-plate splines, kernel ridge regression).
#include "kreg.h"
#include "kutil.h"

#include <algorithm>
#include <cmath>

namespace svk {

namespace {

inline std::size_t z(int i) { return static_cast<std::size_t>(i); }

struct Hh {
  int n = 0, m = 0;
  std::vector<std::vector<double>> v;  // v[k] has n - k entries, |v| = 1
  // x[k:] -= 2 v (v' x[k:]) for one reflector, on x with stride st
  void one(int k, double *x, std::size_t st) const {
    const std::vector<double> &w = v[z(k)];
    double s = 0;
    for (int i = k; i < n; ++i) s += w[z(i - k)] * x[z(i) * st];
    for (int i = k; i < n; ++i) x[z(i) * st] -= 2.0 * s * w[z(i - k)];
  }
  void qt(double *x, std::size_t st = 1) const {
    for (int k = 0; k < m; ++k) one(k, x, st);
  }
  void q(double *x, std::size_t st = 1) const {
    for (int k = m - 1; k >= 0; --k) one(k, x, st);
  }
};

// Householder QR of T: the reflectors and R (m x m); false when T is
// rank deficient.
bool hqr(Mat T, Hh &h, Mat &R) {
  h.n = T.r;
  h.m = T.c;
  R = Mat(T.c, T.c);
  for (int k = 0; k < T.c; ++k) {
    double c0 = 0, nr = 0;
    for (int i = 0; i < T.r; ++i) c0 += T(i, k) * T(i, k);
    for (int i = k; i < T.r; ++i) nr += T(i, k) * T(i, k);
    nr = std::sqrt(nr);
    if (!(nr > 1e-10 * std::sqrt(c0))) return false;
    const double al = T(k, k) > 0 ? -nr : nr;
    std::vector<double> w(z(T.r - k));
    for (int i = k; i < T.r; ++i) w[z(i - k)] = T(i, k);
    w[0] -= al;
    double vn = 0;
    for (double e : w) vn += e * e;
    vn = std::sqrt(vn);
    for (double &e : w) e /= vn;
    h.v.push_back(w);
    for (int j = k; j < T.c; ++j) h.one(k, &T.v[z(j) * z(T.r)], 1);
    for (int j = k; j < T.c; ++j) R(k, j) = T(k, j);
  }
  return true;
}

}  // namespace

bool kreg(const Mat &E, const Mat &T, const std::vector<double> &y, int mode, double lam, Kreg &o, std::string &err) {
  const int n = E.r, m = T.c, nb = n - m;
  Hh h;
  Mat R;
  if (nb < 2 || !hqr(T, h, R)) {
    err = nb < 2 ? msg("at least %d points are needed.", m + 2)
                 : "the unpenalised functions are collinear at these points (the points lie on a line).";
    return false;
  }
  Mat A = E;
  for (int j = 0; j < n; ++j) h.qt(&A.v[z(j) * z(n)], 1);
  for (int i = 0; i < n; ++i) h.qt(&A.v[z(i)], z(n));
  // B = Q2' E Q2 to tridiagonal form P' B P (Householder, O(nb^3) once):
  // diagonal td, subdiagonal te; then each lambda is O(nb)
  Mat B(nb, nb);
  for (int jj = 0; jj < nb; ++jj) {
    kutil::intr(static_cast<double>(nb));
    for (int i = 0; i < nb; ++i) B(i, jj) = 0.5 * (A(m + i, m + jj) + A(m + jj, m + i));
  }
  std::vector<std::vector<double>> pv;
  for (int k = 0; k + 2 < nb; ++k) {
    const int L = nb - k - 1;
    std::vector<double> v(z(L));
    double nr = 0;
    for (int i = 0; i < L; ++i) v[z(i)] = B(k + 1 + i, k), nr += v[z(i)] * v[z(i)];
    nr = std::sqrt(nr);
    if (nr == 0) {
      pv.push_back(std::vector<double>(z(L), 0.0));
      continue;
    }
    const double al = v[0] > 0 ? -nr : nr;
    v[0] -= al;
    double vn = 0;
    for (double e : v) vn += e * e;
    vn = std::sqrt(vn);
    for (double &e : v) e /= vn;
    std::vector<double> q(z(L), 0.0);
    double K = 0;
    for (int i = 0; i < L; ++i) {
      kutil::intr(static_cast<double>(L));
      for (int t = 0; t < L; ++t) q[z(i)] += B(k + 1 + i, k + 1 + t) * v[z(t)];
      K += v[z(i)] * q[z(i)];
    }
    for (int i = 0; i < L; ++i) q[z(i)] -= K * v[z(i)];
    for (int t = 0; t < L; ++t) {
      kutil::intr(static_cast<double>(L));
      for (int i = 0; i < L; ++i) B(k + 1 + i, k + 1 + t) -= 2.0 * (v[z(i)] * q[z(t)] + q[z(i)] * v[z(t)]);
    }
    B(k + 1, k) = B(k, k + 1) = al;
    pv.push_back(v);
  }
  // x -> P' x (dir 1) or P x (dir -1) on the last nb entries of a vector
  auto pap = [&](double *x, int dir) {
    const int nk = static_cast<int>(pv.size());
    for (int s0 = 0; s0 < nk; ++s0) {
      const int k = dir > 0 ? s0 : nk - 1 - s0;
      const std::vector<double> &v = pv[z(k)];
      double s = 0;
      for (std::size_t i = 0; i < v.size(); ++i) s += v[i] * x[z(k + 1) + i];
      for (std::size_t i = 0; i < v.size(); ++i) x[z(k + 1) + i] -= 2.0 * s * v[i];
    }
  };
  std::vector<double> td(z(nb)), te(z(nb), 0.0), w = y;
  for (int i = 0; i < nb; ++i) td[z(i)] = B(i, i);
  for (int i = 0; i + 1 < nb; ++i) te[z(i)] = B(i + 1, i);
  h.qt(w.data());
  std::vector<double> c(w.begin() + m, w.end());
  pap(c.data(), 1);
  double db = 0;
  for (double e : td) db += e / nb;
  if (!(db > 0)) {
    err = "the kernel matrix is zero on the penalised space.";
    return false;
  }
  // (T + l I) u = c by LDL'; the trace of its inverse (Takahashi)
  std::vector<double> dd(z(nb)), ll(z(nb), 0.0), u(z(nb)), sg(z(nb));
  auto at = [&](double l, double &df, double &rss) {
    for (int i = 0; i < nb; ++i) {
      if (i > 0) ll[z(i)] = te[z(i - 1)] / dd[z(i - 1)];
      dd[z(i)] = td[z(i)] + l - (i > 0 ? ll[z(i)] * te[z(i - 1)] : 0.0);
      u[z(i)] = c[z(i)] - (i > 0 ? ll[z(i)] * u[z(i - 1)] : 0.0);
    }
    for (int i = nb - 1; i >= 0; --i) u[z(i)] = u[z(i)] / dd[z(i)] - (i + 1 < nb ? ll[z(i + 1)] * u[z(i + 1)] : 0.0);
    double tr = 0;
    for (int i = nb - 1; i >= 0; --i) {
      sg[z(i)] = 1.0 / dd[z(i)] + (i + 1 < nb ? ll[z(i + 1)] * ll[z(i + 1)] * sg[z(i + 1)] : 0.0);
      tr += sg[z(i)];
    }
    df = m + nb - l * tr;
    rss = 0;
    for (double e : u) rss += l * l * e * e;
  };
  auto gcv = [&](double l) {
    double df, rss;
    at(l, df, rss);
    return df < n ? n * rss / ((n - df) * (n - df)) : HUGE_VAL;
  };
  double l = lam;
  if (mode == 1) {
    // tr H falls from n (lambda -> 0) to m: bisection on log10(lambda / db)
    double lo = -14, hi = 8, df, rss;
    at(db * std::pow(10.0, hi), df, rss);
    if (!(lam > df && lam < n)) {
      err = msg("`df` must be above %.6g and below %d.", df, n);
      return false;
    }
    for (int it = 0; it < 200 && hi - lo > 1e-10; ++it) {
      const double md = 0.5 * (lo + hi);
      at(db * std::pow(10.0, md), df, rss);
      (df > lam ? lo : hi) = md;
    }
    l = db * std::pow(10.0, 0.5 * (lo + hi));
  } else if (mode == 2) {
    int best = 0;
    for (int k = 0; k <= 48; ++k) {
      const double t = db * std::pow(10.0, -10.0 + 0.25 * k);
      double df, rss;
      at(t, df, rss);
      o.gl.push_back(t);
      o.gd.push_back(df);
      o.gg.push_back(gcv(t));
      if (o.gg.back() < o.gg[z(best)]) best = k;
    }
    double lo = -10.0 + 0.25 * std::max(best - 1, 0), hi = -10.0 + 0.25 * std::min(best + 1, 48);
    const double r = 0.5 * (std::sqrt(5.0) - 1.0);
    double a = hi - r * (hi - lo), b = lo + r * (hi - lo);
    double fa = gcv(db * std::pow(10.0, a)), fb = gcv(db * std::pow(10.0, b));
    while (hi - lo > 1e-6) {
      if (fa <= fb) {
        hi = b, b = a, fb = fa, a = hi - r * (hi - lo), fa = gcv(db * std::pow(10.0, a));
      } else {
        lo = a, a = b, fa = fb, b = lo + r * (hi - lo), fb = gcv(db * std::pow(10.0, b));
      }
    }
    l = db * std::pow(10.0, 0.5 * (lo + hi));
    if (o.gg[z(best)] < gcv(l)) l = o.gl[z(best)];
  }
  o.lambda = l;
  at(l, o.df, o.rss);
  o.gcv = gcv(l);
  double df0, rss0;
  at(l, df0, rss0);
  std::vector<double> g(z(n), 0.0);
  for (int i = 0; i < nb; ++i) g[z(m + i)] = u[z(i)];
  pap(&g[z(m)], -1);
  h.q(g.data());
  o.delta = g;
  o.fit.assign(z(n), 0.0);
  std::vector<double> r(z(n));
  for (int i = 0; i < n; ++i) o.fit[z(i)] = y[z(i)] - l * g[z(i)];
  for (int i = 0; i < n; ++i) {
    double s = 0;
    for (int j = 0; j < n; ++j) s += E(i, j) * g[z(j)];
    r[z(i)] = o.fit[z(i)] - s;
  }
  h.qt(r.data());
  o.a.assign(z(m), 0.0);
  for (int k = m - 1; k >= 0; --k) {
    double s = r[z(k)];
    for (int j = k + 1; j < m; ++j) s -= R(k, j) * o.a[z(j)];
    o.a[z(k)] = s / R(k, k);
  }
  return true;
}

}  // namespace svk
