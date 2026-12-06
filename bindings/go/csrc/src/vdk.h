// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The numbers of vodprp() (R/vodprp.R): the sun events of .vdsun(), the
// columns qr() keeps and the logistic fit .vdlgt(), with the Householder
// least squares they rest on. The same code as cli/jplc.inc; the R
// package's kernels (sk4.h) call these. Nothing here knows about R.
#ifndef CLAB_VDK_H
#define CLAB_VDK_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <vector>

namespace vdk {

using Mat = std::vector<double>;  // column-major
const double NaN = std::numeric_limits<double>::quiet_NaN();

// Least squares by Householder QR of the n x k matrix a (column-major)
// with rows scaled by sw (empty: 1). Q is n x k, ri the inverse of R
// (k x k, column-major, upper). bad: the first column whose remaining
// norm falls below 1e-7 of its own (as the rank of R's qr() is found),
// -1 when none.
struct Qr {
  int n = 0, k = 0, bad = -1;
  Mat q, ri;
  // Q'z, then R^-1 of it
  std::vector<double> coef(const std::vector<double>& z) const {
    std::vector<double> t(static_cast<std::size_t>(k), 0.0), b(static_cast<std::size_t>(k), 0.0);
    for (int j = 0; j < k; ++j) {
      double s = 0;
      for (int i = 0; i < n; ++i) s += q[static_cast<std::size_t>(i + n * j)] * z[static_cast<std::size_t>(i)];
      t[static_cast<std::size_t>(j)] = s;
    }
    for (int i = 0; i < k; ++i) {
      double s = 0;
      for (int j = i; j < k; ++j) s += ri[static_cast<std::size_t>(i + k * j)] * t[static_cast<std::size_t>(j)];
      b[static_cast<std::size_t>(i)] = s;
    }
    return b;
  }
  // (R'R)^-1 = ri ri'
  Mat cov() const {
    Mat v(static_cast<std::size_t>(k * k), 0.0);
    for (int i = 0; i < k; ++i) {
      for (int j = 0; j < k; ++j) {
        double s = 0;
        for (int l = std::max(i, j); l < k; ++l) s += ri[static_cast<std::size_t>(i + k * l)] * ri[static_cast<std::size_t>(j + k * l)];
        v[static_cast<std::size_t>(i + k * j)] = s;
      }
    }
    return v;
  }
};

inline Qr qr(const Mat& a0, int n, int k, const std::vector<double>& sw = {}) {
  Qr f;
  f.n = n;
  f.k = k;
  Mat a = a0;
  if (!sw.empty()) {
    for (int j = 0; j < k; ++j) {
      for (int i = 0; i < n; ++i) a[static_cast<std::size_t>(i + n * j)] *= sw[static_cast<std::size_t>(i)];
    }
  }
  std::vector<double> nrm0(static_cast<std::size_t>(k));
  for (int j = 0; j < k; ++j) {
    double s = 0;
    for (int i = 0; i < n; ++i) s += a[static_cast<std::size_t>(i + n * j)] * a[static_cast<std::size_t>(i + n * j)];
    nrm0[static_cast<std::size_t>(j)] = std::sqrt(s);
  }
  Mat v(static_cast<std::size_t>(n * k), 0.0);  // the Householder vectors
  std::vector<double> beta(static_cast<std::size_t>(k), 0.0);
  Mat r(static_cast<std::size_t>(k * k), 0.0);
  for (int j = 0; j < k && j < n; ++j) {
    double s = 0;
    for (int i = j; i < n; ++i) s += a[static_cast<std::size_t>(i + n * j)] * a[static_cast<std::size_t>(i + n * j)];
    const double nr = std::sqrt(s);
    if (f.bad < 0 && !(nr > 1e-7 * nrm0[static_cast<std::size_t>(j)])) f.bad = j;
    const double x0 = a[static_cast<std::size_t>(j + n * j)];
    const double al = x0 >= 0 ? -nr : nr;
    double vn = 0;
    for (int i = j; i < n; ++i) {
      const double e = i == j ? x0 - al : a[static_cast<std::size_t>(i + n * j)];
      v[static_cast<std::size_t>(i + n * j)] = e;
      vn += e * e;
    }
    beta[static_cast<std::size_t>(j)] = vn > 0 ? 2 / vn : 0;
    for (int l = j; l < k; ++l) {
      double d = 0;
      for (int i = j; i < n; ++i) d += v[static_cast<std::size_t>(i + n * j)] * a[static_cast<std::size_t>(i + n * l)];
      d *= beta[static_cast<std::size_t>(j)];
      for (int i = j; i < n; ++i) a[static_cast<std::size_t>(i + n * l)] -= d * v[static_cast<std::size_t>(i + n * j)];
    }
    for (int l = j; l < k; ++l) r[static_cast<std::size_t>(j + k * l)] = a[static_cast<std::size_t>(j + n * l)];
  }
  if (k > n && f.bad < 0) f.bad = n;
  // thin Q: the reflections applied to the first k columns of I
  f.q.assign(static_cast<std::size_t>(n * k), 0.0);
  for (int j = 0; j < k && j < n; ++j) f.q[static_cast<std::size_t>(j + n * j)] = 1;
  for (int j = std::min(k, n) - 1; j >= 0; --j) {
    for (int l = 0; l < k; ++l) {
      double d = 0;
      for (int i = j; i < n; ++i) d += v[static_cast<std::size_t>(i + n * j)] * f.q[static_cast<std::size_t>(i + n * l)];
      d *= beta[static_cast<std::size_t>(j)];
      for (int i = j; i < n; ++i) f.q[static_cast<std::size_t>(i + n * l)] -= d * v[static_cast<std::size_t>(i + n * j)];
    }
  }
  f.ri.assign(static_cast<std::size_t>(k * k), 0.0);
  for (int c0 = 0; c0 < k; ++c0) {
    for (int i = c0; i >= 0; --i) {
      double s = i == c0 ? 1.0 : 0.0;
      for (int l = i + 1; l <= c0; ++l) s -= r[static_cast<std::size_t>(i + k * l)] * f.ri[static_cast<std::size_t>(l + k * c0)];
      f.ri[static_cast<std::size_t>(i + k * c0)] = s / r[static_cast<std::size_t>(i + k * i)];
    }
  }
  return f;
}

inline double at2(const Mat& m, int nr, int i, int j) {
  return m[static_cast<std::size_t>(i + nr * j)];
}


// .vdpos(): declination (radians) and equation of time (minutes).
inline void vdpos(double jd, double& dec, double& eq) {
  const double rad = 3.14159265358979323846 / 180;
  const double tc = (jd - 2451545) / 36525;
  double l0 = std::fmod(280.46646 + tc * (36000.76983 + 0.0003032 * tc), 360.0);
  if (l0 < 0) l0 += 360;
  const double m = 357.52911 + tc * (35999.05029 - 0.0001537 * tc);
  const double e = 0.016708634 - tc * (0.000042037 + 0.0000001267 * tc);
  const double c0 = (1.914602 - tc * (0.004817 + 0.000014 * tc)) * std::sin(rad * m) +
                    (0.019993 - 0.000101 * tc) * std::sin(2 * rad * m) + 0.000289 * std::sin(3 * rad * m);
  const double om = 125.04 - 1934.136 * tc;
  const double lam = l0 + c0 - 0.00569 - 0.00478 * std::sin(rad * om);
  const double eps =
      23 + (26 + (21.448 - tc * (46.815 + tc * (0.00059 - tc * 0.001813))) / 60) / 60 + 0.00256 * std::cos(rad * om);
  double y = std::tan(rad * eps / 2);
  y = y * y;
  eq =
      4 / rad *
      (y * std::sin(2 * rad * l0) - 2 * e * std::sin(rad * m) + 4 * e * y * std::sin(rad * m) * std::cos(2 * rad * l0) -
       0.5 * y * y * std::sin(4 * rad * l0) - 1.25 * e * e * std::sin(2 * rad * m));
  dec = std::asin(std::sin(rad * eps) * std::sin(rad * lam));
}

// .vdev(): one event in minutes UTC (NaN when not reached); st -1 when
// the sun stays above zen, 1 below, 0 otherwise.
inline double vdev(double jd, double lat, double lon, double zen, double sgn, int& st) {
  const double rad = 3.14159265358979323846 / 180;
  double m = 720 - 4 * lon, a = 0;
  for (int it = 0; it < 3; ++it) {
    double dec = 0, eq = 0;
    vdpos(jd + m / 1440, dec, eq);
    a = std::cos(rad * zen) / (std::cos(rad * lat) * std::cos(dec)) - std::tan(rad * lat) * std::tan(dec);
    const double ha = std::acos(std::min(1.0, std::max(-1.0, a))) / rad;
    m = 720 - 4 * (lon + sgn * ha) - eq;
  }
  st = a < -1 ? -1 : a > 1 ? 1 : 0;
  return std::fabs(a) > 1 ? NaN : m;
}

// The columns of a design that are not linear combinations of earlier
// ones (as qr() keeps them with its tolerance 1e-7).
inline std::vector<int> keep(const Mat& x, int n, int k) {
  std::vector<int> kp;
  Mat qb;
  for (int j = 0; j < k; ++j) {
    std::vector<double> v(x.begin() + static_cast<std::ptrdiff_t>(n * j), x.begin() + static_cast<std::ptrdiff_t>(n * (j + 1)));
    double n0 = 0;
    for (double a : v) n0 += a * a;
    n0 = std::sqrt(n0);
    for (std::size_t b = 0; b < kp.size(); ++b) {
      double d = 0;
      for (int i = 0; i < n; ++i) d += qb[static_cast<std::size_t>(i + n * static_cast<int>(b))] * v[static_cast<std::size_t>(i)];
      for (int i = 0; i < n; ++i) v[static_cast<std::size_t>(i)] -= d * qb[static_cast<std::size_t>(i + n * static_cast<int>(b))];
    }
    double nr = 0;
    for (double a : v) nr += a * a;
    nr = std::sqrt(nr);
    if (!(nr > 1e-7 * n0)) continue;
    kp.push_back(j);
    for (double a : v) qb.push_back(a / nr);
  }
  return kp;
}

// .vdlgt(): logistic regression by IRLS; false without a fit.
inline bool vdlgt(const Mat& x, int n, int k, const std::vector<double>& y, const std::vector<int>& cl, bool hascl,
                  std::vector<double>& b, Mat& v) {
  b.assign(static_cast<std::size_t>(k), 0.0);
  double dev = HUGE_VAL;
  bool ok = false;
  std::vector<double> p(static_cast<std::size_t>(n)), eta(static_cast<std::size_t>(n)), sw(static_cast<std::size_t>(n)), z(static_cast<std::size_t>(n));
  auto lin = [&](const std::vector<double>& bb, std::vector<double>& e) {
    for (int i = 0; i < n; ++i) {
      double s = 0;
      for (int j = 0; j < k; ++j) s += at2(x, n, i, j) * bb[static_cast<std::size_t>(j)];
      e[static_cast<std::size_t>(i)] = s;
    }
  };
  auto plg = [](double e) {
    return 1 / (1 + std::exp(-e));
  };
  for (int it = 0; it < 50; ++it) {
    lin(b, eta);
    bool big = false;
    for (double e : eta) big = big || std::fabs(e) > 30;
    if (big) break;
    for (int i = 0; i < n; ++i) {
      const std::size_t u = static_cast<std::size_t>(i);
      p[u] = plg(eta[u]);
      const double w = p[u] * (1 - p[u]);
      sw[u] = std::sqrt(w);
      z[u] = sw[u] * (eta[u] + (y[u] - p[u]) / w);
    }
    b = qr(x, n, k, sw).coef(z);
    lin(b, eta);
    double nw = 0;
    for (int i = 0; i < n; ++i) {
      const std::size_t u = static_cast<std::size_t>(i);
      p[u] = plg(eta[u]);
      nw += y[u] == 1 ? std::log(p[u]) : std::log1p(-p[u]);
    }
    nw *= -2;
    ok = std::fabs(nw - dev) / (std::fabs(nw) + 0.1) < 1e-10;
    dev = nw;
    if (ok) break;
  }
  lin(b, eta);
  bool big = false;
  for (double e : eta) big = big || std::fabs(e) > 15;
  if (!ok || !std::isfinite(dev) || big) return false;
  for (int i = 0; i < n; ++i)
    sw[static_cast<std::size_t>(i)] = std::sqrt(p[static_cast<std::size_t>(i)] * (1 - p[static_cast<std::size_t>(i)]));
  v = qr(x, n, k, sw).cov();
  if (hascl) {
    std::map<int, std::vector<double>> u;
    for (int i = 0; i < n; ++i) {
      auto& r = u[cl[static_cast<std::size_t>(i)]];
      r.resize(static_cast<std::size_t>(k), 0.0);
      for (int j = 0; j < k; ++j)
        r[static_cast<std::size_t>(j)] += at2(x, n, i, j) * (y[static_cast<std::size_t>(i)] - p[static_cast<std::size_t>(i)]);
    }
    const double q = static_cast<double>(u.size());
    Mat m(static_cast<std::size_t>(k * k), 0.0);
    for (const auto& e : u) {
      for (int a = 0; a < k; ++a) {
        for (int bb = 0; bb < k; ++bb)
          m[static_cast<std::size_t>(a + k * bb)] += e.second[static_cast<std::size_t>(a)] * e.second[static_cast<std::size_t>(bb)];
      }
    }
    Mat w(static_cast<std::size_t>(k * k), 0.0);
    for (int a = 0; a < k; ++a) {
      for (int bb = 0; bb < k; ++bb) {
        double s = 0;
        for (int r = 0; r < k; ++r) {
          for (int t = 0; t < k; ++t) s += at2(v, k, a, r) * at2(m, k, r, t) * at2(v, k, t, bb);
        }
        w[static_cast<std::size_t>(a + k * bb)] = s * (q / (q - 1));
      }
    }
    v = w;
  }
  return true;
}

}  // namespace vdk

#endif  // CLAB_VDK_H
