// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// mgwreg(): multiscale geographically weighted regression (Fotheringham,
// Yang and Kang 2017; inference of Yu et al. 2020): each covariate has its
// own adaptive bisquare bandwidth (a number of nearest neighbours), found
// by backfitting with a golden-section search on the AICc of the
// univariate fit to the partial residual; then, with those bandwidths
// fixed, the backfitting is repeated tracking the linear operators C_j
// (beta_j = C_j y) for the effective numbers of parameters and the
// standard errors.
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

#include "kutil.h"
#include "sp4.h"

namespace svk {

namespace {

using sp4::z;
const double Inf = std::numeric_limits<double>::infinity();
const double PI = 3.14159265358979323846;

struct Geo {
  int n = 0;
  std::vector<int> ord;    // n x n: neighbours of i by distance (row i)
  std::vector<double> ds;  // n x n: their distances
  // the bisquare weight of the q-th neighbour of i with bandwidth nn
  double w(int i, int q, int nn) const {
    const double dk = ds[z(i) * z(n) + z(nn - 1)], d = ds[z(i) * z(n) + z(q)];
    if (!(dk > 0)) return d > 0 ? 0.0 : 1.0;
    if (d >= dk) return 0.0;
    const double r = d / dk;
    return (1 - r * r) * (1 - r * r);
  }
};

double aicc(double rss, double tr, int n) {
  if (!(n - 2 - tr > 0) || !(rss > 0)) return Inf;
  return n * std::log(rss / n) + n * std::log(2 * PI) + n * (n + tr) / (n - 2 - tr);
}

// Univariate GWR of r on x (no intercept) with bandwidth nn: beta, and
// false when a local fit has no information (x = 0 near i).
bool ufit(const Geo &g, const std::vector<double> &x, const std::vector<double> &r, int nn, std::vector<double> &b,
          double *tr) {
  const int n = g.n;
  b.assign(z(n), 0.0);
  double t = 0;
  for (int i = 0; i < n; ++i) {
    double a = 0, c = 0;
    for (int q = 0; q < nn; ++q) {
      const int k = g.ord[z(i) * z(n) + z(q)];
      const double w = g.w(i, q, nn);
      a += w * x[z(k)] * x[z(k)];
      c += w * x[z(k)] * r[z(k)];
    }
    if (!(a > 0)) return false;
    b[z(i)] = c / a;
    t += x[z(i)] * x[z(i)] / a;
  }
  if (tr) *tr = t;
  return true;
}

double ucrit(const Geo &g, const std::vector<double> &x, const std::vector<double> &r, int nn) {
  std::vector<double> b;
  double tr = 0;
  if (!ufit(g, x, r, nn, b, &tr)) return Inf;
  double rss = 0;
  for (int i = 0; i < g.n; ++i) rss += (r[z(i)] - x[z(i)] * b[z(i)]) * (r[z(i)] - x[z(i)] * b[z(i)]);
  return aicc(rss, tr, g.n);
}

// Golden-section search over whole numbers in [lo, hi] for the smallest
// criterion; the remaining interval of at most 4 is searched in full.
int gold(const Geo &g, const std::vector<double> &x, const std::vector<double> &r, int lo, int hi) {
  const double gr = (std::sqrt(5.0) - 1) / 2;
  int a = lo, b = hi;
  while (b - a > 4) {
    const int c = static_cast<int>(std::lround(b - gr * (b - a))), d = static_cast<int>(std::lround(a + gr * (b - a)));
    if (ucrit(g, x, r, c) <= ucrit(g, x, r, d)) {
      b = d;
    } else {
      a = c;
    }
  }
  int best = a;
  double bc = Inf;
  for (int k = a; k <= b; ++k) {
    const double v = ucrit(g, x, r, k);
    if (v < bc) {
      bc = v;
      best = k;
    }
  }
  return best;
}

}  // namespace

bool k_mgwreg(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, u, v, bw;
  Mat X;
  if (!getv(a, "y", y, err) || !getm(a, "x", X, err) || !getv(a, "u", u, err) || !getv(a, "v", v, err) ||
      !getv(a, "bw", bw, err, false, true)) {
    return false;
  }
  const int n = static_cast<int>(y.size()), p = X.c;
  int nmin = 0, mi = 0;
  double tol = 0;
  if (!geti(a, "nmin", nmin, err, 2) || !getd(a, "tol", tol, err, 0, 1) || !geti(a, "maxit", mi, err, 1)) return false;
  if (X.r != n || static_cast<int>(u.size()) != n || static_cast<int>(v.size()) != n) {
    err = msg("`x`, `u` and `v` must have one row per value of `y`, %d.", n);
    return false;
  }
  if (n < p + 3 || n < 5) {
    err = msg("at least %d observations are needed for %d columns.", std::max(p + 3, 5), p);
    return false;
  }
  if (!cap(static_cast<double>(n) * n * (p + 1), kutil::maxcell, "n^2 times the columns", err)) return false;
  if (nmin > n) nmin = n;
  if (!bw.empty()) {
    if (static_cast<int>(bw.size()) != p) {
      err = msg("`bw` must give one bandwidth per column of `x`, %d.", p);
      return false;
    }
    for (double e : bw) {
      if (!(e >= 2 && e <= n && e == std::floor(e))) {
        err = msg("`bw` must hold whole numbers of neighbours from 2 to %d.", n);
        return false;
      }
    }
  }
  std::vector<double> bl;
  if (!lsq(X, y, bl)) {
    err = "the columns of `x` are collinear.";
    return false;
  }
  Geo g;
  g.n = n;
  g.ord.resize(z(n) * z(n));
  g.ds.resize(z(n) * z(n));
  std::vector<double> dd(z(n));
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int k = 0; k < n; ++k) dd[z(k)] = std::hypot(u[z(i)] - u[z(k)], v[z(i)] - v[z(k)]);
    int *o = g.ord.data() + z(i) * z(n);
    std::iota(o, o + n, 0);
    std::stable_sort(o, o + n, [&](int s, int t) { return dd[z(s)] < dd[z(t)]; });
    for (int q = 0; q < n; ++q) g.ds[z(i) * z(n) + z(q)] = dd[z(o[q])];
  }
  std::vector<std::vector<double>> xc(z(p), std::vector<double>(z(n))), f(z(p), std::vector<double>(z(n)));
  for (int j = 0; j < p; ++j) {
    for (int i = 0; i < n; ++i) {
      xc[z(j)][z(i)] = X(i, j);
      f[z(j)][z(i)] = X(i, j) * bl[z(j)];
    }
  }
  // phase 1: the bandwidths by backfitting
  std::vector<int> h(z(p));
  for (int j = 0; j < p; ++j) h[z(j)] = bw.empty() ? n : static_cast<int>(bw[z(j)]);
  std::vector<double> r(z(n)), b;
  auto backfit = [&](bool search, int &it) {
    for (it = 1; it <= mi; ++it) {
      double ch = 0, tot = 0;
      for (int j = 0; j < p; ++j) {
        for (int i = 0; i < n; ++i) {
          r[z(i)] = y[z(i)];
          for (int k = 0; k < p; ++k) {
            if (k != j) r[z(i)] -= f[z(k)][z(i)];
          }
        }
        if (search) h[z(j)] = gold(g, xc[z(j)], r, nmin, n);
        if (!ufit(g, xc[z(j)], r, h[z(j)], b, nullptr)) return -(j + 1);
        for (int i = 0; i < n; ++i) {
          const double fn = xc[z(j)][z(i)] * b[z(i)];
          ch += (fn - f[z(j)][z(i)]) * (fn - f[z(j)][z(i)]);
          f[z(j)][z(i)] = fn;
        }
      }
      for (int i = 0; i < n; ++i) {
        double s = 0;
        for (int j = 0; j < p; ++j) s += f[z(j)][z(i)];
        tot += s * s;
      }
      if (std::sqrt(ch / tot) < tol) return 1;
    }
    it = mi;
    return 0;
  };
  int it1 = 0;
  const int rc1 = backfit(bw.empty(), it1);
  if (rc1 < 0) {
    err = msg("column %d of `x` is 0 near some point: its local fit has no information.", -rc1);
    return false;
  }
  // phase 2: the bandwidths fixed, beta_j = C_j y tracked from the OLS
  // start, C_j <- B_j (I - S + R_j), R_j = diag(x_j) C_j, S = sum_j R_j
  Mat XtX = tmul(X, X), Xi;
  if (!inv(XtX, Xi)) {
    err = "the columns of `x` are collinear.";
    return false;
  }
  const Mat P = mult(Xi, X);  // p x n: (X'X)^-1 X'
  const std::size_t nn2 = z(n) * z(n);
  std::vector<std::vector<double>> C(z(p), std::vector<double>(nn2));
  std::vector<double> S(nn2, 0.0), M(nn2), Cn(nn2);
  for (int j = 0; j < p; ++j) {
    for (int i = 0; i < n; ++i) {
      kutil::intr(static_cast<double>(n));
      for (int k = 0; k < n; ++k) {
        C[z(j)][z(i) * z(n) + z(k)] = P(j, k);
        S[z(i) * z(n) + z(k)] += X(i, j) * P(j, k);
      }
    }
  }
  for (int j = 0; j < p; ++j) {
    for (int i = 0; i < n; ++i) f[z(j)][z(i)] = X(i, j) * bl[z(j)];
  }
  int it2 = 0;
  bool conv = false;
  for (it2 = 1; it2 <= mi && !conv; ++it2) {
    double ch = 0, tot = 0;
    for (int j = 0; j < p; ++j) {
      const std::vector<double> &xj = xc[z(j)];
      std::vector<double> &Cj = C[z(j)];
      for (int i = 0; i < n; ++i) {
        kutil::intr(static_cast<double>(n));
        for (int k = 0; k < n; ++k) {
          const std::size_t q = z(i) * z(n) + z(k);
          M[q] = (i == k ? 1.0 : 0.0) - S[q] + xj[z(i)] * Cj[q];
        }
      }
      const int nn = h[z(j)];
      for (int i = 0; i < n; ++i) {
        double aa = 0;
        for (int q = 0; q < nn; ++q) {
          const int k = g.ord[z(i) * z(n) + z(q)];
          aa += g.w(i, q, nn) * xj[z(k)] * xj[z(k)];
        }
        double *row = Cn.data() + z(i) * z(n);
        std::fill(row, row + n, 0.0);
        for (int q = 0; q < nn; ++q) {
          const int k = g.ord[z(i) * z(n) + z(q)];
          const double c = g.w(i, q, nn) * xj[z(k)] / aa;
          if (c == 0) continue;
          const double *mk = M.data() + z(k) * z(n);
          for (int l = 0; l < n; ++l) row[l] += c * mk[l];
        }
      }
      for (int i = 0; i < n; ++i) {
        double bi = 0;
        for (int k = 0; k < n; ++k) {
          const std::size_t q = z(i) * z(n) + z(k);
          S[q] += xj[z(i)] * (Cn[q] - Cj[q]);
          bi += Cn[q] * y[z(k)];
        }
        const double fn = xj[z(i)] * bi;
        ch += (fn - f[z(j)][z(i)]) * (fn - f[z(j)][z(i)]);
        f[z(j)][z(i)] = fn;
      }
      Cj.swap(Cn);
    }
    for (int i = 0; i < n; ++i) {
      double s = 0;
      for (int j = 0; j < p; ++j) s += f[z(j)][z(i)];
      tot += s * s;
    }
    conv = std::sqrt(ch / tot) < tol;
  }
  --it2;
  Mat B(n, p), SE(n, p);
  std::vector<double> yh(z(n), 0.0), res(z(n)), enp(z(p), 0.0), hv(z(p));
  double trs = 0, rss = 0, ym = 0, tss = 0;
  for (int i = 0; i < n; ++i) {
    trs += S[z(i) * z(n) + z(i)];
    for (int k = 0; k < n; ++k) yh[z(i)] += S[z(i) * z(n) + z(k)] * y[z(k)];
    res[z(i)] = y[z(i)] - yh[z(i)];
    rss += res[z(i)] * res[z(i)];
    ym += y[z(i)];
  }
  ym /= n;
  for (double e : y) tss += (e - ym) * (e - ym);
  const double s2 = n - trs > 0 ? rss / (n - trs) : std::numeric_limits<double>::quiet_NaN();
  for (int j = 0; j < p; ++j) {
    hv[z(j)] = h[z(j)];
    for (int i = 0; i < n; ++i) {
      double bi = 0, ss = 0;
      for (int k = 0; k < n; ++k) {
        const double c = C[z(j)][z(i) * z(n) + z(k)];
        bi += c * y[z(k)];
        ss += c * c;
      }
      B(i, j) = bi;
      SE(i, j) = std::sqrt(s2 * ss);
      enp[z(j)] += xc[z(j)][z(i)] * C[z(j)][z(i) * z(n) + z(i)];
    }
  }
  out.add("coef", mnode(B));
  out.add("se", mnode(SE));
  std::vector<std::string> cn;
  if (!getnms(a, "nm", p, cn, err)) return false;
  Node bn = vec(hv), en = vec(enp);
  bn.nm = en.nm = cn;
  out.add("bw", std::move(bn));
  out.add("enp", std::move(en));
  out.add("fitted", vec(yh));
  out.add("resid", vec(res));
  out.add("trs", num(trs));
  out.add("sigma2", num(s2));
  out.add("rss", num(rss));
  out.add("r2", num(1 - rss / tss));
  out.add("aicc", num(aicc(rss, trs, n)));
  out.add("iter", vec({static_cast<double>(it1), static_cast<double>(it2)}));
  out.add("conv", lgl(rc1 == 1 && conv));
  // the coordinates, for the map
  out.add("u", vec(u));
  out.add("v", vec(v));
  return true;
}

}  // namespace svk
