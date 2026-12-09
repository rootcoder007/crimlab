// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, series: the fit of tfarim() (tsfk.h) and its kernel in the
// table of svk.h. The formulas are those of the help page of tfarim().
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <string>
#include <vector>

#include "svk.h"
#include "tsfk.h"
#include "kutil.h"

namespace tsk {

namespace {

// x solving a x = b, a column-major k by k, by Gaussian elimination with
// partial pivoting; false when a pivot is below 1e-12 (singular).
bool gsolve(std::vector<double> a, std::vector<double> b, std::size_t k, std::vector<double> &x) {
  for (std::size_t j = 0; j < k; ++j) {
    std::size_t p = j;
    for (std::size_t i = j + 1; i < k; ++i) {
      if (std::fabs(a[i + j * k]) > std::fabs(a[p + j * k])) p = i;
    }
    if (std::fabs(a[p + j * k]) < 1e-12) return false;
    for (std::size_t m = 0; m < k; ++m) std::swap(a[j + m * k], a[p + m * k]);
    std::swap(b[j], b[p]);
    for (std::size_t i = j + 1; i < k; ++i) {
      const double f = a[i + j * k] / a[j + j * k];
      for (std::size_t m = j; m < k; ++m) a[i + m * k] -= f * a[j + m * k];
      b[i] -= f * b[j];
    }
  }
  x.assign(k, 0.0);
  for (std::size_t j = k; j-- > 0;) {
    double s = b[j];
    for (std::size_t m = j + 1; m < k; ++m) s -= a[j + m * k] * x[m];
    x[j] = s / a[j + j * k];
  }
  return true;
}

using Obj = std::function<double(const std::vector<double> &)>;

// The simplex sorted by its function values, ties in their order.
void nmsort(std::vector<std::vector<double>> &sx, std::vector<double> &fv) {
  const std::size_t k = fv.size() - 1;
  std::vector<std::size_t> o(k + 1);
  for (std::size_t i = 0; i <= k; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return fv[a] < fv[b]; });
  std::vector<std::vector<double>> s2(k + 1);
  std::vector<double> f2(k + 1);
  for (std::size_t i = 0; i <= k; ++i) {
    s2[i] = sx[o[i]];
    f2[i] = fv[o[i]];
  }
  sx.swap(s2);
  fv.swap(f2);
}

// Nelder-Mead of hwfc's .nmin(): unit steps from z0, deterministic;
// conv when the simplex values agree to tol, false after maxf values.
std::vector<double> nmin(const Obj &f, const std::vector<double> &z0, bool &conv, double tol, std::size_t maxf) {
  const std::size_t k = z0.size();
  std::vector<std::vector<double>> sx(k + 1, z0);
  for (std::size_t i = 0; i < k; ++i) sx[i + 1][i] += 1;
  std::vector<double> fv(k + 1);
  for (std::size_t i = 0; i <= k; ++i) fv[i] = f(sx[i]);
  std::size_t ne = k + 1;
  for (;;) {
    nmsort(sx, fv);
    if (std::fabs(fv[k] - fv[0]) <= tol * (std::fabs(fv[0]) + tol) || ne >= maxf) {
      conv = std::fabs(fv[k] - fv[0]) <= tol * (std::fabs(fv[0]) + tol);
      return sx[0];
    }
    std::vector<double> cen(k, 0.0), xr(k), xe(k), xc(k);
    for (std::size_t j = 0; j < k; ++j) {
      long double s = 0;
      for (std::size_t i = 0; i < k; ++i) s += sx[i][j];
      cen[j] = static_cast<double>(s / k);
    }
    for (std::size_t j = 0; j < k; ++j) xr[j] = cen[j] + (cen[j] - sx[k][j]);
    const double fr = f(xr);
    ++ne;
    if (fr < fv[0]) {
      for (std::size_t j = 0; j < k; ++j) xe[j] = cen[j] + 2 * (cen[j] - sx[k][j]);
      const double fe = f(xe);
      ++ne;
      sx[k] = fe < fr ? xe : xr;
      fv[k] = fe < fr ? fe : fr;
    } else if (fr < fv[k - 1]) {
      sx[k] = xr;
      fv[k] = fr;
    } else {
      for (std::size_t j = 0; j < k; ++j) {
        xc[j] = fr < fv[k] ? cen[j] + 0.5 * (xr[j] - cen[j]) : cen[j] + 0.5 * (sx[k][j] - cen[j]);
      }
      const double fc = f(xc);
      ++ne;
      if (fc < std::min(fr, fv[k])) {
        sx[k] = xc;
        fv[k] = fc;
      } else {
        for (std::size_t i = 1; i <= k; ++i) {
          for (std::size_t j = 0; j < k; ++j) sx[i][j] = sx[0][j] + 0.5 * (sx[i][j] - sx[0][j]);
          fv[i] = f(sx[i]);
        }
        ne += k;
      }
    }
  }
}

}  // namespace

Tpar tfunp(const std::vector<double> &z, const Tsp &sp) {
  Tpar o;
  std::size_t i = 0;
  auto take = [&](std::size_t m) {
    std::vector<double> v(z.begin() + static_cast<std::ptrdiff_t>(i), z.begin() + static_cast<std::ptrdiff_t>(i + m));
    i += m;
    return v;
  };
  for (const auto &t : sp.tf) {
    o.w.push_back(take(t[1] + 1));
    o.dl.push_back(take(t[0]));
  }
  if (sp.mean) o.mu = take(1)[0];
  o.ar = take(sp.p);
  o.ma = take(sp.q);
  return o;
}

// .tfeff1(): the effect path of one input (x column-major column k).
std::vector<double> tfeff1(const double *x, std::size_t n, const std::vector<double> &w,
                                  const std::vector<double> &dl, std::size_t b) {
  std::vector<double> u(n, 0.0);
  for (std::size_t t = 1; t <= n; ++t) {
    double v = 0;
    for (std::size_t j = 1; j <= w.size(); ++j) {
      if (t > b + (j - 1)) {
        const std::size_t s = t - b - (j - 1);
        v = v + (j == 1 ? w[j - 1] : -w[j - 1]) * x[s - 1];
      }
    }
    for (std::size_t i = 1; i <= dl.size(); ++i) {
      if (t > i) v = v + dl[i - 1] * u[t - i - 1];
    }
    u[t - 1] = v;
  }
  return u;
}

std::vector<double> rdiff(const std::vector<double> &x, std::size_t d) {
  std::vector<double> v = x;
  for (std::size_t k = 0; k < d; ++k) {
    std::vector<double> e;
    for (std::size_t i = 1; i < v.size(); ++i) e.push_back(v[i] - v[i - 1]);
    v.swap(e);
  }
  return v;
}

// .tfcss(): conditional sum of squares.
Tcss tfcss(const std::vector<double> &z, const std::vector<double> &y, const std::vector<double> &xm,
                  const Tsp &sp) {
  Tcss r;
  r.pr = tfunp(z, sp);
  const std::size_t n = y.size(), K = sp.tf.size();
  r.u.assign(n * K, 0.0);
  for (std::size_t k = 0; k < K; ++k) {
    const std::vector<double> uk = tfeff1(xm.data() + k * n, n, r.pr.w[k], r.pr.dl[k], sp.tf[k][2]);
    std::copy(uk.begin(), uk.end(), r.u.begin() + static_cast<std::ptrdiff_t>(k * n));
  }
  r.nt.assign(n, 0.0);
  for (std::size_t t = 0; t < n; ++t) {
    long double s = 0;
    for (std::size_t k = 0; k < K; ++k) s += r.u[t + k * n];
    r.nt[t] = y[t] - static_cast<double>(s);
  }
  r.w = sp.d ? rdiff(r.nt, sp.d) : r.nt;
  const std::size_t m = r.w.size();
  std::vector<double> a(m, 0.0);
  for (std::size_t t = sp.p + 1; t <= m; ++t) {
    double v = r.w[t - 1] - r.pr.mu;
    for (std::size_t i = 1; i <= sp.p; ++i) v = v - r.pr.ar[i - 1] * (r.w[t - i - 1] - r.pr.mu);
    for (std::size_t j = 1; j <= sp.q; ++j) {
      if (t > j) v = v - r.pr.ma[j - 1] * a[t - j - 1];
    }
    a[t - 1] = v;
  }
  r.a.assign(a.begin() + static_cast<std::ptrdiff_t>(sp.p), a.end());
  long double s = 0;
  for (double e : r.a) s += static_cast<long double>(e) * e;
  r.sse = static_cast<double>(s);
  return r;
}

// .tfstart(): omega_k0 and mu by least squares (normal equations) on the
// differenced series and delayed inputs.
std::vector<double> tfstart(const std::vector<double> &y, const std::vector<double> &xm, const Tsp &sp,
                                   std::size_t np) {
  std::vector<double> z(np, 0.0);
  const std::size_t n = y.size(), K = sp.tf.size();
  if (K == 0 && !sp.mean) return z;
  std::vector<std::vector<double>> cols;
  if (sp.mean) cols.push_back(std::vector<double>(n - sp.d, 1.0));
  for (std::size_t k = 0; k < K; ++k) {
    std::vector<double> xl(n, 0.0);
    const std::size_t b = sp.tf[k][2];
    for (std::size_t t = b; t < n; ++t) xl[t] = xm[(t - b) + k * n];
    cols.push_back(sp.d ? rdiff(xl, sp.d) : xl);
  }
  const std::vector<double> yd = sp.d ? rdiff(y, sp.d) : y;
  const std::size_t P = cols.size(), m = yd.size();
  std::vector<double> A(P * P), bv(P), cf;
  for (std::size_t i = 0; i < P; ++i) {
    long double sb = 0;
    for (std::size_t t = 0; t < m; ++t) sb += cols[i][t] * yd[t];
    bv[i] = static_cast<double>(sb);
    for (std::size_t j = 0; j < P; ++j) {
      long double s = 0;
      for (std::size_t t = 0; t < m; ++t) s += cols[i][t] * cols[j][t];
      A[i + j * P] = static_cast<double>(s);
    }
  }
  if (!gsolve(A, bv, P, cf)) return z;
  std::size_t i = 0;
  for (std::size_t k = 0; k < K; ++k) {
    z[i] = cf[(sp.mean ? 1 : 0) + k];
    i += sp.tf[k][1] + 1 + sp.tf[k][0];
  }
  if (sp.mean) z[i] = cf[0];
  return z;
}

// .tfhess(): central-difference Hessian.
namespace {
std::vector<double> tfhess(const Obj &f, const std::vector<double> &z) {
  const std::size_t k = z.size();
  std::vector<double> hs(k * k, 0.0), h(k);
  for (std::size_t i = 0; i < k; ++i) h[i] = 1e-4 * std::max(1.0, std::fabs(z[i]));
  const double f0 = f(z);
  for (std::size_t i = 0; i < k; ++i) {
    kutil::intr(static_cast<double>(k));
    for (std::size_t j = i; j < k; ++j) {
      auto at = [&](double si, double sj) {
        std::vector<double> v = z;
        v[i] += si * h[i];
        v[j] += sj * h[j];
        return f(v);
      };
      double v;
      if (i == j) {
        std::vector<double> a = z, b = z;
        a[i] += h[i];
        b[i] -= h[i];
        v = (f(a) - 2 * f0 + f(b)) / (h[i] * h[i]);
      } else {
        v = (at(1, 1) - at(1, -1) - at(-1, 1) + at(-1, -1)) / (4 * h[i] * h[j]);
      }
      hs[i + j * k] = v;
      hs[j + i * k] = v;
    }
  }
  return hs;
}
}  // namespace

void tffit(const std::vector<double> &y, const std::vector<double> &xm, const Tsp &sp, std::size_t np, double na,
           std::vector<double> &z, std::vector<double> &vc, bool &conv, Tcss &r) {
  const Obj obj = [&](const std::vector<double> &v) {
    const double s = tfcss(v, y, xm, sp).sse;
    return (!std::isfinite(s) || s <= 0) ? HUGE_VAL : na / 2 * std::log(s / na);
  };
  conv = false;
  z = nmin(obj, tfstart(y, xm, sp, np), conv, 1e-10, 5000);
  r = tfcss(z, y, xm, sp);
  const std::vector<double> hs = tfhess(obj, z);
  vc.assign(np * np, std::nan(""));
  std::vector<double> col;
  for (std::size_t j = 0; j < np; ++j) {
    std::vector<double> e(np, 0.0);
    e[j] = 1;
    if (!gsolve(hs, e, np, col)) {
      std::fill(vc.begin(), vc.end(), std::nan(""));
      return;
    }
    std::copy(col.begin(), col.end(), vc.begin() + static_cast<std::ptrdiff_t>(j * np));
  }
}

void tffc(const std::vector<double> &y, const std::vector<double> &xm, const std::vector<double> &xn, std::size_t h,
          const Tsp &sp, const Tcss &r, double s2, std::vector<double> &mn, std::vector<double> &se) {
  const std::size_t n = y.size(), K = sp.tf.size(), N = n + h;
  const Tpar &pr = r.pr;
  std::vector<long double> sumu(h, 0.0L);
  for (std::size_t k = 0; k < K; ++k) {
    std::vector<double> xe(N);
    for (std::size_t t = 0; t < n; ++t) xe[t] = xm[t + k * n];
    for (std::size_t t = 0; t < h; ++t) xe[n + t] = xn[t + k * h];
    const std::vector<double> ue = tfeff1(xe.data(), N, pr.w[k], pr.dl[k], sp.tf[k][2]);
    for (std::size_t t = 0; t < h; ++t) sumu[t] += ue[n + t];
  }
  std::vector<double> w = r.w, a(sp.p, 0.0);
  a.insert(a.end(), r.a.begin(), r.a.end());
  a.resize(a.size() + h, 0.0);
  const std::size_t m = r.w.size();
  for (std::size_t t = m + 1; t <= m + h; ++t) {
    double v = pr.mu;
    for (std::size_t i = 1; i <= sp.p; ++i) v = v + pr.ar[i - 1] * (w[t - i - 1] - pr.mu);
    for (std::size_t j = 1; j <= sp.q; ++j) {
      if (t > j) v = v + pr.ma[j - 1] * a[t - j - 1];
    }
    w.push_back(v);
  }
  std::vector<double> nt = r.nt, cd(sp.d);
  for (std::size_t j = 1; j <= sp.d; ++j) {
    double ch = 1;
    for (std::size_t q = 1; q <= j; ++q) ch = ch * static_cast<double>(sp.d - j + q) / static_cast<double>(q);
    cd[j - 1] = (j % 2 == 1 ? 1.0 : -1.0) * ch;
  }
  for (std::size_t t = n + 1; t <= n + h; ++t) {
    long double s = 0;
    for (std::size_t j = 1; j <= sp.d; ++j) s += static_cast<long double>(cd[j - 1]) * nt[t - j - 1];
    nt.push_back(w[t - sp.d - 1] + static_cast<double>(s));
  }
  std::vector<double> pp{1};
  for (double e : pr.ar) pp.push_back(-e);
  for (std::size_t i = 0; i < sp.d; ++i) {
    std::vector<double> q2(pp.size() + 1, 0.0);
    for (std::size_t j = 0; j < pp.size(); ++j) {
      q2[j] += pp[j];
      q2[j + 1] -= pp[j];
    }
    pp.swap(q2);
  }
  std::vector<double> ph(pp.begin() + 1, pp.end()), ps(h, 0.0);
  for (double &e : ph) e = -e;
  ps[0] = 1;
  for (std::size_t j = 1; j < h; ++j) {
    double v = j <= sp.q ? pr.ma[j - 1] : 0;
    for (std::size_t i = 1; i <= std::min(j, ph.size()); ++i) v = v + ph[i - 1] * ps[j - i];
    ps[j] = v;
  }
  mn.assign(h, 0.0);
  se.assign(h, 0.0);
  long double cs = 0;
  for (std::size_t i = 0; i < h; ++i) {
    cs += static_cast<long double>(ps[i]) * ps[i];
    se[i] = std::sqrt(s2 * static_cast<double>(cs));
    mn[i] = nt[n + i] + static_cast<double>(sumu[i]);
  }
}

}  // namespace tsk

namespace svk {

// tfarim(): y x? tf? p d q mean na; tf a K x 3 matrix of (r, s, b).
bool k_rstf(const Node &a, Node &out, std::string &err) {
  std::vector<double> y;
  Mat x, tf;
  int p = 0, d = 0, q = 0;
  bool mean = false;
  double na = 0;
  if (!getv(a, "y", y, err) || !getm(a, "x", x, err, false, true) || !getm(a, "tf", tf, err, false, true) ||
      !geti(a, "p", p, err, 0) || !geti(a, "d", d, err, 0) || !geti(a, "q", q, err, 0) ||
      !getb(a, "mean", mean, err) || !getd(a, "na", na, err, 1, 1e15)) {
    return false;
  }
  const std::size_t n = y.size(), K = static_cast<std::size_t>(x.c);
  if ((K && static_cast<std::size_t>(x.r) != n) || static_cast<std::size_t>(tf.r) != K || (K && tf.c != 3) ||
      static_cast<std::size_t>(d) + static_cast<std::size_t>(p) >= n) {
    err = "`x` must have a row per value of `y` and `tf` a row c(r, s, b) per input.";
    return false;
  }
  tsk::Tsp sp;
  std::size_t np = (mean ? 1 : 0) + static_cast<std::size_t>(p + q);
  for (std::size_t k = 0; k < K; ++k) {
    std::array<std::size_t, 3> t{};
    for (int j = 0; j < 3; ++j) {
      const double v = tf(static_cast<int>(k), j);
      if (!(v >= 0 && v < static_cast<double>(n) && v == std::floor(v))) {
        err = "`tf` must hold whole numbers from 0 below the length of `y`.";
        return false;
      }
      t[static_cast<std::size_t>(j)] = static_cast<std::size_t>(v);
    }
    sp.tf.push_back(t);
    np += t[0] + t[1] + 1;
  }
  sp.p = static_cast<std::size_t>(p);
  sp.d = static_cast<std::size_t>(d);
  sp.q = static_cast<std::size_t>(q);
  sp.mean = mean;
  std::vector<double> z, vc;
  bool conv = false;
  tsk::Tcss r;
  tsk::tffit(y, K ? x.v : std::vector<double>(), sp, np, na, z, vc, conv, r);
  Mat v(static_cast<int>(np), static_cast<int>(np)), u(static_cast<int>(n), static_cast<int>(K));
  v.v = vc;
  u.v = r.u;
  out.add("par", vec(z));
  out.add("cov", mnode(v));
  out.add("sse", num(r.sse));
  out.add("a", vec(r.a));
  out.add("u", mnode(u));
  out.add("w", vec(r.w));
  out.add("nt", vec(r.nt));
  out.add("conv", lgl(conv));
  return true;
}

}  // namespace svk

namespace svk {

// .tffc(): y x? xn tf? p d q mean z s2: the forecasts mean and their
// standard errors se for the rows of xn after the fit at z.
bool k_rstfc(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, z;
  Mat x, xn, tf;
  int p = 0, d = 0, q = 0, h = 0;
  bool mean = false;
  double s2 = 0;
  if (!getv(a, "y", y, err) || !getm(a, "x", x, err, false, true) || !getm(a, "xn", xn, err, false, true) ||
      !getm(a, "tf", tf, err, false, true) || !geti(a, "p", p, err, 0) || !geti(a, "d", d, err, 0) ||
      !geti(a, "q", q, err, 0) || !getb(a, "mean", mean, err) || !getv(a, "z", z, err, true) ||
      !getd(a, "s2", s2, err, -HUGE_VAL, HUGE_VAL) || !geti(a, "h", h, err, 1)) {
    return false;
  }
  const std::size_t n = y.size(), K = static_cast<std::size_t>(x.c), H = static_cast<std::size_t>(h);
  if ((K && static_cast<std::size_t>(x.r) != n) || static_cast<std::size_t>(tf.r) != K ||
      static_cast<std::size_t>(xn.c) != K || (K && static_cast<std::size_t>(xn.r) != H) ||
      static_cast<std::size_t>(d) + static_cast<std::size_t>(p) >= n) {
    err = "`x`, `xn` and `tf` must match the fit.";
    return false;
  }
  tsk::Tsp sp;
  std::size_t np = (mean ? 1 : 0) + static_cast<std::size_t>(p + q);
  for (std::size_t k = 0; k < K; ++k) {
    std::array<std::size_t, 3> t{};
    for (int j = 0; j < 3; ++j) t[static_cast<std::size_t>(j)] = static_cast<std::size_t>(tf(static_cast<int>(k), j));
    sp.tf.push_back(t);
    np += t[0] + t[1] + 1;
  }
  sp.p = static_cast<std::size_t>(p);
  sp.d = static_cast<std::size_t>(d);
  sp.q = static_cast<std::size_t>(q);
  sp.mean = mean;
  if (z.size() != np) {
    err = "`z` must have one value per parameter.";
    return false;
  }
  const std::vector<double> xv = K ? x.v : std::vector<double>();
  const tsk::Tcss r = tsk::tfcss(z, y, xv, sp);
  std::vector<double> mn, se;
  tsk::tffc(y, xv, K ? xn.v : std::vector<double>(), H, sp, r, s2, mn, se);
  out = list();
  out.add("mean", vec(mn));
  out.add("se", vec(se));
  return true;
}

}  // namespace svk
