// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The arithmetic of kalfl(), splfit(), strsmp(), clssmp() and jdgdsp()
// (R/estb.R), shared by the R package (src/bsvy.cpp, src/eszk.h) and clab_jrun()
// (cli/jestb.inc), which check the arguments in R's words first. The
// operations run in the order R ran them, so the digits are R's: a sum()
// of R adds in long double, as lsum() does. Header only.
#ifndef CLAB_ESTK_H
#define CLAB_ESTK_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

#include "crimlab.h"
#include "json.h"
#include "kutil.h"

namespace estk {

using clabj::NA;

// sum() of R: the doubles added in long double.
inline double lsum(const std::vector<double> &x) {
  long double s = 0;
  for (double e : x) s += e;
  return static_cast<double>(s);
}

// .esdraw(): in each group, the k[g] units with the smallest uniform u,
// as rows from 0 in frame order.
inline std::vector<std::size_t> esdraw(const std::vector<int> &code, const std::vector<double> &k, const double *u) {
  const std::size_t n = code.size();
  std::vector<std::size_t> o(n), out;
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) {
    return code[a] < code[b] || (code[a] == code[b] && u[a] < u[b]);
  });
  double pos = 0;
  for (std::size_t q = 0; q < n; ++q) {
    pos = q > 0 && code[o[q]] == code[o[q - 1]] ? pos + 1 : 1;
    if (pos <= k[static_cast<std::size_t>(code[o[q]])]) out.push_back(o[q]);
  }
  std::sort(out.begin(), out.end());
  return out;
}

// .esalc(): the real allocation of n in proportion to a, between lb and big.
inline std::vector<double> esalc(const std::vector<double> &a, const std::vector<double> &big,
                                 const std::vector<double> &lb, double n) {
  const std::size_t g = a.size();
  std::vector<double> x(g, 0.0);
  std::vector<char> fix(g, 0);
  for (;;) {
    std::vector<double> wf, xf;
    for (std::size_t h = 0; h < g; ++h) {
      if (fix[h]) xf.push_back(x[h]);
      else wf.push_back(a[h]);
    }
    bool bg = !(lsum(wf) > 0);
    if (bg) {
      wf.clear();
      for (std::size_t h = 0; h < g; ++h) {
        if (!fix[h]) wf.push_back(big[h]);
      }
    }
    const double rem = n - lsum(xf), sw = lsum(wf);
    for (std::size_t h = 0; h < g; ++h) {
      if (!fix[h]) x[h] = rem * (bg ? big[h] : a[h]) / sw;
    }
    bool any = false;
    for (std::size_t h = 0; h < g; ++h) {
      if (!fix[h] && x[h] > big[h]) {
        x[h] = big[h];
        fix[h] = 1;
        any = true;
      }
    }
    if (any) continue;
    for (std::size_t h = 0; h < g; ++h) {
      if (!fix[h] && x[h] < lb[h]) {
        x[h] = lb[h];
        fix[h] = 1;
        any = true;
      }
    }
    if (!any) return x;
  }
}

// .esrnd(): the integer parts, the rest to the largest fractional parts.
inline std::vector<double> esrnd(const std::vector<double> &x, const std::vector<double> &big, double n) {
  const std::size_t g = x.size();
  std::vector<double> k(g), fr(g);
  for (std::size_t h = 0; h < g; ++h) k[h] = std::floor(x[h]);
  const double r = n - lsum(k);
  if (r > 0) {
    std::vector<std::size_t> o(g);
    for (std::size_t h = 0; h < g; ++h) {
      fr[h] = k[h] >= big[h] ? -1 : x[h] - k[h];
      o[h] = h;
    }
    std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return -fr[a] < -fr[b]; });
    for (std::size_t q = 0; q < g && static_cast<double>(q) < r; ++q) k[o[q]] = k[o[q]] + 1;
  }
  return k;
}


// The filter of kalfl(): a, the predicted states (a1, a2, p11, p12, p22)
// of times 1 to n + 1; fl, per time (v, f, f1, f2, q11, q12, q22); the
// log-likelihood and the concentrated one; w, the diffuse elements of the
// AIC. p0 NA: the exact diffuse filter, esxf().
struct Esk {
  std::vector<double> a, fl;
  double ll = 0, s2 = 0, llc = 0;
  int w = 0;
};

constexpr double estpi = 2 * 3.141592653589793;

inline Esk esxf(const std::vector<double> &y, const double *v, bool tr);

inline Esk eskf(const std::vector<double> &y, const double *v, double y1, double p0, bool tr) {
  if (std::isnan(p0)) return esxf(y, v, tr);
  const std::size_t n = y.size();
  Esk k;
  k.a.assign((n + 1) * 5, 0.0);
  k.fl.assign(n * 7, 0.0);
  k.a[0] = y1;
  k.a[2] = p0;
  k.a[4] = tr ? p0 : 0;
  const int d = tr ? 2 : 1;
  int seen = 0, m = 0;
  double ll = 0, sv = 0, sf = 0;
  for (std::size_t t = 0; t < n; ++t) {
    const double *s = &k.a[t * 5];
    const double a1 = s[0], a2 = s[1], p11 = s[2], p12 = s[3], p22 = s[4];
    const double f = p11 + v[0];
    double e = NA, q[5] = {a1, a2, p11, p12, p22};
    if (!std::isnan(y[t])) {
      e = y[t] - a1;
      const double k1 = p11 / f, k2 = p12 / f, g = v[0] / f;
      q[0] = a1 + k1 * e;
      q[1] = a2 + k2 * e;
      q[2] = p11 * g;
      q[3] = p12 * g;
      q[4] = p22 - k2 * p12;
    }
    double *r = &k.fl[t * 7];
    r[0] = e;
    r[1] = f;
    for (int j = 0; j < 5; ++j) r[2 + j] = q[j];
    double *nx = &k.a[(t + 1) * 5];
    nx[0] = q[0] + q[1];
    nx[1] = q[1];
    nx[2] = q[2] + q[3] + q[3] + q[4] + v[1];
    nx[3] = q[3] + q[4];
    nx[4] = q[4] + v[2];
    if (std::isnan(y[t])) continue;
    if (++seen <= d) continue;
    ++m;
    ll = ll + (std::log(estpi) + std::log(f) + e * e / f);
    sv = sv + e * e / f;
    sf = sf + std::log(f);
  }
  k.ll = -0.5 * ll;
  k.s2 = sv / m;
  k.llc = -0.5 * (m * (std::log(estpi) + 1 + std::log(k.s2)) + sf);
  return k;
}

// .esllc(): the concentrated log-likelihood at log10 ratios x, and s2.
inline double esllc(const double *x, const std::vector<double> &y, bool tr, double y1, double p0, double &s2) {
  const double v[3] = {1, std::pow(10.0, x[0]), tr ? std::pow(10.0, x[1]) : 0};
  const Esk k = eskf(y, v, y1, p0, tr);
  s2 = k.s2;
  return k.llc;
}

// .esml(): the grid, then the compass search.
inline void esml(const std::vector<double> &y, bool tr, double y1, double p0, double *v) {
  const int np = tr ? 2 : 1;
  double x[2] = {-6, -6}, fb = -HUGE_VAL, s2 = 0;
  for (int i = 0; i < (tr ? 361 : 19); ++i) {
    const double pt[2] = {-6 + (tr ? i / 19 : i) * 0.5, -6 + (i % 19) * 0.5};
    const double fc = esllc(pt, y, tr, y1, p0, s2);
    if (fc > fb) {
      x[0] = pt[0];
      x[1] = pt[1];
      fb = fc;
    }
  }
  double step = 0.25;
  while (step >= 1e-7) {
    bool moved = false;
    for (int j = 0; j < np; ++j) {
      for (double sg : {1.0, -1.0}) {
        double c1[2] = {x[0], x[1]};
        c1[j] = std::fmin(3, std::fmax(-6, x[j] + sg * step));
        if (c1[j] == x[j]) continue;
        const double fc = esllc(c1, y, tr, y1, p0, s2);
        if (fc > fb) {
          x[0] = c1[0];
          x[1] = c1[1];
          fb = fc;
          moved = true;
        }
      }
    }
    if (!moved) step = step / 2;
  }
  esllc(x, y, tr, y1, p0, s2);
  v[0] = s2;
  v[1] = s2 * std::pow(10.0, x[0]);
  v[2] = tr ? s2 * std::pow(10.0, x[1]) : 0;
}

// .ebmm(), .ebtt(), .ebmv() and .ebq3(): 2 x 2 matrices as (m11, m21,
// m12, m22).
using Es2 = std::array<double, 4>;
using Esv = std::array<double, 2>;
inline Es2 esmm(const Es2 &a, const Es2 &b) {
  return {a[0] * b[0] + a[2] * b[1], a[1] * b[0] + a[3] * b[1], a[0] * b[2] + a[2] * b[3],
          a[1] * b[2] + a[3] * b[3]};
}
inline Es2 estt(const Es2 &a) { return {a[0], a[2], a[1], a[3]}; }
inline Esv esmv(const Es2 &a, const Esv &x) { return {a[0] * x[0] + a[2] * x[1], a[1] * x[0] + a[3] * x[1]}; }
inline Es2 esq3(const Es2 &a, const Es2 &b, const Es2 &c) { return esmm(estt(a), esmm(b, c)); }
inline Es2 esadd(const Es2 &a, const Es2 &b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]}; }
inline Es2 essub(const Es2 &a, const Es2 &b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]}; }
inline Esv esadd(const Esv &a, const Esv &b) { return {a[0] + b[0], a[1] + b[1]}; }

// .ebdf(): one time of the exact diffuse filter.
struct Esd {
  Esv a;
  Es2 ps, pd, l0, l1;
  double e = 0, w = 0, f1 = 0, f2 = 0;
};

inline std::vector<Esd> esdf(const std::vector<double> &y, const double *v, bool tr) {
  const Es2 tm = {1, 0, 1, 1}, q = {v[1], 0, 0, v[2]}, z4 = {0, 0, 0, 0};
  Esv a = {0, 0};
  Es2 pd = {1, 0, 0, tr ? 1.0 : 0.0}, ps = z4;
  const int d = tr ? 2 : 1;
  int seen = 0;
  std::vector<Esd> out(y.size());
  for (std::size_t t = 0; t < y.size(); ++t) {
    Esd &s = out[t];
    s.a = a;
    s.ps = ps;
    s.pd = pd;
    s.l0 = tm;
    s.l1 = z4;
    Esv k0 = {0, 0};
    if (!std::isnan(y[t])) {
      s.e = y[t] - a[0];
      if (seen < d) {
        s.f1 = 1 / pd[0];
        s.f2 = -(ps[0] + v[0]) * s.f1 * s.f1;
        k0 = {(pd[0] + pd[1]) * s.f1, pd[1] * s.f1};
        const Esv u = {ps[0] * s.f1 + pd[0] * s.f2, ps[1] * s.f1 + pd[1] * s.f2};
        s.l1 = {-(u[0] + u[1]), -u[1], 0, 0};
        ++seen;
      } else {
        s.w = 1 / (ps[0] + v[0]);
        k0 = {(ps[0] + ps[1]) * s.w, ps[1] * s.w};
      }
      s.l0 = {1 - k0[0], -k0[1], 1, 1};
    }
    a = {a[0] + a[1] + k0[0] * s.e, a[1] + k0[1] * s.e};
    const Es2 tp = esmm(tm, pd);
    ps = esadd(esadd(esmm(tp, estt(s.l1)), esmm(esmm(tm, ps), estt(s.l0))), q);
    pd = seen >= d ? z4 : esmm(tp, estt(s.l0));
  }
  return out;
}

// .ebxf1(): one time of the exact diffuse filter, the row of eskf() with
// NA where it is not defined.
inline void esxf1(const Esd &s, double yt, const double *v, bool dif, bool done, double *r) {
  const Esv &a = s.a;
  const Es2 &ps = s.ps;
  double q[5] = {a[0], a[1], ps[0], ps[1], ps[3]};
  if (!std::isnan(yt)) {
    // P_* + c2 M M' - g M_*' - M_* g' (see .ebxf1())
    const Esv ms = {ps[0], ps[1]};
    Esv mi = ms, g;
    double c2;
    if (dif) {
      mi = {s.pd[0], s.pd[1]};
      g = {mi[0] * s.f1, mi[1] * s.f1};
      c2 = -s.f2;
    } else {
      g = {ms[0] * s.w, ms[1] * s.w};
      c2 = s.w;
    }
    q[0] = a[0] + g[0] * s.e;
    q[1] = a[1] + g[1] * s.e;
    q[2] = ps[0] + c2 * mi[0] * mi[0] - 2 * g[0] * ms[0];
    q[3] = ps[1] + c2 * mi[0] * mi[1] - g[0] * ms[1] - g[1] * ms[0];
    q[4] = ps[3] + c2 * mi[1] * mi[1] - 2 * g[1] * ms[1];
  }
  r[0] = dif || std::isnan(yt) ? NA : s.e;
  r[1] = dif ? NA : ps[0] + v[0];
  // the level is fixed at an observed time; the slope only after d
  if (!done && std::isnan(yt)) q[0] = q[2] = NA;
  if (!done) q[1] = q[4] = NA;
  for (int j = 0; j < 5; ++j) r[2 + j] = q[j];
}

// .ebxf(): the filter of eskf() from the exact diffuse start, with the
// diffuse log-likelihood.
inline Esk esxf(const std::vector<double> &y, const double *v, bool tr) {
  const std::vector<Esd> st = esdf(y, v, tr);
  const std::size_t n = y.size();
  Esk k;
  k.a.assign((n + 1) * 5, NA);
  k.fl.assign(n * 7, NA);
  const int d = tr ? 2 : 1;
  int seen = 0, m = 0;
  double ld = 0, ll = 0, sv = 0, sf = 0;
  for (std::size_t t = 0; t < n; ++t) {
    const Esd &s = st[t];
    const bool dif = seen < d, ob = !std::isnan(y[t]);
    seen += ob;
    double *r = &k.fl[t * 7];
    esxf1(s, y[t], v, dif, seen >= d, r);
    if (!dif) {
      double *at = &k.a[t * 5];
      at[0] = s.a[0];
      at[1] = s.a[1];
      at[2] = s.ps[0];
      at[3] = s.ps[1];
      at[4] = s.ps[3];
    }
    if (!ob) continue;
    if (dif) {
      ld = ld + (std::log(estpi) + std::log(s.pd[0]));
      continue;
    }
    ++m;
    const double e2 = r[0] * r[0] / r[1];
    ll = ll + (std::log(estpi) + std::log(r[1]) + e2);
    sv = sv + e2;
    sf = sf + std::log(r[1]);
  }
  const double *q = &k.fl[(n - 1) * 7 + 2];
  double *nx = &k.a[n * 5];
  nx[0] = q[0] + q[1];
  nx[1] = q[1];
  nx[2] = q[2] + q[3] + q[3] + q[4] + v[1];
  nx[3] = q[3] + q[4];
  nx[4] = q[4] + v[2];
  k.s2 = sv / m;
  k.ll = -0.5 * (ld + ll);
  k.llc = -0.5 * (ld + m * (std::log(estpi) + 1 + std::log(k.s2)) + sf);
  k.w = d;
  return k;
}

// .ebkfs(): the smoothed states and variances, per time (level, its
// variance, slope, its variance).
inline std::vector<double> eskfs(const std::vector<double> &y, const double *v, bool tr) {
  const std::vector<Esd> st = esdf(y, v, tr);
  const std::size_t n = y.size();
  Esv r0 = {0, 0}, r1 = {0, 0};
  Es2 n0 = {0, 0, 0, 0}, n1 = n0, n2 = n0;
  std::vector<double> sm(n * 4);
  for (std::size_t t = n; t-- > 0;) {
    const Esd &s = st[t];
    const Es2 &l0 = s.l0, &l1 = s.l1;
    r1 = esadd(esadd(Esv{s.e * s.f1, 0}, esmv(estt(l0), r1)), esmv(estt(l1), r0));
    r0 = esadd(Esv{s.e * s.w, 0}, esmv(estt(l0), r0));
    n2 = esadd(esadd(esadd(esadd(Es2{s.f2, 0, 0, 0}, esq3(l0, n2, l0)), esq3(l0, n1, l1)), esq3(l1, estt(n1), l0)),
               esq3(l1, n0, l1));
    n1 = esadd(esadd(Es2{s.f1, 0, 0, 0}, esq3(l0, n1, l0)), esq3(l1, n0, l0));
    n0 = esadd(Es2{s.w, 0, 0, 0}, esq3(l0, n0, l0));
    const Esv m = esadd(esadd(s.a, esmv(s.ps, r0)), esmv(s.pd, r1));
    const Es2 c1 = esmm(s.pd, esmm(n1, s.ps));
    const Es2 vv = essub(essub(essub(essub(s.ps, esmm(s.ps, esmm(n0, s.ps))), estt(c1)), c1), esmm(s.pd, esmm(n2, s.pd)));
    sm[t * 4] = m[0];
    sm[t * 4 + 1] = vv[0];
    sm[t * 4 + 2] = m[1];
    sm[t * 4 + 3] = vv[3];
  }
  return sm;
}

// kalfl() after its checks, from the first value y1 and the start
// variance p0 (NA: exact diffuse): the variances v (estimated when ml),
// the states table st (t, y, pred, predse, resid, filt, fse, smo, sse
// and, for the trend, slope, slse, sslope, ssse), the forecasts fc (h,
// fc, se, lo, hi) h steps ahead at the normal quantile z, the
// log-likelihood ll and w, the diffuse elements counted in the AIC.
struct Kfo {
  std::vector<double> st[13], fc[5];
  double ll = 0;
  int w = 0;
};

inline Kfo kfrun(const std::vector<double> &y, double *v, bool ml, double y1, double p0, bool tr,
                 std::size_t h, double z) {
  if (ml) esml(y, tr, y1, p0, v);
  const Esk k = eskf(y, v, y1, p0, tr);
  const std::vector<double> sm = eskfs(y, v, tr);
  const std::size_t n = y.size();
  auto rt = [](double x) { return std::isnan(x) ? NA : std::sqrt(std::fmax(x, 0.0)); };
  Kfo o;
  for (std::size_t t = 0; t < n; ++t) {
    const double *fl = &k.fl[t * 7], *s = &sm[t * 4];
    const double r[13] = {static_cast<double>(t) + 1, y[t], k.a[t * 5],
                          std::isnan(fl[1]) ? NA : std::sqrt(fl[1]),
                          std::isnan(fl[0]) ? NA : fl[0] / std::sqrt(fl[1]),
                          fl[2], rt(fl[4]), s[0], rt(s[1]), fl[3], rt(fl[6]), s[2], rt(s[3])};
    for (int j = 0; j < 13; ++j) o.st[j].push_back(r[j]);
  }
  double a[5];
  for (int j = 0; j < 5; ++j) a[j] = k.a[n * 5 + j];
  for (std::size_t j = 0; j < h; ++j) {
    const double m = a[0], se = std::sqrt(a[2] + v[0]);
    const double r[5] = {static_cast<double>(j) + 1, m, se, m - z * se, m + z * se};
    for (int i = 0; i < 5; ++i) o.fc[i].push_back(r[i]);
    const double a1 = a[0] + a[1], p11 = a[2] + a[3] + a[3] + a[4] + v[1], p12 = a[3] + a[4];
    a[0] = a1;
    a[2] = p11;
    a[3] = p12;
    a[4] = a[4] + v[2];
  }
  o.ll = k.ll;
  o.w = k.w;
  return o;
}

// The splines. A matrix is column-major, nr x nc.
struct Esm {
  std::vector<double> v;
  std::size_t nr = 0, nc = 0;
  double &at(std::size_t i, std::size_t j) { return v[j * nr + i]; }
  double at(std::size_t i, std::size_t j) const { return v[j * nr + i]; }
};
inline Esm esmat(std::size_t nr, std::size_t nc) {
  Esm m;
  m.nr = nr;
  m.nc = nc;
  m.v.assign(nr * nc, 0.0);
  return m;
}

// .ebbsp(): the cubic B-splines on nseg equal segments of [lo, hi] at x.
inline Esm esbsp(const std::vector<double> &x, double lo, double hi, int nseg) {
  const double dx = (hi - lo) / nseg;
  const std::size_t nk = static_cast<std::size_t>(nseg) + 7, nb = nk - 1, n = x.size();
  std::vector<double> tk(nk);
  for (std::size_t j = 0; j < nk; ++j) tk[j] = lo + (static_cast<double>(j) + 1 - 4) * dx;
  Esm b = esmat(n, nb);
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t iv = static_cast<std::size_t>(std::upper_bound(tk.begin(), tk.end(), x[i]) - tk.begin());
    if (iv >= 1 && iv <= nb) b.at(i, iv - 1) = 1;
  }
  for (std::size_t d = 1; d <= 3; ++d) {
    for (std::size_t j = 0; j + d < nb; ++j) {
      for (std::size_t i = 0; i < n; ++i) {
        b.at(i, j) = (x[i] - tk[j]) / (tk[j + d] - tk[j]) * b.at(i, j) +
                     (tk[j + d + 1] - x[i]) / (tk[j + d + 1] - tk[j + 1]) * b.at(i, j + 1);
      }
    }
  }
  b.nc = static_cast<std::size_t>(nseg) + 3;
  b.v.resize(n * b.nc);
  return b;
}

// .eschol(): the Cholesky factor, passing over a pivot at or below tol
// times the largest diagonal element.
inline Esm eschol(const Esm &a, double tol, std::vector<char> &keep) {
  const std::size_t p = a.nc;
  Esm l = esmat(p, p);
  keep.assign(p, 0);
  double top = -HUGE_VAL;
  for (std::size_t j = 0; j < p; ++j) top = std::fmax(top, a.at(j, j));
  for (std::size_t j = 0; j < p; ++j) {
    long double s0 = 0;
    for (std::size_t k = 0; k < j; ++k) s0 += static_cast<long double>(l.at(j, k)) * l.at(j, k);
    const double s = a.at(j, j) - static_cast<double>(s0);
    if (!(s > tol * top)) continue;
    keep[j] = 1;
    l.at(j, j) = std::sqrt(s);
    for (std::size_t i = j + 1; i < p; ++i) {
      long double t = 0;
      for (std::size_t k = 0; k < j; ++k) t += static_cast<long double>(l.at(i, k)) * l.at(j, k);
      l.at(i, j) = (a.at(i, j) - static_cast<double>(t)) / l.at(j, j);
    }
  }
  return l;
}

// .esfwd(): z with L z = b, the rows not kept 0.
inline std::vector<double> esfwd(const Esm &l, const std::vector<char> &keep, const std::vector<double> &b) {
  std::vector<double> z(b.size(), 0.0);
  for (std::size_t i = 0; i < b.size(); ++i) {
    if (!keep[i]) continue;
    long double s = 0;
    for (std::size_t k = 0; k < i; ++k) s += static_cast<long double>(l.at(i, k)) * z[k];
    z[i] = (b[i] - static_cast<double>(s)) / l.at(i, i);
  }
  return z;
}

// .esxb(): x %*% b by columns.
inline std::vector<double> esxb(const Esm &x, const double *b) {
  std::vector<double> o(x.nr, 0.0);
  for (std::size_t j = 0; j < x.nc; ++j) {
    for (std::size_t i = 0; i < x.nr; ++i) o[i] = o[i] + x.at(i, j) * b[j];
  }
  return o;
}

struct Esf {
  std::vector<double> beta;
  Esm ai;
  double edf = 0, rss = 0, s2 = 0;
};

// .ebpen(): the second-difference penalty D'D of p coefficients.
inline Esm espen(std::size_t p) {
  Esm m = esmat(p, p);
  for (std::size_t r = 0; r + 2 < p; ++r) {
    const double dr[3] = {1, -2, 1};
    for (std::size_t i = 0; i < 3; ++i) {
      kutil::intr(static_cast<double>(3));
      for (std::size_t j = 0; j < 3; ++j) m.at(r + i, r + j) += dr[i] * dr[j];
    }
  }
  return m;
}

// .ebls(): the penalised least-squares fit at lambda (pen null: none);
// false when the basis is singular.
inline bool esls(const Esm &x, const Esm *pen, const std::vector<double> &y, double lambda, Esf &f) {
  const std::size_t p = x.nc, n = x.nr;
  Esm xtx = esmat(p, p);
  for (std::size_t j = 0; j < p; ++j) {
    for (std::size_t k = 0; k <= j; ++k) {
      long double s = 0;
      for (std::size_t i = 0; i < n; ++i) s += static_cast<long double>(x.at(i, j)) * x.at(i, k);
      xtx.at(j, k) = static_cast<double>(s);
      xtx.at(k, j) = xtx.at(j, k);
    }
  }
  Esm a = xtx;
  if (pen != nullptr) {
    for (std::size_t i = 0; i < p * p; ++i) a.v[i] = xtx.v[i] + lambda * pen->v[i];
  }
  std::vector<char> keep;
  const Esm l = eschol(a, 0, keep);
  for (char e : keep) {
    if (!e) return false;
  }
  f.ai = esmat(p, p);
  for (std::size_t col = 0; col < p; ++col) {
    std::vector<double> e(p, 0.0), w(p, 0.0);
    e[col] = 1;
    const std::vector<double> z = esfwd(l, keep, e);
    for (std::size_t i = p; i-- > 0;) {
      long double s = 0;
      for (std::size_t k = i + 1; k < p; ++k) s += static_cast<long double>(l.at(k, i)) * w[k];
      w[i] = (z[i] - static_cast<double>(s)) / l.at(i, i);
    }
    for (std::size_t i = 0; i < p; ++i) f.ai.at(i, col) = w[i];
  }
  std::vector<double> xty(p);
  for (std::size_t j = 0; j < p; ++j) {
    long double s = 0;
    for (std::size_t i = 0; i < n; ++i) s += static_cast<long double>(x.at(i, j)) * y[i];
    xty[j] = static_cast<double>(s);
  }
  f.beta = esxb(f.ai, xty.data());
  const std::vector<double> fit = esxb(x, f.beta.data());
  long double rs = 0, ed = 0;
  for (std::size_t i = 0; i < n; ++i) rs += static_cast<long double>(y[i] - fit[i]) * (y[i] - fit[i]);
  for (std::size_t i = 0; i < p * p; ++i) ed += static_cast<long double>(f.ai.v[i]) * xtx.v[i];
  f.rss = static_cast<double>(rs);
  f.edf = static_cast<double>(ed);
  f.s2 = f.rss / (static_cast<double>(n) - f.edf);
  return true;
}


// The fit of splfit(): lambda NaN takes the value of least GCV on the grid
// 10^(-4 + 0.25 i), i = 0, ..., 48 (.ebgcv()), whose lambda, edf and gcv
// go to g; false when the basis is singular.
inline bool esfit(const Esm &x, const Esm *pen, const std::vector<double> &y, double &lambda,
                  std::vector<double> *g, Esf &f) {
  if (std::isnan(lambda)) {
    const double n = static_cast<double>(y.size());
    std::size_t best = 0;
    for (int i = 0; i < 49; ++i) {
      g[0].push_back(std::pow(10.0, -4 + i * 0.25));
      if (!esls(x, pen, y, g[0].back(), f)) return false;
      g[1].push_back(f.edf);
      g[2].push_back(n * f.rss / ((n - f.edf) * (n - f.edf)));
      if (g[2].back() < g[2][best]) best = static_cast<std::size_t>(i);
    }
    lambda = g[0][best];
  }
  return esls(x, pen, y, lambda, f);
}

// .ebci(): the fit, its standard error and the interval at the rows of x,
// into o (fit, se, lo, hi).
inline void esci(const Esm &x, const Esf &f, double tq, std::vector<double> *o) {
  o[0] = esxb(x, f.beta.data());
  std::vector<double> h(x.nr, 0.0);
  for (std::size_t col = 0; col < x.nc; ++col) {
    const std::vector<double> xa = esxb(x, &f.ai.v[col * f.ai.nr]);
    for (std::size_t i = 0; i < x.nr; ++i) h[i] = h[i] + xa[i] * x.at(i, col);
  }
  for (std::size_t i = 0; i < x.nr; ++i) {
    const double se = std::sqrt(f.s2 * std::fmax(h[i], 0.0));
    o[1].push_back(se);
    o[2].push_back(o[0][i] - tq * se);
    o[3].push_back(o[0][i] + tq * se);
  }
}

// u' V^- u from the factor l of V (.ebqf()).
inline double esqf(const Esm &l, const std::vector<char> &keep, const std::vector<double> &u) {
  const std::vector<double> z = esfwd(l, keep, u);
  long double s = 0;
  for (double e : z) s += static_cast<long double>(e) * e;
  return static_cast<double>(s);
}

// .ebjm(), .ebcmh() and .ebperm() of jdgdsp(), from the judge and stratum
// codes jc and sc (from 0) and the decisions d: per judge the cases nr,
// the decisions o, the expected decisions e and the noise sums vs; the
// generalised Cochran-Mantel-Haenszel statistic q (NA when its df is 0)
// and the permutation p-value pp of nperm permutations of d within
// strata (NA for none), each from a seed of its own drawn from seed, by
// clab_unif() as cunif() draws.
struct Jdm {
  std::vector<double> nr, o, e, vs;
  double q = NA, df = 0, pp = NA;
};

inline Jdm jdcmh(const std::vector<int> &jc, const std::vector<int> &sc, const std::vector<int> &d, std::size_t nj,
                 std::size_t ns, int nperm, double seed) {
  const std::size_t n = jc.size();
  Esm nn = esmat(nj, ns), dd = esmat(nj, ns);
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t a = static_cast<std::size_t>(jc[i]), b = static_cast<std::size_t>(sc[i]);
    nn.at(a, b) += 1;
    if (d[i] == 1) dd.at(a, b) += 1;
  }
  Jdm m;
  std::vector<double> tn(ns, 0.0), td(ns, 0.0), ps(ns);
  m.nr.assign(nj, 0.0);
  m.o.assign(nj, 0.0);
  m.e.resize(nj);
  m.vs.resize(nj);
  for (std::size_t t = 0; t < ns; ++t) {
    for (std::size_t i = 0; i < nj; ++i) {
      tn[t] += nn.at(i, t);
      td[t] += dd.at(i, t);
      m.nr[i] += nn.at(i, t);
      m.o[i] += dd.at(i, t);
    }
    ps[t] = td[t] / tn[t];
  }
  for (std::size_t i = 0; i < nj; ++i) {
    long double a = 0, b = 0;
    for (std::size_t t = 0; t < ns; ++t) {
      a += static_cast<long double>(nn.at(i, t)) * ps[t];
      b += static_cast<long double>(nn.at(i, t)) * ps[t] * (1 - ps[t]);
    }
    m.e[i] = static_cast<double>(a);
    m.vs[i] = static_cast<double>(b);
  }
  Esm v = esmat(nj, nj);
  for (std::size_t t = 0; t < ns; ++t) {
    if (tn[t] < 2 || td[t] == 0 || td[t] == tn[t]) continue;
    const double cs = td[t] * (tn[t] - td[t]) / (tn[t] * tn[t] * (tn[t] - 1));
    for (std::size_t kk = 0; kk < nj; ++kk) {
      kutil::intr(static_cast<double>(nj));
      for (std::size_t i = 0; i < nj; ++i) {
        const double xi = nn.at(i, t), xk = nn.at(kk, t);
        v.at(i, kk) = v.at(i, kk) + cs * ((i == kk ? tn[t] * xi : 0.0) - xi * xk);
      }
    }
  }
  std::vector<char> keep;
  const Esm l = eschol(v, 1e-10, keep);
  for (char k : keep) m.df += k;
  if (m.df == 0) return m;
  std::vector<double> u(nj);
  for (std::size_t i = 0; i < nj; ++i) u[i] = m.o[i] - m.e[i];
  m.q = esqf(l, keep, u);
  if (nperm <= 0) return m;
  std::vector<double> each(static_cast<std::size_t>(nperm)), uu(n);
  clab_unif(seed, nperm, each.data());
  std::vector<std::size_t> o0(n), oo(n);
  for (std::size_t i = 0; i < n; ++i) o0[i] = i;
  std::stable_sort(o0.begin(), o0.end(), [&](std::size_t a, std::size_t b) { return sc[a] < sc[b]; });
  double hit = 0;
  std::vector<int> dp(n);
  for (int r = 0; r < nperm; ++r) {
    clab_unif(std::floor(each[static_cast<std::size_t>(r)] * 4503599627370496.0), static_cast<int>(n), uu.data());
    for (std::size_t i = 0; i < n; ++i) oo[i] = i;
    std::stable_sort(oo.begin(), oo.end(), [&](std::size_t a, std::size_t b) {
      return sc[a] < sc[b] || (sc[a] == sc[b] && uu[a] < uu[b]);
    });
    for (std::size_t i = 0; i < n; ++i) dp[oo[i]] = d[o0[i]];
    std::vector<double> up(nj, 0.0);
    for (std::size_t i = 0; i < n; ++i) up[static_cast<std::size_t>(jc[i])] += dp[i];
    for (std::size_t i = 0; i < nj; ++i) up[i] = up[i] - m.e[i];
    if (esqf(l, keep, up) >= m.q - 1e-9 * (1 + m.q)) hit += 1;
  }
  m.pp = (1 + hit) / (1 + nperm);
  return m;
}

// .eb1st(): the first stage of clssmp(): size 0 (equal) the nc of the ng
// clusters with the smallest u, in frame order; else systematic PPS on the
// sizes ms from the start u[0]. sel from 0, p1 their inclusion chances.
inline void eb1st(int size, const std::vector<double> &ms, double nc, const double *u, std::size_t ng,
                  std::vector<std::size_t> &sel, std::vector<double> &p1) {
  const std::size_t m = static_cast<std::size_t>(nc);
  sel.clear();
  p1.clear();
  if (size == 0) {
    std::vector<std::size_t> o(ng);
    for (std::size_t i = 0; i < ng; ++i) o[i] = i;
    std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return u[a] < u[b]; });
    sel.assign(o.begin(), o.begin() + static_cast<std::ptrdiff_t>(m));
    std::sort(sel.begin(), sel.end());
    p1.assign(m, nc / static_cast<double>(ng));
    return;
  }
  const double t = lsum(ms), k = t / nc, r = u[0] * k;
  std::vector<double> cs(ng);
  long double acc = 0;
  for (std::size_t i = 0; i < ng; ++i) {
    acc += ms[i];
    cs[i] = static_cast<double>(acc);
  }
  for (std::size_t j = 0; j < m; ++j) {
    const double pt = r + static_cast<double>(j) * k;
    // a point rounded up to the total would fall past the last cluster
    const std::size_t i =
        std::min(static_cast<std::size_t>(std::upper_bound(cs.begin(), cs.end(), pt) - cs.begin()), ng - 1);
    sel.push_back(i);
    p1.push_back(nc * ms[i] / t);
  }
}

// .ebhet(): Cochran's heterogeneity statistic of the gaps g of variances
// vv: q, df, p, tau2 (NA without two gaps) and the pooled gap (NA, and df
// 0, without one).
struct Ebh {
  double q = NA, df = 0, p = NA, tau2 = NA, pooled = NA;
};
inline Ebh ebhet(const std::vector<double> &g, const std::vector<double> &vv) {
  Ebh h;
  const std::size_t k = g.size();
  if (k < 1) return h;
  std::vector<double> w, wg, ww, qd;
  for (std::size_t i = 0; i < k; ++i) {
    w.push_back(1 / vv[i]);
    wg.push_back(w[i] * g[i]);
    ww.push_back(w[i] * w[i]);
  }
  const double sw = lsum(w), gb = lsum(wg) / sw;
  for (std::size_t i = 0; i < k; ++i) qd.push_back(w[i] * (g[i] - gb) * (g[i] - gb));
  const double q = lsum(qd), df = static_cast<double>(k) - 1;
  h.df = df;
  h.pooled = gb;
  if (df > 0) {
    h.q = q;
    h.p = clab_pchisq(q, df, 0);
    h.tau2 = std::fmax(0.0, (q - df) / (sw - lsum(ww) / sw));
  }
  return h;
}

// .ebjtab(): each judge's rate with its Wilson limits at z, expected rate,
// effect, its standard error, shrinkage factor and shrunken rate, from the
// counts nr, decisions o, expected e and variances vs; and the spread.
struct Ebj {
  std::vector<double> rate, lo, hi, ex, eff, se, b, shr;
  double tau2 = 0, sdraw = 0, range = 0, rshr = 0;
};
inline Ebj ebjtab(const std::vector<double> &nr, const std::vector<double> &o, const std::vector<double> &e,
                  const std::vector<double> &vs, double z) {
  const std::size_t nj = nr.size();
  Ebj r;
  std::vector<double> vj(nj), e2(nj), sh(nj);
  r.rate.resize(nj);
  r.lo.resize(nj);
  r.hi.resize(nj);
  r.ex.resize(nj);
  r.eff.resize(nj);
  r.se.resize(nj);
  r.b.assign(nj, 1.0);
  r.shr.resize(nj);
  for (std::size_t i = 0; i < nj; ++i) {
    const double m = nr[i], q = o[i] / m;
    const double mid = q + z * z / (2 * m), half = z * std::sqrt(q * (1 - q) / m + z * z / (4 * m * m));
    r.rate[i] = q;
    r.lo[i] = (mid - half) / (1 + z * z / m);
    r.hi[i] = (mid + half) / (1 + z * z / m);
    r.ex[i] = e[i] / m;
    r.eff[i] = (o[i] - e[i]) / m;
    vj[i] = vs[i] / (m * m);
    r.se[i] = std::sqrt(vj[i]);
    e2[i] = r.eff[i] * r.eff[i];
  }
  const double dn = static_cast<double>(nj);
  r.tau2 = std::fmax(0.0, lsum(e2) / dn - lsum(vj) / dn);
  for (std::size_t i = 0; i < nj; ++i) {
    if (vj[i] + r.tau2 > 0) r.b[i] = vj[i] / (vj[i] + r.tau2);
    sh[i] = (1 - r.b[i]) * r.eff[i];
    r.shr[i] = e[i] / nr[i] + sh[i];
  }
  r.sdraw = std::sqrt(lsum(e2) / dn);
  r.range = *std::max_element(r.eff.begin(), r.eff.end()) - *std::min_element(r.eff.begin(), r.eff.end());
  r.rshr = *std::max_element(sh.begin(), sh.end()) - *std::min_element(sh.begin(), sh.end());
  return r;
}

// .ebgap(): each judge's rates in the two groups (gc 0 and 1; jc from 0),
// NA without cases, the gap r2 - r1 and its standard error, and Cochran's
// test of the gaps with a positive variance.
struct Ebg {
  std::vector<double> n1, n2, r1, r2, gap, se;
  Ebh test;
};
template <class D>
inline Ebg ebgap(const std::vector<int> &jc, const std::vector<int> &gc, const std::vector<D> &d, std::size_t nj) {
  Ebg r;
  std::vector<double> x1(nj, 0.0), x2(nj, 0.0), gk, vk;
  r.n1.assign(nj, 0.0);
  r.n2.assign(nj, 0.0);
  r.r1.resize(nj);
  r.r2.resize(nj);
  r.gap.resize(nj);
  r.se.resize(nj);
  for (std::size_t i = 0; i < jc.size(); ++i) {
    const std::size_t k = static_cast<std::size_t>(jc[i]);
    if (gc[i] == 0) {
      r.n1[k] += 1;
      x1[k] += d[i] == 1;
    } else {
      r.n2[k] += 1;
      x2[k] += d[i] == 1;
    }
  }
  for (std::size_t i = 0; i < nj; ++i) {
    const double a = r.n1[i] == 0 ? NA : x1[i] / r.n1[i], b = r.n2[i] == 0 ? NA : x2[i] / r.n2[i];
    const bool na = std::isnan(a) || std::isnan(b);
    const double vv = na ? NA : a * (1 - a) / r.n1[i] + b * (1 - b) / r.n2[i];
    r.r1[i] = a;
    r.r2[i] = b;
    r.gap[i] = na ? NA : b - a;
    r.se[i] = std::isnan(vv) ? NA : std::sqrt(vv);
    if (!std::isnan(vv) && vv > 0) {
      gk.push_back(r.gap[i]);
      vk.push_back(vv);
    }
  }
  r.test = ebhet(gk, vk);
  return r;
}

}  // namespace estk

#endif
