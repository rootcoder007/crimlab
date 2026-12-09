// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// hwfc(): Holt-Winters filtering and forecasts, shared by the R package
// (src/rk.cpp) and the command line (cli/jops.inc), in R's order of
// operations (sum() and mean() of R in long double).
#ifndef CLAB_HWF_H
#define CLAB_HWF_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "crimlab.h"
#include "svk.h"

namespace hwf {

using V = std::vector<double>;

// mean() of R: a long double sum over n, then the mean of the residuals.
inline double mean(const V &x) {
  const long double n = static_cast<long double>(x.size());
  long double s = 0;
  for (double e : x) s += e;
  s /= n;
  if (std::isfinite(static_cast<double>(s))) {
    long double t = 0;
    for (double e : x) t += e - s;
    s += t / n;
  }
  return static_cast<double>(s);
}

// var() of R: the mean as above, then the squares summed in long double.
inline double var(const V &x) {
  const double m = mean(x);
  long double s = 0;
  for (double e : x) s += static_cast<long double>(e - m) * (e - m);
  return static_cast<double>(s / static_cast<long double>(x.size() - 1));
}

// quantile(type = 7) of sorted v.
inline double q7(const V &v, double p) {
  const double n = static_cast<double>(v.size());
  const double ix = 1 + std::max(n - 1, 0.0) * p, lo = std::floor(ix), hi = std::ceil(ix);
  double q = v[static_cast<std::size_t>(lo) - 1];
  const double xh = v[static_cast<std::size_t>(hi) - 1];
  if (ix > lo && xh != q) {
    const double h = ix - lo;
    q = (1 - h) * q + h * xh;
  }
  return q;
}

struct Hws {
  double l = 0, b = 0;
  V s;
};

// .hwstart(): start values of stats::HoltWinters(), the decomposition of
// the first two periods; the level and trend from the line through the
// moving average.
inline Hws hwstart(const V &y, int f, bool mult) {
  const int l = 2 * f;
  V w;
  if (f % 2 == 0) {
    w.push_back(0.5 / f);
    for (int i = 0; i < f - 1; ++i) w.push_back(1.0 / f);
    w.push_back(0.5 / f);
  } else {
    for (int i = 0; i < f; ++i) w.push_back(1.0 / f);
  }
  const int nf = static_cast<int>(w.size()), o = nf / 2;
  V tr(static_cast<std::size_t>(l), 0.0);
  std::vector<char> ok(static_cast<std::size_t>(l), 0);
  for (int i = 0; i < l; ++i) {
    if (i + o - (nf - 1) < 0 || i + o >= l) continue;
    long double z = 0;
    for (int j = 0; j < nf; ++j) z += static_cast<long double>(w[static_cast<std::size_t>(j)]) * y[static_cast<std::size_t>(i + o - j)];
    tr[static_cast<std::size_t>(i)] = static_cast<double>(z);
    ok[static_cast<std::size_t>(i)] = 1;
  }
  Hws h;
  V fig(static_cast<std::size_t>(f));
  for (int i = 0; i < f; ++i) {
    V v;
    for (int k : {i, i + f}) {
      if (ok[static_cast<std::size_t>(k)]) {
        const double t = tr[static_cast<std::size_t>(k)], x = y[static_cast<std::size_t>(k)];
        v.push_back(mult ? x / t : x - t);
      }
    }
    fig[static_cast<std::size_t>(i)] = v.empty() ? NAN : mean(v);
  }
  const double mf = mean(fig);
  for (double &v : fig) v = mult ? v / mf : v - mf;
  V d, k;
  for (int i = 0; i < l; ++i) {
    if (ok[static_cast<std::size_t>(i)]) {
      d.push_back(tr[static_cast<std::size_t>(i)]);
      k.push_back(static_cast<double>(d.size()));
    }
  }
  const double mk = mean(k), md = mean(d);
  long double sxy = 0, sxx = 0;
  for (std::size_t i = 0; i < d.size(); ++i) {
    sxy += static_cast<long double>(k[i] - mk) * (d[i] - md);
    const double e = k[i] - mk;
    sxx += static_cast<long double>(e) * e;
  }
  h.b = static_cast<double>(sxy) / static_cast<double>(sxx);
  h.l = md - h.b * mk;
  h.s = fig;
  return h;
}

struct Hwr {
  V fit, res, s;
  double sse = 0, a = 0, b = 0;
};

// .hwrun(): the recursion of stats' C_HoltWinters from t = f + 1: one-step
// forecasts, errors, SSE and the final level, trend and seasons.
inline Hwr hwrun(const V &y, int f, const double *p, const Hws &st, bool mult, bool trend) {
  const int n = static_cast<int>(y.size());
  const double a = p[0], bt = p[1], g = p[2];
  double lv = st.l, b = trend ? st.b : 0;
  V s(static_cast<std::size_t>(n), 0.0);
  for (int i = 0; i < f; ++i) s[static_cast<std::size_t>(i)] = st.s[static_cast<std::size_t>(i)];
  Hwr r;
  for (int t = f; t < n; ++t) {
    const double sm = s[static_cast<std::size_t>(t - f)], yt = y[static_cast<std::size_t>(t)];
    r.fit.push_back(mult ? (lv + b) * sm : lv + b + sm);
    const double l1 = mult ? a * (yt / sm) + (1 - a) * (lv + b) : a * (yt - sm) + (1 - a) * (lv + b);
    if (trend) b = bt * (l1 - lv) + (1 - bt) * b;
    s[static_cast<std::size_t>(t)] = mult ? g * (yt / l1) + (1 - g) * sm : g * (yt - l1) + (1 - g) * sm;
    lv = l1;
  }
  long double ss = 0;
  for (int t = f; t < n; ++t) {
    const double e = y[static_cast<std::size_t>(t)] - r.fit[static_cast<std::size_t>(t - f)];
    r.res.push_back(e);
    ss += static_cast<long double>(e) * e;
  }
  r.sse = static_cast<double>(ss);
  r.a = lv;
  r.b = b;
  r.s.assign(s.end() - f, s.end());
  return r;
}

struct Nm {
  V par;
  double val = 0;
  bool conv = true;
};

// .nmin(): Nelder-Mead minimisation of f from z0 (unit steps),
// deterministic; the vertices ordered as order() orders them (stable,
// NaN last).
template <class F>
Nm nmin(F f, V z0, double tol = 1e-10, int maxf = 2000) {
  const std::size_t k = z0.size();
  std::vector<V> sx(k + 1, z0);
  for (std::size_t i = 0; i < k; ++i) sx[i + 1][i] += 1;
  V fv(k + 1);
  for (std::size_t i = 0; i <= k; ++i) fv[i] = f(sx[i]);
  int ne = static_cast<int>(k) + 1;
  for (;;) {
    std::vector<std::size_t> o(k + 1);
    for (std::size_t i = 0; i <= k; ++i) o[i] = i;
    std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) {
      return !std::isnan(fv[a]) && (std::isnan(fv[b]) || fv[a] < fv[b]);
    });
    std::vector<V> s2(k + 1);
    V f2(k + 1);
    for (std::size_t i = 0; i <= k; ++i) {
      s2[i] = sx[o[i]];
      f2[i] = fv[o[i]];
    }
    sx = s2;
    fv = f2;
    if (std::fabs(fv[k] - fv[0]) <= tol * (std::fabs(fv[0]) + tol)) return {sx[0], fv[0], true};
    if (ne >= maxf) return {sx[0], fv[0], false};
    V cen(k, 0.0), xr(k), xe(k), xc(k);
    for (std::size_t j = 0; j < k; ++j) {
      long double sm = 0;
      for (std::size_t i = 0; i < k; ++i) sm += sx[i][j];
      cen[j] = static_cast<double>(sm / static_cast<long double>(k));
      xr[j] = cen[j] + (cen[j] - sx[k][j]);
    }
    const double fr = f(xr);
    ++ne;
    if (fr < fv[0]) {
      for (std::size_t j = 0; j < k; ++j) xe[j] = cen[j] + 2 * (cen[j] - sx[k][j]);
      const double fe = f(xe);
      ++ne;
      if (fe < fr) {
        sx[k] = xe;
        fv[k] = fe;
      } else {
        sx[k] = xr;
        fv[k] = fr;
      }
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
        ne += static_cast<int>(k);
      }
    }
  }
}

struct Fit {
  double p[3] = {0.3, 0.1, 0.1};
  bool conv = true;
  Hwr r;
  double s2 = 0;
  V hh, fit, lo, hi;
};

// hwfc() from its checked arguments: p the parameters (fixed where fr is
// false; beta fixed at 0 without a trend), h steps ahead at level, the
// limits of the multiplicative form from nsim paths drawn from g.
inline Fit run(const V &y, int f, const double *p0, const bool *fr0, bool mult, bool trend, int h, double lv,
               int nsim, svk::rng &g) {
  Fit o;
  bool fr[3];
  for (int i = 0; i < 3; ++i) {
    o.p[i] = p0[i];
    fr[i] = fr0[i];
  }
  double *p = o.p;
  if (!trend) {
    fr[1] = false;
    p[1] = 0;
  }
  const Hws st = hwstart(y, f, mult);
  V z0;
  for (int i = 0; i < 3; ++i) {
    if (fr[i]) z0.push_back(std::log(p[i] / (1 - p[i])));
  }
  if (!z0.empty()) {
    auto obj = [&](const V &z) {
      double q[3] = {p[0], p[1], p[2]};
      std::size_t k = 0;
      for (int i = 0; i < 3; ++i) {
        if (fr[i]) q[i] = 1 / (1 + std::exp(-z[k++]));
      }
      return hwrun(y, f, q, st, mult, trend).sse;
    };
    const Nm m = nmin(obj, z0);
    std::size_t k = 0;
    for (int i = 0; i < 3; ++i) {
      if (fr[i]) p[i] = 1 / (1 + std::exp(-m.par[k++]));
    }
    o.conv = m.conv;
  }
  o.r = hwrun(y, f, p, st, mult, trend);
  const Hwr &r = o.r;
  o.s2 = var(r.res);
  const double z = clab_qnorm((1 + lv) / 2);
  V qlo, qhi;
  if (mult) {
    // .hwsim(): paths of the recursion with normal errors, path by path
    const std::size_t ni = static_cast<std::size_t>(nsim), hk = static_cast<std::size_t>(h);
    V zz(ni * hk);
    for (double &x : zz) x = g.norm();
    std::vector<V> ys(hk, V(ni));
    const double sg = std::sqrt(o.s2);
    for (std::size_t j = 0; j < ni; ++j) {
      double l0 = r.a, b0 = r.b;
      V sv = r.s;
      for (std::size_t k = 0; k < hk; ++k) {
        const std::size_t i = k % static_cast<std::size_t>(f);
        const double sm = sv[i];
        const double yy = (l0 + b0) * sm + sg * zz[j * hk + k];
        ys[k][j] = yy;
        const double l1 = p[0] * (yy / sm) + (1 - p[0]) * (l0 + b0);
        if (trend) b0 = p[1] * (l1 - l0) + (1 - p[1]) * b0;
        sv[i] = p[2] * (yy / l1) + (1 - p[2]) * sm;
        l0 = l1;
      }
    }
    const double aq = (1 - lv) / 2;
    for (std::size_t k = 0; k < hk; ++k) {
      std::sort(ys[k].begin(), ys[k].end());
      qlo.push_back(q7(ys[k], aq));
      qhi.push_back(q7(ys[k], 1 - aq));
    }
  }
  for (int k = 1; k <= h; ++k) {
    const double sv = r.s[static_cast<std::size_t>((k - 1) % f)];
    double ft = r.a + (trend ? k * r.b : 0);
    ft = mult ? ft * sv : ft + sv;
    const std::size_t i = static_cast<std::size_t>(k - 1);
    o.hh.push_back(k);
    o.fit.push_back(ft);
    if (mult) {
      o.lo.push_back(qlo[i]);
      o.hi.push_back(qhi[i]);
      continue;
    }
    long double sm = 0;
    for (int j = 1; j <= k - 1; ++j) {
      const double ps = p[0] * (1 + j * p[1]) + (j % f == 0 ? 1 : 0) * p[2] * (1 - p[0]);
      sm += static_cast<long double>(ps) * ps;
    }
    const double v = o.s2 * (1 + (k > 1 ? static_cast<double>(sm) : 0));
    o.lo.push_back(ft - z * std::sqrt(v));
    o.hi.push_back(ft + z * std::sqrt(v));
  }
  return o;
}

}  // namespace hwf

#endif
