// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The helpers of R/jdg2.R (decisions against rules), shared by the R
// package (src/rk.cpp) and the command line (cli/jjdg2.inc).
#ifndef CLAB_JD2_H
#define CLAB_JD2_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "crimlab.h"
#include "kutil.h"

namespace jdg {

using Dvec = std::vector<double>;

// cunif(n, seed).
inline Dvec unif(std::size_t n, double seed) {
  Dvec u(n);
  if (n) clab_unif(seed, static_cast<int>(n), u.data());
  return u;
}
inline Dvec each(std::size_t n, double seed) {
  Dvec u = unif(n, seed);
  for (double &x : u) x = std::floor(x * 4503599627370496.0);
  return u;
}

// .j2bins(): bins 1..nb of x, ceiling(nb F(x)), equal values together.
inline std::vector<int> bins(const Dvec &x, const Dvec &w, int nb) {
  const std::size_t n = x.size();
  Dvec u(x);
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  Dvec cw(u.size(), 0.0);
  std::vector<std::size_t> k(n);
  for (std::size_t i = 0; i < n; ++i) {
    k[i] = static_cast<std::size_t>(std::lower_bound(u.begin(), u.end(), x[i]) - u.begin());
    cw[k[i]] += w[i];
  }
  for (std::size_t j = 1; j < cw.size(); ++j) cw[j] += cw[j - 1];
  std::vector<int> b(n);
  const double tot = cw.empty() ? 0 : cw.back();
  for (std::size_t i = 0; i < n; ++i) {
    const double v = std::ceil(nb * cw[k[i]] / tot - 1e-9);
    b[i] = static_cast<int>(std::fmin(nb, std::fmax(1.0, v)));
  }
  return b;
}

// .j2len(): leniency groups of decision-makers within cells (codes from
// 1); 0 for none. bad: the cells (from 1) without groups.
inline void len(const std::vector<int> &dm, const Dvec &rel, const std::vector<int> &cell, const Dvec &w, int q,
                int minj, std::vector<int> &g, std::vector<int> &bad) {
  const std::size_t n = dm.size();
  long long nd = 0;
  for (int d : dm) nd = std::max<long long>(nd, d);
  std::vector<long long> u(n);
  for (std::size_t i = 0; i < n; ++i) u[i] = (cell[i] - 1) * nd + dm[i];
  std::vector<long long> uc(u);
  std::sort(uc.begin(), uc.end());
  uc.erase(std::unique(uc.begin(), uc.end()), uc.end());
  Dvec ws(uc.size(), 0), rs(uc.size(), 0);
  std::vector<std::size_t> k(n);
  for (std::size_t i = 0; i < n; ++i) {
    k[i] = static_cast<std::size_t>(std::lower_bound(uc.begin(), uc.end(), u[i]) - uc.begin());
    ws[k[i]] += w[i];
    rs[k[i]] += w[i] * rel[i];
  }
  std::vector<int> gu(uc.size(), 0);
  bad.clear();
  std::size_t a = 0;
  while (a < uc.size()) {
    const long long cc = (uc[a] - 1) / nd;
    std::size_t b = a;
    std::vector<std::size_t> ii;
    while (b < uc.size() && (uc[b] - 1) / nd == cc) {
      if (ws[b] > 0) ii.push_back(b);
      ++b;
    }
    if (static_cast<int>(ii.size()) < minj) {
      bad.push_back(static_cast<int>(cc + 1));
    } else {
      std::stable_sort(ii.begin(), ii.end(), [&](std::size_t x, std::size_t y) {
        const double rx = rs[x] / ws[x], ry = rs[y] / ws[y];
        if (rx != ry) return rx > ry;
        return (uc[x] - 1) % nd < (uc[y] - 1) % nd;
      });
      const double J = static_cast<double>(ii.size());
      for (std::size_t p = 0; p < ii.size(); ++p) gu[ii[p]] = static_cast<int>(std::ceil(q * (p + 1.0) / J - 1e-9));
    }
    a = b;
  }
  g.assign(n, 0);
  for (std::size_t i = 0; i < n; ++i) g[i] = gu[k[i]];
}

// .j2at(), .j2inv(), .j2last() on knots (xs, ys).
inline double at(const Dvec &xs, const Dvec &ys, double x) {
  const std::size_t n = xs.size();
  if (std::isnan(x) || x < xs[0] - 1e-12 || x > xs[n - 1] + 1e-12) return NAN;
  x = std::fmin(std::fmax(x, xs[0]), xs[n - 1]);
  // findInterval(x, xs, rightmost.closed = TRUE)
  std::size_t j = static_cast<std::size_t>(std::upper_bound(xs.begin(), xs.end(), x) - xs.begin());
  if (j == n && x == xs[n - 1]) {
    j = n - 1;
    while (j > 1 && xs[j - 1] == x) --j;
  }
  if (j >= n) return ys[n - 1];
  return ys[j - 1] + (ys[j] - ys[j - 1]) * (x - xs[j - 1]) / (xs[j] - xs[j - 1]);
}
inline double inv(const Dvec &xs, const Dvec &ys, double v, bool down) {
  std::size_t j = 0;
  for (; j < ys.size(); ++j) {
    if (down ? ys[j] <= v + 1e-12 : ys[j] >= v - 1e-12) break;
  }
  if (j == ys.size()) return NAN;
  if (j == 0) return xs[0];
  const double d = ys[j] - ys[j - 1];
  const double f = d == 0 ? 1.0 : std::fmin(1.0, std::fmax(0.0, (v - ys[j - 1]) / d));
  return xs[j - 1] + f * (xs[j] - xs[j - 1]);
}
inline double last(const Dvec &xs, const Dvec &ys, double v) {
  if (ys.empty() || !(ys[0] <= v + 1e-12)) return NAN;
  std::size_t k = 0;
  for (std::size_t j = 0; j < ys.size(); ++j) {
    if (ys[j] <= v + 1e-12) k = j;
  }
  if (k == xs.size() - 1) return xs[k];
  return xs[k] + (xs[k + 1] - xs[k]) * (v - ys[k]) / (ys[k + 1] - ys[k]);
}

// .j2ci(): type-7 percentile limits of the finite values.
inline void ci(Dvec v, double level, double &lo, double &hi) {
  Dvec f;
  for (double x : v) {
    if (std::isfinite(x)) f.push_back(x);
  }
  if (f.size() < 2) {
    lo = hi = NAN;
    return;
  }
  std::sort(f.begin(), f.end());
  auto q = [&f](double p) {
    const double idx = 1 + (f.size() - 1) * p;
    const double l = std::floor(idx);
    const double h = idx - l;
    const double a = f[static_cast<std::size_t>(l) - 1];
    const double b = f[static_cast<std::size_t>(std::ceil(idx)) - 1];
    return h > 0 && b != a ? (1 - h) * a + h * b : a;
  };
  const double al = (1 - level) / 2;
  lo = q(al);
  hi = q(1 - al);
}

// .j2bw(): the replicate weights of the bootstrap of decision-makers
// (codes dm from 1) within cells, one vector per draw: .j2unit(), then
// .j2bc() on the stream of each draw.
inline std::vector<Dvec> bw(const std::vector<int> &dm, const std::vector<int> &cell, const Dvec &w, double nboot,
                            double seed) {
  const std::size_t n = dm.size();
  std::vector<Dvec> o;
  long long nd = 0;
  for (int d : dm) nd = std::max<long long>(nd, d);
  std::vector<long long> u(n);
  for (std::size_t i = 0; i < n; ++i) u[i] = (cell[i] - 1) * nd + dm[i];
  std::vector<long long> uc(u);
  std::sort(uc.begin(), uc.end());
  uc.erase(std::unique(uc.begin(), uc.end()), uc.end());
  std::vector<std::size_t> unit(n);
  for (std::size_t i = 0; i < n; ++i) {
    unit[i] = static_cast<std::size_t>(std::lower_bound(uc.begin(), uc.end(), u[i]) - uc.begin());
  }
  for (double e : each(static_cast<std::size_t>(nboot), seed)) {
    const Dvec uu = unif(uc.size(), e);
    std::vector<double> cnt(uc.size(), 0);
    std::size_t a = 0, pos = 0;
    while (a < uc.size()) {
      std::size_t b = a;
      while (b < uc.size() && (uc[b] - 1) / nd == (uc[a] - 1) / nd) ++b;
      const std::size_t gs = b - a;
      for (std::size_t t = 0; t < gs; ++t) {
        const double d = std::fmin(static_cast<double>(gs), std::floor(uu[pos + t] * gs) + 1);
        cnt[a + static_cast<std::size_t>(d) - 1] += 1;
      }
      pos += gs;
      a = b;
    }
    Dvec wb(n);
    for (std::size_t i = 0; i < n; ++i) wb[i] = w[i] * cnt[unit[i]];
    o.push_back(wb);
  }
  return o;
}

// mean(x) as R computes it: a long double sum, then the mean of the
// residuals added back.
inline double rmean(const Dvec &x) {
  const long double n = static_cast<long double>(x.size());
  long double s = 0;
  for (double v : x) s += v;
  s /= n;
  if (std::isfinite(static_cast<double>(s))) {
    long double t = 0;
    for (double v : x) t += v - s;
    s += t / n;
  }
  return static_cast<double>(s);
}

// .j2f(): the F statistic of x on the groups g (codes; any order).
inline double fstat(const Dvec &x, const std::vector<int> &g) {
  const std::size_t n = x.size();
  std::vector<int> u(g);
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  const std::size_t ng = u.size();
  Dvec s(ng, 0), m(ng, 0);
  std::vector<std::size_t> k(n);
  for (std::size_t i = 0; i < n; ++i) {
    k[i] = static_cast<std::size_t>(std::lower_bound(u.begin(), u.end(), g[i]) - u.begin());
    s[k[i]] += x[i];
    m[k[i]] += 1;
  }
  const double mean = rmean(x);
  Dvec gm(ng);
  for (std::size_t j = 0; j < ng; ++j) gm[j] = s[j] / m[j];
  long double ssb = 0, ssw = 0;
  for (std::size_t j = 0; j < ng; ++j) ssb += static_cast<long double>(m[j]) * (static_cast<long double>(gm[j] - mean) * (gm[j] - mean));
  for (std::size_t i = 0; i < n; ++i) {
    const double d = x[i] - gm[k[i]];
    ssw += static_cast<long double>(d) * d;
  }
  return (static_cast<double>(ssb) / (ng - 1.0)) / (static_cast<double>(ssw) / (n - static_cast<double>(ng)));
}

// .j2tie(): the least value that ties with or exceeds f.
inline double tie(double f) { return std::isfinite(f) ? f - 1e-9 * (1 + f) : f; }

// .j2pk(): P(K > t) for Kolmogorov's distribution (Marsaglia, Tsang and
// Wang 2003).
inline double pkol(double t) {
  constexpr double pi = 3.14159265358979323846;
  if (t <= 0) return 1;
  long double s = 0;
  if (t < 1) {
    const double z = -(pi * pi / 8) / (t * t);
    for (int k = 1; k <= 100; ++k) s += std::exp((2.0 * k - 1) * (2.0 * k - 1) * z);
    return 1 - std::sqrt(2 * pi) / t * static_cast<double>(s);
  }
  for (int k = 1; k <= 100; ++k) s += static_cast<long double>(k % 2 ? 1.0 : -1.0) * std::exp((-2.0 * k * k) * (t * t));
  return 2 * static_cast<double>(s);
}

// .j2ks(): one-sample Kolmogorov-Smirnov statistic of p against the
// uniform, its asymptotic p-value and the count.
inline void ks(Dvec s, double o[3]) {
  o[0] = o[1] = NAN;
  o[2] = 0;
  if (s.empty()) return;
  std::sort(s.begin(), s.end());
  const double mm = static_cast<double>(s.size());
  double d = -INFINITY;
  for (std::size_t j = 0; j < s.size(); ++j) d = std::fmax(d, std::fmax((j + 1) / mm - s[j], s[j] - j / mm));
  o[0] = d;
  o[1] = pkol(std::sqrt(mm) * d);
  o[2] = mm;
}

// .j2bal() and .j2mcp(): the cells' F statistics and permutation
// p-values, groups gc (0: none) and cells cell (codes from 1); rows of the
// cells tested, in cell order.
struct Bal {
  std::vector<int> cell, ex;
  Dvec n, g, f, p, np;
  double ks[3];
  double hist[10];
  double nskip = 0;
};
inline Bal bal(const Dvec &x, const std::vector<int> &gc, const std::vector<int> &cell, double np, double sd) {
  const std::size_t m = x.size();
  std::vector<int> cs;
  for (std::size_t j = 0; j < m; ++j) {
    if (gc[j]) cs.push_back(cell[j]);
  }
  std::sort(cs.begin(), cs.end());
  cs.erase(std::unique(cs.begin(), cs.end()), cs.end());
  Bal a;
  std::vector<int> mc;
  for (int cc : cs) {
    Dvec xi;
    std::vector<int> gi;
    for (std::size_t j = 0; j < m; ++j) {
      if (gc[j] && cell[j] == cc) {
        xi.push_back(x[j]);
        gi.push_back(gc[j]);
      }
    }
    std::vector<int> u(gi);
    std::sort(u.begin(), u.end());
    u.erase(std::unique(u.begin(), u.end()), u.end());
    const std::size_t ng = u.size();
    const double f = ng >= 2 && xi.size() > ng ? fstat(xi, gi) : NAN;
    long double sl = 0;
    for (int g : u) sl += std::lgamma(static_cast<double>(std::count(gi.begin(), gi.end(), g)) + 1.0);
    const double la = std::lgamma(xi.size() + 1.0) - static_cast<double>(sl);
    const bool ex = !std::isnan(f) && la <= std::log(np) + 1e-9;
    double p = NAN;
    if (ex) {
      std::vector<int> b(gi);
      std::sort(b.begin(), b.end());
      double hit = 0, tot = 0;
      do {
        tot += 1;
        if (fstat(xi, b) >= tie(f)) hit += 1;
      } while (std::next_permutation(b.begin(), b.end()));
      p = hit / tot;
    } else if (!std::isnan(f)) {
      mc.push_back(cc);
    }
    a.cell.push_back(cc);
    a.n.push_back(static_cast<double>(xi.size()));
    a.g.push_back(static_cast<double>(ng));
    a.f.push_back(f);
    a.p.push_back(p);
    a.ex.push_back(ex);
    a.np.push_back(ex ? std::nearbyint(std::exp(la)) : np);
  }
  auto row = [&a](int cc) {
    return static_cast<std::size_t>(std::find(a.cell.begin(), a.cell.end(), cc) - a.cell.begin());
  };
  if (!mc.empty()) {
    std::vector<std::size_t> ii;
    for (std::size_t j = 0; j < m; ++j) {
      if (gc[j] && std::find(mc.begin(), mc.end(), cell[j]) != mc.end()) ii.push_back(j);
    }
    std::vector<std::size_t> o0(ii.size());
    for (std::size_t t = 0; t < ii.size(); ++t) o0[t] = t;
    std::stable_sort(o0.begin(), o0.end(), [&](std::size_t p, std::size_t q) { return cell[ii[p]] < cell[ii[q]]; });
    Dvec hit(mc.size(), 0);
    for (double e : each(static_cast<std::size_t>(np), sd)) {
      kutil::intr(static_cast<double>(ii.size()) * (20 + mc.size()));
      const Dvec u = unif(ii.size(), e);
      std::vector<std::size_t> o(ii.size());
      for (std::size_t t = 0; t < ii.size(); ++t) o[t] = t;
      std::stable_sort(o.begin(), o.end(), [&](std::size_t p, std::size_t q) {
        if (cell[ii[p]] != cell[ii[q]]) return cell[ii[p]] < cell[ii[q]];
        return u[p] < u[q];
      });
      std::vector<int> gp(ii.size());
      for (std::size_t t = 0; t < ii.size(); ++t) gp[o[t]] = gc[ii[o0[t]]];
      for (std::size_t q = 0; q < mc.size(); ++q) {
        Dvec xi;
        std::vector<int> gi;
        for (std::size_t t = 0; t < ii.size(); ++t) {
          if (cell[ii[t]] == mc[q]) {
            xi.push_back(x[ii[t]]);
            gi.push_back(gp[t]);
          }
        }
        const double fb = fstat(xi, gi);
        if (!std::isnan(fb) && fb >= tie(a.f[row(mc[q])])) hit[q] += 1;
      }
    }
    for (std::size_t q = 0; q < mc.size(); ++q) a.p[row(mc[q])] = (1 + hit[q]) / (1 + np);
  }
  Bal o;
  for (std::size_t r = 0; r < a.cell.size(); ++r) {
    if (std::isnan(a.f[r])) continue;
    o.cell.push_back(a.cell[r]);
    o.n.push_back(a.n[r]);
    o.g.push_back(a.g[r]);
    o.f.push_back(a.f[r]);
    o.p.push_back(a.p[r]);
    o.ex.push_back(a.ex[r]);
    o.np.push_back(a.np[r]);
  }
  ks(o.p, o.ks);
  for (double &h : o.hist) h = 0;
  for (double p : o.p) o.hist[static_cast<int>(std::fmax(1.0, std::fmin(10.0, std::ceil(10 * p - 1e-12)))) - 1] += 1;
  o.nskip = static_cast<double>(cs.size() - o.cell.size());
  return o;
}

// .j2bud(): the bins of v and the budget of each, max(0, rho_b N_b - Q_b).
struct Bud {
  std::vector<int> b;
  Dvec bud;
};
inline Bud budget(const Dvec &w, const Dvec &rel, const Dvec &v, int nb, const Dvec &rmax, const std::vector<char> &rg) {
  Bud B;
  const std::size_t m = static_cast<std::size_t>(nb);
  B.b = bins(v, w, nb);
  Dvec n(m, 0), q(m, 0), gn(m, 0), gr(m, 0);
  for (std::size_t i = 0; i < w.size(); ++i) {
    const std::size_t k = static_cast<std::size_t>(B.b[i] - 1);
    n[k] += w[i];
    q[k] += w[i] * rel[i];
    if (!rg.empty()) {
      gn[k] += w[i] * rg[i];
      gr[k] += w[i] * rel[i] * rg[i];
    }
  }
  B.bud.assign(m, 0);
  for (std::size_t k = 0; k < m; ++k) {
    double cap = q[k];
    if (!rmax.empty()) {
      cap = rmax[k] * n[k];
    } else if (!rg.empty()) {
      const double r = gr[k] / gn[k];
      cap = std::isfinite(r) ? r * n[k] : q[k];
    }
    B.bud[k] = std::fmax(0.0, cap - q[k]);
  }
  return B;
}

// .j2con(): the contribution of each case (0 outside e) at factor a, the
// detained of e taking their bin's budget in ascending order of (sc, v);
// the budget used is cumsum()'s, a long double sum per bin.
inline Dvec contrib(const Dvec &w, const Dvec &rel, const Dvec &y, const Dvec &v, const Dvec &sc, double a, const Bud &B,
                    const std::vector<char> &e) {
  const std::size_t n = w.size();
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; ++i) o[i] = i;
  kutil::intr(static_cast<double>(n) * 20);  // called once a replicate
  std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t z) {
    if (sc[x] != sc[z]) return sc[x] < sc[z];
    return v[x] < v[z];
  });
  std::vector<long double> used(B.bud.size(), 0);
  Dvec con(n, 0);
  for (std::size_t i : o) {
    const double wd = rel[i] == 0 && e[i] ? w[i] : 0;
    const std::size_t k = static_cast<std::size_t>(B.b[i] - 1);
    used[k] += wd;
    const double cw = static_cast<double>(used[k]);
    if (!e[i]) continue;
    if (rel[i] != 0) {
      con[i] = w[i] * y[i];
      continue;
    }
    const double tk = std::fmin(wd, std::fmax(0.0, B.bud[k] - (cw - wd)));
    const double hi = std::isinf(a) ? 1.0 : std::fmin(1.0, a * v[i]);
    con[i] = tk * v[i] + (wd - tk) * hi;
  }
  return con;
}

// .j2rcv(): the knots of the rule releasing by sc from the lowest:
// release rate s, outcome rate cr and unseen share un.
inline void knots(const Dvec &w, const Dvec &rel, const Dvec &sc, const Dvec &con, Dvec &s, Dvec &cr, Dvec &un) {
  Dvec u(sc);
  std::sort(u.begin(), u.end());
  u.erase(std::unique(u.begin(), u.end()), u.end());
  Dvec bw(u.size(), 0), bc(u.size(), 0), bd(u.size(), 0);
  long double tl = 0;
  for (std::size_t i = 0; i < w.size(); ++i) {
    const std::size_t k = static_cast<std::size_t>(std::lower_bound(u.begin(), u.end(), sc[i]) - u.begin());
    bw[k] += w[i];
    bc[k] += con[i];
    bd[k] += w[i] * (rel[i] == 0);
    tl += w[i];
  }
  const double tw = static_cast<double>(tl);
  s.assign(1, 0);
  cr.assign(1, 0);
  un.assign(1, 0);
  long double a = 0, b = 0, d = 0;
  for (std::size_t k = 0; k < u.size(); ++k) {
    a += bw[k];
    b += bc[k];
    d += bd[k];
    s.push_back(static_cast<double>(a) / tw);
    cr.push_back(static_cast<double>(b) / tw);
    un.push_back(static_cast<double>(d) / tw);
  }
}

// .j2dmc(), .j2dmsh() and .j2spr(): the four outcome rates of jdgdm(),
// the three shares of the gap, and the weighted mean and standard
// deviation of jh in nq bins of m.
struct Dm {
  double c[4], sh[3], rj;
  Dvec bin, n, risk, mean, sd;
};
inline Dm dm(const Dvec &w, const Dvec &rel, const Dvec &y, const Dvec &v, const Dvec &jh, const Dvec &m, int cells,
             double alpha, int nb, const Dvec &rmax, const std::vector<char> &rg, int nq) {
  const std::size_t n = w.size();
  Dm o;
  long double tw = 0, sr = 0, sc = 0;
  for (std::size_t i = 0; i < n; ++i) {
    tw += w[i];
    sr += static_cast<long double>(w[i]) * rel[i];
    sc += static_cast<long double>(w[i]) * rel[i] * y[i];
  }
  o.rj = static_cast<double>(sr) / static_cast<double>(tw);
  const Bud B = budget(w, rel, v, nb, rmax, rg);
  const std::vector<char> e(n, 1);
  auto atr = [&](const Dvec &s) {
    const Dvec con = contrib(w, rel, y, v, s, alpha, B, e);
    Dvec ks, cr, un;
    knots(w, rel, s, con, ks, cr, un);
    return at(ks, cr, o.rj);
  };
  auto rs = [n](const std::vector<int> &b, int nk, auto f, Dvec &s, std::vector<char> &has) {
    s.assign(static_cast<std::size_t>(nk) + 1, 0);
    has.assign(s.size(), 0);
    for (std::size_t i = 0; i < n; ++i) {
      s[static_cast<std::size_t>(b[i])] += f(i);
      has[static_cast<std::size_t>(b[i])] = 1;
    }
  };
  Dvec nj(n), cm(n), a, b;
  std::vector<char> h;
  for (std::size_t i = 0; i < n; ++i) nj[i] = -jh[i];
  const std::vector<int> ck = bins(jh, w, cells);
  rs(ck, cells, [&](std::size_t i) { return w[i] * m[i]; }, a, h);
  rs(ck, cells, [&](std::size_t i) { return w[i]; }, b, h);
  for (std::size_t i = 0; i < n; ++i) cm[i] = a[static_cast<std::size_t>(ck[i])] / b[static_cast<std::size_t>(ck[i])];
  o.c[0] = static_cast<double>(sc) / static_cast<double>(tw);
  o.c[1] = atr(nj);
  o.c[2] = atr(cm);
  o.c[3] = atr(m);
  const double gap = o.c[0] - o.c[3];
  o.sh[0] = (o.c[0] - o.c[1]) / gap;
  o.sh[1] = (o.c[1] - o.c[2]) / gap;
  o.sh[2] = (o.c[2] - o.c[3]) / gap;
  const std::vector<int> qb = bins(m, w, nq);
  Dvec sw, sj, sm, sd;
  rs(qb, nq, [&](std::size_t i) { return w[i]; }, sw, h);
  rs(qb, nq, [&](std::size_t i) { return w[i] * jh[i]; }, sj, h);
  rs(qb, nq, [&](std::size_t i) { return w[i] * m[i]; }, sm, h);
  Dvec mj(sw.size());
  for (std::size_t k = 0; k < sw.size(); ++k) mj[k] = sj[k] / sw[k];
  rs(qb, nq, [&](std::size_t i) {
    const double d = jh[i] - mj[static_cast<std::size_t>(qb[i])];
    return w[i] * (d * d);
  }, sd, h);
  for (std::size_t k = 1; k < sw.size(); ++k) {
    if (!h[k]) continue;
    o.bin.push_back(static_cast<double>(k));
    o.n.push_back(sw[k]);
    o.risk.push_back(sm[k] / sw[k]);
    o.mean.push_back(mj[k]);
    o.sd.push_back(std::sqrt(sd[k] / sw[k]));
  }
  return o;
}

// .j2size(): sizes by largest remainder, floor(p r), the rest one each to
// the largest fractional parts (ties to the earlier).
inline Dvec psize(const Dvec &p, double r) {
  Dvec e(p.size()), s(p.size());
  long double ss = 0;
  for (std::size_t j = 0; j < p.size(); ++j) {
    e[j] = p[j] * r;
    s[j] = std::floor(e[j] + 1e-9);
    ss += s[j];
  }
  const double k = r - static_cast<double>(ss);
  if (k > 0) {
    std::vector<std::size_t> o(p.size());
    for (std::size_t j = 0; j < o.size(); ++j) o[j] = j;
    std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t y) { return -(e[x] - s[x]) < -(e[y] - s[y]); });
    for (std::size_t j = 0; j < static_cast<std::size_t>(k) && j < o.size(); ++j) s[o[j]] += 1;
  }
  return s;
}

// lckbox(): clusters cc (1..ng in sorted order of their labels, 0 for
// none) and cases (lock set already for those after `after`) held back at
// shares hcl and hca, the rest split by the shares ps; part 0 for the
// locked box, j for the j-th part; held the clusters held, ascending.
inline void lck(const std::vector<int> &cc, std::size_t ng, std::vector<char> lock, double hcl, double hca,
                const Dvec &ps, double seed, std::vector<int> &part, std::vector<int> &held, Dvec &sz) {
  const std::size_t n = cc.size();
  const Dvec u = unif(ng + 2 * n, seed);
  std::vector<std::size_t> og(ng);
  for (std::size_t j = 0; j < ng; ++j) og[j] = j;
  std::stable_sort(og.begin(), og.end(), [&u](std::size_t x, std::size_t y) { return u[x] < u[y]; });
  const std::size_t kh = static_cast<std::size_t>(std::floor(hcl * static_cast<double>(ng) + 0.5));
  held.clear();
  for (std::size_t j = 0; j < kh && j < ng; ++j) held.push_back(static_cast<int>(og[j]) + 1);
  std::sort(held.begin(), held.end());
  for (std::size_t i = 0; i < n; ++i) {
    if (cc[i] && std::binary_search(held.begin(), held.end(), cc[i])) lock[i] = 1;
  }
  auto order = [&](std::size_t off) {
    std::vector<std::size_t> v;
    for (std::size_t i = 0; i < n; ++i) {
      if (!lock[i]) v.push_back(i);
    }
    std::stable_sort(v.begin(), v.end(), [&](std::size_t x, std::size_t y) { return u[off + x] < u[off + y]; });
    return v;
  };
  const std::vector<std::size_t> left = order(ng);
  const std::size_t kc = static_cast<std::size_t>(std::floor(hca * static_cast<double>(left.size()) + 0.5));
  for (std::size_t j = 0; j < kc && j < left.size(); ++j) lock[left[j]] = 1;
  const std::vector<std::size_t> rest = order(ng + n);
  sz = psize(ps, static_cast<double>(rest.size()));
  part.assign(n, 0);
  std::size_t pos = 0;
  for (std::size_t j = 0; j < ps.size(); ++j) {
    for (double m = 0; m < sz[j] && pos < rest.size(); ++m) part[rest[pos++]] = static_cast<int>(j) + 1;
  }
}

}  // namespace jdg

#endif
