// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The arithmetic of the exposure designs of R/apx2.R shared by the R
// package (src/bapx.cpp) and clab_jrun() (cli/jax2.inc, cli/jestb.inc),
// in R's order of operations. Header only.
#ifndef CLAB_AXK_H
#define CLAB_AXK_H

#include <algorithm>
#include <cmath>
#include <climits>
#include <cstddef>
#include <map>
#include <utility>
#include <vector>

#include "crimlab.h"
#include "svk.h"
#include "kutil.h"

namespace axk {

// .axrcs(): x and the k - 2 cubic terms of the restricted cubic spline at
// the knots t, column-major n x (k - 1); x alone for fewer than 3 knots.
inline std::vector<double> rcs(const std::vector<double> &x, const std::vector<double> &t, int &nc) {
  const std::size_t n = x.size(), k = t.size();
  nc = k < 3 ? 1 : static_cast<int>(k) - 1;
  std::vector<double> m(n * static_cast<std::size_t>(nc));
  for (std::size_t i = 0; i < n; ++i) m[i] = x[i];
  if (k < 3) return m;
  // pmax(u, 0)^3 as a product (u^3 is pow(), or powl() on x86-64, which
  // differ in the last bit); NA stays NA
  const auto p = [](double u) {
    const double v = std::isnan(u) || u > 0 ? u : 0.0;
    return v * v * v;
  };
  const double tk = t[k - 1], tk1 = t[k - 2], d = tk - t[0], d2 = d * d;
  for (std::size_t j = 0; j + 2 < k; ++j) {
    for (std::size_t i = 0; i < n; ++i) {
      m[(j + 1) * n + i] = (p(x[i] - t[j]) - p(x[i] - tk1) * (tk - t[j]) / (tk - tk1) +
                            p(x[i] - tk) * (tk1 - t[j]) / (tk - tk1)) /
                           d2;
    }
  }
  return m;
}

// x %% y of R (myfmod() of arithmetic.c): the remainder in long double.
inline double rmod(double x, double y) {
  const double q = x / y;
  const long double t = static_cast<long double>(x) - std::floor(q) * static_cast<long double>(y);
  return static_cast<double>(t - std::floor(t / y) * y);
}

// .axsec(): the sector (1..nb) of direction dir for sectors of width
// degrees from start, by the kernel's edges (paper: a direction on an
// edge falls in the sector below it). A missing direction is returned
// as it came out of %% (the caller writes its NA).
inline double sec(double dir, double width, double start, bool paper) {
  const double a = rmod(dir - start, 360);
  if (std::isnan(a)) return a;
  const double b = paper ? (a == 0 ? 0 : std::ceil(a / width) - 1) : std::floor(a / width);
  return std::min(b, std::nearbyint(360 / width) - 1) + 1;
}

// .axnwlag(): the bandwidth of Newey and West (1994) for the Bartlett
// kernel from the rows' scores sco (n x p, column-major), the units u
// (codes from 0, ng of them) and the days tv. rowSums() and sum() add in
// long double, the products are R's doubles.
inline double nwlag(const std::vector<double> &sco, std::size_t n, int p, const std::vector<int> &u, int ng,
                    const std::vector<double> &tv) {
  // ponytail: no rows is an error in R (0:NaN); 0 here
  if (n == 0 || ng < 1) return 0;
  const std::size_t pp = static_cast<std::size_t>(p);
  std::vector<double> h(n);
  for (std::size_t i = 0; i < n; ++i) {
    long double s = 0.0;
    for (std::size_t j = 0; j < pp; ++j) s += sco[j * n + i];
    h[i] = static_cast<double>(s);
  }
  std::vector<int> tab(static_cast<std::size_t>(ng), 0);
  for (int v : u) ++tab[static_cast<std::size_t>(v)];
  const double tt = *std::max_element(tab.begin(), tab.end());
  const int nn = static_cast<int>(std::floor(4 * std::pow(tt / 100, 2.0 / 9)));
  // match(paste(u, tv - j), paste(u, tv)): the first row of a unit and day
  std::map<std::pair<int, double>, std::size_t> key;
  for (std::size_t i = 0; i < n; ++i) key.emplace(std::make_pair(u[i], tv[i]), i);
  std::vector<double> sg;
  for (int j = 0; j <= nn; ++j) {
    long double s = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      const auto it = key.find(std::make_pair(u[i], tv[i] - j));
      if (it != key.end()) s += static_cast<long double>(h[i]) * h[it->second];
    }
    sg.push_back(static_cast<double>(s));
  }
  long double a = 0.0, b = 0.0;
  for (int j = 1; j <= nn; ++j) {
    a += static_cast<long double>(j) * sg[static_cast<std::size_t>(j)];
    b += sg[static_cast<std::size_t>(j)];
  }
  const double s1 = 2 * static_cast<double>(a), s0 = sg[0] + 2 * static_cast<double>(b);
  if (!std::isfinite(s1 / s0)) return 0;
  const double r = s1 / s0;
  return std::floor(1.1447 * std::pow(r * r, 1.0 / 3) * std::pow(tt, 1.0 / 3));
}

// .axdklag(): nwlag() of the one series of the scores sco (n x p) summed
// over the rows of each time tv (rowsum() adds in double, in row order).
inline double dklag(const std::vector<double> &sco, std::size_t n, int p, const std::vector<double> &tv) {
  std::vector<double> ut = tv;
  std::sort(ut.begin(), ut.end());
  ut.erase(std::unique(ut.begin(), ut.end()), ut.end());
  const std::size_t nt = ut.size(), pp = static_cast<std::size_t>(p);
  std::vector<double> h(nt * pp, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    const auto t = static_cast<std::size_t>(std::lower_bound(ut.begin(), ut.end(), tv[i]) - ut.begin());
    for (std::size_t j = 0; j < pp; ++j) h[j * nt + t] += sco[j * n + i];
  }
  return nwlag(h, nt, p, std::vector<int>(nt, 0), 1, ut);
}

// mean() of R: the long double sum over n, then the mean of the
// remainders added.
inline double lmean(const std::vector<double> &x) {
  long double s = 0.0;
  for (double v : x) s += v;
  s /= static_cast<long double>(x.size());
  if (std::isfinite(static_cast<double>(s))) {
    long double t = 0.0;
    for (double v : x) t += v - s;
    s += t / static_cast<long double>(x.size());
  }
  return static_cast<double>(s);
}

// .axnest() on codes: each code of f falls in one code of c.
inline bool nest(const std::vector<int> &f, const std::vector<int> &c) {
  std::map<int, int> h;
  for (std::size_t i = 0; i < f.size(); ++i) {
    const auto it = h.emplace(f[i], c[i]);
    if (!it.second && it.first->second != c[i]) return false;
  }
  return true;
}

// .axvark(): p + 1, plus for each effect (codes fc, nl levels) nested in
// none of the clusters cc its levels less one.
inline double vark(int p, const std::vector<std::vector<int>> &fc, const std::vector<double> &nl,
                   const std::vector<std::vector<int>> &cc) {
  double k = p + 1;
  for (std::size_t j = 0; j < fc.size(); ++j) {
    bool any = false;
    for (const std::vector<int> &c : cc) any = any || nest(fc[j], c);
    if (!any) k += nl[j] - 1;
  }
  return k;
}

// .axvarvc() and the tail of .axvar(): the sandwich of clab_vcx() of kind
// (0 cluster, 1 twoway, 2 hc1, 3 nw, 4 dk) with the small-sample factor by
// ssc (0 G, 1 nk, 2 none) of the fewest clusters gm; each two-way
// component with its own factor (each); the negative eigenvalues of a
// two-way variance set to 0 (eig). clab_vcx()'s code; v is p x p.
inline int vc(const double *sco, int n, int p, const double *brd, int kind, int ssc, bool each, bool eig, const int *c1,
              int n1, const int *c2, int n2, const double *tv, int lg, double k, double gm, std::vector<double> &v) {
  const double dn = n;
  const auto ff = [&](double gg) {
    return ssc == 0 ? gg / (gg - 1) : ssc == 1 ? gg / (gg - 1) * (dn - 1) / (dn - k) : 1.0;
  };
  const std::size_t pp = static_cast<std::size_t>(p) * static_cast<std::size_t>(p);
  v.assign(pp, 0.0);
  int rc = CLAB_OK;
  if (kind == 1 && each) {
    // Cameron, Gelbach and Miller (2011, p. 241): each of the three
    // components with its own factor, G, H and I (the intersections,
    // coded as .axcode(paste(c1, c2)) codes them)
    std::map<std::pair<int, int>, int> h;
    std::vector<int> c12(static_cast<std::size_t>(n));
    for (std::size_t i = 0; i < c12.size(); ++i) {
      c12[i] = h.emplace(std::make_pair(c1[i], c2[i]), static_cast<int>(h.size())).first->second;
    }
    const int n12 = static_cast<int>(h.size());
    std::vector<double> v2(pp), v3(pp);
    rc = clab_vcx(sco, n, p, brd, 0, c1, n1, nullptr, 0, nullptr, 0, ff(n1), v.data());
    if (rc == CLAB_OK) rc = clab_vcx(sco, n, p, brd, 0, c2, n2, nullptr, 0, nullptr, 0, ff(n2), v2.data());
    if (rc == CLAB_OK) rc = clab_vcx(sco, n, p, brd, 0, c12.data(), n12, nullptr, 0, nullptr, 0, ff(n12), v3.data());
    if (rc != CLAB_OK) return rc;
    for (std::size_t a = 0; a < pp; ++a) v[a] = v[a] + v2[a] - v3[a];
  } else {
    rc = clab_vcx(sco, n, p, brd, kind, c1, n1, c2, n2, tv, lg, ff(gm), v.data());
    if (rc != CLAB_OK) return rc;
  }
  if (kind == 1 && eig) {
    // the eigenvalues below 0 set to 0 (Cameron, Gelbach and Miller 2011,
    // p. 241-242, after Politis 2007)
    svk::Mat m(p, p), e;
    m.v = v;
    std::vector<double> ev;
    svk::eigsym(m, ev, e);
    for (int a = 0; a < p; ++a) {
      kutil::intr(static_cast<double>(p));
      for (int b = 0; b < p; ++b) {
        double s = 0.0;
        for (int l = 0; l < p; ++l) s += e(a, l) * std::max(ev[static_cast<std::size_t>(l)], 0.0) * e(b, l);
        v[static_cast<std::size_t>(b) * static_cast<std::size_t>(p) + static_cast<std::size_t>(a)] = s;
      }
    }
  }
  return CLAB_OK;
}

// The "diag" of invsn(): the count of ok, the mean of z over them (mean()
// of a logical: the long double sum over the count) and the least and most
// of dv over them; NaN for none.
struct Dg {
  int n = 0;
  double zero = NAN, min = NAN, max = NAN;
};
inline Dg indg(const std::vector<int> &ok, const std::vector<int> &z, const std::vector<double> &dv) {
  Dg r;
  long double s = 0.0;
  double lo = INFINITY, hi = -INFINITY;
  for (std::size_t i = 0; i < ok.size(); ++i) {
    if (!ok[i]) continue;
    ++r.n;
    s += z[i];
    lo = std::min(lo, dv[i]);
    hi = std::max(hi, dv[i]);
  }
  if (r.n) {
    r.zero = static_cast<double>(s / r.n);
    r.min = lo;
    r.max = hi;
  }
  return r;
}

// .axinby(): per group (codes k from 0, ng of them) the count of finite
// readings up, their mean (sg 0 upper; 1 ground, the mean negated; NaN
// without one) and the inversion by rule (0 all above 0, 1 any, 2 the
// mean above 0; -1 without one).
inline void inby(const std::vector<int> &k, const std::vector<double> &up, int ng, int sg, int rule,
                 std::vector<int> &nn, std::vector<double> &df, std::vector<int> &inv) {
  std::vector<std::vector<double>> u(static_cast<std::size_t>(ng));
  for (std::size_t i = 0; i < up.size(); ++i) {
    if (std::isfinite(up[i])) u[static_cast<std::size_t>(k[i])].push_back(up[i]);
  }
  nn.assign(u.size(), 0);
  df.assign(u.size(), NAN);
  inv.assign(u.size(), -1);
  for (std::size_t g = 0; g < u.size(); ++g) {
    nn[g] = static_cast<int>(u[g].size());
    if (u[g].empty()) continue;
    const double m = lmean(u[g]);
    bool all = true, any = false;
    for (double x : u[g]) {
      all = all && x > 0;
      any = any || x > 0;
    }
    df[g] = sg == 0 ? m : -m;
    inv[g] = rule == 0 ? all : (rule == 1 ? any : m > 0);
  }
}

// cov() of R (cov.c) of the n x p x (column-major) over the rows with ok:
// the means in long double with the mean of the remainders added, the
// products summed in long double over nobs - 1.
inline std::vector<double> rcov(const std::vector<double> &x, std::size_t n, int p, const std::vector<char> &ok) {
  const std::size_t sp = static_cast<std::size_t>(p);
  long double nobs = 0;
  for (char k : ok) nobs += k ? 1 : 0;
  std::vector<double> xm(sp), v(sp * sp);
  for (std::size_t i = 0; i < sp; ++i) {
    const double *xx = &x[i * n];
    long double sum = 0.0;
    for (std::size_t k = 0; k < n; ++k) {
      if (ok[k]) sum += xx[k];
    }
    long double tmp = sum / nobs;
    if (std::isfinite(static_cast<double>(tmp))) {
      sum = 0.0;
      for (std::size_t k = 0; k < n; ++k) {
        if (ok[k]) sum += xx[k] - tmp;
      }
      tmp = tmp + sum / nobs;
    }
    xm[i] = static_cast<double>(tmp);
  }
  for (std::size_t i = 0; i < sp; ++i) {
    for (std::size_t j = 0; j <= i; ++j) {
      const double *xx = &x[i * n], *yy = &x[j * n];
      long double sum = 0.0;
      for (std::size_t k = 0; k < n; ++k) {
        if (ok[k]) sum += static_cast<long double>(xx[k] - xm[i]) * (yy[k] - xm[j]);
      }
      v[i + j * sp] = v[j + i * sp] = static_cast<double>(sum / (nobs - 1));
    }
  }
  return v;
}

// .axccma(): each of the nm columns x (n x nm, column-major) averaged
// over the k days to the day of each row (codes u of the places, days t),
// NaN where a day is missing; clab_dshift()'s code.
inline int ccma(const std::vector<int> &u, const std::vector<double> &t, std::vector<double> &x, std::size_t nm,
                int k) {
  const std::size_t n = t.size();
  std::vector<double> s(x);
  std::vector<int> ix(n), ord(n);
  for (int j = 1; j <= k - 1; ++j) {
    const int rc = clab_dshift(u.data(), t.data(), static_cast<int>(n), -j, ix.data(), ord.data());
    if (rc != CLAB_OK) return rc;
    for (std::size_t m = 0; m < nm; ++m) {
      for (std::size_t i = 0; i < n; ++i) s[m * n + i] += ix[i] < 0 ? NAN : x[m * n + static_cast<std::size_t>(ix[i])];
    }
  }
  for (std::size_t i = 0; i < s.size(); ++i) x[i] = s[i] / k;
  return CLAB_OK;
}

// median() of R: the middle value, or the mean() of the two middle ones;
// NaN with a missing value.
inline double rmed(std::vector<double> v) {
  for (double e : v) {
    if (std::isnan(e)) return NAN;
  }
  std::sort(v.begin(), v.end());
  const std::size_t h = (v.size() + 1) / 2;
  return v.size() % 2 ? v[h - 1] : lmean({v[h - 1], v[h]});
}

// The backgrounds of smkiv() (.axsmpm()): per place and season (codes g
// from 0, ng of them) the days without a plume (pl 0) of pv; their count
// nc, and per row the mean mu, the median md and whether the row has a
// plume and pv above mu + z sd (hi; -1 for NA).
inline void smst(const std::vector<int> &g, int ng, const std::vector<double> &pv, const std::vector<double> &pl,
                 double z, std::vector<int> &nc, std::vector<double> &mu, std::vector<double> &md,
                 std::vector<int> &hi) {
  const std::size_t n = pv.size();
  std::vector<std::vector<double>> v(static_cast<std::size_t>(ng));
  for (std::size_t i = 0; i < n; ++i) {
    if (pl[i] == 0) v[static_cast<std::size_t>(g[i])].push_back(pv[i]);
  }
  std::vector<double> gm(v.size()), gs(v.size()), gd(v.size());
  nc.assign(v.size(), 0);
  for (std::size_t j = 0; j < v.size(); ++j) {
    nc[j] = static_cast<int>(v[j].size());
    if (v[j].empty()) continue;
    gm[j] = lmean(v[j]);
    gs[j] = std::sqrt(rcov(v[j], v[j].size(), 1, std::vector<char>(v[j].size(), 1))[0]);
    gd[j] = rmed(v[j]);
  }
  mu.resize(n);
  md.resize(n);
  hi.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t j = static_cast<std::size_t>(g[i]);
    mu[i] = gm[j];
    md[i] = gd[j];
    const double th = gm[j] + z * gs[j];
    // NA as -1, as R's & gives it
    hi[i] = pl[i] != 1 ? 0 : std::isnan(pv[i]) || std::isnan(th) ? -1 : pv[i] > th;
  }
}

// The background of Childs et al. (2022, equation 2) (.axchilds()): per
// place and month (codes g from 0, ng of them) and year yr (INT_MIN for a
// missing one), the median of pv over the days of the years yr - 1 to yr
// + 1 without a plume (pl 0); NaN without one.
inline std::vector<double> childs(const std::vector<int> &g, int ng, const std::vector<int> &yr,
                                  const std::vector<double> &pv, const std::vector<double> &pl) {
  const std::size_t n = pv.size();
  std::vector<std::vector<std::size_t>> rw(static_cast<std::size_t>(ng));
  for (std::size_t i = 0; i < n; ++i) rw[static_cast<std::size_t>(g[i])].push_back(i);
  std::vector<double> bg(n, NAN);
  for (const auto &r : rw) {
    // a day without a plume and without a year makes every median NA
    bool nay = false;
    for (std::size_t i : r) nay = nay || (yr[i] == INT_MIN && pl[i] == 0);
    std::map<int, double> by;
    for (std::size_t i : r) {
      if (yr[i] == INT_MIN) continue;
      const auto it = by.find(yr[i]);
      if (it != by.end()) {
        bg[i] = it->second;
        continue;
      }
      std::vector<double> w;
      for (std::size_t l : r) {
        if (yr[l] != INT_MIN && std::abs(yr[l] - yr[i]) <= 1 && pl[l] == 0) w.push_back(pv[l]);
      }
      if (nay) w.push_back(NAN);
      bg[i] = by[yr[i]] = w.empty() ? NAN : rmed(w);
    }
  }
  return bg;
}

}  // namespace axk

#endif
