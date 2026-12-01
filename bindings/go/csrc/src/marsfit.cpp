// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, learning: marsfit(), multivariate adaptive regression
// splines (Friedman 1991; Berk 2016, sec. 3.14). Forward pass: from the
// intercept, add the pair of hinges B_m(x) max(0, x_v - t) and
// B_m(x) max(0, t - x_v) (a parent term B_m of degree below `degree`, a
// variable v not in it, a knot t among at most `nknot` order statistics
// of x_v where B_m > 0) that lowers the residual sum of squares most,
// until `nk` terms or a relative fall below `thresh`; each candidate is
// scored by its projection on the orthonormalised current basis, O(n M).
// Backward pass: drop, one at a time, the term whose removal raises the
// RSS least; keep the subset of least GCV = (RSS / n) / (1 - C / n)^2,
// C = M + pen (M - 1) / 2 (Friedman 1991; earth's criterion).
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "svk.h"

namespace svk {

namespace {

inline std::size_t z(int i) { return static_cast<std::size_t>(i); }

struct Hg {
  int v;
  double t, s;  // the factor max(0, s (x_v - t))
};
using Term = std::vector<Hg>;

void tcol(const Term &tm, const Mat &x, std::vector<double> &c) {
  c.assign(z(x.r), 1.0);
  for (const Hg &h : tm)
    for (int i = 0; i < x.r; ++i) c[z(i)] *= std::max(0.0, h.s * (x(i, h.v) - h.t));
}

// c minus its projection on the orthonormal columns q (twice, for
// stability); its norm before and after
double orth(const std::vector<std::vector<double>> &q, std::vector<double> &c) {
  for (int pass = 0; pass < 2; ++pass) {
    for (const auto &u : q) {
      double d = 0;
      for (std::size_t i = 0; i < c.size(); ++i) d += u[i] * c[i];
      for (std::size_t i = 0; i < c.size(); ++i) c[i] -= d * u[i];
    }
  }
  double s = 0;
  for (double e : c) s += e * e;
  return std::sqrt(s);
}

double rssof(const std::vector<std::vector<double>> &cols, const std::vector<int> &use, const std::vector<double> &y,
             std::vector<double> &b) {
  const int n = static_cast<int>(y.size()), q = static_cast<int>(use.size());
  Mat X(n, q);
  for (int c = 0; c < q; ++c)
    for (int i = 0; i < n; ++i) X(i, c) = cols[z(use[z(c)])][z(i)];
  if (!lsq(X, y, b)) return HUGE_VAL;
  double r = 0;
  for (int i = 0; i < n; ++i) {
    double f = 0;
    for (int c = 0; c < q; ++c) f += X(i, c) * b[z(c)];
    r += (y[z(i)] - f) * (y[z(i)] - f);
  }
  return r;
}

}  // namespace

bool k_marsfit(const Node &a, Node &out, std::string &err) {
  Mat x, nx;
  std::vector<double> y;
  int deg = 1, nk = 0, nkn = 0;
  double th = 0, pen = 0;
  if (!getm(a, "x", x, err) || !getv(a, "y", y, err) || !geti(a, "degree", deg, err, 1) ||
      !geti(a, "nk", nk, err, 3) || !geti(a, "nknot", nkn, err, 1) || !getd(a, "thresh", th, err, 0.0, 1.0) ||
      !getm(a, "newx", nx, err, false, true)) {
    return false;
  }
  const int n = x.r, p = x.c;
  if (static_cast<int>(y.size()) != n || n < 4) {
    err = msg("`y` must have one value per row of `x`, %d, at least 4.", n);
    return false;
  }
  if (nx.r > 0 && nx.c != p) {
    err = msg("`newx` must have the %d columns of `x`.", p);
    return false;
  }
  if (has(a, "penalty")) {
    if (!getd(a, "penalty", pen, err, 0.0, HUGE_VAL)) return false;
  } else {
    pen = deg > 1 ? 3.0 : 2.0;
  }
  nk = std::min(nk, n - 1);
  std::vector<Term> terms(1);
  std::vector<std::vector<double>> cols(1, std::vector<double>(z(n), 1.0)), q;
  double ym = 0;
  for (double e : y) ym += e / n;
  q.push_back(std::vector<double>(z(n), 1.0 / std::sqrt(static_cast<double>(n))));
  std::vector<double> r(z(n));
  double rss = 0;
  for (int i = 0; i < n; ++i) r[z(i)] = y[z(i)] - ym, rss += r[z(i)] * r[z(i)];
  const double rss0 = rss;
  std::vector<double> c1, c2, e1, e2, u;
  while (static_cast<int>(terms.size()) < nk && rss > 1e-12 * rss0) {
    double best = 0;
    int bm = -1, bv = -1;
    double bt = 0;
    for (std::size_t m = 0; m < terms.size(); ++m) {
      if (static_cast<int>(terms[m].size()) >= deg) continue;
      for (int v = 0; v < p; ++v) {
        bool in = false;
        for (const Hg &h : terms[m]) in = in || h.v == v;
        if (in) continue;
        u.clear();
        for (int i = 0; i < n; ++i) {
          if (cols[m][z(i)] > 0) u.push_back(x(i, v));
        }
        std::sort(u.begin(), u.end());
        u.erase(std::unique(u.begin(), u.end()), u.end());
        if (u.size() < 2) continue;
        u.pop_back();  // a knot at the largest value adds nothing new
        std::vector<double> kn;
        const int nu = static_cast<int>(u.size());
        if (nu <= nkn) {
          kn = u;
        } else {
          for (int k = 0; k < nkn; ++k) kn.push_back(u[z(static_cast<int>(std::floor(static_cast<double>(k) * (nu - 1) / (nkn - 1 > 0 ? nkn - 1 : 1))))]);
          kn.erase(std::unique(kn.begin(), kn.end()), kn.end());
        }
        for (double t : kn) {
          c1.assign(z(n), 0.0), c2.assign(z(n), 0.0);
          double n1 = 0, n2 = 0;
          for (int i = 0; i < n; ++i) {
            c1[z(i)] = cols[m][z(i)] * std::max(0.0, x(i, v) - t);
            c2[z(i)] = cols[m][z(i)] * std::max(0.0, t - x(i, v));
            n1 += c1[z(i)] * c1[z(i)], n2 += c2[z(i)] * c2[z(i)];
          }
          e1 = c1, e2 = c2;
          const double o1 = orth(q, e1), o2 = orth(q, e2);
          const bool g1 = o1 > 1e-7 * std::sqrt(n1), g2 = o2 > 1e-7 * std::sqrt(n2);
          double a11 = 0, a12 = 0, a22 = 0, b1 = 0, b2 = 0;
          for (int i = 0; i < n; ++i) {
            a11 += e1[z(i)] * e1[z(i)], a12 += e1[z(i)] * e2[z(i)], a22 += e2[z(i)] * e2[z(i)];
            b1 += e1[z(i)] * r[z(i)], b2 += e2[z(i)] * r[z(i)];
          }
          double red = 0;
          const double dt = a11 * a22 - a12 * a12;
          if (g1 && g2 && dt > 1e-12 * a11 * a22) {
            red = (a22 * b1 * b1 - 2 * a12 * b1 * b2 + a11 * b2 * b2) / dt;
          } else if (g1) {
            red = b1 * b1 / a11;
          } else if (g2) {
            red = b2 * b2 / a22;
          }
          if (red > best) best = red, bm = static_cast<int>(m), bv = v, bt = t;
        }
      }
    }
    if (bm < 0 || best < th * rss) break;
    // add the pair (or the one of it that is new)
    for (int sg = 1; sg >= -1; sg -= 2) {
      if (static_cast<int>(terms.size()) >= nk) break;
      Term tm = terms[z(bm)];
      tm.push_back({bv, bt, static_cast<double>(sg)});
      std::vector<double> c;
      tcol(tm, x, c);
      double n0 = 0;
      for (double e : c) n0 += e * e;
      std::vector<double> e = c;
      const double o = orth(q, e);
      if (!(o > 1e-7 * std::sqrt(n0))) continue;
      for (double &v : e) v /= o;
      double d = 0;
      for (int i = 0; i < n; ++i) d += e[z(i)] * r[z(i)];
      for (int i = 0; i < n; ++i) r[z(i)] -= d * e[z(i)];
      rss -= d * d;
      q.push_back(e);
      terms.push_back(tm);
      cols.push_back(c);
    }
  }
  // backward pass
  const int M = static_cast<int>(terms.size());
  auto gcv = [&](double rs, int mm) {
    const double C = mm + pen * (mm - 1) / 2.0;
    return C < n ? rs / n / ((1 - C / n) * (1 - C / n)) : HUGE_VAL;
  };
  std::vector<int> cur(z(M));
  for (int j = 0; j < M; ++j) cur[z(j)] = j;
  std::vector<double> b, ps, pr, pg;
  double rs = rssof(cols, cur, y, b);
  std::vector<int> bestset = cur;
  double bg = gcv(rs, M);
  ps.push_back(M), pr.push_back(rs), pg.push_back(bg);
  while (cur.size() > 1) {
    double br = HUGE_VAL;
    std::size_t bj = 0;
    for (std::size_t j = 1; j < cur.size(); ++j) {
      std::vector<int> t = cur;
      t.erase(t.begin() + static_cast<long>(j));
      const double r2 = rssof(cols, t, y, b);
      if (r2 < br) br = r2, bj = j;
    }
    cur.erase(cur.begin() + static_cast<long>(bj));
    const double g = gcv(br, static_cast<int>(cur.size()));
    ps.push_back(static_cast<double>(cur.size())), pr.push_back(br), pg.push_back(g);
    if (g < bg) bg = g, bestset = cur;
  }
  rs = rssof(cols, bestset, y, b);
  std::vector<double> fit(z(n), 0.0), pv(z(nx.r), 0.0), tid, tv, tk, tsg, c;
  for (std::size_t q2 = 0; q2 < bestset.size(); ++q2) {
    const Term &tm = terms[z(bestset[q2])];
    for (int i = 0; i < n; ++i) fit[z(i)] += b[q2] * cols[z(bestset[q2])][z(i)];
    if (nx.r > 0) {
      tcol(tm, nx, c);
      for (int i = 0; i < nx.r; ++i) pv[z(i)] += b[q2] * c[z(i)];
    }
    for (const Hg &h : tm) {
      tid.push_back(static_cast<double>(q2) + 1), tv.push_back(h.v + 1), tk.push_back(h.t), tsg.push_back(h.s);
    }
  }
  out.add("coef", vec(b));
  out.add("tid", ivec(tid));
  out.add("var", ivec(tv));
  out.add("knot", vec(tk));
  out.add("sign", ivec(tsg));
  out.add("fit", vec(fit));
  out.add("pred", vec(pv));
  out.add("rss", num(rs));
  out.add("gcv", num(bg));
  out.add("rsq", num(1 - rs / rss0));
  out.add("nfwd", ival(M));
  Node pa = list();
  pa.add("size", ivec(ps));
  pa.add("rss", vec(pr));
  pa.add("gcv", vec(pg));
  out.add("path", pa);
  return true;
}

}  // namespace svk
