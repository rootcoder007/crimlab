// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, learning: ssinf(), inference after model selection by
// sample splitting (Berk 2016, sec. 2.8; Berk, Brown, Buja, Zhang and
// Zhao 2013). The rows are split at random (as tvtspl() draws, through
// svk::rng) into a selection part A and an inference part B; forward
// stepwise least squares on A picks the predictors (AIC or BIC); the
// chosen model is refitted on B, where the usual t intervals and tests
// hold for the coefficients of that model because B played no part in
// choosing it. The same model refitted on all rows (the naive intervals,
// which ignore the selection) is returned beside them.
#include <cmath>
#include <string>
#include <vector>

#include "crimlab.h"
#include "svk.h"

namespace svk {

namespace {

inline std::size_t z(int i) { return static_cast<std::size_t>(i); }

// least squares of y on an intercept and the columns s of x at rows r:
// false when singular; else coefficients, their se, rss
bool ols(const Mat &x, const std::vector<double> &y, const std::vector<int> &r, const std::vector<int> &s,
         std::vector<double> &b, std::vector<double> &se, double &rss) {
  const int n = static_cast<int>(r.size()), q = static_cast<int>(s.size()) + 1;
  if (n <= q) return false;
  Mat X(n, q);
  std::vector<double> yy(z(n));
  for (int i = 0; i < n; ++i) {
    X(i, 0) = 1.0;
    for (int c = 1; c < q; ++c) X(i, c) = x(r[z(i)], s[z(c - 1)]);
    yy[z(i)] = y[z(r[z(i)])];
  }
  Mat V;
  if (!lsq(X, yy, b) || !inv(tmul(X, X), V)) return false;
  rss = 0;
  for (int i = 0; i < n; ++i) {
    double f = 0;
    for (int c = 0; c < q; ++c) f += X(i, c) * b[z(c)];
    rss += (yy[z(i)] - f) * (yy[z(i)] - f);
  }
  se.assign(z(q), 0.0);
  for (int c = 0; c < q; ++c) se[z(c)] = std::sqrt(std::max(V(c, c), 0.0) * rss / (n - q));
  return true;
}

// the table of a fit: estimate, se, t, p (two-sided), interval
Node tab(const std::vector<double> &b, const std::vector<double> &se, int df, double lev) {
  std::vector<double> t, p, lo, hi;
  const double q = clab_qt((1 + lev) / 2, df, 1);
  for (std::size_t c = 0; c < b.size(); ++c) {
    t.push_back(b[c] / se[c]);
    p.push_back(2 * clab_pt(-std::fabs(t.back()), df, 1));
    lo.push_back(b[c] - q * se[c]);
    hi.push_back(b[c] + q * se[c]);
  }
  Node o = list();
  o.add("est", vec(b));
  o.add("se", vec(se));
  o.add("t", vec(t));
  o.add("p", vec(p));
  o.add("lo", vec(lo));
  o.add("hi", vec(hi));
  o.add("df", ival(df));
  return o;
}

}  // namespace

bool k_ssinf(const Node &a, Node &out, std::string &err) {
  Mat x;
  std::vector<double> y;
  double fr = 0, lev = 0;
  int seed = 0, mx = 0;
  if (!getm(a, "x", x, err) || !getv(a, "y", y, err) || !getd(a, "frac", fr, err, 0.0, 1.0) ||
      !getd(a, "level", lev, err, 0.0, 1.0) || !geti(a, "seed", seed, err, 0)) {
    return false;
  }
  const int n = x.r, p = x.c;
  if (static_cast<int>(y.size()) != n) {
    err = msg("`y` must have one value per row of `x`, %d.", n);
    return false;
  }
  const Node *cr = a.at("crit");
  const bool bic = cr && cr->k == Node::STR && cr->s.size() == 1 && cr->s[0] == "bic";
  if (!cr || cr->k != Node::STR || cr->s.size() != 1 || (!bic && cr->s[0] != "aic")) {
    err = "`crit` must be \"aic\" or \"bic\".";
    return false;
  }
  if (!(lev > 0 && lev < 1)) {
    err = "`level` must be a number between 0 and 1.";
    return false;
  }
  const int na = static_cast<int>(std::floor(fr * n + 0.5)), nb = n - na;
  if (na < 3 || nb < 3) {
    err = msg("`frac` leaves %d rows for selection and %d for inference: each needs at least 3.", na, nb);
    return false;
  }
  mx = std::min(p, std::min(na, nb) - 2);
  if (has(a, "maxp")) {
    if (!geti(a, "maxp", mx, err, 0)) return false;
    mx = std::min(mx, std::min(p, std::min(na, nb) - 2));
  }
  // the split: R's sample.int(n) after set.seed(seed)
  rng g(seed);
  std::vector<int> pool(z(n)), ra, rb, all(z(n));
  for (int i = 0; i < n; ++i) pool[z(i)] = all[z(i)] = i;
  for (int i = 0, m = n; i < n; ++i) {
    const int j = static_cast<int>(g.index(m));
    (i < na ? ra : rb).push_back(pool[z(j)]);
    pool[z(j)] = pool[z(--m)];
  }
  // forward selection on A
  std::vector<int> sel;
  std::vector<double> b, se, crit;
  double rss = 0;
  if (!ols(x, y, ra, sel, b, se, rss)) {
    err = "the selection rows cannot fit an intercept.";
    return false;
  }
  const double pen = bic ? std::log(static_cast<double>(na)) : 2.0;
  double cur = na * std::log(rss / na) + pen;
  crit.push_back(cur);
  while (static_cast<int>(sel.size()) < mx) {
    int best = -1;
    double br = HUGE_VAL;
    for (int j = 0; j < p; ++j) {
      bool in = false;
      for (int s : sel) in = in || s == j;
      if (in) continue;
      std::vector<int> t = sel;
      t.push_back(j);
      double r2 = 0;
      if (ols(x, y, ra, t, b, se, r2) && r2 < br) br = r2, best = j;
    }
    if (best < 0) break;
    const double c = na * std::log(br / na) + pen * (sel.size() + 2);
    if (!(c < cur)) break;
    cur = c;
    sel.push_back(best);
    crit.push_back(c);
  }
  std::vector<double> bb, sb, bn, sn;
  double rb2 = 0, rn = 0;
  if (!ols(x, y, rb, sel, bb, sb, rb2) || !ols(x, y, all, sel, bn, sn, rn)) {
    err = "the selected predictors are collinear in the inference rows.";
    return false;
  }
  const int q = static_cast<int>(sel.size()) + 1;
  std::vector<double> sv, sa;
  for (int s : sel) sv.push_back(s + 1);
  for (int i : ra) sa.push_back(i + 1);
  out.add("sel", ivec(sv));
  out.add("crit", vec(crit));
  out.add("split", tab(bb, sb, nb - q, lev));
  out.add("naive", tab(bn, sn, n - q, lev));
  out.add("rowsa", ivec(sa));
  return true;
}

}  // namespace svk
