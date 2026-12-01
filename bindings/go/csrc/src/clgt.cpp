// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// clgt(): McFadden's conditional logit of a choice among alternatives
// described by their attributes, as in models of crime location choice
// (Bernasco and Nieuwbeerta 2005; Levine 2015, CrimeStat IV ch. 21-22;
// Train 2009 ch. 3): P(n chooses j) = exp(x_nj'b) / sum_k exp(x_nk'b) over
// the alternatives of case n, fitted by Newton-Raphson with step halving.
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>

#include "crimlab.h"
#include "sp4.h"

namespace svk {

namespace {

using sp4::z;

// The log likelihood, gradient and observed information at b; the cases
// are the row lists g (the chosen row first is not assumed).
double llik(const Mat &X, const std::vector<double> &y, const std::vector<std::vector<int>> &g,
            const std::vector<double> &b, std::vector<double> *gr, Mat *H) {
  const int p = X.c;
  double ll = 0;
  if (gr) gr->assign(z(p), 0.0);
  if (H) *H = Mat(p, p);
  std::vector<double> eta, pr, xb(z(p));
  for (const auto &rows : g) {
    const int m = static_cast<int>(rows.size());
    eta.assign(z(m), 0.0);
    double mx = -HUGE_VAL;
    for (int k = 0; k < m; ++k) {
      for (int j = 0; j < p; ++j) eta[z(k)] += X(rows[z(k)], j) * b[z(j)];
      mx = std::max(mx, eta[z(k)]);
    }
    double s = 0;
    for (double e : eta) s += std::exp(e - mx);
    const double lse = mx + std::log(s);
    pr.assign(z(m), 0.0);
    std::fill(xb.begin(), xb.end(), 0.0);
    for (int k = 0; k < m; ++k) {
      pr[z(k)] = std::exp(eta[z(k)] - lse);
      if (y[z(rows[z(k)])] > 0) ll += eta[z(k)] - lse;
      for (int j = 0; j < p; ++j) xb[z(j)] += pr[z(k)] * X(rows[z(k)], j);
    }
    for (int k = 0; k < m; ++k) {
      const int r = rows[z(k)];
      for (int j = 0; j < p; ++j) {
        const double dj = X(r, j) - xb[z(j)];
        if (gr && y[z(r)] > 0) (*gr)[z(j)] += dj;
        if (H) {
          for (int l = 0; l <= j; ++l) (*H)(j, l) += pr[z(k)] * dj * (X(r, l) - xb[z(l)]);
        }
      }
    }
  }
  if (H) {
    for (int j = 0; j < p; ++j) {
      for (int l = 0; l < j; ++l) (*H)(l, j) = (*H)(j, l);
    }
  }
  return ll;
}

}  // namespace

bool k_clgt(const Node &a, Node &out, std::string &err) {
  std::vector<double> y, cs;
  Mat X;
  if (!getv(a, "y", y, err) || !getm(a, "x", X, err) || !getv(a, "case", cs, err)) return false;
  const int n = X.r, p = X.c;
  double lev = 0, tol = 0;
  int mi = 0;
  if (!getd(a, "level", lev, err, 0, 1) || !getd(a, "tol", tol, err, 0, 1) || !geti(a, "maxit", mi, err, 1)) {
    return false;
  }
  if (!(lev > 0 && lev < 1)) {
    err = "`level` must lie strictly between 0 and 1.";
    return false;
  }
  std::vector<std::string> xn;
  const Node *nn = a.at("xn");
  if (nn && nn->k == Node::STR && static_cast<int>(nn->s.size()) == p) xn = nn->s;
  for (int j = 0; static_cast<int>(xn.size()) < p; ++j) xn.push_back(msg("x%d", j + 1));
  if (static_cast<int>(y.size()) != n || static_cast<int>(cs.size()) != n) {
    err = msg("`y` and `case` must have one value per row of `x`, %d.", n);
    return false;
  }
  if (p < 1 || n < 2) {
    err = "`x` must have a column and at least two rows.";
    return false;
  }
  for (double e : y) {
    if (e != 0 && e != 1) {
      err = "`y` must be 1 for the chosen alternative and 0 for the others.";
      return false;
    }
  }
  std::map<double, int> cid;
  std::vector<std::vector<int>> g;
  for (int r = 0; r < n; ++r) {
    auto it = cid.insert({cs[z(r)], static_cast<int>(g.size())});
    if (it.second) g.emplace_back();
    g[z(it.first->second)].push_back(r);
  }
  double ll0 = 0;
  for (std::size_t q = 0; q < g.size(); ++q) {
    int ch = 0;
    for (int r : g[q]) ch += y[z(r)] > 0;
    if (ch != 1 || g[q].size() < 2) {
      err = msg("each case must have one chosen alternative among at least two; case %g has %d chosen of %d.",
                cs[z(g[q][0])], ch, static_cast<int>(g[q].size()));
      return false;
    }
    ll0 -= std::log(static_cast<double>(g[q].size()));
  }
  for (int j = 0; j < p; ++j) {
    bool var = false;
    for (std::size_t q = 0; q < g.size() && !var; ++q) {
      for (int r : g[q]) var = var || X(r, j) != X(g[q][0], j);
    }
    if (!var) {
      err = msg("`%s` does not vary among the alternatives of any case: its effect is not identified.",
                xn[z(j)].c_str());
      return false;
    }
  }
  std::vector<double> b(z(p), 0.0), gr;
  Mat H, V;
  double ll = llik(X, y, g, b, &gr, &H);
  {
    // collinear attributes: the information at 0 (a scatter of the
    // within-case deviations) is rank deficient
    std::vector<double> ev;
    Mat vv;
    eigsym(H, ev, vv);
    if (!(ev.back() > 1e-10 * ev.front())) {
      err = "the attributes are collinear among the alternatives: the information matrix is singular.";
      return false;
    }
  }
  bool conv = false;
  int it = 0;
  while (it < mi && !conv) {
    ++it;
    Mat G(p, 1), S;
    for (int j = 0; j < p; ++j) G(j, 0) = gr[z(j)];
    if (!solve(H, G, S)) {
      err = "the attributes are collinear among the alternatives: the information matrix is singular.";
      return false;
    }
    double f = 1, ln = 0;
    std::vector<double> bn(z(p));
    for (int h = 0; h < 40; ++h, f /= 2) {
      for (int j = 0; j < p; ++j) bn[z(j)] = b[z(j)] + f * S(j, 0);
      ln = llik(X, y, g, bn, nullptr, nullptr);
      if (ln >= ll - 1e-12 * (1 + std::fabs(ll))) break;
    }
    conv = std::fabs(ln - ll) <= tol * (std::fabs(ln) + tol);
    b = bn;
    ll = llik(X, y, g, b, &gr, &H);
  }
  if (ll > -1e-8 * static_cast<double>(g.size())) {
    err = "the choices are predicted perfectly (separation): the estimates do not exist.";
    return false;
  }
  if (!inv(H, V)) {
    err = "the information matrix is singular at the estimate: the attributes are collinear.";
    return false;
  }
  const double q = qnorm((1 + lev) / 2);
  std::vector<double> se(z(p)), zv(z(p)), pv(z(p)), orr(z(p)), lo(z(p)), hi(z(p));
  for (int j = 0; j < p; ++j) {
    se[z(j)] = std::sqrt(std::max(V(j, j), 0.0));
    zv[z(j)] = b[z(j)] / se[z(j)];
    pv[z(j)] = 2 * pnorm(-std::fabs(zv[z(j)]));
    orr[z(j)] = std::exp(b[z(j)]);
    lo[z(j)] = std::exp(b[z(j)] - q * se[z(j)]);
    hi[z(j)] = std::exp(b[z(j)] + q * se[z(j)]);
  }
  Node t = list();
  Node nm;
  nm.k = Node::STR;
  nm.s = xn;
  t.add("term", std::move(nm));
  t.add("est", vec(b));
  t.add("se", vec(se));
  t.add("z", vec(zv));
  t.add("p", vec(pv));
  t.add("or", vec(orr));
  t.add("lo", vec(lo));
  t.add("hi", vec(hi));
  out.add("coef", std::move(t));
  out.add("vcov", mnode(V));
  out.add("ll", num(ll));
  out.add("ll0", num(ll0));
  out.add("rho2", num(1 - ll / ll0));
  out.add("aic", num(-2 * ll + 2 * p));
  out.add("ncase", num(static_cast<double>(g.size())));
  out.add("nobs", num(n));
  out.add("iter", num(it));
  out.add("conv", lgl(conv));
  out.add("level", num(lev));
  return true;
}

}  // namespace svk
