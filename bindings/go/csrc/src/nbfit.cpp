// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, nbfit(): naive Bayes (James et al. 2021, An Introduction to
// Statistical Learning, 2nd ed., section 4.4.4). Each numeric column is
// normal within a class (mean and standard deviation of the class's rows),
// each categorical one has the probabilities (count + a) / (n_k + L a) of
// its L levels; the log posterior is log pi_k plus the sum of the columns'
// log densities, normalised by softmax (NaN when every class has
// probability 0, as a level unseen in every class with laplace 0 gives).
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "lrn2k.h"
#include "svk.h"

namespace nbk {
using svk::Mat;
using svk::Node;

// The table: K rows; column j takes 2 columns (mean, sd) or ncat[j].
int width(const std::vector<double> &ncat, std::vector<int> &off) {
  off.assign(ncat.size() + 1, 0);
  for (std::size_t j = 0; j < ncat.size(); ++j) off[j + 1] = off[j] + (ncat[j] > 0 ? static_cast<int>(ncat[j]) : 2);
  return off.back();
}

// Posteriors and classes of the rows of z into out; false (err) for a
// category that is not a level.
bool fore(const Mat &z, const std::vector<double> &ncat, const Mat &tab, const std::vector<double> &pr, Node &out,
          const char *pn, const char *cn, std::string &err) {
  const int K = tab.r, p = z.c;
  std::vector<int> off;
  width(ncat, off);
  Mat P(z.r, K);
  std::vector<double> d(static_cast<std::size_t>(K)), c(static_cast<std::size_t>(z.r));
  for (int i = 0; i < z.r; ++i) {
    for (int k = 0; k < K; ++k) d[static_cast<std::size_t>(k)] = std::log(pr[static_cast<std::size_t>(k)]);
    for (int j = 0; j < p; ++j) {
      const double v = z(i, j), L = ncat[static_cast<std::size_t>(j)];
      const int o = off[static_cast<std::size_t>(j)];
      if (L > 0 && !(v >= 0 && v < L && v == std::floor(v))) {
        err = svk::msg("column %d of `newx` holds a category not seen in `x`.", j + 1);
        return false;
      }
      for (int k = 0; k < K; ++k) {
        double &e = d[static_cast<std::size_t>(k)];
        if (L > 0) {
          e += std::log(tab(k, o + static_cast<int>(v)));
        } else {
          const double s = tab(k, o + 1), u = (v - tab(k, o)) / s;
          e += -(0.918938533204672741780329736406 + 0.5 * u * u + std::log(s));
        }
      }
    }
    double mx = -std::numeric_limits<double>::infinity();
    for (double e : d) mx = std::max(mx, e);
    if (std::isfinite(mx)) lrn2k::smax(d.data(), K);
    for (int k = 0; k < K; ++k) P(i, k) = std::isfinite(mx) ? d[static_cast<std::size_t>(k)] : std::nan("");
    c[static_cast<std::size_t>(i)] = std::isfinite(mx) ? lrn2k::amax(P, i) : std::nan("");
  }
  out.add(pn, svk::mnode(P));
  out.add(cn, svk::ivec(c));
  return true;
}

}  // namespace nbk

namespace svk {

// nbfit: x (n x p; a categorical column holds level codes 0..L-1), ncat
// NULL (all numeric) or p level counts (0: numeric), y class codes,
// laplace >= 0, prior NULL or K positive numbers summing to 1, newx; or
// mdl and newx.
bool k_nbfit(const Node &a, Node &out, std::string &err) {
  using namespace nbk;
  Mat X, z, tab;
  std::vector<double> ncat, pr;
  int p = 0;
  if (has(a, "mdl")) {
    const Node *m = nullptr;
    if (!lrn2k::mread(a, "nbfit", m, p, err) || !getv(*m, "ncat", ncat, err) || !getm(*m, "tab", tab, err) ||
        !getv(*m, "prior", pr, err))
      return false;
    std::vector<int> off;
    bool ok = static_cast<int>(ncat.size()) == p && static_cast<int>(pr.size()) == tab.r;
    for (double v : ncat) ok = ok && v >= 0 && v == std::floor(v) && v < 1e6;
    if (ok) ok = width(ncat, off) == tab.c;
    for (int j = 0; ok && j < p; ++j) {
      for (int k = 0; k < tab.r; ++k) ok = ok && (ncat[static_cast<std::size_t>(j)] > 0 || tab(k, off[static_cast<std::size_t>(j)] + 1) > 0);
    }
    if (!ok) {
      err = "`mdl`: `ncat`, `tab` and `prior` do not match its classes and columns.";
      return false;
    }
    if (!lrn2k::newx(a, p, z, err)) return false;
    if (z.r == 0) {
      err = "`newx` must be a numeric matrix.";
      return false;
    }
    return fore(z, ncat, tab, pr, out, "post", "class", err);
  }
  std::vector<int> y;
  int K = 0;
  if (!getm(a, "x", X, err) || !lrn2k::ycode(a, "y", X.r, K, y, err)) return false;
  const int n = X.r;
  p = X.c;
  ncat.assign(static_cast<std::size_t>(p), 0.0);
  if (has(a, "ncat") && !getv(a, "ncat", ncat, err)) return false;
  bool ok = static_cast<int>(ncat.size()) == p;
  for (double v : ncat) ok = ok && v >= 0 && v == std::floor(v) && v < 1e6;
  if (!ok) {
    err = msg("`ncat` must be %d level counts, 0 for a numeric column.", p);
    return false;
  }
  double lap = 0;
  if (has(a, "laplace") && !getd(a, "laplace", lap, err, 0, 1e300)) return false;
  std::vector<int> nk(static_cast<std::size_t>(K), 0);
  for (int c : y) ++nk[static_cast<std::size_t>(c)];
  for (int k = 0; k < K; ++k) {
    if (nk[static_cast<std::size_t>(k)] < 2) {
      err = msg("class %d has one row.", k);
      return false;
    }
  }
  if (has(a, "prior")) {
    if (!getv(a, "prior", pr, err)) return false;
    double s = 0;
    ok = static_cast<int>(pr.size()) == K;
    for (double v : pr) ok = ok && v > 0, s += v;
    if (!ok || std::fabs(s - 1) > 1e-8) {
      err = msg("`prior` must be %d positive numbers that sum to 1.", K);
      return false;
    }
  } else {
    for (int k = 0; k < K; ++k) pr.push_back(static_cast<double>(nk[static_cast<std::size_t>(k)]) / n);
  }
  std::vector<int> off;
  tab = Mat(K, width(ncat, off));
  std::vector<double> v;
  for (int j = 0; j < p; ++j) {
    const double L = ncat[static_cast<std::size_t>(j)];
    const int o = off[static_cast<std::size_t>(j)];
    for (int k = 0; k < K; ++k) {
      v.clear();
      for (int i = 0; i < n; ++i) {
        if (y[static_cast<std::size_t>(i)] == k) v.push_back(X(i, j));
      }
      if (L > 0) {
        for (double e : v) {
          if (!(e >= 0 && e < L && e == std::floor(e))) {
            err = msg("column %d of `x` must hold the level codes 0 to %g.", j + 1, L - 1);
            return false;
          }
          tab(k, o + static_cast<int>(e)) += 1;
        }
        for (int l = 0; l < static_cast<int>(L); ++l) tab(k, o + l) = (tab(k, o + l) + lap) / (v.size() + L * lap);
      } else {
        double s = 0;
        for (double e : v) s += e;
        tab(k, o) = s / static_cast<double>(v.size());
        tab(k, o + 1) = sdv(v.data(), static_cast<int>(v.size()));
        if (!(tab(k, o + 1) > 0)) {
          err = msg("column `x%d` is constant in class %d.", j + 1, k);
          return false;
        }
      }
    }
  }
  out.add("prior", vec(pr));
  out.add("tab", mnode(tab));
  if (!nbk::fore(X, ncat, tab, pr, out, "post", "class", err) || !lrn2k::newx(a, p, z, err)) return false;
  if (z.r > 0 && !nbk::fore(z, ncat, tab, pr, out, "ppost", "pred", err)) return false;
  Node m = lrn2k::mhead("nbfit", p, a);
  m.add("ncat", ivec(ncat));
  m.add("prior", vec(pr));
  m.add("tab", mnode(tab));
  lrn2k::mlev(m, a, K);
  out.add("mdl", m);
  return true;
}

}  // namespace svk
