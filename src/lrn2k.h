// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// Shared readers of the baseline learners on the kernel table of svk.h
// (ldafit.cpp, knnfit.cpp, nbfit.cpp, qrfor.cpp, gamfit.cpp): class codes,
// the head of a kept model ("crimlab model", version 1) and its check,
// rows to forecast, and the softmax of log scores. Nothing here knows R.
#ifndef CLAB_LRN2K_H
#define CLAB_LRN2K_H
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "svk.h"

namespace lrn2k {
using svk::Mat;
using svk::Node;

// Classes coded 0..K-1, one per row, K >= 2, every class with a row.
inline bool ycode(const Node &a, const char *nm, int n, int &K, std::vector<int> &y, std::string &err) {
  std::vector<double> v;
  if (!svk::getv(a, nm, v, err)) return false;
  if (static_cast<int>(v.size()) != n) {
    err = svk::msg("`%s` must have one value per row of `x`, %d.", nm, n);
    return false;
  }
  K = 0;
  y.assign(v.size(), 0);
  for (std::size_t i = 0; i < v.size(); ++i) {
    if (v[i] < 0 || v[i] != std::floor(v[i]) || v[i] > 1e6) {
      err = svk::msg("`%s` must be class codes 0, 1, 2, ...", nm);
      return false;
    }
    y[i] = static_cast<int>(v[i]);
    K = std::max(K, y[i] + 1);
  }
  std::vector<int> nk(static_cast<std::size_t>(K), 0);
  for (int c : y) ++nk[static_cast<std::size_t>(c)];
  // one class only: the words of R's check
  if (std::count(nk.begin(), nk.end(), 0) == K - 1) {
    err = svk::msg("`%s` is constant.", nm);
    return false;
  }
  if (K < 2 || *std::min_element(nk.begin(), nk.end()) == 0) {
    err = svk::msg("`%s` must hold two or more classes, each code from 0 to the largest with a row.", nm);
    return false;
  }
  return true;
}

// The head of a kept model and its column names `nm`: the argument `nm`
// when it names the p columns, else pre1, pre2, ... as R names the columns
// of a matrix without names (R passes its own names in place of these).
inline Node mhead(const char *kind, int p, const Node &a, const char *pre = "x") {
  Node m = svk::list();
  m.add("fmt", svk::str("crimlab model"));
  m.add("ver", svk::ival(1));
  m.add("kind", svk::str(kind));
  m.add("p", svk::ival(p));
  Node nm;
  nm.k = Node::STR;
  const Node *g = a.at("nm");
  if (g && g->k == Node::STR && static_cast<int>(g->s.size()) == p) {
    nm.s = g->s;
  } else {
    for (int j = 1; j <= p; ++j) nm.s.push_back(pre + std::to_string(j));
  }
  m.add("nm", nm);
  return m;
}

// The class labels `lev` at the end of a kept model: the argument `lev`
// when it names the K classes, else the codes 0 to K - 1 as text (R's
// labels of classes given as those codes).
inline void mlev(Node &m, const Node &a, int K) {
  Node lv;
  lv.k = Node::STR;
  const Node *g = a.at("lev");
  if (g && g->k == Node::STR && static_cast<int>(g->s.size()) == K) {
    lv.s = g->s;
  } else {
    for (int j = 0; j < K; ++j) lv.s.push_back(std::to_string(j));
  }
  m.add("lev", lv);
}

// A string argument, or def when it is absent.
inline std::string gstr(const Node &a, const char *nm, const char *def) {
  const Node *n = a.at(nm);
  return n && n->k == Node::STR && !n->s.empty() ? n->s[0] : std::string(def);
}

// The kept model `mdl` of kind, checked: its head and its p columns.
inline bool mread(const Node &a, const char *kind, const Node *&m, int &p, std::string &err) {
  m = a.at("mdl");
  if (!m || m->k != Node::LIST || gstr(*m, "fmt", "") != "crimlab model") {
    err = svk::msg("`mdl` must be a kept model: the `mdl` of %s().", kind);
    return false;
  }
  double ver = 0;
  if (!svk::getd(*m, "ver", ver, err, -1e300, 1e300)) return false;
  if (ver != 1) {
    err = svk::msg("`mdl` is a model of format version %g; this crimlab reads version 1.", ver);
    return false;
  }
  if (gstr(*m, "kind", "") != kind) {
    err = svk::msg("`mdl$kind` must be \"%s\".", kind);
    return false;
  }
  return svk::geti(*m, "p", p, err, 1);
}

// The rows to forecast, `newx` with p columns; an empty matrix when absent.
inline bool newx(const Node &a, int p, Mat &z, std::string &err) {
  if (!svk::getm(a, "newx", z, err, false, true)) return false;
  if (z.r > 0 && z.c != p) {
    err = svk::msg("`newx` must have the %d columns of `x`.", p);
    return false;
  }
  return true;
}

// d (K log scores) into probabilities: exp(d - max) over their sum.
inline void smax(double *d, int K) {
  const double mx = *std::max_element(d, d + K);
  double s = 0;
  for (int k = 0; k < K; ++k) s += d[k] = std::exp(d[k] - mx);
  for (int k = 0; k < K; ++k) d[k] /= s;
}

// The class of largest probability in row i of P (the first of ties).
inline double amax(const Mat &P, int i) {
  int b = 0;
  for (int k = 1; k < P.c; ++k) {
    if (P(i, k) > P(i, b)) b = k;
  }
  return b;
}

}  // namespace lrn2k
#endif
