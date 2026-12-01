// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, learning: the genetic algorithm of genalg.h and gastep(),
// one generation for a caller that computes the fitness itself (R's
// gaopt(), the other bindings): Berk (2016, sec. 8.3).
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "genalg.h"

namespace svk {

namespace {
inline std::size_t z(int i) { return static_cast<std::size_t>(i); }

bool word(const Node &a, const char *nm, const char *a0, const char *a1, int &k, std::string &err) {
  const Node *n = a.at(nm);
  if (n && n->k == Node::STR && n->s.size() == 1 && (n->s[0] == a0 || n->s[0] == a1)) {
    k = n->s[0] == a1;
    return true;
  }
  err = msg("`%s` must be \"%s\" or \"%s\".", nm, a0, a1);
  return false;
}
}  // namespace

bool gaget(const Node &a, int nv, Ga &g, std::string &err) {
  g.nv = nv;
  int ox = 0;
  if (!geti(a, "popsize", g.np, err, 2) || !getd(a, "pc", g.pc, err, 0.0, 1.0) || !geti(a, "elite", g.elite, err, 0) ||
      !geti(a, "tour", g.tour, err, 1) || !getd(a, "sigma", g.sigma, err, 0.0, HUGE_VAL) ||
      !word(a, "xover", "onepoint", "uniform", ox, err) || !word(a, "type", "binary", "real", g.real, err)) {
    return false;
  }
  g.unif = ox;
  g.pm = 1.0 / nv;
  if (has(a, "pm") && !getd(a, "pm", g.pm, err, 0.0, 1.0)) return false;
  if (g.elite >= g.np) {
    err = msg("`elite` must be below `popsize`, %d.", g.np);
    return false;
  }
  if (g.real) {
    if (!getv(a, "lo", g.lo, err) || !getv(a, "hi", g.hi, err)) return false;
    if (static_cast<int>(g.lo.size()) != nv || static_cast<int>(g.hi.size()) != nv) {
      err = msg("`lo` and `hi` must have one bound per gene, %d.", nv);
      return false;
    }
    for (int j = 0; j < nv; ++j) {
      if (!(g.lo[z(j)] < g.hi[z(j)])) {
        err = "`lo` must be below `hi` for every gene.";
        return false;
      }
    }
  }
  return true;
}

Mat gainit(const Ga &g, int seed) {
  rng r(seed);
  Mat p(g.np, g.nv);
  for (int i = 0; i < g.np; ++i)
    for (int j = 0; j < g.nv; ++j) {
      const double u = r.unif();
      p(i, j) = g.real ? g.lo[z(j)] + u * (g.hi[z(j)] - g.lo[z(j)]) : (u < 0.5 ? 1.0 : 0.0);
    }
  return p;
}

Mat gastep(const Ga &g, const Mat &pop, const std::vector<double> &fit, int seed) {
  rng r(seed);
  std::vector<double> f = fit;
  for (double &e : f) {
    if (std::isnan(e)) e = -HUGE_VAL;
  }
  std::vector<int> o(z(g.np));
  for (int i = 0; i < g.np; ++i) o[z(i)] = i;
  std::stable_sort(o.begin(), o.end(), [&](int a, int b) { return f[z(a)] > f[z(b)]; });
  Mat nx(g.np, g.nv);
  int k = 0;
  for (; k < g.elite; ++k)
    for (int j = 0; j < g.nv; ++j) nx(k, j) = pop(o[z(k)], j);
  auto tour = [&]() {
    int b = static_cast<int>(r.index(g.np));
    for (int t = 1; t < g.tour; ++t) {
      const int c = static_cast<int>(r.index(g.np));
      if (f[z(c)] > f[z(b)]) b = c;
    }
    return b;
  };
  std::vector<double> c1(z(g.nv)), c2(z(g.nv));
  while (k < g.np) {
    const int p1 = tour(), p2 = tour();
    for (int j = 0; j < g.nv; ++j) c1[z(j)] = pop(p1, j), c2[z(j)] = pop(p2, j);
    if (r.unif() < g.pc) {
      if (g.unif) {
        for (int j = 0; j < g.nv; ++j) {
          if (r.unif() < 0.5) std::swap(c1[z(j)], c2[z(j)]);
        }
      } else if (g.nv > 1) {
        const int cut = 1 + static_cast<int>(r.index(g.nv - 1));
        for (int j = cut; j < g.nv; ++j) std::swap(c1[z(j)], c2[z(j)]);
      }
    }
    for (std::vector<double> *c : {&c1, &c2}) {
      for (int j = 0; j < g.nv; ++j) {
        if (r.unif() >= g.pm) continue;
        double &e = (*c)[z(j)];
        if (!g.real) {
          e = 1.0 - e;
        } else {
          const double w = g.hi[z(j)] - g.lo[z(j)];
          e = std::min(g.hi[z(j)], std::max(g.lo[z(j)], e + r.rnorm(0.0, g.sigma * w)));
        }
      }
    }
    for (int j = 0; j < g.nv; ++j) nx(k, j) = c1[z(j)];
    if (++k < g.np) {
      for (int j = 0; j < g.nv; ++j) nx(k, j) = c2[z(j)];
      ++k;
    }
  }
  return nx;
}

bool k_gastep(const Node &a, Node &out, std::string &err) {
  int nv = 0, gen = 0, seed = 0;
  Ga g;
  if (!geti(a, "nv", nv, err, 1) || !geti(a, "gen", gen, err, 0) || !geti(a, "seed", seed, err, 0) ||
      !gaget(a, nv, g, err)) {
    return false;
  }
  if (static_cast<double>(seed) + 1.0 + gen > 2147483647.0) {
    err = "`seed` + `gen` + 1 must be at most 2147483647.";
    return false;
  }
  Mat p;
  if (!has(a, "pop")) {
    p = gainit(g, seed);
  } else {
    Mat q;
    std::vector<double> f;
    if (!getm(a, "pop", q, err) || !getv(a, "fit", f, err, true)) return false;
    if (q.r != g.np || q.c != nv || static_cast<int>(f.size()) != g.np) {
      err = msg("`pop` must be %d x %d and `fit` hold %d values.", g.np, nv, g.np);
      return false;
    }
    p = gastep(g, q, f, seed + 1 + gen);
  }
  out.add("pop", mnode(p));
  return true;
}

}  // namespace svk
