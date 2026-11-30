// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// libcrimlab, learning: gasel(), predictor selection by the genetic
// algorithm of genalg.h (Berk 2016, sec. 8.3), the fitness computed here:
// minus the K-fold cross-validated loss of a learner fitted to an
// intercept and the predictors a binary chromosome switches on. Learners:
// "ols" (least squares; loss the squared error) and "logit" (logistic
// regression by Newton's method; loss the deviance -2 [y log p + (1 - y)
// log(1 - p)], p kept in [1e-10, 1 - 1e-10]); the loss is pooled over the
// held-out rows of all folds and divided by n. A fit that fails (a
// singular design, no convergence in 50 steps) has loss +Inf. Folds: row
// at position q of R's sample.int(n) after set.seed(seed) goes to fold
// q mod K. The run: population 0 from seed, generation g's step from
// seed + 1 + g, as gaopt() in R steps it.
#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <vector>

#include "genalg.h"

namespace svk {

namespace {

inline std::size_t z(int i) { return static_cast<std::size_t>(i); }

// coefficients of y on [1, x_s] at rows tr; false on failure
bool fitr(const Mat &x, const std::vector<double> &y, const std::vector<int> &s, const std::vector<int> &tr, int lg,
          std::vector<double> &b) {
  const int n = static_cast<int>(tr.size()), q = static_cast<int>(s.size()) + 1;
  if (n <= q) return false;
  Mat X(n, q);
  std::vector<double> yy(z(n));
  for (int i = 0; i < n; ++i) {
    X(i, 0) = 1.0;
    for (int c = 1; c < q; ++c) X(i, c) = x(tr[z(i)], s[z(c - 1)]);
    yy[z(i)] = y[z(tr[z(i)])];
  }
  if (!lg) return lsq(X, yy, b);
  b.assign(z(q), 0.0);
  for (int it = 0; it < 50; ++it) {
    Mat H(q, q), dv(q, 1), st;
    for (int i = 0; i < n; ++i) {
      double e = 0;
      for (int c = 0; c < q; ++c) e += X(i, c) * b[z(c)];
      const double p = 1.0 / (1.0 + std::exp(-e)), w = p * (1 - p);
      for (int c = 0; c < q; ++c) {
        dv(c, 0) += X(i, c) * (yy[z(i)] - p);
        for (int d = 0; d < q; ++d) H(c, d) += w * X(i, c) * X(i, d);
      }
    }
    if (!solve(H, dv, st)) return false;
    double mx = 0, bm = 0;
    for (int c = 0; c < q; ++c) {
      b[z(c)] += st(c, 0);
      mx = std::max(mx, std::fabs(st(c, 0))), bm = std::max(bm, std::fabs(b[z(c)]));
    }
    if (!std::isfinite(mx)) return false;
    if (mx < 1e-10 * (1 + bm)) return true;
  }
  return false;
}

}  // namespace

bool k_gasel(const Node &a, Node &out, std::string &err) {
  Mat x;
  std::vector<double> y;
  int nf = 0, mg = 0, stl = 0, seed = 0, lg = 0;
  if (!getm(a, "x", x, err) || !getv(a, "y", y, err) || !geti(a, "fold", nf, err, 2) ||
      !geti(a, "maxgen", mg, err, 1) || !geti(a, "stall", stl, err, 1) || !geti(a, "seed", seed, err, 0)) {
    return false;
  }
  const Node *ln = a.at("lrn");
  if (!ln || ln->k != Node::STR || ln->s.size() != 1 || (ln->s[0] != "ols" && ln->s[0] != "logit")) {
    err = "`lrn` must be \"ols\" or \"logit\".";
    return false;
  }
  lg = ln->s[0] == "logit";
  const int n = x.r, p = x.c;
  Ga g;
  if (!gaget(a, p, g, err)) return false;
  if (g.real) {
    err = "`type` must be \"binary\" for predictor selection.";
    return false;
  }
  if (static_cast<int>(y.size()) != n || nf > n) {
    err = msg("`y` must have one value per row of `x`, %d, and `fold` at most %d.", n, n);
    return false;
  }
  for (double e : y) {
    if (lg && e != 0 && e != 1) {
      err = "`y` must hold 0 and 1 for \"logit\".";
      return false;
    }
  }
  if (static_cast<double>(seed) + mg > 2147483647.0) {
    err = "`seed` + `maxgen` must be at most 2147483647.";
    return false;
  }
  std::vector<int> fo(z(n)), pool(z(n));
  {
    rng r(seed);
    for (int i = 0; i < n; ++i) pool[z(i)] = i;
    for (int q = 0, m = n; q < n; ++q) {
      const int j = static_cast<int>(r.index(m));
      fo[z(pool[z(j)])] = q % nf;
      pool[z(j)] = pool[z(--m)];
    }
  }
  std::map<std::vector<char>, double> memo;
  auto loss = [&](const std::vector<char> &ch) {
    auto it = memo.find(ch);
    if (it != memo.end()) return it->second;
    std::vector<int> s;
    for (int j = 0; j < p; ++j) {
      if (ch[z(j)]) s.push_back(j);
    }
    double tot = 0;
    for (int k = 0; k < nf && std::isfinite(tot); ++k) {
      std::vector<int> tr, te;
      for (int i = 0; i < n; ++i) (fo[z(i)] == k ? te : tr).push_back(i);
      std::vector<double> b;
      if (!fitr(x, y, s, tr, lg, b)) {
        tot = HUGE_VAL;
        break;
      }
      for (int i : te) {
        double e = b[0];
        for (std::size_t c = 0; c < s.size(); ++c) e += b[c + 1] * x(i, s[c]);
        if (!lg) {
          tot += (y[z(i)] - e) * (y[z(i)] - e);
        } else {
          const double pr = std::min(1 - 1e-10, std::max(1e-10, 1.0 / (1.0 + std::exp(-e))));
          tot += -2 * (y[z(i)] * std::log(pr) + (1 - y[z(i)]) * std::log(1 - pr));
        }
      }
    }
    return memo[ch] = tot / n;
  };
  Mat pop = gainit(g, seed);
  std::vector<double> fit(z(g.np)), hist, best(z(p), 0.0);
  std::vector<char> ch(z(p));
  double bf = -HUGE_VAL;
  int gen = 0, st = 0;
  for (;;) {
    for (int i = 0; i < g.np; ++i) {
      for (int j = 0; j < p; ++j) ch[z(j)] = pop(i, j) != 0;
      fit[z(i)] = -loss(ch);
    }
    ++gen;
    int bi = -1;
    for (int i = 0; i < g.np; ++i) {
      if (fit[z(i)] > bf && (bi < 0 || fit[z(i)] > fit[z(bi)])) bi = i;
    }
    if (bi >= 0) {
      bf = fit[z(bi)], st = 0;
      for (int j = 0; j < p; ++j) best[z(j)] = pop(bi, j);
    } else {
      ++st;
    }
    hist.push_back(-bf);
    if (gen >= mg || st >= stl) break;
    pop = gastep(g, pop, fit, seed + gen);
  }
  std::vector<double> sel;
  for (int j = 0; j < p; ++j) {
    if (best[z(j)] != 0) sel.push_back(j + 1);
  }
  out.add("sel", ivec(sel));
  out.add("loss", num(-bf));
  out.add("hist", vec(hist));
  out.add("ngen", ival(gen));
  out.add("nfit", ival(static_cast<double>(memo.size())));
  out.add("pop", mnode(pop));
  out.add("fold", ivec(std::vector<double>(fo.begin(), fo.end())));
  return true;
}

}  // namespace svk
