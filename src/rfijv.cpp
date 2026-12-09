// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, learning: rfijv(), the variance of a regression forest's
// prediction by the infinitesimal jackknife (Wager, Hastie and Efron
// 2014; Berk 2016, sec. 5.12), the kernel of rfor(ijv = TRUE). The forest
// is clab_rfork()'s (same arguments, same trees); the in-bag counts N_bi
// are replayed from its bag draws (kutil::rng seeded by seed * 1000003 +
// b, as src/rf.cpp draws them: replayed, not new draws). With t_b(z) the
// tree's prediction and B trees,
//   C_i = (1/B) sum_b (N_bi - mean_b N_bi)(t_b(z) - mean_b t_b(z)),
//   repl (bootstrap of n): V = sum_i C_i^2 - (n / B^2) sum_b (t_b - tbar)^2
//   (the bias-corrected V_IJ-U of their eq. (7)),
//   without (subsamples of s rows): V = (n - 1)/n (n / (n - s))^2 sum C_i^2
//   (Wager and Athey 2018, eq. (8)), no correction.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

#include "crimlab.h"
#include "kutil.h"
#include "svk.h"

namespace svk {

namespace {
inline std::size_t z(int i) { return static_cast<std::size_t>(i); }
}  // namespace

bool k_rfijv(const Node &a, Node &out, std::string &err) {
  Mat x, nx;
  std::vector<double> y;
  int nt = 0, mtry = 0, mn = 0;
  double fr = 0, imb = 0, sd = 0;
  bool repl = true, hon = false;
  if (!getm(a, "x", x, err) || !getv(a, "y", y, err) || !getm(a, "newx", nx, err) || !geti(a, "ntree", nt, err, 2) ||
      !geti(a, "minnode", mn, err, 1) || !getd(a, "frac", fr, err, 0.0, 1.0) || !getb(a, "repl", repl, err) ||
      !getb(a, "hon", hon, err) || !getd(a, "imb", imb, err, 0.0, 0.5) || !getd(a, "seed", sd, err, 0.0, 4294967295.0)) {
    return false;
  }
  const int n = x.r, p = x.c, ne = nx.r;
  const unsigned int seed = static_cast<unsigned int>(sd);
  if (sd != std::floor(sd)) {
    err = "`seed` must be one whole number from 0 to 4294967295.";
    return false;
  }
  mtry = std::min(static_cast<int>(std::ceil(std::sqrt(static_cast<double>(p)) + 20.0)), p);
  if (has(a, "mtry") && !geti(a, "mtry", mtry, err, 1)) return false;
  if (static_cast<int>(y.size()) != n || n < 2 || nx.c != p || mtry > p) {
    err = msg("`y` must have one value per row of `x` (at least 2), `newx` its %d columns, `mtry` at most %d.", p, p);
    return false;
  }
  const int m = static_cast<int>(std::lround(fr * n));
  if (m < (hon ? 2 : 1) || (!repl && m >= n)) {
    err = "`frac` leaves too few rows in a bag (or, without replacement, all of them).";
    return false;
  }
  const std::int64_t room = static_cast<std::int64_t>(nt) * (2 * m + 1);
  if (!cap(static_cast<double>(room), 2e8, "the nodes of the forest", err)) return false;
  std::vector<double> work(z(p) * 255 + 4 * z(n) + 768 + z(ne) + 5 * (2 * z(n) + 1)), pred(z(ne));
  std::vector<int> iwork((static_cast<std::size_t>(n + ne) * z(p) + 3) / 4 + 4 * z(n) + z(ne) + z(p) + 1);
  std::vector<int> off(z(nt) + 1), var(static_cast<std::size_t>(room)), lft(var.size()), rgt(var.size());
  std::vector<double> cut(var.size()), val(var.size());
  const int rc = clab_rfork(x.v.data(), n, p, y.data(), nullptr, nx.v.data(), ne, nt, mtry, mn, fr, repl, hon, imb,
                            seed, pred.data(), nullptr, work.data(), iwork.data(),
                            off.data(), var.data(), lft.data(), rgt.data(), cut.data(), val.data());
  if (rc != CLAB_OK) {
    err = rc == CLAB_EINTR ? "" : msg("%s", clab_strerror(rc));
    return false;
  }
  // the in-bag counts, replayed as src/rf.cpp draws the bags (all rows train)
  std::vector<double> N(z(n) * z(nt), 0.0);
  std::vector<int> stk(z(n));
  for (int b = 0; b < nt; ++b) {
    kutil::rng g(static_cast<std::uint64_t>(seed) * 1000003ULL + b);
    double *cb = &N[z(b) * z(n)];
    if (repl) {
      for (int k = 0; k < m; ++k) cb[g.below(n)] += 1;
    } else {
      for (int k = 0; k < n; ++k) stk[z(k)] = k;
      for (int k = 0; k < m; ++k) {
        const int r = k + g.below(n - k);
        std::swap(stk[z(k)], stk[z(r)]);
        cb[stk[z(k)]] += 1;
      }
    }
  }
  std::vector<double> tb(z(ne) * z(nt)), se(z(ne)), vr(z(ne)), nb(z(n), 0.0);
  for (int b = 0; b < nt; ++b) {
    for (int k = 0; k < ne; ++k) {
      int nd = off[z(b)];
      while (var[z(nd)] >= 0) nd = nx(k, var[z(nd)]) <= cut[z(nd)] ? lft[z(nd)] : rgt[z(nd)];
      tb[z(b) * z(ne) + z(k)] = val[z(nd)];
    }
    for (int i = 0; i < n; ++i) nb[z(i)] += N[z(b) * z(n) + z(i)] / nt;
  }
  for (int k = 0; k < ne; ++k) {
    double tm = 0, vb = 0, s = 0;
    for (int b = 0; b < nt; ++b) tm += tb[z(b) * z(ne) + z(k)] / nt;
    for (int b = 0; b < nt; ++b) vb += (tb[z(b) * z(ne) + z(k)] - tm) * (tb[z(b) * z(ne) + z(k)] - tm);
    for (int i = 0; i < n; ++i) {
      double c = 0;
      for (int b = 0; b < nt; ++b) c += (N[z(b) * z(n) + z(i)] - nb[z(i)]) * (tb[z(b) * z(ne) + z(k)] - tm);
      c /= nt;
      s += c * c;
    }
    vr[z(k)] = repl ? s - static_cast<double>(n) * vb / (static_cast<double>(nt) * nt)
                    : (n - 1.0) / n * (static_cast<double>(n) / (n - m)) * (static_cast<double>(n) / (n - m)) * s;
    se[z(k)] = std::sqrt(std::max(vr[z(k)], 0.0));
  }
  Node tm = vec(tb);
  tm.dim = {ne, nt};
  out.add("pred", vec(pred));
  out.add("var", vec(vr));
  out.add("se", vec(se));
  out.add("trees", tm);
  Node nm = vec(N);
  nm.dim = {n, nt};
  out.add("inbag", ivec(nm.d));
  return true;
}

// --- the walks, proximities and Gini importance of rfcls() -----------------

// The node (from 0, over the forest) each row of x reaches in each tree
// of a kept model (off, var, cut, lft, rgt and, classifying, cat and cs
// with ncat): an n by B matrix; with k (classes from 0) and w (a weight
// per row, or per row and tree), the weighted class counts of every node,
// nodes by K, each step's sums added as rowsum() adds them.
bool k_rfwalk(const Node &a, Node &out, std::string &err) {
  std::vector<double> off, var, cut, lft, rgt, cat, cs, ncat, k;
  Mat x, w;
  double K = 0;
  if (!getv(a, "off", off, err) || !getv(a, "var", var, err) || !getv(a, "cut", cut, err) ||
      !getv(a, "lft", lft, err, false, true) || !getv(a, "rgt", rgt, err) || !getv(a, "cat", cat, err, false, true) ||
      !getv(a, "cs", cs, err, false, true) || !getv(a, "ncat", ncat, err, false, true) || !getm(a, "x", x, err, true) ||
      !getv(a, "k", k, err, false, true) || !getm(a, "w", w, err, false, true) || !getd(a, "K", K, err, 0, 1e9)) {
    return false;
  }
  const std::size_t n = static_cast<std::size_t>(x.r), B = off.size() - 1, nk = static_cast<std::size_t>(K);
  const bool cls = !cat.empty(), wc = !k.empty();
  // a classification forest (rfcls()) goes left to the next node and has
  // no lft; the trees of a regression forest name their left nodes
  if (!cls && lft.size() != var.size()) {
    err = "`lft` must be a numeric vector.";
    return false;
  }
  // w: a column of weights per row, or a matrix of n by B
  const bool wm = w.c > 1;
  std::vector<double> nd(n * B), cnt(wc ? var.size() * nk : 0), tmp(cnt.size(), 0);
  std::vector<char> mk(cnt.size(), 0);
  std::vector<std::size_t> act, used;
  for (std::size_t b = 0; b < B; ++b) {
    for (std::size_t r = 0; r < n; ++r) nd[b * n + r] = off[b];
  }
  auto add = [&](const std::vector<std::size_t> &ii) {
    if (!wc) return;
    for (std::size_t i : ii) {
      const std::size_t g = static_cast<std::size_t>(nd[i]) * nk + static_cast<std::size_t>(k[i % n]);
      if (!mk[g]) {
        mk[g] = 1;
        used.push_back(g);
      }
      tmp[g] += wm ? w.v[i] : w.v[i % n];
    }
    for (std::size_t g : used) {
      cnt[g] = cnt[g] + tmp[g];
      tmp[g] = 0;
      mk[g] = 0;
    }
    used.clear();
  };
  for (std::size_t i = 0; i < nd.size(); ++i) act.push_back(i);
  add(act);
  for (;;) {
    act.clear();
    for (std::size_t i = 0; i < nd.size(); ++i) {
      if (var[static_cast<std::size_t>(nd[i])] >= 0) act.push_back(i);
    }
    if (act.empty()) break;
    if (kutil::stop(static_cast<double>(act.size()))) {
      err.clear();
      return false;
    }
    for (std::size_t i : act) {
      const std::size_t at = static_cast<std::size_t>(nd[i]);
      const std::size_t j = static_cast<std::size_t>(var[at]);
      const double xv = x.v[j * n + i % n];
      if (cls) {
        const double ct = cat[at], L = ncat[j];
        const double c0 = xv >= 0 && xv < L ? std::floor(xv) : -1;
        const bool lf = ct < 0 ? xv <= cut[at] : cs[static_cast<std::size_t>(std::fmax(ct, 0) + c0 + 1)] != 0;
        nd[i] = lf ? static_cast<double>(at) + 1 : rgt[at];
      } else {
        nd[i] = xv <= cut[at] ? lft[at] : rgt[at];
      }
    }
    add(act);
  }
  Mat N(static_cast<int>(n), static_cast<int>(B));
  N.v = nd;
  Node nn = mnode(N);
  nn.k = Node::INT;
  out.add("node", nn);
  if (wc) {
    Mat C(static_cast<int>(var.size()), static_cast<int>(nk));
    for (std::size_t g = 0; g < var.size(); ++g) {
      for (std::size_t c = 0; c < nk; ++c) C(static_cast<int>(g), static_cast<int>(c)) = cnt[g * nk + c];
    }
    out.add("cnt", mnode(C));
  }
  return true;
}

// Proximities: the share of trees in which two rows share a leaf; with
// inb (the bag counts, rows by trees), over the trees that left both rows
// out of their bag (0 for a pair never out together; 1 on the diagonal).
bool k_rfprx(const Node &a, Node &out, std::string &err) {
  Mat nd, inb;
  if (!getm(a, "nd", nd, err) || !getm(a, "inb", inb, err, false, true)) return false;
  const int n = nd.r, B = nd.c;
  if (!cap(static_cast<double>(n) * n, 2147483647.0, "the proximities", err)) return false;
  Mat P(n, n), D;
  if (inb.r > 0) D = Mat(n, n);
  for (int b = 0; b < B; ++b) {
    if (kutil::stop(static_cast<double>(n) * n)) {
      err.clear();
      return false;
    }
    for (int j = 0; j < n; ++j) {
      if (inb.r > 0 && inb(j, b) != 0) continue;
      for (int i = 0; i < n; ++i) {
        if (inb.r > 0 && inb(i, b) != 0) continue;
        P(i, j) = P(i, j) + (nd(i, b) == nd(j, b));
        if (inb.r > 0) D(i, j) = D(i, j) + 1;
      }
    }
  }
  for (std::size_t q = 0; q < P.v.size(); ++q) {
    P.v[q] = inb.r > 0 ? (D.v[q] > 0 ? P.v[q] / std::fmax(D.v[q], 1) : 0) : P.v[q] / B;
  }
  if (inb.r > 0) {
    for (int i = 0; i < n; ++i) P(i, i) = 1;
  }
  out.add("P", mnode(P));
  return true;
}

// Gini importance from the class counts of every node, per column: the
// weighted decrease of Gini impurity at its splits, summed over the trees,
// over the number of trees and the total weight.
bool k_rfgini(const Node &a, Node &out, std::string &err) {
  std::vector<double> off, var, rgt;
  Mat cnt;
  double p = 0;
  if (!getv(a, "off", off, err) || !getv(a, "var", var, err) || !getv(a, "rgt", rgt, err) ||
      !getm(a, "cnt", cnt, err) || !getd(a, "p", p, err, 0, 1e9)) {
    return false;
  }
  const int m = cnt.r, K = cnt.c;
  std::vector<double> W(static_cast<std::size_t>(m)), G(W.size());
  for (int i = 0; i < m; ++i) {
    long double s = 0;
    for (int c = 0; c < K; ++c) s += cnt(i, c);
    W[static_cast<std::size_t>(i)] = static_cast<double>(s);
  }
  for (int i = 0; i < m; ++i) {
    const double wi = W[static_cast<std::size_t>(i)], dv = std::fmax(wi, std::numeric_limits<double>::min());
    long double s = 0;
    for (int c = 0; c < K; ++c) {
      const double q = cnt(i, c) / dv;
      s += static_cast<long double>(q) * q;
    }
    G[static_cast<std::size_t>(i)] = wi * (1 - static_cast<double>(s));
  }
  std::vector<double> imp(static_cast<std::size_t>(p), 0);
  for (std::size_t s = 0; s < var.size(); ++s) {
    if (!(var[s] >= 0)) continue;
    const double d = G[s] - G[s + 1] - G[static_cast<std::size_t>(rgt[s])];
    imp[static_cast<std::size_t>(var[s])] += d;
  }
  const double nb = static_cast<double>(off.size() - 1);
  for (double &v : imp) v = v / nb / W[0];
  out.add("imp", vec(imp));
  return true;
}

}  // namespace svk
