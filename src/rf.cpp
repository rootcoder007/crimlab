// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, learning: random forests (Breiman 2001,
// doi:10.1023/A:1010933404324) for regression and for the probability of
// a 0/1 outcome (the mean of the outcome in a leaf; the variance split of a
// 0/1 outcome is the Gini split). Each column is cut once into at most 256
// bins at its own order statistics, so a node's best split comes from one
// pass over its rows into a histogram, and the forest depends on the
// columns only through their ranks: a strictly increasing transform of a
// column leaves every tree unchanged. Trees are grown and used one at a
// time, so memory does not grow with the number of trees.
#include <cstdint>
#include <algorithm>
#include <cmath>

#include "crimlab.h"
#include "kutil.h"
#include "learn.h"

namespace {

const int NB = 256;

// The cut points of column j over the training rows: with at most NB
// distinct values, the midpoints between neighbours (every split a sort
// would find); otherwise NB - 1 order statistics. Returns their number.
int cuts(const double *xj, const int *tr, int mt, double *buf, double *cut) {
  for (int i = 0; i < mt; ++i) buf[i] = xj[tr[i]];
  std::sort(buf, buf + mt);
  int k = 0;
  for (int i = 1; i < mt; ++i) {
    if (buf[i] != buf[k]) buf[++k] = buf[i];
  }
  const int u = k + 1;  // distinct values, sorted, in buf[0..u)
  if (u <= NB) {
    for (int i = 0; i + 1 < u; ++i) cut[i] = buf[i] + 0.5 * (buf[i + 1] - buf[i]);
    return u - 1;
  }
  int c = 0;
  for (int b = 1; b < NB; ++b) {
    const double v = buf[static_cast<std::int64_t>(b) * u / NB];
    if (c == 0 || v > cut[c - 1]) cut[c++] = v;
  }
  return c;
}

// the bin of v: the number of cut points below it
inline unsigned char bin(double v, const double *cut, int c) {
  return static_cast<unsigned char>(std::lower_bound(cut, cut + c, v) - cut);
}

struct Node {
  int j, b, l, r;  // split: column j, bins <= b to l; leaf: j = -1
  double v;        // leaf value
};

}  // namespace

namespace lrn {

std::int64_t fwork(int n, int p, int nt) {
  // cut points, a sort buffer, the histogram (sums, weights, rows), the
  // sums of predictions, the nodes (three doubles each, at most 2n + 1),
  // the cumulative weights
  return static_cast<std::int64_t>(p) * (NB - 1) + n + std::int64_t{3} * NB + nt + std::int64_t{2} * n +
         std::int64_t{5} * (std::int64_t{2} * n + 1) + n;
}
std::int64_t fiwork(int n, int p, int nt) {
  // bins (bytes, four to an int), the bag, its counts, the stack, columns
  return (static_cast<std::int64_t>(n + nt) * p + 3) / 4 + std::int64_t{3} * n + 1 + p;
}

int forest(const double *x, int n, int p, const double *y, const int *tr,
           int mt, const double *xp, int np, const int *te, int me,
           const Forest &f, double *out, double *oob, double *work,
           int *iwork) {
  if (mt < 2 || f.ntree < 1 || f.mtry < 1 || f.mtry > p || f.minnode < 1 ||
      !(f.frac > 0.0 && f.frac <= 1.0) || !(f.imb >= 0.0 && f.imb < 0.5))
    return CLAB_EARG;
  const int m = static_cast<int>(std::lround(f.frac * mt));
  if (m < (f.hon ? 2 : 1)) return CLAB_EARG;
  // honest trees (Wager and Athey 2018): the first half of a shuffled bag
  // places the splits, the second half the leaf means
  const int mg = f.hon ? m / 2 : m;
  double *cut = work, *buf = cut + static_cast<std::int64_t>(p) * (NB - 1);
  double *hs = buf + n, *hc = hs + NB, *acc = hc + NB, *oa = acc + me,
         *on = oa + n;
  // 2m + 1 nodes in the doubles that follow (a node is 24 bytes)
  static_assert(sizeof(Node) == 3 * sizeof(double), "a node is three doubles");
  Node *node = reinterpret_cast<Node *>(on + n);
  double *es = on + n + std::int64_t{3} * (std::int64_t{2} * n + 1), *ec = es + std::int64_t{2} * n + 1;
  double *hn = ec + std::int64_t{2} * n + 1, *cu = hn + NB;
  // case weights: draw probabilities of a bag drawn with replacement, or
  // weights in the criterion and the means of a bag drawn without
  const bool wd = f.w != nullptr && f.repl, wc = f.w != nullptr && !f.repl;
  if (wd) {
    double s = 0.0;
    for (int k = 0; k < mt; ++k) cu[k] = s += f.w[tr[k]];
  }
  unsigned char *bx = reinterpret_cast<unsigned char *>(iwork);
  int *bag = iwork + (static_cast<std::int64_t>(n + me) * p + 3) / 4, *cnt = bag + n;
  int *stk = cnt + n, *col = stk + n + 1;
  // bins: training rows first (rows of x), then the rows to predict
  const std::int64_t ld = static_cast<std::int64_t>(n) + me;
  for (int j = 0; j < p; ++j) {
    const double *xj = x + static_cast<std::int64_t>(j) * n;
    double *cj = cut + static_cast<std::int64_t>(j) * (NB - 1);
    const int c = cuts(xj, tr, mt, buf, cj);
    unsigned char *bj = bx + j * ld;
    for (int i = 0; i < n; ++i) bj[i] = bin(xj[i], cj, c);
    const double *pj = xp + static_cast<std::int64_t>(j) * np;
    for (int i = 0; i < me; ++i) bj[n + i] = bin(pj[te[i]], cj, c);
  }
  for (int i = 0; i < me; ++i) acc[i] = 0.0;
  if (oob != nullptr) {
    for (int i = 0; i < n; ++i) oa[i] = on[i] = 0.0;
  }
  for (int t = 0; t < f.ntree; ++t) {
    if (kutil::stop(16.0 * mt * (f.mtry + 1))) return CLAB_EINTR;
    kutil::rng g(static_cast<std::uint64_t>(f.seed) * 1000003ULL + t);
    // the bag: m draws with replacement, or the first m of a shuffle
    for (int i = 0; i < n; ++i) cnt[i] = 0;
    if (wd) {
      for (int k = 0; k < m; ++k) {
        const double u = g.unif() * cu[mt - 1];
        const int r = static_cast<int>(std::upper_bound(cu, cu + mt, u) - cu);
        bag[k] = tr[r < mt ? r : mt - 1];
      }
    } else if (f.repl) {
      for (int k = 0; k < m; ++k) bag[k] = tr[g.below(mt)];
    } else {
      for (int k = 0; k < mt; ++k) stk[k] = k;
      for (int k = 0; k < m; ++k) {
        const int r = k + g.below(mt - k), s = stk[k];
        stk[k] = stk[r];
        stk[r] = s;
        bag[k] = tr[stk[k]];
      }
    }
    for (int k = 0; k < m; ++k) ++cnt[bag[k]];
    if (f.hon) {
      for (int k = m - 1; k > 0; --k) {
        const int r = g.below(k + 1), s = bag[k];
        bag[k] = bag[r];
        bag[r] = s;
      }
    }
    // the bag kept: the draws of each row of x (honest: into the half
    // that sets the leaf means)
    if (f.inb != nullptr) {
      int *ib = f.inb + static_cast<std::int64_t>(t) * n;
      for (int i = 0; i < n; ++i) ib[i] = f.hon ? 0 : cnt[i];
      for (int k = mg; f.hon && k < m; ++k) ++ib[bag[k]];
    }
    // grow: a node is the range [lo, hi) of bag, kept on a stack
    int nn = 1, sp = 0;
    node[0].l = 0;
    node[0].r = mg;
    stk[sp++] = 0;
    while (sp > 0) {
      const int id = stk[--sp], lo = node[id].l, hi = node[id].r, sz = hi - lo;
      // s: the (weighted) sum of y; sw: the node's weight (its rows,
      // without weights in the criterion)
      double s = 0.0, sw = 0.0;
      bool pure = true;
      for (int k = lo; k < hi; ++k) {
        const double a = wc ? f.w[bag[k]] : 1.0;
        s += a * y[bag[k]];
        sw += a;
        pure = pure && y[bag[k]] == y[bag[lo]];
      }
      if (!wc) sw = sz;
      node[id].j = -1;
      node[id].v = s / sw;
      if (sz <= f.minnode || pure) continue;
      // mtry columns without replacement
      for (int j = 0; j < p; ++j) col[j] = j;
      double best = s * s / sw;
      int bj = -1, bb = 0;
      for (int k = 0; k < f.mtry; ++k) {
        const int r = k + g.below(p - k), c = col[k];
        col[k] = col[r];
        col[r] = c;
        const int j = col[k];
        const unsigned char *bv = bx + j * ld;
        for (int b = 0; b < NB; ++b) hs[b] = hc[b] = hn[b] = 0.0;
        for (int q = lo; q < hi; ++q) {
          const double a = wc ? f.w[bag[q]] : 1.0;
          hs[bv[bag[q]]] += a * y[bag[q]];
          hc[bv[bag[q]]] += a;
          hn[bv[bag[q]]] += 1.0;
        }
        // each child holds at least imb of the node's rows (and one row)
        const double cmin = std::fmax(1.0, std::ceil(f.imb * sz));
        double sl = 0.0, nl = 0.0, kl = 0.0;
        for (int b = 0; b + 1 < NB; ++b) {
          sl += hs[b];
          nl += hc[b];
          kl += hn[b];
          if (kl < cmin) continue;
          if (sz - kl < cmin) break;
          const double sr = s - sl, nr = sw - nl;
          const double v = sl * sl / nl + sr * sr / nr;
          if (v > best * (1.0 + 1e-12)) {
            best = v;
            bj = j;
            bb = b;
          }
        }
      }
      if (bj < 0) continue;
      // partition the range: bins <= bb first
      const unsigned char *bv = bx + bj * ld;
      int a = lo, z = hi - 1;
      while (a <= z) {
        if (bv[bag[a]] <= bb) {
          ++a;
        } else {
          const int u = bag[a];
          bag[a] = bag[z];
          bag[z--] = u;
        }
      }
      node[id].j = bj;
      node[id].b = bb;
      const int l = nn++, r = nn++;
      node[l].l = lo;
      node[l].r = a;
      node[r].l = a;
      node[r].r = hi;
      node[id].l = l;
      node[id].r = r;
      stk[sp++] = r;
      stk[sp++] = l;
    }
    // honest: the estimation half's sums and counts at every node on
    // its rows' paths; a leaf without estimation rows takes the mean of
    // its deepest ancestor that has some (the root always has)
    if (f.hon) {
      for (int k = 0; k < nn; ++k) es[k] = ec[k] = 0.0;
      for (int q = mg; q < m; ++q) {
        const int i = bag[q];
        int k = 0;
        const double a = wc ? f.w[i] : 1.0;
        for (;;) {
          es[k] += a * y[i];
          ec[k] += a;
          if (node[k].j < 0) break;
          k = bx[node[k].j * ld + i] <= node[k].b ? node[k].l : node[k].r;
        }
      }
    }
    // the value at the leaf of the row at column offset o of the bins
    auto val = [&](std::int64_t o) {
      int k = 0, h = 0;
      for (;;) {
        if (f.hon && ec[k] > 0.0) h = k;
        if (node[k].j < 0) break;
        k = bx[node[k].j * ld + o] <= node[k].b ? node[k].l : node[k].r;
      }
      return f.hon ? es[h] / ec[h] : node[k].v;
    };
    // the tree as a model keeps it: bin <= b is x <= the b-th cut point
    // (the cut points rise strictly and a split's b is below their
    // number), so a kept tree sends every row where this one does
    if (f.keep != nullptr) {
      const Forest::Keep &kp = *f.keep;
      if (t == 0) kp.off[0] = 0;
      const int o = kp.off[t];
      kp.off[t + 1] = o + nn;
      for (int k = 0; k < nn; ++k) {
        const Node &d = node[k];
        kp.var[o + k] = d.j;
        kp.cut[o + k] = d.j < 0 ? 0.0 : cut[static_cast<std::int64_t>(d.j) * (NB - 1) + d.b];
        kp.lft[o + k] = d.j < 0 ? -1 : o + d.l;
        kp.rgt[o + k] = d.j < 0 ? -1 : o + d.r;
        if (!f.hon) kp.val[o + k] = d.j < 0 ? d.v : 0.0;
      }
      // honest: a node's value is its own estimation mean, or its
      // parent's when it has no estimation row; children follow parents
      if (f.hon) {
        kp.val[o] = es[0] / ec[0];
        for (int k = 0; k < nn; ++k) {
          if (node[k].j < 0) continue;
          for (const int ch : {node[k].l, node[k].r}) {
            kp.val[o + ch] = ec[ch] > 0.0 ? es[ch] / ec[ch] : kp.val[o + k];
          }
        }
      }
    }
    // predict: the rows asked for, and the training rows out of the bag
    for (int i = 0; i < me; ++i) acc[i] += val(n + i);
    if (oob != nullptr) {
      for (int q = 0; q < mt; ++q) {
        const int i = tr[q];
        if (cnt[i] > 0) continue;
        oa[i] += val(i);
        on[i] += 1.0;
      }
    }
  }
  for (int i = 0; i < me; ++i) out[i] = acc[i] / f.ntree;
  if (oob != nullptr) {
    for (int q = 0; q < mt; ++q) {
      const int i = tr[q];
      oob[q] = on[i] > 0.0 ? oa[i] / on[i] : kutil::nan();
    }
  }
  return CLAB_OK;
}

}  // namespace lrn

extern "C" {

int clab_rfor(const double *x, int n, int p, const double *y,
              const double *xt, int nt, int ntree, int mtry, int minnode,
              double frac, int repl, int hon, double imb, unsigned int seed,
              double *pred, double *oob, double *work, int *iwork) CLAB_TRY {
  return clab_rforw(x, n, p, y, nullptr, xt, nt, ntree, mtry, minnode, frac, repl, hon, imb, seed,
                    pred, oob, work, iwork);
} CLAB_CATCH(CLAB_ENOMEM)

int clab_rforw(const double *x, int n, int p, const double *y, const double *w,
               const double *xt, int nt, int ntree, int mtry, int minnode,
               double frac, int repl, int hon, double imb, unsigned int seed,
               double *pred, double *oob, double *work, int *iwork) CLAB_TRY {
  return clab_rfork(x, n, p, y, w, xt, nt, ntree, mtry, minnode, frac, repl, hon, imb, seed, pred, oob,
                    work, iwork, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
} CLAB_CATCH(CLAB_ENOMEM)

int clab_rfork(const double *x, int n, int p, const double *y, const double *w,
               const double *xt, int nt, int ntree, int mtry, int minnode,
               double frac, int repl, int hon, double imb, unsigned int seed,
               double *pred, double *oob, double *work, int *iwork, int *off,
               int *var, int *lft, int *rgt, double *cut, double *val) CLAB_TRY {
  if (n < 2 || p < 1 || nt < 0) return CLAB_EARG;
  for (std::int64_t k = 0; k < static_cast<std::int64_t>(n) * p; ++k) {
    if (!std::isfinite(x[k])) return CLAB_EDOM;
  }
  for (std::int64_t k = 0; k < static_cast<std::int64_t>(nt) * p; ++k) {
    if (!std::isfinite(xt[k])) return CLAB_EDOM;
  }
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(y[i])) return CLAB_EDOM;
    if (w != nullptr && !(std::isfinite(w[i]) && w[i] > 0.0)) return CLAB_EDOM;
  }
  // rows: 0..n-1 of x to train on, 0..nt-1 of xt to predict; the index
  // lists sit at the front of iwork, the forest's scratch after them
  int *tr = iwork, *te = tr + n;
  for (int i = 0; i < n; ++i) tr[i] = i;
  for (int i = 0; i < nt; ++i) te[i] = i;
  lrn::Forest f = {ntree, mtry, minnode, frac, repl, seed, hon, imb};
  f.w = w;
  lrn::Forest::Keep kp = {off, var, lft, rgt, cut, val};
  if (off != nullptr) f.keep = &kp;
  return lrn::forest(x, n, p, y, tr, n, xt, nt, te, nt, f, pred, oob, work,
                     te + nt);
} CLAB_CATCH(CLAB_ENOMEM)

}  // extern "C"
