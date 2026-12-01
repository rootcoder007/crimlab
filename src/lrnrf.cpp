// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, learning: classification forests (Breiman 2001,
// doi:10.1023/A:1010933404324). Each tree is grown on a bag of rows, drawn
// from each class separately when the bags are stratified (the sizes of
// the strata then set the prior of the classes in a bag, and so the
// relative cost of the two kinds of error), to nodes of one class or of
// minnode rows, on the best Gini split of mtry columns drawn at each node;
// a leaf votes for its largest class. Votes of a training row come from
// the trees whose bag left it out; the importance of a column for a class
// is the mean over trees of the fall in the share of that class's
// out-of-bag rows voted right when the column is shuffled among them.
// Numeric columns are cut at their distinct values when there are at most
// 256 of them and at 255 order statistics otherwise, as rf.cpp.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "crimlab.h"
#include "kutil.h"
#include "lrn.h"

namespace lrx {

namespace {

struct Task {
  int lo, hi, par;
};

// the leaf of row i of x (ld rows) in the tree at node r0 of m; when
// jo >= 0, column jo is read at row io instead
inline int rfleaf(const RfMdl &m, int r0, const double *x, std::int64_t ld, const int *ncat, int i, int jo, int io) {
  int at = r0;
  while (m.var[at] >= 0) {
    const int j = m.var[at];
    const double v = x[j * ld + (j == jo ? io : i)];
    at = goleft(v, m.cut[at], m.cat[at], m.cs.data(), ncat[j]) ? at + 1 : m.rgt[at];
  }
  return at;
}

}  // namespace

int rfcls(const RfIn &in, RfOut &o) {
  const int n = in.n, p = in.p, K = in.K;
  if (n < 2 || p < 1 || K < 2 || in.ntree < 1 || in.mtry < 1 || in.mtry > p || in.minnode < 1 || in.maxcat < 2 ||
      in.maxcat > 15 || in.nt < 0) {
    return CLAB_EARG;
  }
  // the strata: the rows of each class, or all rows
  const int ns = in.strat ? K : 1;
  std::vector<std::vector<int>> st(static_cast<std::size_t>(ns));
  for (int i = 0; i < n; ++i) {
    if (in.cls[i] < 0 || in.cls[i] >= K) return CLAB_EARG;
    if (in.w == nullptr || in.w[i] > 0.0) st[in.strat ? in.cls[i] : 0].push_back(i);
  }
  // the cumulative chances of the rows of each stratum
  std::vector<std::vector<double>> cw(static_cast<std::size_t>(ns));
  for (int s = 0; s < ns; ++s) {
    const int m = static_cast<int>(st[s].size());
    if (in.nbag[s] < 0 || (in.nbag[s] > 0 && m == 0) || (!in.repl && in.nbag[s] > m)) return CLAB_EARG;
    if (in.w == nullptr) continue;
    cw[s].resize(static_cast<std::size_t>(m));
    double a = 0.0;
    for (int q = 0; q < m; ++q) cw[s][q] = (a += in.w[st[s][q]]);
  }
  Cod cd;
  const int rc = code(in.x, n, p, in.ncat, 256, cd);
  if (rc != CLAB_OK) return rc;
  std::vector<double> wt(static_cast<std::size_t>(n), 0.0), sb(static_cast<std::size_t>(K)), key;
  std::vector<int> ct(static_cast<std::size_t>(n), 0), idx, col(static_cast<std::size_t>(p)), ob, pm, pb, tmp;
  const Tgt tg = {0, K, in.cls, nullptr, wt.data(), ct.data(), in.maxcat};
  Wk wk;
  wkinit(cd, tg, wk);
  std::vector<double> ov(static_cast<std::size_t>(n) * K, 0.0), pv(static_cast<std::size_t>(in.nt) * K, 0.0);
  o = RfOut();
  o.noob.assign(static_cast<std::size_t>(n), 0);
  if (in.imp) o.imp.assign(static_cast<std::size_t>(p) * (K + 1), 0.0);
  std::vector<char> used(static_cast<std::size_t>(p));
  std::vector<int> right(static_cast<std::size_t>(K)), rperm(static_cast<std::size_t>(K)), nout(static_cast<std::size_t>(K));
  RfMdl one;
  std::vector<Task> stk;
  o.m.off.push_back(0);
  for (int t = 0; t < in.ntree; ++t) {
    kutil::rng g(static_cast<std::uint64_t>(in.seed) * 1000003ULL + static_cast<std::uint64_t>(t));
    // the bag: ct counts the draws of each row
    for (int i : idx) ct[i] = 0;
    idx.clear();
    for (int s = 0; s < ns; ++s) {
      const int m = static_cast<int>(st[s].size()), nb = in.nbag[s];
      if (in.repl) {
        for (int q = 0; q < nb; ++q) {
          int r;
          if (in.w == nullptr) {
            r = g.below(m);
          } else {
            const double u = g.unif() * cw[s][m - 1];
            r = static_cast<int>(std::upper_bound(cw[s].begin(), cw[s].end(), u) - cw[s].begin());
            if (r >= m) r = m - 1;
          }
          const int i = st[s][r];
          if (ct[i]++ == 0) idx.push_back(i);
        }
      } else if (in.w == nullptr) {
        // the first nb of a shuffle
        tmp = st[s];
        for (int q = 0; q < nb; ++q) {
          const int r = q + g.below(m - q);
          std::swap(tmp[q], tmp[r]);
          ct[tmp[q]] = 1;
          idx.push_back(tmp[q]);
        }
      } else {
        // without replacement and with unequal chances: the nb largest
        // of the keys log(u) / w (Efraimidis and Spirakis 2006)
        key.resize(static_cast<std::size_t>(m));
        tmp.resize(static_cast<std::size_t>(m));
        for (int q = 0; q < m; ++q) {
          key[q] = std::log(1.0 - g.unif()) / in.w[st[s][q]];
          tmp[q] = q;
        }
        std::sort(tmp.begin(), tmp.end(), [&](int a, int b) { return key[a] > key[b] || (key[a] == key[b] && a < b); });
        for (int q = 0; q < nb; ++q) {
          ct[st[s][tmp[q]]] = 1;
          idx.push_back(st[s][tmp[q]]);
        }
      }
    }
    if (idx.empty()) return CLAB_EARG;
    // in the order of the rows, so that a tree does not depend on the
    // order of the draws
    std::sort(idx.begin(), idx.end());
    for (int i : idx) wt[i] = ct[i];
    if (in.keep) o.inb.insert(o.inb.end(), ct.begin(), ct.begin() + n);
    // grow, depth first: a node is a range of idx
    one = RfMdl();
    std::fill(used.begin(), used.end(), char(0));
    stk.clear();
    stk.push_back({0, static_cast<int>(idx.size()), -1});
    while (!stk.empty()) {
      const Task k = stk.back();
      stk.pop_back();
      const int me = static_cast<int>(one.var.size());
      if (k.par >= 0) one.rgt[k.par] = me;
      int cnt = 0;
      stat(tg, idx.data(), k.lo, k.hi, sb.data(), &cnt);
      int lc = 0;
      for (int c = 1; c < K; ++c) {
        if (sb[c] > sb[lc]) lc = c;
      }
      one.var.push_back(-1);
      one.cut.push_back(0.0);
      one.cat.push_back(-1);
      one.rgt.push_back(-1);
      one.lc.push_back(lc);
      if (kutil::stop(static_cast<double>(k.hi - k.lo) * in.mtry)) return CLAB_EINTR;
      const double im = imp(tg, sb.data());
      if (cnt <= in.minnode || !(im > 0.0)) continue;
      // mtry columns without replacement
      for (int j = 0; j < p; ++j) col[j] = j;
      Spl sp;
      for (int q = 0; q < in.mtry; ++q) std::swap(col[q], col[q + g.below(p - q)]);
      // tried in the order of the columns: of equal splits the first
      // column stays, as in cart()
      std::sort(col.begin(), col.begin() + in.mtry);
      for (int q = 0; q < in.mtry; ++q) {
        best1(cd, tg, idx.data(), k.lo, k.hi, col[q], 1, sb.data(), cnt, 1e-10 * im, sp, wk);
      }
      if (sp.j < 0) continue;
      const int mid = part(cd, idx.data(), k.lo, k.hi, sp);
      int nl = 0;
      for (int q = k.lo; q < mid; ++q) nl += ct[idx[q]];
      one.var[me] = sp.j;
      used[sp.j] = 1;
      if (sp.cat) {
        one.cat[me] = catblk(sp, cd.nc[sp.j], nl >= cnt - nl, one.cs);
      } else {
        one.cut[me] = cd.thr(sp.j, sp.a, sp.b);
      }
      stk.push_back({mid, k.hi, me});
      stk.push_back({k.lo, mid, -1});
    }
    // the votes of the rows left out, and of the rows to forecast
    ob.clear();
    pb.clear();
    for (int i = 0; i < n; ++i) {
      if (ct[i] > 0) continue;
      const int c = one.lc[rfleaf(one, 0, in.x, n, in.ncat, i, -1, 0)];
      ov[static_cast<std::size_t>(i) * K + c] += 1.0;
      ++o.noob[i];
      ob.push_back(i);
      pb.push_back(c);
    }
    for (int i = 0; i < in.nt; ++i) {
      pv[static_cast<std::size_t>(i) * K + one.lc[rfleaf(one, 0, in.xt, in.nt, in.ncat, i, -1, 0)]] += 1.0;
    }
    const int m = static_cast<int>(ob.size());
    if (in.imp && m > 0) {
      std::fill(right.begin(), right.end(), 0);
      std::fill(nout.begin(), nout.end(), 0);
      int ra = 0;
      for (int q = 0; q < m; ++q) {
        const int c = in.cls[ob[q]];
        ++nout[c];
        if (pb[q] == c) {
          ++right[c];
          ++ra;
        }
      }
      for (int j = 0; j < p; ++j) {
        if (!used[j]) continue;
        // column j shuffled among the rows left out
        pm = ob;
        for (int q = m - 1; q > 0; --q) std::swap(pm[q], pm[g.below(q + 1)]);
        std::fill(rperm.begin(), rperm.end(), 0);
        int rp = 0;
        for (int q = 0; q < m; ++q) {
          const int c = in.cls[ob[q]];
          if (one.lc[rfleaf(one, 0, in.x, n, in.ncat, ob[q], j, pm[q])] == c) {
            ++rperm[c];
            ++rp;
          }
        }
        for (int c = 0; c < K; ++c) {
          if (nout[c] > 0) o.imp[static_cast<std::size_t>(c) * p + j] += static_cast<double>(right[c] - rperm[c]) / nout[c];
        }
        o.imp[static_cast<std::size_t>(K) * p + j] += static_cast<double>(ra - rp) / m;
      }
    }
    if (in.keep) {
      const int base = o.m.off.back(), cb = static_cast<int>(o.m.cs.size());
      for (std::size_t i = 0; i < one.var.size(); ++i) {
        o.m.var.push_back(one.var[i]);
        o.m.cut.push_back(one.cut[i]);
        o.m.cat.push_back(one.cat[i] < 0 ? -1 : one.cat[i] + cb);
        o.m.rgt.push_back(one.rgt[i] < 0 ? -1 : one.rgt[i] + base);
        o.m.lc.push_back(one.lc[i]);
      }
      o.m.cs.insert(o.m.cs.end(), one.cs.begin(), one.cs.end());
      o.m.off.push_back(base + static_cast<int>(one.var.size()));
    }
  }
  // shares, column-major
  o.vote.assign(static_cast<std::size_t>(n) * K, kutil::nan());
  for (int i = 0; i < n; ++i) {
    if (o.noob[i] == 0) continue;
    for (int c = 0; c < K; ++c) o.vote[static_cast<std::size_t>(c) * n + i] = ov[static_cast<std::size_t>(i) * K + c] / o.noob[i];
  }
  o.pvote.assign(static_cast<std::size_t>(in.nt) * K, 0.0);
  for (int i = 0; i < in.nt; ++i) {
    for (int c = 0; c < K; ++c) o.pvote[static_cast<std::size_t>(c) * in.nt + i] = pv[static_cast<std::size_t>(i) * K + c] / in.ntree;
  }
  for (double &v : o.imp) v /= in.ntree;
  return CLAB_OK;
}

void rfrun(const double *x, int n, const int *ncat, int K, int ntree,
           const int *off, const int *var, const double *cut, const int *cat,
           const int *cs, const int *rgt, const int *lc, double *vote) {
  for (std::int64_t q = 0; q < static_cast<std::int64_t>(n) * K; ++q) vote[q] = 0.0;
  for (int t = 0; t < ntree; ++t) {
    for (int i = 0; i < n; ++i) {
      int at = off[t];
      while (var[at] >= 0) {
        const int j = var[at];
        at = goleft(x[static_cast<std::int64_t>(j) * n + i], cut[at], cat[at], cs, ncat[j]) ? at + 1 : rgt[at];
      }
      vote[static_cast<std::int64_t>(lc[at]) * n + i] += 1.0;
    }
  }
  for (std::int64_t q = 0; q < static_cast<std::int64_t>(n) * K; ++q) vote[q] /= ntree;
}

}  // namespace lrx
