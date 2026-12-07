// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The back-door check and the minimal valid adjustment sets of dagcol()
// (.dggraph(), .dgpaths(), .dgblk() and .dgfind() of R/dagcol.R once),
// the paths in R's order. No R headers: the R glue (bmap.cpp) and the
// JSON entry (cli/jmap.inc) both call it. Nodes count from 0.
#ifndef CLAB_DGK_H
#define CLAB_DGK_H

#include <algorithm>
#include <cstddef>
#include <functional>
#include <vector>

namespace dgk {

using Iv = std::vector<int>;

inline std::size_t zz(int i) { return static_cast<std::size_t>(i); }
inline bool in(const Iv &v, int k) { return std::find(v.begin(), v.end(), k) != v.end(); }

// children, parents, neighbours and descendants of each node, sorted
struct G {
  std::vector<Iv> ch, pa, nb, de;
};

inline G graph(const Iv &fc, const Iv &tc, std::size_t nn) {
  G g;
  g.ch.resize(nn);
  g.pa.resize(nn);
  g.nb.resize(nn);
  g.de.resize(nn);
  for (std::size_t i = 0; i < fc.size(); ++i) {
    g.ch[zz(fc[i])].push_back(tc[i]);
    g.pa[zz(tc[i])].push_back(fc[i]);
  }
  const auto uniq = [](Iv &v) {
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
  };
  for (std::size_t v = 0; v < nn; ++v) {
    uniq(g.ch[v]);
    uniq(g.pa[v]);
    g.nb[v] = g.ch[v];
    g.nb[v].insert(g.nb[v].end(), g.pa[v].begin(), g.pa[v].end());
    uniq(g.nb[v]);
  }
  for (std::size_t v = 0; v < nn; ++v) {
    Iv q = g.ch[v];
    std::vector<char> seen(nn, 0);
    for (std::size_t h = 0; h < q.size(); ++h) {
      const int w = q[h];
      if (seen[zz(w)]) continue;
      seen[zz(w)] = 1;
      g.de[v].push_back(w);
      q.insert(q.end(), g.ch[zz(w)].begin(), g.ch[zz(w)].end());
    }
    uniq(g.de[v]);
  }
  return g;
}

// The back-door paths from xi to yi, depth first, neighbours in order;
// false when there are more than 10000.
inline bool paths(const G &g, int xi, int yi, std::vector<Iv> &ps) {
  ps.clear();
  Iv p{xi};
  bool over = false;
  std::function<void()> dfs = [&]() {
    const int v = p.back();
    if (v == yi) {
      ps.push_back(p);
      over = over || ps.size() > 10000;
      return;
    }
    for (int w : g.nb[zz(v)]) {
      if (over) return;
      if (in(p, w)) continue;
      p.push_back(w);
      dfs();
      p.pop_back();
    }
  };
  for (int w : g.pa[zz(xi)]) {
    if (over) break;
    p.push_back(w);
    dfs();
    p.pop_back();
  }
  return !over;
}

// Whether the set s blocks the path q.
inline bool blk(const G &g, const Iv &q, const Iv &s) {
  for (std::size_t i = 1; i + 1 < q.size(); ++i) {
    const int v = q[i];
    const bool cl = in(g.ch[zz(q[i - 1])], v) && in(g.ch[zz(q[i + 1])], v);
    bool dz = false;
    for (int d : g.de[zz(v)]) dz = dz || in(s, d);
    if (cl && !in(s, v) && !dz) return true;
    if (!cl && in(s, v)) return true;
  }
  return false;
}

// The minimal valid adjustment sets of at most mk nodes, in the order of
// combn(); false when there are more than 100000 candidate sets.
inline bool find(const G &g, const std::vector<Iv> &ps, int xi, int yi, int mk, std::vector<Iv> &found) {
  found.clear();
  Iv cand;
  for (std::size_t v = 0; v < g.ch.size(); ++v) {
    const int k = static_cast<int>(v);
    if (k != xi && k != yi && !in(g.de[zz(xi)], k)) cand.push_back(k);
  }
  const std::size_t nc = cand.size(), km = std::min(nc, static_cast<std::size_t>(mk));
  double tot = 0, cb = 1;
  for (std::size_t k = 0; k <= km; ++k) {
    if (k > 0) cb = cb * static_cast<double>(nc - k + 1) / static_cast<double>(k);
    tot += cb;
  }
  if (tot > 1e5) return false;
  for (std::size_t k = 0; k <= km; ++k) {
    std::vector<std::size_t> ix(k);
    for (std::size_t i = 0; i < k; ++i) ix[i] = i;
    for (;;) {
      Iv s;
      for (std::size_t i : ix) s.push_back(cand[i]);
      bool sup = false;
      for (const auto &t : found) {
        bool all = true;
        for (int v : t) all = all && in(s, v);
        sup = sup || all;
      }
      bool ok = !sup;
      for (std::size_t i = 0; ok && i < ps.size(); ++i) ok = blk(g, ps[i], s);
      if (ok) found.push_back(s);
      // the next combination in lexicographic order, as combn()
      std::size_t i = k;
      while (i > 0 && ix[i - 1] == nc - k + i - 1) --i;
      if (i == 0) break;
      ++ix[i - 1];
      for (std::size_t j = i; j < k; ++j) ix[j] = ix[j - 1] + 1;
    }
  }
  return true;
}

}  // namespace dgk

#endif
