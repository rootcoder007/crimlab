// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// lnnidx(): the linear nearest-neighbour index of incidents along a street
// network (Levine 2015, CrimeStat IV ch. 6, pp. 6.13-6.21; Hammond and
// McCullagh 1978): the mean nearest-neighbour distance along the network
// (shortest paths between points snapped to the lines) or in Manhattan
// distance, against 0.5 L / (N - 1) for L the network length.
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <queue>
#include <utility>

#include "crimlab.h"
#include "sp4.h"

namespace svk {

namespace {

using sp4::z;
const double NaN = std::numeric_limits<double>::quiet_NaN();
const double Inf = std::numeric_limits<double>::infinity();

struct Net {
  std::vector<std::vector<std::pair<int, double>>> adj;
  void link(int a, int b, double d) {
    adj[z(a)].push_back({b, d});
    adj[z(b)].push_back({a, d});
  }
};

// Shortest distance from node s to the nearest point node other than s
// (point nodes are those >= np0); its index in *who (-1 for none).
double near(const Net &g, int s, int np0, int *who) {
  std::vector<double> d(g.adj.size(), Inf);
  using It = std::pair<double, int>;
  std::priority_queue<It, std::vector<It>, std::greater<It>> q;
  d[z(s)] = 0;
  q.push({0.0, s});
  while (!q.empty()) {
    const It t = q.top();
    q.pop();
    if (t.first > d[z(t.second)]) continue;
    if (t.second >= np0 && t.second != s) {
      *who = t.second - np0;
      return t.first;
    }
    for (const auto &e : g.adj[z(t.second)]) {
      const double nd = t.first + e.second;
      if (nd < d[z(e.first)]) {
        d[z(e.first)] = nd;
        q.push({nd, e.first});
      }
    }
  }
  *who = -1;
  return Inf;
}

}  // namespace

bool k_lnnidx(const Node &a, Node &out, std::string &err) {
  std::vector<double> x, y, sx, sy, sid, ln;
  if (!sp4::getxy(a, x, y, 3, err) || !getv(a, "sx", sx, err, false, true) || !getv(a, "sy", sy, err, false, true) ||
      !getv(a, "sid", sid, err, false, true) || !getv(a, "len", ln, err, false, true)) {
    return false;
  }
  std::string dn;
  if (!sp4::getsx(a, "dist", "network manhattan", dn, err)) return false;
  const bool net = dn == "network";
  const int n = static_cast<int>(x.size());
  if (sx.size() != sy.size() || sx.size() != sid.size()) {
    err = "the lines must give x, y and a line label for every vertex.";
    return false;
  }
  // edges: consecutive vertices of one line, zero-length ones dropped
  std::vector<int> ea, eb;
  double L = 0;
  for (std::size_t v = 1; v < sx.size(); ++v) {
    if (sid[v] != sid[v - 1]) continue;
    const double d = std::hypot(sx[v] - sx[v - 1], sy[v] - sy[v - 1]);
    if (!(d > 0)) continue;
    ea.push_back(static_cast<int>(v - 1));
    eb.push_back(static_cast<int>(v));
    L += d;
  }
  if (!ln.empty()) {
    if (ln.size() != 1 || !(ln[0] > 0)) {
      err = "`len` must be one positive length.";
      return false;
    }
    L = ln[0];
  }
  if (net && ea.empty()) {
    err = "network distances need `seg`: lines of at least two distinct vertices.";
    return false;
  }
  if (!(L > 0)) {
    err = "the network length is unknown: give `seg` or `len`.";
    return false;
  }
  std::vector<double> nnd(z(n)), snp(z(n), 0.0);
  std::vector<double> nnw(z(n));
  if (net) {
    // vertices merged on equal coordinates; then the points, each on its
    // nearest edge (the first of equals), chained along the edge
    std::map<std::pair<double, double>, int> vid;
    std::vector<int> vn(sx.size());
    for (std::size_t v = 0; v < sx.size(); ++v) {
      auto it = vid.insert({{sx[v], sy[v]}, static_cast<int>(vid.size())});
      vn[v] = it.first->second;
    }
    const int nv = static_cast<int>(vid.size());
    std::vector<std::vector<std::pair<double, int>>> on(ea.size());
    for (int i = 0; i < n; ++i) {
      double best = Inf, bt = 0;
      std::size_t be = 0;
      for (std::size_t e = 0; e < ea.size(); ++e) {
        const double ax = sx[z(ea[e])], ay = sy[z(ea[e])], dx = sx[z(eb[e])] - ax, dy = sy[z(eb[e])] - ay;
        double t = ((x[z(i)] - ax) * dx + (y[z(i)] - ay) * dy) / (dx * dx + dy * dy);
        t = std::min(1.0, std::max(0.0, t));
        const double d = std::hypot(x[z(i)] - ax - t * dx, y[z(i)] - ay - t * dy);
        if (d < best) {
          best = d;
          bt = t;
          be = e;
        }
      }
      snp[z(i)] = best;
      on[be].push_back({bt, i});
    }
    Net g;
    g.adj.resize(z(nv + n));
    for (std::size_t e = 0; e < ea.size(); ++e) {
      const double le = std::hypot(sx[z(eb[e])] - sx[z(ea[e])], sy[z(eb[e])] - sy[z(ea[e])]);
      std::sort(on[e].begin(), on[e].end());
      int prev = vn[z(ea[e])];
      double pt = 0;
      for (const auto &p : on[e]) {
        g.link(prev, nv + p.second, (p.first - pt) * le);
        prev = nv + p.second;
        pt = p.first;
      }
      g.link(prev, vn[z(eb[e])], (1 - pt) * le);
    }
    for (int i = 0; i < n; ++i) {
      int who = -1;
      nnd[z(i)] = near(g, nv + i, nv, &who);
      if (who < 0) {
        err = msg("point %d reaches no other point along the lines.", i + 1);
        return false;
      }
      nnw[z(i)] = who + 1;
    }
  } else {
    for (int i = 0; i < n; ++i) {
      double best = Inf;
      int who = 0;
      for (int j = 0; j < n; ++j) {
        if (j == i) continue;
        const double d = std::fabs(x[z(i)] - x[z(j)]) + std::fabs(y[z(i)] - y[z(j)]);
        if (d < best) {
          best = d;
          who = j;
        }
      }
      nnd[z(i)] = best;
      nnw[z(i)] = who + 1;
    }
  }
  double m = 0, s2 = 0;
  for (double d : nnd) m += d;
  m /= n;
  for (double d : nnd) s2 += (d - m) * (d - m);
  const double sd = std::sqrt(s2 / (n - 1)), se = sd / std::sqrt(static_cast<double>(n));
  const double ex = 0.5 * L / (n - 1), t = se > 0 ? (m - ex) / se : NaN;
  const double df = n - 1.0;
  const double pl = std::isnan(t) ? NaN : clab_pt(t, df, 1);
  const double pu = std::isnan(t) ? NaN : clab_pt(t, df, 0);
  static const char *const nm[] = {"n", "mean", "min", "max", "exp", "index", "sd", "se", "t", "df", "pclu", "ptwo",
                                   "len"};
  const double v[] = {static_cast<double>(n), m, *std::min_element(nnd.begin(), nnd.end()),
                      *std::max_element(nnd.begin(), nnd.end()), ex, m / ex, sd, se, t, df, pl,
                      std::isnan(t) ? NaN : std::min(1.0, 2 * std::min(pl, pu)), L};
  Node st = vec(std::vector<double>(v, v + 13));
  for (const char *e : nm) st.nm.push_back(e);
  out.add("stat", std::move(st));
  out.add("nnd", vec(nnd));
  out.add("nn", ivec(nnw));
  out.add("snap", vec(snp));
  out.add("dist", str(dn));
  // the incidents and the lines (a table of vertices: x, y and the line
  // number), for the plot
  out.add("x", vec(x));
  out.add("y", vec(y));
  if (!sx.empty()) {
    Node sg = list();
    sg.df = true;
    sg.add("x", vec(sx));
    sg.add("y", vec(sy));
    sg.add("id", ivec(sid));
    out.add("seg", std::move(sg));
  }
  return true;
}

}  // namespace svk
