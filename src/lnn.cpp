// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// lnnidx(): the linear nearest-neighbour index of incidents along a street
// network (Levine 2015, CrimeStat IV ch. 6, pp. 6.13-6.21; Hammond and
// McCullagh 1978): the mean nearest-neighbour distance along the network
// (shortest paths between points snapped to the lines) or in Manhattan
// distance, against 0.5 L / (N - 1) for L the network length. Below, the
// nearest piece of each point of snapln().
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <queue>
#include <utility>

#include "crimlab.h"
#include "kutil.h"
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

// snapln() (R/snapln.R): the nearest piece of each point, over a grid of
// square cells that index the pieces' bounding boxes.
namespace svk {

namespace {

struct Pcs {
  std::vector<double> ax, ay, bx, by, ln;
};

// The squared distance of (px, py) to piece k, the foot at its ends
// exactly, so that pieces meeting at a vertex tie.
// With f, the place u of the foot (qx, qy) along the piece goes to f[0..2].
double snd2(double px, double py, const Pcs &g, std::size_t k, double *f = nullptr) {
  const double dx = g.bx[k] - g.ax[k], dy = g.by[k] - g.ay[k], l2 = dx * dx + dy * dy;
  double u = l2 == 0 ? 0 : ((px - g.ax[k]) * dx + (py - g.ay[k]) * dy) / l2;
  u = std::min(1.0, std::max(0.0, u));
  const double qx = u <= 0 ? g.ax[k] : u >= 1 ? g.bx[k] : g.ax[k] + u * dx;
  const double qy = u <= 0 ? g.ay[k] : u >= 1 ? g.by[k] : g.ay[k] + u * dy;
  if (f) {
    f[0] = u;
    f[1] = qx;
    f[2] = qy;
  }
  return (px - qx) * (px - qx) + (py - qy) * (py - qy);
}

// Cells of side h from (x0, y0), nx by ny: a side of the box over the
// pieces over sqrt(np), doubled until the cells the pieces' boxes meet
// number at most 16 np + 64.
struct Grid {
  double x0 = 0, y0 = 0, h = 1;
  long long nx = 1, ny = 1;
  std::map<long long, std::vector<int>> cell;
};

Grid sngrid(const Pcs &g) {
  Grid G;
  const std::size_t np = g.ax.size();
  double x1 = -Inf, y1 = -Inf;
  G.x0 = G.y0 = Inf;
  for (std::size_t k = 0; k < np; ++k) {
    G.x0 = std::min({G.x0, g.ax[k], g.bx[k]});
    G.y0 = std::min({G.y0, g.ay[k], g.by[k]});
    x1 = std::max({x1, g.ax[k], g.bx[k]});
    y1 = std::max({y1, g.ay[k], g.by[k]});
  }
  const double w = std::max(x1 - G.x0, y1 - G.y0);
  G.h = w > 0 ? w / std::ceil(std::sqrt(static_cast<double>(np))) : 1;
  std::vector<long long> i0(np), i1(np), j0(np), j1(np);
  for (;;) {
    double tot = 0;
    for (std::size_t k = 0; k < np; ++k) {
      i0[k] = static_cast<long long>(std::floor((std::min(g.ax[k], g.bx[k]) - G.x0) / G.h));
      i1[k] = static_cast<long long>(std::floor((std::max(g.ax[k], g.bx[k]) - G.x0) / G.h));
      j0[k] = static_cast<long long>(std::floor((std::min(g.ay[k], g.by[k]) - G.y0) / G.h));
      j1[k] = static_cast<long long>(std::floor((std::max(g.ay[k], g.by[k]) - G.y0) / G.h));
      tot += static_cast<double>((i1[k] - i0[k] + 1) * (j1[k] - j0[k] + 1));
    }
    if (tot <= 16.0 * static_cast<double>(np) + 64) break;
    G.h *= 2;
  }
  for (std::size_t k = 0; k < np; ++k) {
    G.nx = std::max(G.nx, i1[k] + 1);
    G.ny = std::max(G.ny, j1[k] + 1);
  }
  for (std::size_t k = 0; k < np; ++k) {
    for (long long j = j0[k]; j <= j1[k]; ++j) {
      for (long long i = i0[k]; i <= i1[k]; ++i) G.cell[i + G.nx * j].push_back(static_cast<int>(k));
    }
  }
  return G;
}

// The nearest piece of a point: the first by line, then piece, of those
// within 2e-9 (relative) of the least distance, and the number of lines
// so tied. Rings of cells around the point's cell are searched until
// nothing unseen can be nearer; past 32 rings into the grid, every piece.
int snone(double px, double py, const Pcs &g, const Grid &G, int &ties) {
  const long long ci = static_cast<long long>(std::floor((px - G.x0) / G.h));
  const long long cj = static_cast<long long>(std::floor((py - G.y0) / G.h));
  const long long rmax = std::max({ci, G.nx - 1 - ci, cj, G.ny - 1 - cj, -ci, -cj}) + 1;
  std::vector<std::pair<int, double>> cand;
  double best = Inf;
  auto look = [&](long long i, long long j) {
    if (i < 0 || j < 0 || i >= G.nx || j >= G.ny) return;
    const auto it = G.cell.find(i + G.nx * j);
    if (it == G.cell.end()) return;
    for (int k : it->second) {
      const double d2 = snd2(px, py, g, static_cast<std::size_t>(k));
      cand.emplace_back(k, d2);
      best = std::min(best, d2);
    }
  };
  const long long r0 = std::max({0LL, -ci, ci - (G.nx - 1), -cj, cj - (G.ny - 1)});
  bool all = true;
  for (long long r = r0; r <= std::min(rmax, r0 + 32); ++r) {
    if (r == 0) {
      look(ci, cj);
    } else {
      for (long long d = -r; d <= r; ++d) {
        look(ci + d, cj - r);
        look(ci + d, cj + r);
      }
      for (long long d = -r + 1; d <= r - 1; ++d) {
        look(ci - r, cj + d);
        look(ci + r, cj + d);
      }
    }
    const double lim = static_cast<double>(r) * G.h;
    if (best < lim * lim * (1 - 1e-8) || r == rmax) {
      all = false;
      break;
    }
  }
  if (all) {
    cand.clear();
    for (std::size_t k = 0; k < g.ax.size(); ++k) {
      const double d2 = snd2(px, py, g, k);
      cand.emplace_back(static_cast<int>(k), d2);
      best = std::min(best, d2);
    }
  }
  int pc = -1;
  std::vector<double> lines;
  for (const auto &e : cand) {
    if (!(e.second <= best * (1 + 2e-9))) continue;
    const std::size_t k = static_cast<std::size_t>(e.first);
    lines.push_back(g.ln[k]);
    if (pc < 0 || g.ln[k] < g.ln[static_cast<std::size_t>(pc)] ||
        (g.ln[k] == g.ln[static_cast<std::size_t>(pc)] && e.first < pc)) {
      pc = e.first;
    }
  }
  std::sort(lines.begin(), lines.end());
  ties = static_cast<int>(std::unique(lines.begin(), lines.end()) - lines.begin());
  return pc;
}

}  // namespace

// The nearest of the pieces (ax, ay)-(bx, by) of lines ln to each point
// (px, py): pc the piece (from 1), ties the lines tied for it.
bool k_snnear(const Node &a, Node &out, std::string &err) {
  std::vector<double> px, py;
  Pcs g;
  if (!getv(a, "px", px, err) || !getv(a, "py", py, err) || !getv(a, "ax", g.ax, err) || !getv(a, "ay", g.ay, err) ||
      !getv(a, "bx", g.bx, err) || !getv(a, "by", g.by, err) || !getv(a, "ln", g.ln, err)) {
    return false;
  }
  const std::size_t n = px.size(), np = g.ax.size();
  if (py.size() != n || g.ay.size() != np || g.bx.size() != np || g.by.size() != np || g.ln.size() != np) {
    err = "the coordinates must come in pairs of one length.";
    return false;
  }
  const Grid G = sngrid(g);
  std::vector<double> pc(n), ti(n);
  for (std::size_t i = 0; i < n; ++i) {
    if (kutil::stop(static_cast<double>(np))) {
      err.clear();
      return false;
    }
    int t = 0;
    pc[i] = snone(px[i], py[i], g, G, t) + 1;
    ti[i] = t;
  }
  out.add("pc", ivec(pc));
  out.add("ties", ivec(ti));
  return true;
}

// snapln(): the points (px, py), NA for a missing one, onto the lines
// 1..nl of the vertices (vx, vy) sorted by their line vl: the pieces
// between consecutive vertices of one line, the nearest by snone(), the
// foot, the place along the line, the counts per line and their
// concentration, in the arithmetic of the R code this replaces (cumsum()
// in long double, rowsum() in double).
bool k_snap(const Node &a, Node &out, std::string &err) {
  std::vector<double> vx, vy, vl;
  int nl = 0;
  double maxd = 0;
  if (!getv(a, "vx", vx, err) || !getv(a, "vy", vy, err) || !getv(a, "vl", vl, err) || !geti(a, "nl", nl, err, 1) ||
      !getd(a, "maxd", maxd, err, 0, Inf)) {
    return false;
  }
  const Node *npx = a.at("px"), *npy = a.at("py");
  if (!npx || !npy || npx->k != Node::NUM || npy->k != Node::NUM || npx->d.size() != npy->d.size() || vy.size() != vx.size() ||
      vl.size() != vx.size()) {
    err = "the coordinates must come in pairs of one length.";
    return false;
  }
  const std::vector<double> &px = npx->d, &py = npy->d;
  Pcs g;
  std::vector<double> pl, cum, len(static_cast<std::size_t>(nl), 0.0);
  long double run = 0;
  for (std::size_t i = 0; i + 1 < vl.size(); ++i) {
    if (vl[i] != vl[i + 1]) continue;
    if (g.ln.empty() || g.ln.back() != vl[i]) run = 0;
    const double ax = vx[i], ay = vy[i], bx = vx[i + 1], by = vy[i + 1];
    const double d = std::sqrt((bx - ax) * (bx - ax) + (by - ay) * (by - ay));
    g.ax.push_back(ax);
    g.ay.push_back(ay);
    g.bx.push_back(bx);
    g.by.push_back(by);
    g.ln.push_back(vl[i]);
    pl.push_back(d);
    run += d;
    cum.push_back(static_cast<double>(run) - d);
    len[static_cast<std::size_t>(vl[i]) - 1] += d;
  }
  const std::size_t n = px.size(), np = g.ax.size();
  const double na = kutil::nan();
  std::vector<double> ln(n, na), dist(n, na), pos(n, na), ti(n, na), fx(n, na), fy(n, na);
  std::vector<double> k(static_cast<std::size_t>(nl), 0.0);
  double nties = 0, nout = 0, nmiss = 0;
  const Grid G = sngrid(g);
  for (std::size_t i = 0; i < n; ++i) {
    if (std::isnan(px[i]) || std::isnan(py[i])) {
      ++nmiss;
      continue;
    }
    if (kutil::stop(static_cast<double>(np))) {
      err.clear();
      return false;
    }
    int t = 0;
    const std::size_t pc = static_cast<std::size_t>(snone(px[i], py[i], g, G, t));
    double f[3];
    dist[i] = std::sqrt(snd2(px[i], py[i], g, pc, f));
    if (dist[i] > maxd) {
      ++nout;
      continue;
    }
    const std::size_t l = static_cast<std::size_t>(g.ln[pc]) - 1;
    ln[i] = g.ln[pc];
    pos[i] = len[l] == 0 ? 0 : (cum[pc] + f[0] * pl[pc]) / len[l];
    ti[i] = t;
    if (t > 1) ++nties;
    fx[i] = f[1];
    fy[i] = f[2];
    k[l] += 1;
  }
  std::vector<double> rate(k.size()), cs(k);
  double tot = 0, zero = 0;
  for (std::size_t j = 0; j < k.size(); ++j) {
    rate[j] = len[j] > 0 ? k[j] / len[j] : na;
    tot += k[j];
    if (k[j] == 0) ++zero;
  }
  std::sort(cs.begin(), cs.end(), std::greater<double>());
  for (std::size_t j = 1; j < cs.size(); ++j) cs[j] += cs[j - 1];
  const double m = static_cast<double>(nl);
  auto sh = [&](double fr) {
    if (!(tot > 0)) return na;
    std::size_t j = 0;
    while (cs[j] < fr * tot) ++j;
    return static_cast<double>(j + 1) / m;
  };
  out.add("ln", ivec(ln));
  out.add("dist", vec(dist));
  out.add("pos", vec(pos));
  out.add("ties", ivec(ti));
  out.add("fx", vec(fx));
  out.add("fy", vec(fy));
  out.add("len", vec(len));
  out.add("n", ivec(k));
  out.add("rate", vec(rate));
  out.add("conc", vec({m, tot, sh(0.5), sh(0.25), static_cast<double>(static_cast<long double>(zero) / m)}));
  out.add("nties", ival(nties));
  out.add("out", ival(nout));
  out.add("miss", ival(nmiss));
  return true;
}

}  // namespace svk
