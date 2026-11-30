// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// rsfor(): random survival forests (Ishwaran, Kogalur, Blackstone and
// Lauer 2008). Each tree grows on a bootstrap sample; a node of at least
// 2 minnode rows with an event tries mtry columns drawn at random and, in
// each, at most nsplit cut points drawn among the distinct values (all of
// them when nsplit is 0), keeping the split of largest absolute log-rank
// statistic with minnode rows on each side; a leaf holds the
// Nelson-Aalen cumulative hazard of its rows at the event times of all
// rows. The forest's hazard of a row is the mean over the trees (out of
// bag for the training rows); Harrell's concordance of the summed hazard
// and the permutation importance of each column use the out-of-bag
// rows. Every draw is svk::rng's in the order of R's sample.int() calls
// of the R version, so a seed gives the forest R's set.seed() gives.
#include <algorithm>
#include <cmath>
#include <numeric>

#include "kutil.h"
#include "lrn2.h"

namespace lr2 {

namespace {

using svk::msg;

// the log-rank statistic of the rows o (sorted by time t) split by g
double logrk(const std::vector<int> &o, const double *t, const double *d, const std::vector<char> &g) {
  const int m = static_cast<int>(o.size());
  double U = 0.0, V = 0.0, YL = 0.0;
  for (int i = 0; i < m; ++i) YL += g[o[i]];
  // walk the distinct times upwards; YL counts the rows of g still at risk
  for (int a = 0; a < m;) {
    int b = a;
    double dt = 0.0, dL = 0.0, gl = 0.0;
    while (b < m && t[o[b]] == t[o[a]]) {
      dt += d[o[b]];
      dL += d[o[b]] * g[o[b]];
      gl += g[o[b]];
      ++b;
    }
    const double Y = m - a;
    if (dt > 0) {
      const double r = YL / Y;
      U += dL - YL * dt / Y;
      if (Y > 1) V += r * (1 - r) * (Y - dt) / (Y - 1) * dt;
    }
    YL -= gl;
    a = b;
  }
  return V > 0 ? U / std::sqrt(V) : 0.0;
}

// the Nelson-Aalen cumulative hazard of the rows r at the times grid
void nahaz(const std::vector<int> &r, const double *t, const double *d, const std::vector<double> &grid, double *H) {
  std::vector<int> o(r);
  std::stable_sort(o.begin(), o.end(), [&](int u, int v) { return t[u] < t[v]; });
  const int m = static_cast<int>(o.size()), G = static_cast<int>(grid.size());
  double h = 0.0;
  int q = 0;
  for (int a = 0; a < m;) {
    int b = a;
    double de = 0.0;
    while (b < m && t[o[b]] == t[o[a]]) de += d[o[b++]];
    if (de > 0) {
      for (; q < G && grid[q] < t[o[a]]; ++q) H[q] = h;
      h += de / (m - a);
    }
    a = b;
  }
  for (; q < G; ++q) H[q] = h;
}

// one tree: nodes in depth-first order, the left child next; var -1 at a
// leaf, whose hazard is row lf of hz
struct Tree {
  std::vector<int> var, rgt, lf;
  std::vector<double> cut, hz;
};

struct Grow {
  const Mat &X;        // the bootstrap sample's rows
  const double *t, *d;
  const std::vector<double> &grid;
  int mtry, minnode, nsplit;
  svk::rng &g;
  Tree tr;
  void node(const std::vector<int> &r);
  bool best(const std::vector<int> &r, int &bj, double &bc);
};

bool Grow::best(const std::vector<int> &r, int &bj, double &bc) {
  const int m = static_cast<int>(r.size()), p = X.c;
  bool ev = false;
  for (int i : r) ev = ev || d[i] == 1;
  if (m < 2 * minnode || !ev) return false;
  std::vector<int> cols(static_cast<std::size_t>(mtry)), o(r);
  samp(g, p, mtry, cols.data());
  std::stable_sort(o.begin(), o.end(), [&](int u, int v) { return t[u] < t[v]; });
  std::vector<char> gl(static_cast<std::size_t>(X.r), 0);
  double bs = 0.0;
  bool any = false;
  for (int j : cols) {
    std::vector<double> u;
    for (int i : r) u.push_back(X(i, j));
    std::sort(u.begin(), u.end());
    u.erase(std::unique(u.begin(), u.end()), u.end());
    u.pop_back();
    if (u.empty()) continue;
    if (nsplit > 0 && static_cast<int>(u.size()) > nsplit) {
      std::vector<int> k(static_cast<std::size_t>(nsplit));
      samp(g, static_cast<int>(u.size()), nsplit, k.data());
      std::vector<double> w;
      for (int q : k) w.push_back(u[q]);
      u = w;
    }
    for (double c : u) {
      int nl = 0;
      for (int i : r) nl += (gl[i] = X(i, j) <= c);
      if (nl < minnode || m - nl < minnode) continue;
      const double s = std::fabs(logrk(o, t, d, gl));
      if (s > bs) {
        bs = s;
        bj = j;
        bc = c;
        any = true;
      }
    }
  }
  return any;
}

void Grow::node(const std::vector<int> &r) {
  const int k = static_cast<int>(tr.var.size());
  int j = -1;
  double c = 0.0;
  tr.var.push_back(-1);
  tr.rgt.push_back(-1);
  tr.cut.push_back(0.0);
  tr.lf.push_back(-1);
  if (!best(r, j, c)) {
    const std::size_t G = grid.size(), at = tr.hz.size();
    tr.lf[k] = static_cast<int>(at / std::max<std::size_t>(G, 1));
    tr.hz.resize(at + G);
    nahaz(r, t, d, grid, tr.hz.data() + at);
    return;
  }
  std::vector<int> L, R;
  for (int i : r) (X(i, j) <= c ? L : R).push_back(i);
  tr.var[k] = j;
  tr.cut[k] = c;
  node(L);
  tr.rgt[k] = static_cast<int>(tr.var.size());
  node(R);
}

// the leaf (row of the hazards) of row i of z in the tree at nodes from a
int leaf(const std::vector<int> &var, const std::vector<double> &cut, const std::vector<int> &rgt,
         const std::vector<int> &lf, int a, const Mat &z, int i) {
  while (var[a] >= 0) a = z(i, var[a]) <= cut[a] ? a + 1 : rgt[a];
  return lf[a];
}

// Harrell's concordance of the risk m (rows with finite m): NaN with no
// usable pair
double conc(const double *t, const double *d, const std::vector<double> &m) {
  double num = 0.0, den = 0.0;
  const int n = static_cast<int>(m.size());
  for (int i = 0; i < n; ++i) {
    if (d[i] != 1 || !std::isfinite(m[i])) continue;
    for (int j = 0; j < n; ++j) {
      if (!std::isfinite(m[j]) || !(t[j] > t[i])) continue;
      den += 1;
      num += m[i] > m[j] ? 1.0 : m[i] == m[j] ? 0.5 : 0.0;
    }
  }
  return den == 0 ? NAN : num / den;
}

// a kept forest read back: off (ntree), var, cut, rgt, lf, the hazards hz
// (leaves x times, by rows) and the times
struct Kept {
  std::vector<int> off, var, rgt, lf;
  std::vector<double> cut, hz, times;
  bool read(const Node &m, int p, std::string &err) {
    std::vector<double> o, v, r, l;
    if (!mnum(m, "times", -1, times, err) || !mnum(m, "off", -1, o, err) || !mnum(m, "var", -1, v, err) ||
        !mnum(m, "cut", static_cast<int>(v.size()), cut, err) || !mnum(m, "rgt", static_cast<int>(v.size()), r, err) ||
        !mnum(m, "lf", static_cast<int>(v.size()), l, err) || !mnum(m, "hz", -1, hz, err)) {
      return false;
    }
    off.assign(o.begin(), o.end());
    var.assign(v.begin(), v.end());
    rgt.assign(r.begin(), r.end());
    lf.assign(l.begin(), l.end());
    const int nn = static_cast<int>(var.size()), G = static_cast<int>(times.size());
    const double nl = G > 0 ? static_cast<double>(hz.size()) / G : -1;
    bool ok = !off.empty() && G > 0 && nl == std::floor(nl);
    for (std::size_t t = 0; ok && t < off.size(); ++t) {
      const int a = off[t], b = t + 1 < off.size() ? off[t + 1] : nn;
      ok = a >= 0 && a < b && b <= nn;
      for (int q = a; ok && q < b; ++q) {
        ok = var[q] < p && (var[q] >= 0 ? q + 1 < b && rgt[q] > q + 1 && rgt[q] < b : lf[q] >= 0 && lf[q] < nl);
      }
    }
    if (!ok) err = msg("`mdl` must hold survival trees of the %d columns.", p);
    return ok;
  }
  // the mean cumulative hazard of the rows of z over the trees
  Mat chf(const Mat &z) const {
    const int G = static_cast<int>(times.size()), T = static_cast<int>(off.size());
    Mat H(z.r, G);
    for (int i = 0; i < z.r; ++i) {
      for (int t = 0; t < T; ++t) {
        const double *h = hz.data() + static_cast<std::size_t>(leaf(var, cut, rgt, lf, off[t], z, i)) * G;
        for (int q = 0; q < G; ++q) H(i, q) += h[q];
      }
      for (int q = 0; q < G; ++q) H(i, q) /= T;
    }
    return H;
  }
};

}  // namespace

bool prsfor(const Node &m, const Mat &z, const std::string &type, Node &out, std::string &err) {
  static const char *const ty[] = {"surv", "chf", "mort"};
  Node tn = svk::list();
  if (!type.empty()) tn.add("type", svk::str(type));
  int tk = 0;
  Kept k;
  if (!getch(tn, "type", ty, 3, tk, err) || !k.read(m, z.c, err)) return false;
  Mat H = k.chf(z);
  if (tk == 2) {
    std::vector<double> s(static_cast<std::size_t>(z.r), 0.0);
    for (int i = 0; i < z.r; ++i) {
      for (int q = 0; q < H.c; ++q) s[i] += H(i, q);
    }
    out.add("pred", svk::vec(s));
    return true;
  }
  if (tk == 0) {
    for (double &v : H.v) v = std::exp(-v);
  }
  out.add("pred", svk::mnode(H));
  return true;
}

}  // namespace lr2

namespace svk {

// rsfor: time event x ntree mtry? minnode nsplit imp nm? newx? seed
bool k_rsfor(const Node &a, Node &out, std::string &err) {
  Mat X, Z;
  std::vector<double> tm, ev;
  int nt = 1, mtry = 1, mn = 1, ns = 0, seed = 1;
  bool imp = false;
  if (!lr2::getx(a, X, Z, err) || !getv(a, "time", tm, err) || !getv(a, "event", ev, err) ||
      !geti(a, "ntree", nt, err, 1) || !geti(a, "minnode", mn, err, 1) || !geti(a, "nsplit", ns, err, 0) ||
      !getb(a, "imp", imp, err) || !geti(a, "seed", seed, err, -2147483647)) {
    return false;
  }
  const int n = X.r, p = X.c;
  bool ok = static_cast<int>(tm.size()) == n && static_cast<int>(ev.size()) == n, any = false;
  for (int i = 0; ok && i < n; ++i) {
    ok = tm[i] > 0 && (ev[i] == 0 || ev[i] == 1);
    any = any || ev[i] == 1;
  }
  if (!ok) err = msg("`time` (positive) and `event` (0 or 1) must have one value per row, %d.", n);
  else if (!any) err = "`event` has no event.";
  mtry = static_cast<int>(std::ceil(std::sqrt(static_cast<double>(p))));
  double md = mtry;
  if (err.empty() && a.at("mtry") && a.at("mtry")->k != Node::NUL && getd(a, "mtry", md, err, -HUGE_VAL, HUGE_VAL)) {
    // in the words of R's checks: the range, then wholeness
    if (!(md >= 1 && md <= p)) {
      err = msg("`mtry` must be between 1 and %d.", p);
    } else if (md != std::floor(md)) {
      err = "`mtry` must be a whole number.";
    }
    mtry = static_cast<int>(md);
  }
  if (!err.empty() || !cap(static_cast<double>(n) * nt, 2147483647.0, "`ntree` times the rows", err)) return false;
  std::vector<double> grid;
  for (int i = 0; i < n; ++i) {
    if (ev[i] == 1) grid.push_back(tm[i]);
  }
  std::sort(grid.begin(), grid.end());
  grid.erase(std::unique(grid.begin(), grid.end()), grid.end());
  const int G = static_cast<int>(grid.size());
  svk::rng g(seed);
  lr2::Kept k;
  k.times = grid;
  std::vector<char> oob(static_cast<std::size_t>(n) * nt, 1);
  std::vector<int> s(static_cast<std::size_t>(n)), all(static_cast<std::size_t>(n));
  std::iota(all.begin(), all.end(), 0);
  Mat Xb(n, p);
  std::vector<double> tb(static_cast<std::size_t>(n)), db(tb);
  for (int b = 0; b < nt; ++b) {
    if (kutil::stop(static_cast<double>(n) * p * 20)) {
      err.clear();
      return false;
    }
    for (int i = 0; i < n; ++i) {
      s[i] = static_cast<int>(g.index(n));
      oob[static_cast<std::size_t>(b) * n + s[i]] = 0;
      tb[i] = tm[s[i]];
      db[i] = ev[s[i]];
      for (int j = 0; j < p; ++j) Xb(i, j) = X(s[i], j);
    }
    lr2::Grow gr{Xb, tb.data(), db.data(), grid, mtry, mn, ns, g, lr2::Tree()};
    gr.node(all);
    const int base = static_cast<int>(k.var.size()), lb = static_cast<int>(k.hz.size() / G);
    k.off.push_back(base);
    for (std::size_t q = 0; q < gr.tr.var.size(); ++q) {
      k.var.push_back(gr.tr.var[q]);
      k.cut.push_back(gr.tr.cut[q]);
      k.rgt.push_back(gr.tr.var[q] < 0 ? -1 : gr.tr.rgt[q] + base);
      k.lf.push_back(gr.tr.var[q] < 0 ? gr.tr.lf[q] + lb : -1);
    }
    k.hz.insert(k.hz.end(), gr.tr.hz.begin(), gr.tr.hz.end());
  }
  // out-of-bag hazards of the training rows (NaN for a row in every bag)
  std::vector<int> lv(static_cast<std::size_t>(n) * nt);
  for (int b = 0; b < nt; ++b) {
    for (int i = 0; i < n; ++i) lv[static_cast<std::size_t>(b) * n + i] = lr2::leaf(k.var, k.cut, k.rgt, k.lf, k.off[b], X, i);
  }
  auto oobh = [&](const std::vector<int> &L, Mat &H) {
    H = Mat(n, G);
    std::vector<double> cnt(static_cast<std::size_t>(n), 0.0);
    for (int b = 0; b < nt; ++b) {
      for (int i = 0; i < n; ++i) {
        if (!oob[static_cast<std::size_t>(b) * n + i]) continue;
        cnt[i] += 1;
        const double *h = k.hz.data() + static_cast<std::size_t>(L[static_cast<std::size_t>(b) * n + i]) * G;
        for (int q = 0; q < G; ++q) H(i, q) += h[q];
      }
    }
    std::vector<double> mort(static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
      for (int q = 0; q < G; ++q) mort[i] += (H(i, q) /= cnt[i]);
    }
    return mort;
  };
  Mat H;
  const std::vector<double> mort = oobh(lv, H);
  const double ci = lr2::conc(tm.data(), ev.data(), mort);
  std::vector<double> vi;
  for (int j = 0; imp && j < p; ++j) {
    std::vector<int> lp(lv);
    for (int b = 0; b < nt; ++b) {
      std::vector<int> r;
      for (int i = 0; i < n; ++i) {
        if (oob[static_cast<std::size_t>(b) * n + i]) r.push_back(i);
      }
      if (r.empty()) continue;
      std::vector<int> pm(r.size());
      lr2::samp(g, static_cast<int>(r.size()), static_cast<int>(r.size()), pm.data());
      Mat Xp(static_cast<int>(r.size()), p);
      for (std::size_t q = 0; q < r.size(); ++q) {
        for (int c = 0; c < p; ++c) Xp(static_cast<int>(q), c) = X(r[q], c);
        Xp(static_cast<int>(q), j) = X(r[pm[q]], j);
      }
      for (std::size_t q = 0; q < r.size(); ++q) {
        lp[static_cast<std::size_t>(b) * n + r[q]] = lr2::leaf(k.var, k.cut, k.rgt, k.lf, k.off[b], Xp, static_cast<int>(q));
      }
    }
    Mat Hp;
    vi.push_back(ci - lr2::conc(tm.data(), ev.data(), oobh(lp, Hp)));
  }
  Node m = lr2::mhead("rsfor", p, a);
  m.add("times", vec(grid));
  m.add("off", ivec(std::vector<double>(k.off.begin(), k.off.end())));
  m.add("var", ivec(std::vector<double>(k.var.begin(), k.var.end())));
  m.add("cut", vec(k.cut));
  m.add("rgt", ivec(std::vector<double>(k.rgt.begin(), k.rgt.end())));
  m.add("lf", ivec(std::vector<double>(k.lf.begin(), k.lf.end())));
  m.add("hz", vec(k.hz));
  Mat S = H;
  for (double &v : S.v) v = std::exp(-v);
  out.add("times", vec(grid));
  out.add("ntree", ival(nt));
  out.add("chf", mnode(H));
  out.add("surv", mnode(S));
  out.add("mort", vec(mort));
  out.add("cindex", num(ci));
  out.add("err", num(1 - ci));
  if (imp) out.add("imp", vec(vi));
  if (!Z.v.empty()) {
    const Mat P = k.chf(Z);
    Mat Q = P;
    std::vector<double> pm(static_cast<std::size_t>(Z.r), 0.0);
    for (int i = 0; i < Z.r; ++i) {
      for (int q = 0; q < G; ++q) pm[i] += P(i, q);
    }
    for (double &v : Q.v) v = std::exp(-v);
    out.add("pchf", mnode(P));
    out.add("psurv", mnode(Q));
    out.add("pmort", vec(pm));
  }
  out.add("port", m);
  return true;
}

}  // namespace svk
