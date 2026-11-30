// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// libcrimlab, learning: the split search shared by the tree learners, and
// classification and regression trees (Breiman, Friedman, Olshen and Stone
// 1984): binary splits by the decrease of the Gini index, the entropy or
// the sum of squares, priors and losses as altered priors, and the nested
// subtrees of minimal cost-complexity with their cross-validated risk.
// The complexity of a node is computed as in 'rpart' (Therneau and
// Atkinson), whose trees and tables the tests reproduce.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "crimlab.h"
#include "kutil.h"
#include "lrn.h"

namespace lrx {

int code(const double *x, int n, int p, const int *ncat, int maxb, Cod &o, bool na) {
  o.n = n;
  o.p = p;
  o.nc.assign(static_cast<std::size_t>(p), 0);
  o.c.assign(static_cast<std::size_t>(n) * static_cast<std::size_t>(p), 0);
  o.v.clear();
  o.off.assign(static_cast<std::size_t>(p) + 1, 0);
  o.ex.assign(static_cast<std::size_t>(p), 1);
  std::vector<double> b(static_cast<std::size_t>(n));
  for (int j = 0; j < p; ++j) {
    const double *xj = x + static_cast<std::int64_t>(j) * n;
    if (ncat != nullptr && ncat[j] > 0) {
      o.nc[j] = ncat[j];
      o.ex[j] = 2;
      o.off[j + 1] = static_cast<int>(o.v.size());
      int *cj = o.c.data() + static_cast<std::int64_t>(j) * n;
      for (int i = 0; i < n; ++i) {
        if (na && std::isnan(xj[i])) {
          cj[i] = -1;
          continue;
        }
        if (!(xj[i] >= 0.0 && xj[i] < ncat[j]) || xj[i] != std::floor(xj[i])) return CLAB_EDOM;
        cj[i] = static_cast<int>(xj[i]);
      }
      continue;
    }
    b.clear();
    for (int i = 0; i < n; ++i) {
      if (!(na && std::isnan(xj[i]))) b.push_back(xj[i]);
    }
    std::sort(b.begin(), b.end());
    const int u = static_cast<int>(std::unique(b.begin(), b.end()) - b.begin());
    const std::size_t at = o.v.size();
    if (maxb < 1 || u <= maxb) {
      o.v.insert(o.v.end(), b.begin(), b.begin() + u);
    } else {
      o.ex[j] = 0;
      for (int q = 1; q < maxb; ++q) {
        const double v = b[static_cast<std::size_t>(static_cast<std::int64_t>(q) * u / maxb)];
        if (o.v.size() == at || v > o.v.back()) o.v.push_back(v);
      }
    }
    o.off[j + 1] = static_cast<int>(o.v.size());
    const double *v0 = o.v.data() + at, *v1 = o.v.data() + o.v.size();
    int *cj = o.c.data() + static_cast<std::int64_t>(j) * n;
    for (int i = 0; i < n; ++i) {
      cj[i] = na && std::isnan(xj[i]) ? -1 : static_cast<int>(std::lower_bound(v0, v1, xj[i]) - v0);
    }
  }
  return CLAB_OK;
}

void stat(const Tgt &t, const int *idx, int lo, int hi, double *s, int *cnt) {
  const int S = nst(t);
  for (int k = 0; k < S; ++k) s[k] = 0.0;
  int c = 0;
  for (int q = lo; q < hi; ++q) {
    const int i = idx[q];
    c += t.ct != nullptr ? t.ct[i] : 1;
    if (t.crit == 2) {
      const double wy = t.wt[i] * t.y[i];
      s[0] += t.wt[i];
      s[1] += wy;
      s[2] += wy * t.y[i];
    } else {
      s[t.cls[i]] += t.wt[i];
    }
  }
  *cnt = c;
}

namespace {

// the part of minus the impurity mass that depends on the split
inline double half(const Tgt &t, const double *s) {
  if (t.crit == 2) return s[0] > 0.0 ? s[1] * s[1] / s[0] : 0.0;
  double W = 0.0, a = 0.0;
  for (int k = 0; k < t.K; ++k) W += s[k];
  if (!(W > 0.0)) return 0.0;
  if (t.crit == 0) {
    for (int k = 0; k < t.K; ++k) a += s[k] * s[k];
    return a / W;
  }
  for (int k = 0; k < t.K; ++k) {
    if (s[k] > 0.0) a += s[k] * std::log(s[k] / W);
  }
  return a;
}

}  // namespace

double imp(const Tgt &t, const double *s) {
  if (t.crit == 2) return std::fmax(s[2] - half(t, s), 0.0);
  double W = 0.0;
  for (int k = 0; k < t.K; ++k) W += s[k];
  return std::fmax((t.crit == 0 ? W : 0.0) - half(t, s), 0.0);
}

void wkinit(const Cod &cd, const Tgt &t, Wk &w) {
  int mb = 1;
  for (int j = 0; j < cd.p; ++j) mb = std::max(mb, cd.nb(j));
  const std::size_t S = static_cast<std::size_t>(nst(t));
  w.hw.assign(static_cast<std::size_t>(mb) * S, 0.0);
  w.hn.assign(static_cast<std::size_t>(mb), 0);
  w.lf.assign(S, 0.0);
  w.rt.assign(S, 0.0);
  w.key.assign(static_cast<std::size_t>(mb), 0.0);
  w.tch.clear();
  w.ord.clear();
}

void best1(const Cod &cd, const Tgt &t, const int *idx, int lo, int hi, int j,
           int minb, const double *s, int cnt, double tol, Spl &sp, Wk &w) {
  const int S = nst(t), H = t.crit == 2 ? 2 : S;
  const int *cj = cd.c.data() + static_cast<std::int64_t>(j) * cd.n;
  w.tch.clear();
  bool miss = false;
  for (int q = lo; q < hi; ++q) {
    const int i = idx[q], c = cj[i];
    if (c < 0) {
      miss = true;
      continue;
    }
    if (w.hn[c] == 0) w.tch.push_back(c);
    w.hn[c] += t.ct != nullptr ? t.ct[i] : 1;
    double *h = &w.hw[static_cast<std::size_t>(c) * S];
    if (t.crit == 2) {
      h[0] += t.wt[i];
      h[1] += t.wt[i] * t.y[i];
    } else {
      h[t.cls[i]] += t.wt[i];
    }
  }
  const int m = static_cast<int>(w.tch.size());
  const bool cat = cd.ex[j] == 2;
  // with missing values: the sums and rows of the observed rows, and the
  // share of the node's weight they hold
  std::vector<double> so;
  double fr = 1.0;
  if (miss && m > 0) {
    so.assign(static_cast<std::size_t>(S), 0.0);
    int co = 0;
    for (int c : w.tch) {
      const double *h = &w.hw[static_cast<std::size_t>(c) * S];
      for (int k = 0; k < H; ++k) so[k] += h[k];
      co += w.hn[c];
    }
    double Wn = 0.0, Wo = 0.0;
    for (int k = 0; k < (t.crit == 2 ? 1 : S); ++k) {
      Wn += s[k];
      Wo += so[k];
    }
    fr = Wn > 0.0 ? Wo / Wn : 0.0;
    s = so.data();
    cnt = co;
  }
  if (m > 1) {
    std::sort(w.tch.begin(), w.tch.end());
    const double base = half(t, s);
    // the right side from the left, and the gain of the division
    auto gain = [&]() {
      for (int k = 0; k < H; ++k) w.rt[k] = std::fmax(s[k] - w.lf[k], t.crit == 2 && k == 1 ? -HUGE_VAL : 0.0);
      return fr * (half(t, w.lf.data()) + half(t, w.rt.data()) - base);
    };
    // the codes in the order ord, cut after each in turn; a categorical
    // column keeps the levels to the left of the best cut
    auto sweep = [&](const std::vector<int> &ord) {
      for (int k = 0; k < S; ++k) w.lf[k] = 0.0;
      int nl = 0;
      for (int u = 0; u + 1 < m; ++u) {
        const int c = ord[u];
        const double *h = &w.hw[static_cast<std::size_t>(c) * S];
        for (int k = 0; k < H; ++k) w.lf[k] += h[k];
        nl += w.hn[c];
        if (nl < minb) continue;
        if (cnt - nl < minb) break;
        const double g = gain();
        if (!(g > sp.gain + tol)) continue;
        sp.gain = g;
        sp.j = j;
        sp.cat = cat;
        if (!cat) {
          sp.a = c;
          sp.b = ord[u + 1];
          continue;
        }
        sp.lv.assign(static_cast<std::size_t>(cd.nc[j]), 2);
        for (int v = 0; v < m; ++v) sp.lv[ord[v]] = v <= u ? 1 : 0;
      }
    };
    // the levels ordered by a key (ties by level)
    auto bykey = [&](int k) {
      for (int c : w.tch) {
        const double *h = &w.hw[static_cast<std::size_t>(c) * S];
        double tot = 0.0;
        for (int q = 0; q < H; ++q) tot += h[q];
        w.key[c] = t.crit == 2 ? h[1] / h[0] : h[k] / tot;
      }
      w.ord = w.tch;
      std::sort(w.ord.begin(), w.ord.end(), [&](int a, int b) { return w.key[a] < w.key[b] || (w.key[a] == w.key[b] && a < b); });
      sweep(w.ord);
    };
    if (!cat) {
      sweep(w.tch);
    } else if (t.crit == 2 || t.K == 2) {
      // exact: the best division is a cut of the levels ordered by their
      // mean, or by the share of one class
      bykey(1);
    } else if (m <= t.maxcat) {
      // every division of the m levels into two sets, the last level on
      // the right
      for (std::uint32_t mk = 1; mk < (std::uint32_t{1} << (m - 1)); ++mk) {
        for (int k = 0; k < S; ++k) w.lf[k] = 0.0;
        int nl = 0;
        for (int v = 0; v + 1 < m; ++v) {
          if (!((mk >> v) & 1U)) continue;
          const double *h = &w.hw[static_cast<std::size_t>(w.tch[v]) * S];
          for (int k = 0; k < H; ++k) w.lf[k] += h[k];
          nl += w.hn[w.tch[v]];
        }
        if (nl < minb || cnt - nl < minb) continue;
        const double g = gain();
        if (!(g > sp.gain + tol)) continue;
        sp.gain = g;
        sp.j = j;
        sp.cat = true;
        sp.lv.assign(static_cast<std::size_t>(cd.nc[j]), 2);
        for (int v = 0; v < m; ++v) sp.lv[w.tch[v]] = (v + 1 < m && ((mk >> v) & 1U)) ? 1 : 0;
      }
    } else {
      // a heuristic: the best cut of the levels ordered by the share of
      // each class in turn
      for (int k = 0; k < t.K; ++k) bykey(k);
    }
  }
  for (int c : w.tch) {
    w.hn[c] = 0;
    double *h = &w.hw[static_cast<std::size_t>(c) * S];
    for (int k = 0; k < H; ++k) h[k] = 0.0;
  }
}

int catblk(const Spl &sp, int L, bool lbig, std::vector<int> &cs) {
  const int at = static_cast<int>(cs.size());
  cs.push_back(lbig ? 1 : 0);
  for (int c = 0; c < L; ++c) cs.push_back(sp.lv[c] == 2 ? (lbig ? 1 : 0) : sp.lv[c]);
  return at;
}

int part(const Cod &cd, int *idx, int lo, int hi, const Spl &sp) {
  const int *cj = cd.c.data() + static_cast<std::int64_t>(sp.j) * cd.n;
  // stable: the rows keep their order on each side, so that sums over a
  // node do not depend on the splits above it beyond its rows
  int *e = std::stable_partition(idx + lo, idx + hi, [&](int i) { return sp.cat ? sp.lv[cj[i]] == 1 : cj[i] <= sp.a; });
  return static_cast<int>(e - idx);
}

namespace {

struct Nd {
  int var, cat, rgt, lo, hi, n, dep;
  double cut, id, wt, risk, cmpl, gain, yval;
};

// A surrogate split (Breiman, Friedman, Olshen and Stone 1984, sec. 5.3;
// rpart's rule): another column's split that sends the node's rows the
// way the primary split sends them. Numeric (lv empty): x <= c goes left
// when dir is 1, x > c when 0; categorical: lv[c] 1 left, 0 right, -1 a
// level the node did not hold. a: the agreeing weight over the weight of
// the rows observed on the primary column.
struct Sg {
  int j, dir;
  double c, a;
  std::vector<int> lv;
};

// The surrogates of a split at the rows r, side[i] 1 or 0 where the
// primary column is observed, 2 where it is missing. For each other column,
// over the rows observed on both: the cut and direction (numeric) or the
// partition of the levels, each level to the side the primary split sends
// most of its weight (categorical: the agreement is a sum over the levels,
// so this is the best of all partitions, the best cut of the levels
// ordered by the share sent left), kept when the agreeing weight beats
// the majority rule on those rows; at most sur, most agreement first.
std::vector<Sg> surr(const CartIn &in, const std::vector<int> &r, const std::vector<char> &side, int pv, double &wl,
                     double &W) {
  std::vector<Sg> sg;
  wl = W = 0.0;
  for (int i : r) {
    if (side[i] == 2) continue;
    W += in.w[i];
    wl += side[i] ? in.w[i] : 0.0;
  }
  std::vector<int> o;
  for (int j = 0; j < in.p; ++j) {
    if (j == pv) continue;
    const double *xj = in.x + static_cast<std::int64_t>(j) * in.n;
    o.clear();
    double Wj = 0.0, wlj = 0.0;
    for (int i : r) {
      if (side[i] == 2 || std::isnan(xj[i])) continue;
      o.push_back(i);
      Wj += in.w[i];
      wlj += side[i] ? in.w[i] : 0.0;
    }
    const double base = std::fmax(wlj, Wj - wlj);
    if (in.ncat[j] > 0) {
      const int L = in.ncat[j];
      std::vector<double> wL(static_cast<std::size_t>(L), 0.0), wt(wL);
      for (int i : o) {
        const int c = static_cast<int>(xj[i]);
        wt[c] += in.w[i];
        if (side[i]) wL[c] += in.w[i];
      }
      Sg b = {j, 1, 0.0, 0.0, std::vector<int>(static_cast<std::size_t>(L), -1)};
      double ag = 0.0;
      bool two[2] = {false, false};
      for (int c = 0; c < L; ++c) {
        if (!(wt[c] > 0.0)) continue;
        b.lv[c] = wL[c] > wt[c] - wL[c] ? 1 : 0;
        two[b.lv[c]] = true;
        ag += std::fmax(wL[c], wt[c] - wL[c]);
      }
      if (two[0] && two[1] && ag > base) {
        b.a = ag / W;
        sg.push_back(b);
      }
      continue;
    }
    std::stable_sort(o.begin(), o.end(), [&](int u, int v) { return xj[u] < xj[v]; });
    double best = base, wlo = 0.0, wll = 0.0;
    Sg b = {-1, 1, 0.0, 0.0, {}};
    for (std::size_t q = 0; q + 1 < o.size(); ++q) {
      wlo += in.w[o[q]];
      wll += side[o[q]] ? in.w[o[q]] : 0.0;
      if (!(xj[o[q]] < xj[o[q + 1]])) continue;
      // the agreement of "x <= c goes left", and of its reverse
      const double al = wll + ((Wj - wlj) - (wlo - wll)), a2 = Wj - al;
      if (al > best || a2 > best) {
        const bool d = al >= a2;
        best = d ? al : a2;
        b = {j, d ? 1 : 0, xj[o[q]] + 0.5 * (xj[o[q + 1]] - xj[o[q]]), 0.0, {}};
      }
    }
    if (b.j >= 0) {
      b.a = best / W;
      sg.push_back(b);
    }
  }
  std::stable_sort(sg.begin(), sg.end(), [](const Sg &u, const Sg &v) { return u.a > v.a; });
  if (static_cast<int>(sg.size()) > in.sur) sg.resize(static_cast<std::size_t>(in.sur));
  return sg;
}

// The side of a row missing the split's column: the first surrogate it
// has, else the majority (mj 1: left).
bool bysur(const CartIn &in, const std::vector<Sg> &sg, int mj, int i) {
  for (const Sg &e : sg) {
    const double u = in.x[static_cast<std::int64_t>(e.j) * in.n + i];
    if (std::isnan(u)) continue;
    if (e.lv.empty()) return (u <= e.c) == (e.dir == 1);
    const int c = u >= 0.0 && u < static_cast<double>(e.lv.size()) ? static_cast<int>(u) : -1;
    if (c < 0 || e.lv[c] < 0) continue;
    return e.lv[c] == 1;
  }
  return mj == 1;
}

// One tree on a subset of the rows.
struct Fit {
  const CartIn &in;
  const Cod &cd;
  int S;
  std::vector<int> idx;
  std::vector<double> sw, fac, afac, cnt, sb;
  std::vector<int> cs;
  std::vector<Nd> nd;
  std::vector<std::vector<Sg>> sg;  // in.sur > 0: the surrogates of each node
  std::vector<int> mj;              // and its majority side (1: left)
  std::vector<char> side;
  double alpha = 0.0, W = 0.0;
  bool intr = false;
  Tgt tg;
  Wk wk;

  Fit(const CartIn &i, const Cod &c) : in(i), cd(c), S(i.reg ? 3 : i.K) {
    sw.assign(static_cast<std::size_t>(in.n), 0.0);
    side.assign(static_cast<std::size_t>(in.n), 0);
    tg = {in.reg ? 2 : in.crit, in.K, in.cls, in.y, sw.data(), nullptr, in.maxcat};
    wkinit(cd, tg, wk);
    sb.assign(static_cast<std::size_t>(S), 0.0);
  }

  // the node's rows, weight, sums, forecast and risk
  void eval(int me) {
    cnt.resize(static_cast<std::size_t>(me + 1) * S);
    double *c = &cnt[static_cast<std::size_t>(me) * S];
    for (int k = 0; k < S; ++k) c[k] = 0.0;
    double w = 0.0;
    for (int q = nd[me].lo; q < nd[me].hi; ++q) {
      const int i = idx[q];
      w += in.w[i];
      if (in.reg) {
        const double wy = in.w[i] * in.y[i];
        c[0] += in.w[i];
        c[1] += wy;
        c[2] += wy * in.y[i];
      } else {
        c[in.cls[i]] += in.w[i];
      }
    }
    nd[me].wt = w;
    nd[me].n = nd[me].hi - nd[me].lo;
    if (in.reg) {
      nd[me].yval = c[1] / c[0];
      nd[me].risk = std::fmax(c[2] - c[1] * c[1] / c[0], 0.0);
      return;
    }
    int bj = 0;
    double br = 0.0;
    for (int j = 0; j < in.K; ++j) {
      double r = 0.0;
      for (int k = 0; k < in.K; ++k) r += c[k] * fac[k] * in.loss[k + in.K * j];
      if (j == 0 || r < br) {
        br = r;
        bj = j;
      }
    }
    nd[me].yval = bj;
    nd[me].risk = br;
  }

  int push(int lo, int hi, int dep, double id) {
    Nd z = {-1, -1, -1, lo, hi, 0, dep, 0.0, id, 0.0, 0.0, 0.0, 0.0, 0.0};
    nd.push_back(z);
    sg.emplace_back();
    mj.push_back(1);
    const int me = static_cast<int>(nd.size()) - 1;
    eval(me);
    return me;
  }

  int leaf(int me, double &sum) {
    nd.resize(static_cast<std::size_t>(me) + 1);
    sg.resize(static_cast<std::size_t>(me) + 1);
    mj.resize(static_cast<std::size_t>(me) + 1);
    sg[me].clear();
    mj[me] = 1;
    cnt.resize(static_cast<std::size_t>(me + 1) * S);
    nd[me].var = -1;
    nd[me].rgt = -1;
    nd[me].cmpl = alpha;
    sum = nd[me].risk;
    return 0;
  }

  // grows below node me; returns its splits and, in sum, the risk of its
  // leaves (the recursion of 'rpart', partition.c; at most maxdepth deep)
  int grow(int me, double &sum) {
    const int lo = nd[me].lo, hi = nd[me].hi;
    if (intr || kutil::stop(static_cast<double>(hi - lo) * in.p)) {
      intr = true;
      return leaf(me, sum);
    }
    if (hi - lo < in.minsplit || nd[me].dep >= in.maxdepth || nd[me].risk <= alpha) return leaf(me, sum);
    const double *c = &cnt[static_cast<std::size_t>(me) * S];
    for (int k = 0; k < S; ++k) sb[k] = in.reg ? c[k] : c[k] * afac[k];
    const double im = imp(tg, sb.data());
    Spl sp;
    if (im > 0.0) {
      for (int j = 0; j < in.p; ++j) best1(cd, tg, idx.data(), lo, hi, j, in.minb, sb.data(), hi - lo, 1e-10 * im, sp, wk);
    }
    if (sp.j < 0) return leaf(me, sum);
    int mid;
    if (in.sur > 0) {
      // the primary split where its column is observed, the surrogates,
      // then the rows missing it by their surrogates or the majority
      const int *cj = cd.c.data() + static_cast<std::int64_t>(sp.j) * cd.n;
      for (int q = lo; q < hi; ++q) {
        const int i = idx[q], c = cj[i];
        side[i] = c < 0 ? 2 : (sp.cat ? sp.lv[c] == 1 : c <= sp.a) ? 1 : 0;
      }
      const std::vector<int> r(idx.begin() + lo, idx.begin() + hi);
      double wl = 0.0, wo = 0.0;
      sg[me] = surr(in, r, side, sp.j, wl, wo);
      mj[me] = wl >= wo - wl ? 1 : 0;
      for (int i : r) {
        if (side[i] == 2) side[i] = bysur(in, sg[me], mj[me], i) ? 1 : 0;
      }
      mid = static_cast<int>(std::stable_partition(idx.begin() + lo, idx.begin() + hi, [&](int i) { return side[i] == 1; }) -
                             idx.begin());
    } else {
      mid = part(cd, idx.data(), lo, hi, sp);
    }
    nd[me].var = sp.j;
    nd[me].cat = sp.cat ? catblk(sp, cd.nc[sp.j], mid - lo >= hi - mid, cs) : -1;
    nd[me].cut = sp.cat ? kutil::nan() : cd.thr(sp.j, sp.a, sp.b);
    nd[me].gain = sp.gain;
    double lr = 0.0, rr = 0.0;
    const double id = nd[me].id, risk = nd[me].risk;
    const int dep = nd[me].dep;
    const int l = push(lo, mid, dep + 1, 2.0 * id);
    int ls = grow(l, lr);
    const int r = push(mid, hi, dep + 1, 2.0 * id + 1.0);
    nd[me].rgt = r;
    int rs = grow(r, rr);
    const double lc = nd[l].cmpl, rc = nd[r].cmpl;
    double tc = (risk - (lr + rr)) / (ls + rs + 1);
    if (rc > lc) {
      if (tc > lc) {
        lr = nd[l].risk;
        ls = 0;
        tc = (risk - (lr + rr)) / (ls + rs + 1);
        if (tc > rc) {
          rr = nd[r].risk;
          rs = 0;
        }
      }
    } else if (tc > rc) {
      rr = nd[r].risk;
      rs = 0;
      tc = (risk - (lr + rr)) / (ls + rs + 1);
      if (tc > lc) {
        lr = nd[l].risk;
        ls = 0;
      }
    }
    nd[me].cmpl = (risk - (lr + rr)) / (ls + rs + 1);
    if (nd[me].cmpl <= alpha) return leaf(me, sum);
    sum = lr + rr;
    return ls + rs + 1;
  }

  // no node more complex than its parent
  void fix(int me, double pc) {
    if (nd[me].cmpl > pc) nd[me].cmpl = pc;
    if (nd[me].var < 0) return;
    fix(me + 1, nd[me].cmpl);
    fix(nd[me].rgt, nd[me].cmpl);
  }

  // rows: the rows to fit; al: the complexity below which nothing is kept
  // (negative: cp times the risk of the root); fb: the class factors to
  // use (a fold keeps those of the whole sample, as rpart does), or
  // nullptr for those of these rows, each class present
  void fit(const std::vector<int> &rows, double al, const std::vector<double> *fb) {
    idx = rows;
    W = 0.0;
    for (int i : idx) W += in.w[i];
    if (in.reg) {
      for (int i : idx) sw[i] = in.w[i];
    } else {
      std::vector<double> F(static_cast<std::size_t>(in.K), 0.0);
      for (int i : idx) F[in.cls[i]] += in.w[i];
      fac.assign(static_cast<std::size_t>(in.K), 0.0);
      afac = fac;
      double tl = 0.0;
      for (int k = 0; k < in.K; ++k) {
        double lk = 0.0;
        for (int j = 0; j < in.K; ++j) lk += in.loss[k + in.K * j];
        afac[k] = lk;
        tl += in.prior[k] * lk;
      }
      for (int k = 0; k < in.K; ++k) {
        // prior over relative frequency, in this order: exactly 1 when the
        // prior is the relative frequency
        fac[k] = fb != nullptr ? (*fb)[k] : in.prior[k] / (F[k] / W);
        afac[k] *= fac[k] / tl;
      }
      for (int i : idx) sw[i] = in.w[i] * afac[in.cls[i]];
    }
    nd.clear();
    sg.clear();
    mj.clear();
    cnt.clear();
    cs.clear();
    alpha = 0.0;
    const int root = push(0, static_cast<int>(idx.size()), 0, 1.0);
    alpha = al >= 0.0 ? al : in.cp * nd[root].risk;
    double sum = 0.0;
    grow(root, sum);
    fix(0, nd[0].cmpl);
  }
};

}  // namespace

int cart(const CartIn &in, CartOut &o) {
  if (in.n < 1 || in.p < 1 || in.minsplit < 1 || in.minb < 1 || in.maxcat < 2 || in.maxcat > 15 || in.maxdepth < 0 || in.maxdepth > 30 ||
      !(in.cp >= 0.0) || (!in.reg && in.K < 2) || in.nf < 0 || in.nf == 1) {
    return CLAB_EARG;
  }
  Cod cd;
  const int rc = code(in.x, in.n, in.p, in.ncat, 0, cd, in.sur > 0);
  if (rc != CLAB_OK) return rc;
  std::vector<int> all(static_cast<std::size_t>(in.n));
  for (int i = 0; i < in.n; ++i) all[i] = i;
  Fit f(in, cd);
  f.fit(all, -1.0, nullptr);
  if (f.intr) return CLAB_EINTR;
  const int nn = static_cast<int>(f.nd.size());
  const double R = f.nd[0].risk, sc = R > 0.0 ? R : 1.0;
  o = CartOut();
  for (int i = 0; i < nn; ++i) {
    const Nd &z = f.nd[i];
    o.id.push_back(z.id);
    o.var.push_back(z.var);
    o.cut.push_back(z.var < 0 ? kutil::nan() : z.cut);
    // the blocks of the nodes kept, in their order
    if (z.var >= 0 && z.cat >= 0) {
      o.cat.push_back(static_cast<int>(o.cs.size()));
      o.cs.insert(o.cs.end(), f.cs.begin() + z.cat, f.cs.begin() + z.cat + cd.nc[z.var] + 1);
    } else {
      o.cat.push_back(-1);
    }
    o.rgt.push_back(z.rgt);
    o.n.push_back(z.n);
    o.wt.push_back(z.wt);
    o.risk.push_back(z.risk);
    o.cmpl.push_back(z.cmpl / sc);
    o.gain.push_back(z.var < 0 ? kutil::nan() : z.gain);
    o.yval.push_back(z.yval);
  }
  o.cnt = f.cnt;
  // the nested subtrees: one for each distinct complexity of a split, and
  // the tree kept at cp
  std::vector<double> cs;
  for (const Nd &z : f.nd) {
    if (z.var >= 0) cs.push_back(z.cmpl);
  }
  std::sort(cs.begin(), cs.end(), [](double a, double b) { return a > b; });
  cs.erase(std::unique(cs.begin(), cs.end()), cs.end());
  cs.push_back(f.alpha);
  const int nc = static_cast<int>(cs.size());
  for (int r = 0; r < nc; ++r) {
    int ns = 0;
    double rk = 0.0;
    // the leaves of the subtree whose splits have complexity above cs[r]
    std::vector<int> stk = {0};
    while (!stk.empty()) {
      const int i = stk.back();
      stk.pop_back();
      if (f.nd[i].var >= 0 && f.nd[i].cmpl > cs[r]) {
        ++ns;
        stk.push_back(f.nd[i].rgt);
        stk.push_back(i + 1);
      } else {
        rk += f.nd[i].risk;
      }
    }
    o.cp.push_back(cs[r] / sc);
    o.nsplit.push_back(ns);
    o.rel.push_back(rk / sc);
  }
  if (in.sur > 0) {
    // the surrogates kept at each node (CartOut)
    o.soff.assign(1, 0);
    for (int me = 0; me < nn; ++me) {
      for (const Sg &e : f.sg[me]) {
        o.svar.push_back(e.j);
        o.sdir.push_back(e.dir);
        o.scut.push_back(e.c);
        o.sagr.push_back(e.a);
        o.scat.push_back(e.lv.empty() ? -1 : static_cast<int>(o.scs.size()));
        o.scs.insert(o.scs.end(), e.lv.begin(), e.lv.end());
      }
      o.soff.push_back(static_cast<int>(o.svar.size()));
      o.maj.push_back(f.mj[me]);
    }
  }
  if (in.nf < 2) return CLAB_OK;
  // cross-validation: each fold's rows run down the tree of the others at
  // the geometric means of neighbouring complexities
  std::vector<double> be(static_cast<std::size_t>(nc)), xr(static_cast<std::size_t>(nc), 0.0), xs = xr;
  be[0] = 10.0 * cs[0];
  for (int r = 1; r < nc; ++r) be[r] = std::sqrt(cs[r - 1] * cs[r]);
  const std::vector<double> fb = f.fac;
  Fit g(in, cd);
  std::vector<int> tr;
  for (int k = 0; k < in.nf; ++k) {
    tr.clear();
    double wf = 0.0;
    for (int i = 0; i < in.n; ++i) {
      if (in.fold[i] != k) {
        tr.push_back(i);
        wf += in.w[i];
      }
    }
    if (tr.empty() || static_cast<int>(tr.size()) == in.n) return CLAB_EARG;
    const double sh = wf / f.W;
    g.fit(tr, f.alpha * sh, &fb);
    if (g.intr) return CLAB_EINTR;
    for (int i = 0; i < in.n; ++i) {
      if (in.fold[i] != k) continue;
      int at = 0;
      for (int r = 0; r < nc; ++r) {
        while (g.nd[at].var >= 0 && g.nd[at].cmpl > be[r] * sh) {
          const Nd &z = g.nd[at];
          const double v = in.x[static_cast<std::int64_t>(z.var) * in.n + i];
          const bool l = std::isnan(v) && in.sur > 0 ? bysur(in, g.sg[at], g.mj[at], i)
                                                     : goleft(v, z.cut, z.cat, g.cs.data(), cd.nc[z.var]);
          at = l ? at + 1 : z.rgt;
        }
        double e;
        if (in.reg) {
          const double d = in.y[i] - g.nd[at].yval;
          e = d * d;
        } else {
          e = g.fac[in.cls[i]] * in.loss[in.cls[i] + in.K * static_cast<int>(g.nd[at].yval)];
        }
        xr[r] += in.w[i] * e;
        xs[r] += in.w[i] * e * e;
      }
    }
  }
  for (int r = 0; r < nc; ++r) {
    o.xerr.push_back(xr[r] / sc);
    o.xstd.push_back(std::sqrt(std::fmax(xs[r] - xr[r] * xr[r] / f.W, 0.0)) / sc);
  }
  return CLAB_OK;
}

void cartrun(const double *x, int n, const int *ncat, int nn, const int *var,
             const double *cut, const int *cat, const int *cs, const int *rgt,
             const double *cmpl, double cp, int *node) {
  for (int i = 0; i < n; ++i) {
    int at = 0;
    while (at < nn && var[at] >= 0 && cmpl[at] > cp) {
      const int j = var[at];
      at = goleft(x[static_cast<std::int64_t>(j) * n + i], cut[at], cat[at], cs, ncat[j]) ? at + 1 : rgt[at];
    }
    node[i] = at;
  }
}

void cartruns(const double *x, int n, const int *ncat, int nn, const int *var, const double *cut, const int *cat,
              const int *cs, const int *rgt, const double *cmpl, double cp, const int *soff, const int *svar,
              const double *scut, const int *sdir, const int *maj, const int *scat, const int *scs, int *node) {
  for (int i = 0; i < n; ++i) {
    int at = 0;
    while (at < nn && var[at] >= 0 && cmpl[at] > cp) {
      const int j = var[at];
      const double v = x[static_cast<std::int64_t>(j) * n + i];
      bool l = maj[at] == 1;
      if (!std::isnan(v)) {
        l = goleft(v, cut[at], cat[at], cs, ncat[j]);
      } else {
        for (int q = soff[at]; q < soff[at + 1]; ++q) {
          const double u = x[static_cast<std::int64_t>(svar[q]) * n + i];
          if (std::isnan(u)) continue;
          if (scat[q] >= 0) {
            // a level the node did not hold, or not seen at all: the next surrogate
            const int L = ncat[svar[q]], c = u >= 0.0 && u < L ? static_cast<int>(u) : -1;
            if (c < 0 || scs[scat[q] + c] < 0) continue;
            l = scs[scat[q] + c] == 1;
          } else {
            l = (u <= scut[q]) == (sdir[q] == 1);
          }
          break;
        }
      }
      at = l ? at + 1 : rgt[at];
    }
    node[i] = at;
  }
}

}  // namespace lrx
