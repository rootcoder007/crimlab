// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// Causal forest kernel of cfrst(): see cfr.h.
#include "cfr.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace cfr {
namespace {

inline std::size_t zz(int i) { return static_cast<std::size_t>(i); }

// xorshift64* seeded through splitmix64, as kutil::rng.
struct rng {
  std::uint64_t s;
  explicit rng(std::uint64_t seed) {
    std::uint64_t z = seed + 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    s = (z ^ (z >> 31)) | 1ULL;
  }
  std::uint64_t next() {
    s ^= s >> 12;
    s ^= s << 25;
    s ^= s >> 27;
    return s * 0x2545F4914F6CDD1DULL;
  }
  // an integer in [0, m), m >= 1, by rejection
  int below(int m) {
    const std::uint64_t mm = static_cast<std::uint64_t>(m);
    const std::uint64_t lim = (~0ULL) - (~0ULL) % mm;
    std::uint64_t v;
    do {
      v = next();
    } while (v >= lim);
    return static_cast<int>(v % mm);
  }
};

// The first k entries of v become a uniform draw without replacement.
void draw(std::vector<int> &v, int k, rng &g) {
  const int n = static_cast<int>(v.size());
  for (int i = 0; i < k && i < n - 1; ++i) {
    std::swap(v[zz(i)], v[zz(i + g.below(n - i))]);
  }
}

// Each column as at most 256 bins at its own order statistics; cut[j][b]
// is the largest value of bin b.
struct bins {
  std::vector<unsigned char> code;        // n x p, column-major
  std::vector<std::vector<double>> cut;   // per column
};

void mkbins(const double *x, int n, int p, bins &bn) {
  bn.code.assign(zz(n) * zz(p), 0);
  bn.cut.assign(zz(p), std::vector<double>());
  std::vector<double> v(zz(n));
  for (int j = 0; j < p; ++j) {
    const double *c = x + zz(j) * zz(n);
    std::copy(c, c + n, v.begin());
    std::sort(v.begin(), v.end());
    std::vector<double> u(v);
    u.erase(std::unique(u.begin(), u.end()), u.end());
    if (u.size() > 256) {
      u.clear();
      for (int b = 1; b <= 256; ++b) {
        // the order statistic at b / 256, type 1
        const int k = static_cast<int>(std::ceil(static_cast<double>(n) * b / 256.0)) - 1;
        const double q = v[zz(std::min(std::max(k, 0), n - 1))];
        if (u.empty() || q > u.back()) u.push_back(q);
      }
    }
    for (int i = 0; i < n; ++i) {
      const std::size_t b = static_cast<std::size_t>(std::lower_bound(u.begin(), u.end(), c[i]) - u.begin());
      bn.code[zz(j) * zz(n) + zz(i)] = static_cast<unsigned char>(std::min(b, u.size() - 1));
    }
    bn.cut[zz(j)] = u;
  }
}

struct work {
  int at, lo, hi, depth;  // node, its rows idx[lo, hi), its depth from 1
};

}  // namespace

int fit(const double *x, int n, int p, const double *y, const double *w, int ntree, int mtry,
        int minnode, double frac, bool hon, double imb, std::uint64_t seed, bool reg,
        forest &f) {
  if (n < 4 || p < 1 || ntree < 1 || minnode < 1 || !(frac > 0.0) || frac > 0.5 || !(imb >= 0.0) ||
      imb >= 0.5 || (w == nullptr && !reg)) {
    return 1;
  }
  // with reg the treatment is a constant 0: its moments vanish
  std::vector<double> w0;
  if (reg) {
    w0.assign(zz(n), 0.0);
    w = w0.data();
  }
  if (mtry < 1 || mtry > p) mtry = p;
  ntree += ntree % 2;
  f = forest();
  f.p = p;
  f.ntree = ntree;
  f.reg = reg ? 1 : 0;
  f.imp.assign(4 * zz(p), 0.0);
  f.off.push_back(0);
  bins bn;
  mkbins(x, n, p, bn);
  rng g(seed);
  const int half = n / 2;
  const int s = std::max(2, std::min(half, static_cast<int>(std::floor(frac * n))));
  const int ns = hon ? (s + 1) / 2 : s;  // rows that place the splits
  std::vector<int> all(zz(n)), bag, idx(zz(ns)), cols(zz(p)), tmp;
  std::vector<double> rho(zz(n));
  double bs[256];
  int bc[256], bh[256];
  std::vector<work> stack;
  for (int t = 0; t < ntree; ++t) {
    if (t % 2 == 0) {
      // a new little bag: half the rows
      for (int i = 0; i < n; ++i) all[zz(i)] = i;
      draw(all, half, g);
      bag.assign(all.begin(), all.begin() + half);
    }
    // each tree draws from its own stream, so its rows and columns do
    // not depend on the shapes of the trees before it
    rng gt(seed + 0x9E3779B97F4A7C15ULL * static_cast<std::uint64_t>(t + 1));
    // the tree's rows: s of the bag, shuffled; the first ns place splits
    draw(bag, s, gt);
    std::copy(bag.begin(), bag.begin() + ns, idx.begin());
    const int root = static_cast<int>(f.var.size());
    auto node = [&f]() {
      f.var.push_back(-1);
      f.thr.push_back(0.0);
      f.lc.push_back(-1);
      f.rc.push_back(-1);
      f.st.insert(f.st.end(), 5, 0.0);
      return static_cast<int>(f.var.size()) - 1;
    };
    stack.clear();
    stack.push_back({node(), 0, ns, 1});
    while (!stack.empty()) {
      const work k = stack.back();
      stack.pop_back();
      const int np = k.hi - k.lo;
      if (np < 2 * minnode) continue;
      double mw = 0.0, my = 0.0;
      for (int i = k.lo; i < k.hi; ++i) {
        mw += w[idx[zz(i)]];
        my += y[idx[zz(i)]];
      }
      mw /= np;
      my /= np;
      double sww = 0.0, swy = 0.0;
      for (int i = k.lo; i < k.hi; ++i) {
        const double dw = w[idx[zz(i)]] - mw;
        sww += dw * dw;
        swy += dw * (y[idx[zz(i)]] - my);
      }
      if (!reg && !(sww > 1e-12 * np)) continue;
      const double beta = reg ? 0.0 : swy / sww;
      int nhi = 0;
      for (int i = k.lo; i < k.hi; ++i) {
        const int r = idx[zz(i)];
        const double dw = w[r] - mw;
        // the pseudo-outcome: the row's influence on the node's estimate
        // (up to the factor 1 / sww common to the node)
        rho[zz(r)] = reg ? y[r] - my : dw * (y[r] - my - dw * beta);
        nhi += w[r] > mw;
      }
      const int small = std::max(1, static_cast<int>(std::ceil(imb * np)));
      for (int j = 0; j < p; ++j) cols[zz(j)] = j;
      draw(cols, mtry, gt);
      double best = 0.0;
      int bj = -1, bb = -1;
      for (int c = 0; c < mtry; ++c) {
        const int j = cols[zz(c)];
        const int nb = static_cast<int>(bn.cut[zz(j)].size());
        if (nb < 2) continue;
        for (int b = 0; b < nb; ++b) {
          bs[b] = 0.0;
          bc[b] = 0;
          bh[b] = 0;
        }
        const unsigned char *code = bn.code.data() + zz(j) * zz(n);
        for (int i = k.lo; i < k.hi; ++i) {
          const int r = idx[zz(i)];
          const int b = code[r];
          bs[b] += rho[zz(r)];
          ++bc[b];
          bh[b] += w[r] > mw;
        }
        double sl = 0.0;
        int nl = 0, hl = 0;
        for (int b = 0; b < nb - 1; ++b) {
          sl += bs[b];
          nl += bc[b];
          hl += bh[b];
          if (bc[b] == 0) continue;
          const int nr = np - nl;
          if (nl < small || nr < small) continue;
          if (nl < minnode || nr < minnode) continue;
          if (!reg && (hl < minnode || nl - hl < minnode || nhi - hl < minnode ||
                       nr - (nhi - hl) < minnode)) {
            continue;
          }
          const double v = sl * sl * (1.0 / nl + 1.0 / nr);
          if (v > best) {
            best = v;
            bj = j;
            bb = b;
          }
        }
      }
      if (bj < 0) continue;
      const unsigned char *code = bn.code.data() + zz(bj) * zz(n);
      const int mid = static_cast<int>(
          std::partition(idx.begin() + k.lo, idx.begin() + k.hi,
                         [code, bb](int r) { return code[r] <= bb; }) -
          idx.begin());
      const int a = node();
      const int b = node();
      f.var[zz(k.at)] = bj;
      f.thr[zz(k.at)] = bn.cut[zz(bj)][zz(bb)];
      f.lc[zz(k.at)] = a;
      f.rc[zz(k.at)] = b;
      if (k.depth <= 4) f.imp[zz(k.depth - 1) * zz(p) + zz(bj)] += 1.0;
      stack.push_back({b, mid, k.hi, k.depth + 1});
      stack.push_back({a, k.lo, mid, k.depth + 1});
    }
    // the estimation rows: the rest of the tree's rows when honest
    const int e0 = hon ? ns : 0;
    for (int i = e0; i < s; ++i) {
      const int r = bag[zz(i)];
      int at = root;
      for (;;) {
        double *q = f.st.data() + 5 * zz(at);
        q[0] += 1.0;
        q[1] += w[r];
        q[2] += y[r];
        q[3] += w[r] * w[r];
        q[4] += w[r] * y[r];
        const int j = f.var[zz(at)];
        if (j < 0) break;
        at = x[zz(j) * zz(n) + zz(r)] <= f.thr[zz(at)] ? f.lc[zz(at)] : f.rc[zz(at)];
      }
    }
    f.off.push_back(static_cast<int>(f.var.size()));
  }
  return 0;
}

bool valid(const forest &f) {
  const std::size_t nn = f.var.size();
  if (f.p < 1 || f.ntree < 2 || f.ntree % 2 != 0 || f.off.size() != zz(f.ntree) + 1 ||
      f.thr.size() != nn || f.lc.size() != nn || f.rc.size() != nn || f.st.size() != 5 * nn ||
      f.off[0] != 0 || zz(f.off[zz(f.ntree)]) != nn) {
    return false;
  }
  for (int t = 0; t < f.ntree; ++t) {
    if (f.off[zz(t) + 1] <= f.off[zz(t)]) return false;
  }
  for (std::size_t i = 0; i < nn; ++i) {
    if (f.var[i] >= f.p) return false;
    if (f.var[i] < 0) continue;
    // children come after their parent: the descent always ends
    if (f.lc[i] <= static_cast<int>(i) || f.rc[i] <= static_cast<int>(i) || zz(f.lc[i]) >= nn ||
        zz(f.rc[i]) >= nn) {
      return false;
    }
  }
  return true;
}

void predict(const forest &f, const double *x, int m, double *tau, double *var) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  std::vector<double> lv(4 * zz(f.ntree));
  std::vector<char> ok(zz(f.ntree));
  for (int r = 0; r < m; ++r) {
    double a[4] = {0.0, 0.0, 0.0, 0.0};
    int good = 0;
    for (int t = 0; t < f.ntree; ++t) {
      int at = f.off[zz(t)], use = -1;
      for (;;) {
        if (f.st[5 * zz(at)] > 0.0) use = at;
        const int j = f.var[zz(at)];
        if (j < 0) break;
        at = x[zz(j) * zz(m) + zz(r)] <= f.thr[zz(at)] ? f.lc[zz(at)] : f.rc[zz(at)];
      }
      ok[zz(t)] = use >= 0;
      if (use < 0) continue;
      const double *q = f.st.data() + 5 * zz(use);
      for (int c = 0; c < 4; ++c) {
        lv[4 * zz(t) + zz(c)] = q[c + 1] / q[0];
        a[c] += lv[4 * zz(t) + zz(c)];
      }
      ++good;
    }
    tau[r] = nan;
    var[r] = nan;
    if (good == 0) continue;
    for (int c = 0; c < 4; ++c) a[c] /= good;
    // a: mean w, mean y, mean w w, mean w y under the forest's weights
    const bool rg = f.reg != 0;
    const double den = rg ? 1.0 : a[2] - a[0] * a[0];
    if (!(den > 1e-12)) continue;
    const double th = rg ? a[1] : (a[3] - a[0] * a[1]) / den;
    const double mu = rg ? 0.0 : a[1] - a[0] * th;
    tau[r] = th;
    // bootstrap of little bags over pairs of trees
    double between = 0.0, total = 0.0;
    int ng = 0, nt = 0;
    for (int t = 0; t + 1 < f.ntree; t += 2) {
      if (!ok[zz(t)] || !ok[zz(t) + 1]) continue;
      double gr = 0.0;
      for (int u = t; u < t + 2; ++u) {
        const double *l = lv.data() + 4 * zz(u);
        const double p1 = l[3] - l[2] * th - l[0] * mu;
        const double p2 = l[1] - l[0] * th - mu;
        const double rh = rg ? l[1] - th : (p1 - a[0] * p2) / den;
        total += rh * rh;
        gr += rh;
        ++nt;
      }
      gr /= 2.0;
      between += gr * gr;
      ++ng;
    }
    if (ng < 2) continue;
    between /= ng;
    total /= nt;
    const double noise = total - between;  // (total - between) / (2 - 1)
    // the debiasing of 'grf': Bayes rule with a flat prior on positive
    // values for between - noise, its standard error taken as known
    const double est = between - noise;
    const double se = std::max(between, noise) * std::sqrt(2.0 / ng);
    if (!(se > 0.0)) {
      var[r] = std::max(est, 0.0);
      continue;
    }
    const double ratio = est / se;
    const double num = std::exp(-ratio * ratio / 2.0) * 0.3989422804014327;
    const double dn = 0.5 * std::erfc(-ratio / 1.4142135623730951);
    var[r] = est + se * num / dn;
  }
}

}  // namespace cfr
