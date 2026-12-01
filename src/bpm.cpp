// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The permutation test of a treatment effect with the assignment
// permuted within blocks (crimlab.h, blkprm()): every arrangement keeps
// each block's number of treated units, as a blocked design randomises
// them (Rosenbaum 2002, ch. 2; Good 2005, sec. 3.6). Both statistics are
// linear in the blocks' treated sums S_b, T = c0 + sum_b a_b S_b, and the
// observed value and every permuted one are made by that one formula, so
// an arrangement equal to the observed one gives the observed value bit
// for bit. Exact: every arrangement, block by block in lexicographic
// order of the treated positions; otherwise nperm draws of the package's
// generator. Work: O(nperm n) or O(arrangements x blocks).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include "crimlab.h"
#include "kutil.h"

namespace {

using std::size_t;
inline size_t z(int i) { return static_cast<size_t>(i); }

// The sums of y over every choice of t of the m positions of pos, in
// lexicographic order of the chosen positions, each summed in increasing
// order.
void sums(const double *y, const std::vector<int> &pos, int t, std::vector<double> &out) {
  const int m = static_cast<int>(pos.size());
  out.clear();
  std::vector<int> c(z(t));
  for (int i = 0; i < t; ++i) c[z(i)] = i;
  for (;;) {
    double s = 0;
    for (int i = 0; i < t; ++i) s += y[pos[z(c[z(i)])]];
    out.push_back(s);
    int i = t - 1;
    while (i >= 0 && c[z(i)] == m - t + i) --i;
    if (i < 0) return;
    ++c[z(i)];
    for (int j = i + 1; j < t; ++j) c[z(j)] = c[z(j - 1)] + 1;
  }
}

// The test of the two statistics on values y (the body of clab_blkprm).
int core(const double *y, const int *d, const int *blk, int n, int nb, int stat, int alt, int nperm, int exact,
         unsigned int seed, int ndist, double *st, double *dist) {
  if (n < 2 || nb < 1 || stat < 0 || stat > 1 || alt < 0 || alt > 2 || nperm < 1 || ndist < 0) return CLAB_EARG;
  std::vector<std::vector<int>> pos(z(nb));
  std::vector<int> tb(z(nb), 0);
  double n1 = 0, stot = 0, ymax = 0;
  for (int i = 0; i < n; ++i) {
    if (blk[i] < 0 || blk[i] >= nb || (d[i] != 0 && d[i] != 1) || !std::isfinite(y[i])) return CLAB_EARG;
    pos[z(blk[i])].push_back(i);
    tb[z(blk[i])] += d[i];
    n1 += d[i];
    stot += y[i];
    ymax = std::fmax(ymax, std::fabs(y[i]));
  }
  const double n0 = n - n1;
  if (n1 < 1 || n0 < 1) return CLAB_EDOM;
  // T = c0 + sum_b a_b S_b
  std::vector<double> a(z(nb)), sb(z(nb), 0.0), s1(z(nb), 0.0);
  for (int i = 0; i < n; ++i) {
    sb[z(blk[i])] += y[i];
    if (d[i]) s1[z(blk[i])] += y[i];
  }
  double c0 = 0;
  if (stat == 0) {
    c0 = -stot / n0;
    for (int b = 0; b < nb; ++b) a[z(b)] = 1 / n1 + 1 / n0;
  } else {
    for (int b = 0; b < nb; ++b) {
      const double m = static_cast<double>(pos[z(b)].size()), t = tb[z(b)];
      if (t < 1 || t > m - 1) return CLAB_EDOM;
      a[z(b)] = (m / n) * (1 / t + 1 / (m - t));
      c0 -= (m / n) * sb[z(b)] / (m - t);
    }
  }
  auto tval = [&](const double *s) {
    double v = c0;
    for (int b = 0; b < nb; ++b) v += a[z(b)] * s[b];
    return v;
  };
  // the treated sums of the observed arrangement, each in row order
  const double obs = tval(s1.data()), tol = 1e-9 * (std::fabs(obs) + ymax);
  auto ext = [&](double v) {
    if (alt == 0) return std::fabs(v) >= std::fabs(obs) - tol;
    if (alt == 1) return v >= obs - tol;
    return v <= obs + tol;
  };
  double nge = 0, cnt = 0;
  std::vector<double> cur(s1);
  if (exact) {
    std::vector<std::vector<double>> v(z(nb));
    double tot = 1;
    for (int b = 0; b < nb; ++b) {
      sums(y, pos[z(b)], tb[z(b)], v[z(b)]);
      tot *= static_cast<double>(v[z(b)].size());
      if (tot > ndist) return CLAB_EARG;
    }
    std::vector<size_t> at(z(nb), 0);
    for (int b = 0; b < nb; ++b) cur[z(b)] = v[z(b)][0];
    for (;;) {
      if (kutil::stop(nb)) return CLAB_EINTR;
      const double t = tval(cur.data());
      dist[static_cast<size_t>(cnt)] = t;
      cnt += 1;
      if (ext(t)) nge += 1;
      int b = nb - 1;
      while (b >= 0 && at[z(b)] + 1 == v[z(b)].size()) {
        at[z(b)] = 0;
        cur[z(b)] = v[z(b)][0];
        --b;
      }
      if (b < 0) break;
      cur[z(b)] = v[z(b)][++at[z(b)]];
    }
    st[1] = nge / cnt;
  } else {
    if (nperm > ndist) return CLAB_EARG;
    kutil::rng r(seed);
    std::vector<int> ix;
    for (int k = 0; k < nperm; ++k) {
      if (kutil::stop(n)) return CLAB_EINTR;
      for (int b = 0; b < nb; ++b) {
        // the first tb positions of a partial Fisher-Yates shuffle
        ix = pos[z(b)];
        const int m = static_cast<int>(ix.size());
        double s = 0;
        for (int i = 0; i < tb[z(b)]; ++i) {
          const int j = i + r.below(m - i);
          const int q = ix[z(j)];
          ix[z(j)] = ix[z(i)];
          ix[z(i)] = q;
          s += y[q];
        }
        cur[z(b)] = s;
      }
      const double t = tval(cur.data());
      dist[k] = t;
      if (ext(t)) nge += 1;
    }
    cnt = nperm;
    st[1] = (1 + nge) / (1 + cnt);
  }
  st[0] = obs;
  st[2] = cnt;
  st[3] = nge;
  return CLAB_OK;
}

// The next choice of t of m positions in lexicographic order, as sums()
// makes them; false (c unchanged) after the last.
bool nextc(std::vector<int> &c, int m) {
  const int t = static_cast<int>(c.size());
  int i = t - 1;
  while (i >= 0 && c[z(i)] == m - t + i) --i;
  if (i < 0) return false;
  ++c[z(i)];
  for (int j = i + 1; j < t; ++j) c[z(j)] = c[z(j - 1)] + 1;
  return true;
}

// The blocks: the positions of each, its treated count.
struct Blk {
  std::vector<std::vector<int>> pos;
  std::vector<int> tb;
};

// Every arrangement in the order of core()'s dist, f(sel) with sel[b] the
// treated positions of block b in the order core() sums them: exact, the
// lexicographic choices of each block, the last block fastest; drawn, the
// same partial Fisher-Yates shuffles of the same stream. CLAB_EINTR when
// interrupted.
template <class F>
int walk(const Blk &k, int n, int exact, int nperm, unsigned int seed, F f) {
  const int nb = static_cast<int>(k.pos.size());
  std::vector<std::vector<int>> sel(z(nb)), c(z(nb));
  auto fill = [&](int b) {
    sel[z(b)].clear();
    for (int i : c[z(b)]) sel[z(b)].push_back(k.pos[z(b)][z(i)]);
  };
  auto first = [&](int b) {
    c[z(b)].resize(z(k.tb[z(b)]));
    for (int i = 0; i < k.tb[z(b)]; ++i) c[z(b)][z(i)] = i;
    fill(b);
  };
  if (exact) {
    for (int b = 0; b < nb; ++b) first(b);
    for (;;) {
      if (kutil::stop(nb)) return CLAB_EINTR;
      f(sel);
      int b = nb - 1;
      while (b >= 0 && !nextc(c[z(b)], static_cast<int>(k.pos[z(b)].size()))) first(b--);
      if (b < 0) return CLAB_OK;
      fill(b);
    }
  }
  kutil::rng r(seed);
  std::vector<int> ix;
  for (int q = 0; q < nperm; ++q) {
    if (kutil::stop(n)) return CLAB_EINTR;
    for (int b = 0; b < nb; ++b) {
      ix = k.pos[z(b)];
      const int m = static_cast<int>(ix.size());
      sel[z(b)].clear();
      for (int i = 0; i < k.tb[z(b)]; ++i) {
        const int j = i + r.below(m - i);
        const int u = ix[z(j)];
        ix[z(j)] = ix[z(i)];
        ix[z(i)] = u;
        sel[z(b)].push_back(u);
      }
    }
    f(sel);
  }
  return CLAB_OK;
}

// The aligned ranks (Hodges and Lehmann 1962): the ranks, ties averaged,
// of v less its block's mean over all units (plain ranks with one
// block), the block sums in long double as R's sum().
void arank(const double *v, const int *blk, int n, int nb, std::vector<double> &r) {
  std::vector<double> a(v, v + n);
  if (nb > 1) {
    std::vector<long double> s(z(nb), 0.0L);
    std::vector<double> m(z(nb), 0.0);
    for (int i = 0; i < n; ++i) {
      s[z(blk[i])] += v[i];
      m[z(blk[i])] += 1;
    }
    for (int i = 0; i < n; ++i) a[z(i)] = v[i] - static_cast<double>(s[z(blk[i])]) / m[z(blk[i])];
  }
  std::vector<int> o(z(n));
  for (int i = 0; i < n; ++i) o[z(i)] = i;
  std::stable_sort(o.begin(), o.end(), [&](int p, int q) { return a[z(p)] < a[z(q)]; });
  r.assign(z(n), 0.0);
  for (int i = 0; i < n;) {
    int j = i;
    while (j + 1 < n && a[z(o[z(j + 1)])] == a[z(o[z(i)])]) ++j;
    for (int k = i; k <= j; ++k) r[z(o[z(k)])] = (i + j) / 2.0 + 1;
    i = j + 1;
  }
}

// T = c0 + sum_b a_b S_b of core() for the values v (stat 0 or 1).
struct Lin {
  std::vector<double> a;
  double c0 = 0;
  void make(const double *v, const int *blk, const Blk &k, int n, double n1, int stat) {
    const int nb = static_cast<int>(k.pos.size());
    double stot = 0;
    std::vector<double> sb(z(nb), 0.0);
    for (int i = 0; i < n; ++i) {
      sb[z(blk[i])] += v[i];
      stot += v[i];
    }
    a.assign(z(nb), 0.0);
    c0 = 0;
    const double n0 = n - n1;
    if (stat == 0) {
      c0 = -stot / n0;
      for (int b = 0; b < nb; ++b) a[z(b)] = 1 / n1 + 1 / n0;
      return;
    }
    for (int b = 0; b < nb; ++b) {
      const double m = static_cast<double>(k.pos[z(b)].size()), t = k.tb[z(b)];
      a[z(b)] = (m / n) * (1 / t + 1 / (m - t));
      c0 -= (m / n) * sb[z(b)] / (m - t);
    }
  }
  double t(const double *v, const std::vector<std::vector<int>> &sel) const {
    double r = c0;
    for (std::size_t b = 0; b < a.size(); ++b) {
      double s = 0;
      for (int i : sel[b]) s += v[i];
      r += a[b] * s;
    }
    return r;
  }
};

// The one-sided p-values (greater, less) of rndtst(): the observed
// statistic t0 among those of every arrangement, (cc + #) / (M + cc),
// values within 1e-9 (|t0| + max |v|) counting.
void pone(const double *a, std::size_t na, double t0, double vmax, int cc, double *p) {
  const double tol = 1e-9 * (std::fabs(t0) + vmax);
  double g = 0, l = 0;
  for (std::size_t i = 0; i < na; ++i) {
    g += a[i] >= t0 - tol;
    l += a[i] <= t0 + tol;
  }
  const double m = static_cast<double>(na) + cc;
  p[0] = (cc + g) / m;
  p[1] = (cc + l) / m;
}

// Where ok() turns from false to true on [a, b], by 60 bisections; out
// when ok(a) already, or not ok(b).
template <class F>
double bis(F ok, double a, double b, double out) {
  if (ok(a) || !ok(b)) return out;
  for (int i = 0; i < 60; ++i) {
    const double m = (a + b) / 2;
    if (ok(m)) b = m;
    else a = m;
  }
  return (a + b) / 2;
}

// The interval of the rank statistic by bisection on tau, the outcomes
// y - tau d re-ranked under the same arrangements.
int rankci(const double *y, const int *d, const int *blk, const Blk &k, int n, double n1, int exact, int nperm,
           unsigned int seed, double al, int alt, double *ci) {
  const int nb = static_cast<int>(k.pos.size());
  std::vector<std::vector<int>> obs(z(nb));
  for (int i = 0; i < n; ++i) {
    if (d[i]) obs[z(blk[i])].push_back(i);
  }
  double lo = y[0], hi = y[0];
  for (int i = 1; i < n; ++i) {
    lo = std::fmin(lo, y[i]);
    hi = std::fmax(hi, y[i]);
  }
  const double h = 2 * (hi - lo > 0 ? hi - lo : 1);
  std::vector<double> u(z(n)), v, a;
  int rc = CLAB_OK;
  auto pk = [&](double tau, int side) {
    for (int i = 0; i < n; ++i) u[z(i)] = y[i] - tau * d[i];
    arank(u.data(), blk, n, nb, v);
    Lin w;
    w.make(v.data(), blk, k, n, n1, 1);
    a.clear();
    const int r = walk(k, n, exact, nperm, seed, [&](const std::vector<std::vector<int>> &s) {
      a.push_back(w.t(v.data(), s));
    });
    if (r != CLAB_OK) rc = r;
    double vm = 0, p[2];
    for (double e : v) vm = std::fmax(vm, std::fabs(e));
    pone(a.data(), a.size(), w.t(v.data(), obs), vm, exact ? 0 : 1, p);
    return p[side];
  };
  const double inf = std::numeric_limits<double>::infinity();
  ci[0] = alt == 2 ? -inf : bis([&](double t) { return pk(t, 0) > al; }, -h, h, -inf);
  ci[1] = alt == 1 ? inf : bis([&](double t) { return pk(t, 1) <= al; }, -h, h, inf);
  return rc;
}

// The interval of a linear statistic: T(y - tau d) = A - tau B over the
// arrangements, its ends order statistics of (A - T0) / (B - 1) over the
// arrangements other than the observed one (rndtst()).
int linci(const double *y, const int *d, const int *blk, const Blk &k, int n, double n1, int stat, int exact,
          int nperm, unsigned int seed, double al, int alt, double t0, double *ci) {
  std::vector<double> dd(d, d + n), q;
  Lin wy, wd;
  wy.make(y, blk, k, n, n1, stat);
  wd.make(dd.data(), blk, k, n, n1, stat);
  double na = 0, ns = 0;
  const int rc = walk(k, n, exact, nperm, seed, [&](const std::vector<std::vector<int>> &s) {
    na += 1;
    bool same = true;
    for (const auto &sb : s) {
      for (int i : sb) same = same && d[i] == 1;
    }
    if (same) {
      ns += 1;
      return;
    }
    q.push_back((wy.t(y, s) - t0) / (wd.t(dd.data(), s) - 1));
  });
  if (rc != CLAB_OK) return rc;
  std::sort(q.begin(), q.end());
  const double inf = std::numeric_limits<double>::infinity();
  const double j = std::floor(al * (na + (exact ? 0 : 1)) - (exact ? 0 : 1) - ns) + 1;
  const bool none = j <= 0 || q.empty();
  ci[0] = alt == 2 || none ? -inf : q[static_cast<std::size_t>(j) - 1];
  ci[1] = alt == 1 || none ? inf : q[q.size() - static_cast<std::size_t>(j)];
  return CLAB_OK;
}

}  // namespace

extern "C" int clab_blkprm(const double *y, const int *d, const int *blk, int n, int nb, int stat, int alt,
                           int nperm, int exact, unsigned int seed, int ndist, double *st, double *dist) CLAB_TRY {
  return core(y, d, blk, n, nb, stat, alt, nperm, exact, seed, ndist, st, dist);
}
CLAB_CATCH(CLAB_ENOMEM)

extern "C" int clab_blkprmz(const double *y, const int *d, const int *blk, int n, int nb, int stat, int alt,
                            int nperm, int exact, unsigned int seed, int ndist, double level, double *st,
                            double *dist, double *ci, int *zout) CLAB_TRY {
  if (stat < 0 || stat > 2 || (ci && !(level > 0 && level < 1)) || n < 2 || nb < 1) return CLAB_EARG;
  for (int i = 0; i < n; ++i) {
    if (blk[i] < 0 || blk[i] >= nb || (d[i] != 0 && d[i] != 1)) return CLAB_EARG;
  }
  // the rank statistic: the stratified one on the aligned ranks
  std::vector<double> rk;
  if (stat == 2) arank(y, blk, n, nb, rk);
  const double *v = stat == 2 ? rk.data() : y;
  const int s01 = stat == 2 ? 1 : stat;
  int rc = core(v, d, blk, n, nb, s01, alt, nperm, exact, seed, ndist, st, dist);
  if (rc != CLAB_OK || (ci == nullptr && zout == nullptr)) return rc;
  Blk k;
  k.pos.resize(z(nb));
  k.tb.assign(z(nb), 0);
  double n1 = 0, vm = 0;
  for (int i = 0; i < n; ++i) {
    k.pos[z(blk[i])].push_back(i);
    k.tb[z(blk[i])] += d[i];
    n1 += d[i];
    vm = std::fmax(vm, std::fabs(v[i]));
  }
  if (zout) {
    std::size_t q = 0;
    rc = walk(k, n, exact, nperm, seed, [&](const std::vector<std::vector<int>> &s) {
      int *col = zout + q++ * z(n);
      for (int i = 0; i < n; ++i) col[i] = 0;
      for (const auto &sb : s) {
        for (int i : sb) col[i] = 1;
      }
    });
    if (rc != CLAB_OK || ci == nullptr) return rc;
  }
  const double al = alt == 0 ? (1 - level) / 2 : 1 - level;
  pone(dist, static_cast<std::size_t>(st[2]), st[0], vm, exact ? 0 : 1, ci + 2);
  if (stat == 2) return rankci(y, d, blk, k, n, n1, exact, nperm, seed, al, alt, ci);
  return linci(y, d, blk, k, n, n1, stat, exact, nperm, seed, al, alt, st[0], ci);
}
CLAB_CATCH(CLAB_ENOMEM)
