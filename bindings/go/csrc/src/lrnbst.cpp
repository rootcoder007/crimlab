// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// libcrimlab, learning: stochastic gradient boosting (Friedman 2001,
// doi:10.1214/aos/1013203451; Friedman 2002,
// doi:10.1016/S0167-9473(01)00065-2). F starts at the constant of least
// loss; each tree is a least-squares regression tree of the negative
// gradient on a random share of the rows, grown best first to nsplit
// splits as 'gbm' grows them, each leaf then taking the value of one
// Newton step (the exact minimiser for the gaussian, poisson, laplace and
// quantile losses) over its rows in the bag; F moves by the shrinkage
// times the tree. The split search is that of the other trees (lrntr.cpp),
// numeric columns cut at their distinct values when there are at most 256
// of them and at 255 order statistics otherwise.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

#include "crimlab.h"
#include "kutil.h"
#include "lrn.h"

namespace lrx {

namespace {

inline double sgm(double f) {
  if (f >= 0.0) return 1.0 / (1.0 + std::exp(-f));
  const double e = std::exp(f);
  return e / (1.0 + e);
}

// log(1 + exp(f)) without overflow
inline double l1pe(double f) { return f > 0.0 ? f + std::log1p(std::exp(-f)) : std::log1p(std::exp(f)); }

inline double loss1(int d, double a, double y, double f) {
  switch (d) {
    case 0:
      return (y - f) * (y - f);
    case 1:
      return -2.0 * (y * f - l1pe(f));
    case 2:
      return -2.0 * (y * f - std::exp(f));
    case 3:
      return std::fabs(y - f);
    case 4:
      return y > f ? a * (y - f) : (1.0 - a) * (f - y);
    default:
      return std::exp(-(2.0 * y - 1.0) * f);
  }
}

// the negative gradient of the loss in F (for 0, 1 and 2 up to a factor)
inline double grad(int d, double a, double y, double f) {
  switch (d) {
    case 0:
      return y - f;
    case 1:
      return y - sgm(f);
    case 2:
      return y - std::exp(f);
    case 3:
      return y - f > 0.0 ? 1.0 : -1.0;
    case 4:
      return y > f ? a : -(1.0 - a);
    default: {
      const double s = 2.0 * y - 1.0;
      return s * std::exp(-s * f);
    }
  }
}

// the weighted a-quantile of the values (sorted here). mid false: the
// least v with the weight of the values <= v above a times the total;
// mid true: the least v with that weight at least a times the total,
// averaged with the next value when it is exactly a times the total (the
// median of R for unit weights). These are the rules of 'gbm' for its
// quantile and laplace losses.
double wqt(std::vector<std::pair<double, double>> &vw, double a, bool mid) {
  std::sort(vw.begin(), vw.end());
  double W = 0.0;
  for (const auto &z : vw) W += z.second;
  const double h = a * W, e = 1e-12 * W;
  double c = 0.0;
  const std::size_t m = vw.size();
  for (std::size_t q = 0; q < m; ++q) {
    c += vw[q].second;
    if (c < h - e) continue;
    if (c <= h + e) {
      if (!mid) continue;
      if (q + 1 < m) return 0.5 * (vw[q].first + vw[q + 1].first);
    }
    return vw[q].first;
  }
  return vw.back().first;
}

// the constant of least loss for the rows r (f: an offset, 0 for F0)
double best(const BstIn &in, const std::vector<int> &r, const double *f, std::vector<std::pair<double, double>> &vw) {
  const int d = in.dist;
  if (d == 3 || d == 4) {
    vw.clear();
    for (int i : r) {
      if (in.w[i] > 0.0) vw.emplace_back(in.y[i] - (f ? f[i] : 0.0), in.w[i]);
    }
    return vw.empty() ? 0.0 : wqt(vw, d == 3 ? 0.5 : in.alpha, d == 3);
  }
  double a = 0.0, b = 0.0, lo = HUGE_VAL, hi = -HUGE_VAL;
  for (int i : r) {
    const double w = in.w[i], y = in.y[i], fi = f ? f[i] : 0.0;
    lo = std::fmin(lo, fi);
    hi = std::fmax(hi, fi);
    switch (d) {
      case 0:
        a += w * (y - fi);
        b += w;
        break;
      case 1:
        if (f) {
          const double p = sgm(fi);
          a += w * (y - p);
          b += w * p * (1.0 - p);
        } else {
          a += w * y;
          b += w * (1.0 - y);
        }
        break;
      case 2:
        a += w * y;
        b += w * std::exp(fi);
        break;
      default: {
        const double s = 2.0 * y - 1.0, e = std::exp(-s * fi);
        if (f) {
          a += w * s * e;
          b += w * e;
        } else {
          a += w * y;
          b += w * (1.0 - y);
        }
      }
    }
  }
  if (!(b > 0.0)) return 0.0;
  if (d == 0 || (d == 1 && f)) return a / b;
  if (d == 5 && f) return a / b;
  if (d == 2) {
    // a leaf without counts: -19; then F kept within [-19, 19] at the
    // leaf's rows, as 'gbm' keeps it
    const double v = a > 0.0 ? std::log(a / b) : -19.0;
    return f ? std::fmax(std::fmin(v, 19.0 - hi), -19.0 - lo) : v;
  }
  return (d == 1 ? 1.0 : 0.5) * std::log(a / b);
}

struct Leaf {
  int lo, hi, node;
  double s[3];
  int cnt;
  Spl sp;
};

// One run of boosting on the rows tr; F kept for the rows tr and ev.
struct Run {
  const BstIn &in;
  const Cod &cd;
  std::vector<double> F, r;
  std::vector<int> idx, pool;
  Tgt tg;
  Wk wk;
  std::vector<Leaf> lv;
  BstMdl one;
  std::vector<std::pair<double, double>> vw;
  std::vector<int> rows;

  Run(const BstIn &i, const Cod &c) : in(i), cd(c) {
    F.assign(static_cast<std::size_t>(in.n), 0.0);
    r.assign(static_cast<std::size_t>(in.n), 0.0);
    tg = {2, 0, nullptr, r.data(), in.w, nullptr, in.maxcat};
    wkinit(cd, tg, wk);
  }

  void look(Leaf &l) {
    stat(tg, idx.data(), l.lo, l.hi, l.s, &l.cnt);
    l.sp = Spl();
    const double im = imp(tg, l.s);
    if (l.hi - l.lo < 2 * in.minnode || !(im > 0.0)) return;
    for (int j = 0; j < in.p; ++j) best1(cd, tg, idx.data(), l.lo, l.hi, j, in.minnode, l.s, l.cnt, 1e-10 * im, l.sp, wk);
  }

  int node() {
    one.var.push_back(-1);
    one.cat.push_back(-1);
    one.lft.push_back(-1);
    one.rgt.push_back(-1);
    one.cut.push_back(0.0);
    one.val.push_back(0.0);
    return static_cast<int>(one.var.size()) - 1;
  }

  // one tree on the bag idx, grown best first; infl gets the gains
  void grow(std::vector<double> *infl) {
    one = BstMdl();
    lv.clear();
    Leaf root;
    root.lo = 0;
    root.hi = static_cast<int>(idx.size());
    root.node = node();
    look(root);
    lv.push_back(root);
    for (int s = 0; s < in.nsplit; ++s) {
      int b = -1;
      for (int q = 0; q < static_cast<int>(lv.size()); ++q) {
        if (lv[q].sp.j >= 0 && (b < 0 || lv[q].sp.gain > lv[b].sp.gain)) b = q;
      }
      if (b < 0) break;
      Leaf l = lv[b];
      const int mid = part(cd, idx.data(), l.lo, l.hi, l.sp), me = l.node;
      one.var[me] = l.sp.j;
      if (l.sp.cat) {
        one.cat[me] = catblk(l.sp, cd.nc[l.sp.j], mid - l.lo >= l.hi - mid, one.cs);
      } else {
        one.cut[me] = cd.thr(l.sp.j, l.sp.a, l.sp.b);
      }
      if (infl) (*infl)[l.sp.j] += l.sp.gain;
      Leaf a, c;
      a.lo = l.lo;
      a.hi = mid;
      c.lo = mid;
      c.hi = l.hi;
      a.node = node();
      c.node = node();
      one.lft[me] = a.node;
      one.rgt[me] = c.node;
      look(a);
      look(c);
      lv[b] = a;
      lv.insert(lv.begin() + b + 1, c);
    }
    // the leaf values from the rows of the bag
    for (const Leaf &l : lv) {
      rows.assign(idx.begin() + l.lo, idx.begin() + l.hi);
      one.val[l.node] = in.shr * (in.dist == 6 ? mleaf(rows) : best(in, rows, F.data(), vw));
    }
  }

  // Friedman's leaf of class k of K: (K - 1) / K sum w r / sum w |r| (1 - |r|)
  double mleaf(const std::vector<int> &rows) const {
    double a = 0.0, b = 0.0;
    for (int i : rows) {
      a += in.w[i] * r[i];
      b += in.w[i] * std::fabs(r[i]) * (1.0 - std::fabs(r[i]));
    }
    return b > 0.0 ? (in.K - 1.0) / in.K * a / b : 0.0;
  }

  // the bag: the first m of a shuffle of tr, then in row order
  void bagof(const std::vector<int> &tr, int m, kutil::rng &g) {
    const int N = static_cast<int>(tr.size());
    if (m < N) {
      pool = tr;
      for (int q = 0; q < m; ++q) std::swap(pool[q], pool[q + g.below(N - q)]);
      idx.assign(pool.begin(), pool.begin() + m);
      std::sort(idx.begin(), idx.end());
    } else {
      idx = tr;
    }
  }

  // the tree just grown appended to keep
  void keepone(BstMdl *keep) const {
    const int base = keep->off.back(), cb = static_cast<int>(keep->cs.size());
    for (std::size_t q = 0; q < one.var.size(); ++q) {
      keep->var.push_back(one.var[q]);
      keep->cut.push_back(one.cut[q]);
      keep->cat.push_back(one.cat[q] < 0 ? -1 : one.cat[q] + cb);
      keep->lft.push_back(one.lft[q] < 0 ? -1 : one.lft[q] + base);
      keep->rgt.push_back(one.rgt[q] < 0 ? -1 : one.rgt[q] + base);
      keep->val.push_back(one.val[q]);
    }
    keep->cs.insert(keep->cs.end(), one.cs.begin(), one.cs.end());
    keep->off.push_back(base + static_cast<int>(one.var.size()));
  }

  int leaf(const double *x, std::int64_t ld, int i) const {
    int at = 0;
    while (one.var[at] >= 0) {
      const int j = one.var[at];
      at = goleft(x[j * ld + i], one.cut[at], one.cat[at], one.cs.data(), cd.nc[j]) ? one.lft[at] : one.rgt[at];
    }
    return at;
  }

  // ntree trees on the rows tr (w > 0); F updated at tr and ev. dev, ev
  // losses: the summed w l at each tree (nullptr: not kept). str: the
  // stream of the draws.
  int run(const std::vector<int> &tr, const std::vector<int> &ev, std::uint64_t str, double &f0,
          std::vector<double> *dtr, std::vector<double> *dev, BstMdl *keep, std::vector<double> *infl) {
    f0 = best(in, tr, nullptr, vw);
    for (int i : tr) F[i] = f0;
    for (int i : ev) F[i] = f0;
    const int N = static_cast<int>(tr.size());
    const int m = in.bag >= 1.0 ? N : static_cast<int>(std::floor(in.bag * N));
    if (m < 1) return CLAB_EARG;
    if (keep) {
      *keep = BstMdl();
      keep->off.push_back(0);
    }
    for (int t = 0; t < in.ntree; ++t) {
      if (kutil::stop(static_cast<double>(N) * in.p * (in.nsplit + 1))) return CLAB_EINTR;
      kutil::rng g(str + static_cast<std::uint64_t>(t));
      bagof(tr, m, g);
      for (int i : idx) r[i] = grad(in.dist, in.alpha, in.y[i], F[i]);
      grow(infl);
      for (int i : tr) F[i] += one.val[leaf(in.x, in.n, i)];
      for (int i : ev) F[i] += one.val[leaf(in.x, in.n, i)];
      if (dtr) {
        double a = 0.0;
        for (int i : tr) a += in.w[i] * loss1(in.dist, in.alpha, in.y[i], F[i]);
        (*dtr)[t] += a;
      }
      if (dev) {
        double a = 0.0;
        for (int i : ev) a += in.w[i] * loss1(in.dist, in.alpha, in.y[i], F[i]);
        (*dev)[t] += a;
      }
      if (keep) keepone(keep);
    }
    return CLAB_OK;
  }

  // dist 6: K trees a round on the rows tr (w > 0); Fk (n x K) at tr and
  // ev; the losses are the summed w (-log p_y); keep: the trees class by
  // class (K x ntree of them)
  std::vector<double> Fk, f0k;
  static double nlp(const double *f, int K, int n, int i, int y) {
    double mx = f[i];
    for (int k = 1; k < K; ++k) mx = std::fmax(mx, f[static_cast<std::size_t>(k) * n + i]);
    double s = 0.0;
    for (int k = 0; k < K; ++k) s += std::exp(f[static_cast<std::size_t>(k) * n + i] - mx);
    return mx + std::log(s) - f[static_cast<std::size_t>(y) * n + i];
  }
  int runm(const std::vector<int> &tr, const std::vector<int> &ev, std::uint64_t str, std::vector<double> *dtr,
           std::vector<double> *dev, BstMdl *keep, std::vector<double> *infl) {
    const int K = in.K, n = in.n, N = static_cast<int>(tr.size());
    const int m = in.bag >= 1.0 ? N : static_cast<int>(std::floor(in.bag * N));
    if (m < 1) return CLAB_EARG;
    f0k.assign(static_cast<std::size_t>(K), 0.0);
    double W = 0.0;
    for (int i : tr) {
      f0k[static_cast<int>(in.y[i])] += in.w[i];
      W += in.w[i];
    }
    for (double &f : f0k) f = f > 0.0 ? std::log(f / W) : -19.0;
    Fk.assign(static_cast<std::size_t>(n) * K, 0.0);
    for (int k = 0; k < K; ++k) {
      for (int i : tr) Fk[static_cast<std::size_t>(k) * n + i] = f0k[k];
      for (int i : ev) Fk[static_cast<std::size_t>(k) * n + i] = f0k[k];
    }
    std::vector<BstMdl> per(static_cast<std::size_t>(K));
    for (BstMdl &b : per) b.off.push_back(0);
    std::vector<double> P(static_cast<std::size_t>(n) * K);
    for (int t = 0; t < in.ntree; ++t) {
      if (kutil::stop(static_cast<double>(N) * in.p * (in.nsplit + 1) * K)) return CLAB_EINTR;
      kutil::rng g(str + static_cast<std::uint64_t>(t));
      bagof(tr, m, g);
      for (int i : idx) {
        for (int k = 0; k < K; ++k) {
          P[static_cast<std::size_t>(k) * n + i] = std::exp(-nlp(Fk.data(), K, n, i, k));
        }
      }
      for (int k = 0; k < K; ++k) {
        for (int i : idx) r[i] = (static_cast<int>(in.y[i]) == k ? 1.0 : 0.0) - P[static_cast<std::size_t>(k) * n + i];
        grow(infl);
        double *f = Fk.data() + static_cast<std::size_t>(k) * n;
        for (int i : tr) f[i] += one.val[leaf(in.x, in.n, i)];
        for (int i : ev) f[i] += one.val[leaf(in.x, in.n, i)];
        if (keep) keepone(&per[k]);
      }
      if (dtr) {
        double a = 0.0;
        for (int i : tr) a += in.w[i] * nlp(Fk.data(), K, n, i, static_cast<int>(in.y[i]));
        (*dtr)[t] += a;
      }
      if (dev) {
        double a = 0.0;
        for (int i : ev) a += in.w[i] * nlp(Fk.data(), K, n, i, static_cast<int>(in.y[i]));
        (*dev)[t] += a;
      }
    }
    if (keep) {
      *keep = BstMdl();
      keep->off.push_back(0);
      for (const BstMdl &b : per) {
        const int base = keep->off.back(), cb = static_cast<int>(keep->cs.size());
        for (std::size_t q = 0; q < b.var.size(); ++q) {
          keep->var.push_back(b.var[q]);
          keep->cut.push_back(b.cut[q]);
          keep->cat.push_back(b.cat[q] < 0 ? -1 : b.cat[q] + cb);
          keep->lft.push_back(b.lft[q] < 0 ? -1 : b.lft[q] + base);
          keep->rgt.push_back(b.rgt[q] < 0 ? -1 : b.rgt[q] + base);
          keep->val.push_back(b.val[q]);
        }
        keep->cs.insert(keep->cs.end(), b.cs.begin(), b.cs.end());
        for (std::size_t t = 1; t < b.off.size(); ++t) keep->off.push_back(base + b.off[t]);
      }
    }
    return CLAB_OK;
  }
};

}  // namespace

double bstloss(int dist, double alpha, const double *y, const double *w, const double *f, int n) {
  double a = 0.0, b = 0.0;
  for (int i = 0; i < n; ++i) {
    if (!(w[i] > 0.0)) continue;
    a += w[i] * loss1(dist, alpha, y[i], f[i]);
    b += w[i];
  }
  return b > 0.0 ? a / b : kutil::nan();
}

int sgbst(const BstIn &in, BstOut &o) {
  if (in.n < 2 || in.p < 1 || in.dist < 0 || in.dist > 6 || (in.dist == 6 && in.K < 2) || in.ntree < 1 || in.nsplit < 1 || in.minnode < 1 ||
      in.maxcat < 2 || in.maxcat > 15 || !(in.shr > 0.0) || !(in.bag > 0.0 && in.bag <= 1.0) ||
      !(in.alpha > 0.0 && in.alpha < 1.0) || in.nf < 0 || in.nf == 1) {
    return CLAB_EARG;
  }
  for (int i = 0; in.dist == 6 && i < in.n; ++i) {
    if (!(in.y[i] >= 0 && in.y[i] < in.K && in.y[i] == std::floor(in.y[i]))) return CLAB_EARG;
  }
  Cod cd;
  const int rc = code(in.x, in.n, in.p, in.ncat, 256, cd);
  if (rc != CLAB_OK) return rc;
  o = BstOut();
  Run R(in, cd);
  const std::uint64_t base = static_cast<std::uint64_t>(in.seed) * 1000003ULL;
  std::vector<int> tr, ev;
  if (in.nf > 0) {
    std::vector<double> num(static_cast<std::size_t>(in.ntree), 0.0);
    double den = 0.0;
    for (int k = 0; k < in.nf; ++k) {
      tr.clear();
      ev.clear();
      for (int i = 0; i < in.n; ++i) {
        if (!(in.w[i] > 0.0)) continue;
        (in.fold[i] == k ? ev : tr).push_back(i);
        if (in.fold[i] == k) den += in.w[i];
      }
      if (tr.empty() || ev.empty()) return CLAB_EARG;
      double f0 = 0.0;
      const std::uint64_t sk = base + (static_cast<std::uint64_t>(k + 1) << 40);
      const int e = in.dist == 6 ? R.runm(tr, ev, sk, nullptr, &num, nullptr, nullptr)
                                 : R.run(tr, ev, sk, f0, nullptr, &num, nullptr, nullptr);
      if (e != CLAB_OK) return e;
    }
    o.cv.resize(num.size());
    for (std::size_t t = 0; t < num.size(); ++t) o.cv[t] = num[t] / den;
    return CLAB_OK;
  }
  double W = 0.0;
  for (int i = 0; i < in.n; ++i) {
    if (in.w[i] > 0.0) {
      tr.push_back(i);
      W += in.w[i];
    } else {
      ev.push_back(i);
    }
  }
  if (tr.empty()) return CLAB_EARG;
  o.dev.assign(static_cast<std::size_t>(in.ntree), 0.0);
  o.infl.assign(static_cast<std::size_t>(in.p), 0.0);
  const int e = in.dist == 6 ? R.runm(tr, ev, base, &o.dev, nullptr, &o.m, &o.infl)
                             : R.run(tr, ev, base, o.f0, &o.dev, nullptr, &o.m, &o.infl);
  if (e != CLAB_OK) return e;
  for (double &d : o.dev) d /= W;
  o.fit = in.dist == 6 ? R.Fk : R.F;
  if (in.dist == 6) o.f0k = R.f0k;
  return CLAB_OK;
}

void bstrun(const double *x, int n, const int *ncat, double f0, int ntree,
            const int *off, const int *var, const double *cut, const int *cat,
            const int *cs, const int *lft, const int *rgt, const double *val,
            double *f) {
  for (int i = 0; i < n; ++i) f[i] = f0;
  for (int t = 0; t < ntree; ++t) {
    for (int i = 0; i < n; ++i) {
      int at = off[t];
      while (var[at] >= 0) {
        const int j = var[at];
        at = goleft(x[static_cast<std::int64_t>(j) * n + i], cut[at], cat[at], cs, ncat[j]) ? lft[at] : rgt[at];
      }
      f[i] += val[at];
    }
  }
}

}  // namespace lrx
