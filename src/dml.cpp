// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, causal: double machine learning by cross-fitting
// (Chernozhukov et al. 2018, doi:10.1111/ectj.12097). One engine fits
// every nuisance function fold by fold with the learners of learn.cpp and
// writes the out-of-fold predictions; the estimators are then closed forms
// of those predictions: the linear Neyman-orthogonal scores of the
// partially linear models, the interactive models, difference in
// differences and sample selection, the augmented inverse probability
// weighting estimator and targeted maximum likelihood. Nothing is
// allocated; no R here.
#include <cstdint>
#include <cmath>
#include <initializer_list>
#include <new>
#include <vector>

#include "crimlab.h"
#include "kutil.h"
#include "learn.h"
#include "lrn.h"

namespace {

inline double expit(double e) { return 1.0 / (1.0 + std::exp(-e)); }
inline double clip(double v, double lo, double hi) {
  return v < lo ? lo : (v > hi ? hi : v);
}

// Scratch of one learner: doubles and ints, for a design of n rows and p
// columns. A stack's: its cross-fitted predictions (n per learner), one
// learner's predictions (n), the normal equations of the meta-weights and
// the scratch of its largest learner; ints, the folds and the training and
// test rows of a fold (3n) and its learners' ints.
std::int64_t lw(const clab_lrn &l, int n, int p) {
  if (l.kind == 0) return std::int64_t{2} * (p + 1) + lrn::gwork(p) + n;
  if (l.kind == 4 || l.kind == 5) return n;
  if (l.kind == 2) return lrn::fwork(n, p, n) + n;
  if (l.kind == 3) {
    std::int64_t m = 0;
    for (int j = 0; j < l.nsub; ++j) {
      const std::int64_t v = lw(l.sub[j], n, p);
      m = v > m ? v : m;
    }
    const std::int64_t q = l.nsub;
    return (q + 1) * n + 2 * q * q + 8 * q + m;
  }
  return static_cast<std::int64_t>(l.nlam) * (p + 4) + lrn::cvwork(n, p, l.nlam, l.nfold) + n;
}
std::int64_t liw(const clab_lrn &l, int n, int p) {
  if (l.kind == 0 || l.kind == 4 || l.kind == 5) return 0;
  if (l.kind == 2) return lrn::fiwork(n, p, n);
  if (l.kind == 3) {
    std::int64_t m = 0;
    for (int j = 0; j < l.nsub; ++j) {
      const std::int64_t v = liw(l.sub[j], n, p);
      m = v > m ? v : m;
    }
    return std::int64_t{3} * n + l.nsub + m;
  }
  return std::int64_t{3} * n + p;
}

// A learner's settings: CLAB_EARG or CLAB_EDOM for one out of range. A
// stack (kind 3, only at the top) checks each of its learners.
int lok(const clab_lrn &l, bool top) {
  if (l.kind == 3) {
    if (!top || l.sub == nullptr || l.nsub < 1 || l.nsub > 16 || l.nstk < 2 || l.disc < 0 ||
        l.disc > 1)
      return CLAB_EARG;
    for (int j = 0; j < l.nsub; ++j) {
      const int rc = lok(l.sub[j], false);
      if (rc != CLAB_OK) return rc;
    }
    return CLAB_OK;
  }
  if (l.kind < 0 || l.kind > 5 || l.kind == 3 || (l.kind == 1 && (l.nlam < 1 || l.nfold < 2)) ||
      ((l.kind == 2 || l.kind == 5) && l.ntree < 1))
    return CLAB_EARG;
  if (!(l.alpha >= 0.0 && l.alpha <= 1.0) || (l.kind == 1 && !(l.tol > 0.0))) return CLAB_EDOM;
  return CLAB_OK;
}

// The n rows shuffled by g and dealt round robin into k folds.
void deal(int n, int k, kutil::rng &g, int *f, int *pm) {
  for (int i = 0; i < n; ++i) pm[i] = i;
  for (int i = n - 1; i > 0; --i) {
    const int j = g.below(i + 1), t = pm[i];
    pm[i] = pm[j];
    pm[j] = t;
  }
  for (int i = 0; i < n; ++i) f[pm[i]] = i % k;
}

// The system g[P, P] s[P] = b[P] of the normal equations restricted to the
// learners in P (pas[j] == 1), by Gaussian elimination with partial
// pivoting; s is 0 off P. False when the system is singular to within
// 1e-12 of the largest diagonal element (learners that predict alike).
// a: L (L + 1) doubles.
bool psolve(const double *g, const double *b, int L, const int *pas, double *s, double *a) {
  int idx[16], rv[16], m = 0;
  for (int j = 0; j < L; ++j) {
    s[j] = 0.0;
    if (pas[j] == 1) idx[m++] = j;
  }
  const int c1 = m + 1;
  for (int r = 0; r < m; ++r) {
    kutil::intr(static_cast<double>(m));
    for (int c = 0; c < m; ++c) a[r * c1 + c] = g[idx[c] * L + idx[r]];
    a[r * c1 + m] = b[idx[r]];
    rv[r] = r;
    if (!(g[idx[r] * L + idx[r]] > 0)) return false;
  }
  // a pivot is judged against the diagonal elements of its row's and its
  // column's learners, so the scale of a learner's predictions does not
  // matter
  auto dg = [&](int r) { return g[idx[r] * L + idx[r]]; };
  for (int c = 0; c < m; ++c) {
    int pr = c;
    for (int r = c + 1; r < m; ++r) {
      if (std::fabs(a[r * c1 + c]) > std::fabs(a[pr * c1 + c])) pr = r;
    }
    if (!(std::fabs(a[pr * c1 + c]) > 1e-12 * std::sqrt(dg(rv[pr]) * dg(c)))) return false;
    const int tv = rv[c];
    rv[c] = rv[pr];
    rv[pr] = tv;
    for (int q = 0; q < c1; ++q) {
      const double t = a[c * c1 + q];
      a[c * c1 + q] = a[pr * c1 + q];
      a[pr * c1 + q] = t;
    }
    for (int r = c + 1; r < m; ++r) {
      const double f = a[r * c1 + c] / a[c * c1 + c];
      for (int q = c; q < c1; ++q) a[r * c1 + q] -= f * a[c * c1 + q];
    }
  }
  for (int r = m - 1; r >= 0; --r) {
    double v = a[r * c1 + m];
    for (int c = r + 1; c < m; ++c) v -= a[r * c1 + c] * s[idx[c]];
    s[idx[r]] = v / a[r * c1 + r];
  }
  return true;
}

// Non-negative least squares by the active set method of Lawson and
// Hanson (1974, ch. 23) on the normal equations g = Z'Z (L by L,
// column-major) and b = Z'y. Out: w (L). A learner whose column makes the
// system singular is left out (weight 0). work: L^2 + 2L doubles; pas: L
// ints.
void nnls(const double *g, const double *b, int L, double *w, double *work, int *pas) {
  double *s = work, *a = s + L;
  double bb = 0.0;
  for (int j = 0; j < L; ++j) {
    w[j] = 0.0;
    pas[j] = 0;
    bb = std::fmax(bb, std::fabs(b[j]));
  }
  const double tol = 1e-12 * bb;
  for (int it = 0; it < 3 * L; ++it) {
    int t = -1;
    double top = tol;
    for (int j = 0; j < L; ++j) {
      if (pas[j] != 0) continue;
      double gj = b[j];
      for (int k = 0; k < L; ++k) gj -= g[k * L + j] * w[k];
      if (gj > top) {
        top = gj;
        t = j;
      }
    }
    if (t < 0) break;
    pas[t] = 1;
    for (int in = 0; in <= L; ++in) {
      // singular with t: t is left out for good (in exact arithmetic a
      // column in the span of the others never has a positive gradient,
      // so this guards against rounding only)
      if (!psolve(g, b, L, pas, s, a)) pas[t] = -1;
      if (pas[t] == -1) break;
      bool pos = true;
      for (int j = 0; j < L; ++j) pos = pos && (pas[j] != 1 || s[j] > 0.0);
      if (pos) {
        for (int j = 0; j < L; ++j) w[j] = s[j];
        break;
      }
      // step from w towards s until the first coefficient reaches 0
      double al = 1.0;
      for (int j = 0; j < L; ++j) {
        if (pas[j] == 1 && s[j] <= 0.0) al = std::fmin(al, w[j] / (w[j] - s[j]));
      }
      for (int j = 0; j < L; ++j) {
        if (pas[j] != 1) continue;
        w[j] += al * (s[j] - w[j]);
        if (w[j] <= 0.0 || s[j] <= 0.0) {
          w[j] = 0.0;
          pas[j] = 0;
        }
      }
    }
  }
}

int nfit(const clab_lrn &l, int fam, const double *x, int n, int p,
         const double *y, const int *tr, int mt, const int *te, int me,
         unsigned int seed, double *out, double *w, int *iw, const double *cw = nullptr);

// The stack l (kind 3) fitted to y over the training rows tr[0..mt), its
// predictions at the test rows te[0..me) written to out[te[i]]. fold: the
// fold of each training row, or null for clab_kfold()'s from seed. Out:
// the cross-fitted predictions of learner j at training row tr[i] are left
// in w[j n + tr[i]]; risk and wt (nsub each, or null). cw: the case
// weights of the n rows, or null: passed to every learner, and the risks
// and the normal equations of the meta-weights weight each row by them.
int sfit(const clab_lrn &l, int fam, const double *x, int n, int p, const double *y,
         const int *tr, int mt, const int *te, int me, const int *fold, unsigned int seed,
         double *out, double *w, int *iw, double *risk, double *wt, const double *cw = nullptr) {
  const int L = l.nsub, K = l.nstk;
  double *Z = w, *tmp = Z + static_cast<std::int64_t>(n) * L, *g = tmp + n, *b = g + L * L;
  double *wv = b + L, *rk = wv + L, *nw = rk + L, *sw = nw + L * L + 2 * L;
  int *f = iw, *trk = f + n, *tek = trk + n, *pas = tek + n, *siw = pas + L;
  if (mt < K) return CLAB_EDOM;
  if (fold != nullptr) {
    for (int i = 0; i < mt; ++i) f[i] = fold[i];
  } else {
    kutil::rng gen(seed);
    deal(mt, K, gen, f, trk);
  }
  for (int k = 0; k < K; ++k) {
    int a = 0, c = 0;
    for (int i = 0; i < mt; ++i) {
      if (f[i] == k) {
        tek[c++] = tr[i];
      } else {
        trk[a++] = tr[i];
      }
    }
    if (a < 1 || c < 1) return CLAB_EDOM;
    for (int j = 0; j < L; ++j) {
      const int rc = nfit(l.sub[j], fam, x, n, p, y, trk, a, tek, c,
                          seed + 7919U * static_cast<unsigned int>(k + 1), tmp, sw, siw, cw);
      if (rc != CLAB_OK) return rc;
      double *zj = Z + static_cast<std::int64_t>(j) * n;
      for (int i = 0; i < c; ++i) zj[tek[i]] = tmp[tek[i]];
    }
  }
  // the risks, and the normal equations of y on the predictions (each row
  // weighted by its case weight, when there are some)
  kutil::ksum tw;
  for (int i = 0; i < mt; ++i) tw.add(cw != nullptr ? cw[tr[i]] : 1.0);
  for (int j = 0; j < L; ++j) {
    const double *zj = Z + static_cast<std::int64_t>(j) * n;
    kutil::ksum r, bj;
    for (int i = 0; i < mt; ++i) {
      const double v = y[tr[i]] - zj[tr[i]], a = cw != nullptr ? cw[tr[i]] : 1.0;
      r.add(a * v * v);
      bj.add(a * zj[tr[i]] * y[tr[i]]);
    }
    rk[j] = cw != nullptr ? r.val() / tw.val() : r.val() / mt;
    b[j] = bj.val();
    for (int k = 0; k <= j; ++k) {
      const double *zk = Z + static_cast<std::int64_t>(k) * n;
      kutil::ksum s;
      for (int i = 0; i < mt; ++i) s.add((cw != nullptr ? cw[tr[i]] : 1.0) * zj[tr[i]] * zk[tr[i]]);
      g[j * L + k] = g[k * L + j] = s.val();
    }
  }
  double tot = 0.0;
  if (l.disc == 0) {
    nnls(g, b, L, wv, nw, pas);
    for (int j = 0; j < L; ++j) tot += wv[j];
  }
  if (tot > 0.0) {
    for (int j = 0; j < L; ++j) wv[j] /= tot;
  } else {
    int best = 0;
    for (int j = 1; j < L; ++j) {
      if (rk[j] < rk[best]) best = j;
    }
    for (int j = 0; j < L; ++j) wv[j] = j == best ? 1.0 : 0.0;
  }
  // the learners refitted on all the training rows
  for (int i = 0; i < me; ++i) out[te[i]] = 0.0;
  for (int j = 0; j < L; ++j) {
    if (!(wv[j] > 0.0)) continue;
    const int rc = nfit(l.sub[j], fam, x, n, p, y, tr, mt, te, me, seed, tmp, sw, siw, cw);
    if (rc != CLAB_OK) return rc;
    for (int i = 0; i < me; ++i) out[te[i]] += wv[j] * tmp[te[i]];
  }
  if (risk != nullptr) {
    for (int j = 0; j < L; ++j) {
      risk[j] = rk[j];
      wt[j] = wv[j];
    }
  }
  return CLAB_OK;
}

// Fit learner l to y over the training rows tr[0..mt) and write its
// predictions at the test rows te[0..me) to out[te[i]]: the mean of y, or
// the probability for fam 1. A training outcome that is constant is its
// own prediction. cw: the case weights of the n rows, or null, handed to
// the learner (glm: weighted likelihood; elastic net: glmnet's weights;
// forest: draw probabilities of its bootstrap bags; tree and boosting:
// their case weights).
int nfit(const clab_lrn &l, int fam, const double *x, int n, int p,
         const double *y, const int *tr, int mt, const int *te, int me,
         unsigned int seed, double *out, double *w, int *iw, const double *cw) {
  if (mt < 1) return CLAB_EDOM;
  bool cst = true;
  for (int i = 1; i < mt && cst; ++i) cst = y[tr[i]] == y[tr[0]];
  if (cst) {
    for (int i = 0; i < me; ++i) out[te[i]] = y[tr[0]];
    return CLAB_OK;
  }
  if (l.kind == 3) {
    return sfit(l, fam, x, n, p, y, tr, mt, te, me, nullptr, seed, out, w, iw, nullptr, nullptr, cw);
  }
  lrn::Dat d = {x, n, p, y, tr, mt};
  d.w = cw;
  double *eta = w;
  if (l.kind == 4 || l.kind == 5) {
    // the tree of cartr() (a regression tree of y: its leaf means are the
    // probabilities for fam 1; minsplit 20, minbkt 7, cp 0.01) or the
    // boosting of sgbst() (gaussian, or binomial for fam 1; ntree trees of
    // 3 splits, shrinkage 0.1, half the rows per tree, minnode 10), on
    // copies of the training and test rows (a failed allocation reaches
    // the CLAB_TRY of the clab_* function, as everywhere in the kernels)
    {
      const std::size_t P = static_cast<std::size_t>(p);
      std::vector<double> xs(static_cast<std::size_t>(mt) * P), xt(static_cast<std::size_t>(me) * P),
          ys(static_cast<std::size_t>(mt)), ws(static_cast<std::size_t>(mt), 1.0);
      for (int j = 0; j < p; ++j) {
        for (int i = 0; i < mt; ++i) xs[static_cast<std::size_t>(j) * mt + i] = x[static_cast<std::int64_t>(j) * n + tr[i]];
        for (int i = 0; i < me; ++i) xt[static_cast<std::size_t>(j) * me + i] = x[static_cast<std::int64_t>(j) * n + te[i]];
      }
      for (int i = 0; i < mt; ++i) {
        ys[i] = y[tr[i]];
        if (cw != nullptr) ws[i] = cw[tr[i]];
      }
      std::vector<int> nc(P, 0);
      if (l.kind == 4) {
        const lrx::CartIn in = {xs.data(), mt, p, nc.data(), 1, 0, nullptr, ys.data(), ws.data(), nullptr, nullptr,
                                0, 20, 7, 30, 10, 0.01, 0, nullptr};
        lrx::CartOut o;
        const int rc = lrx::cart(in, o);
        if (rc != CLAB_OK) return rc;
        std::vector<int> at(static_cast<std::size_t>(me));
        lrx::cartrun(xt.data(), me, nc.data(), static_cast<int>(o.var.size()), o.var.data(), o.cut.data(),
                     o.cat.data(), o.cs.data(), o.rgt.data(), o.cmpl.data(), o.cp.back(), at.data());
        for (int i = 0; i < me; ++i) out[te[i]] = o.yval[at[i]];
        return CLAB_OK;
      }
      const lrx::BstIn in = {xs.data(), mt, p, nc.data(), fam == 1 ? 1 : 0, 0.5, ys.data(), ws.data(), l.ntree, 3, 10,
                             10, 0.1, 0.5, seed, 0, nullptr};
      lrx::BstOut o;
      const int rc = lrx::sgbst(in, o);
      if (rc != CLAB_OK) return rc;
      lrx::bstrun(xt.data(), me, nc.data(), o.f0, l.ntree, o.m.off.data(), o.m.var.data(), o.m.cut.data(),
                  o.m.cat.data(), o.m.cs.data(), o.m.lft.data(), o.m.rgt.data(), o.m.val.data(), eta);
      for (int i = 0; i < me; ++i) out[te[i]] = fam == 1 ? expit(eta[i]) : eta[i];
      return CLAB_OK;
    }
  }
  if (l.kind == 2) {
    // the forest's mean is already a probability for a 0/1 target; the
    // smallest node left unsplit defaults to ranger's 5 and 10
    const int mn = l.minnode > 0 ? l.minnode : (fam == 1 ? 10 : 5);
    const int mtry = l.mtry > 0 ? (l.mtry < p ? l.mtry : p)
                                : static_cast<int>(std::fmin(std::ceil(std::sqrt(p) + 20.0), p));
    lrn::Forest f = {l.ntree, mtry, mn, l.hon ? 0.5 : 1.0, l.hon ? 0 : 1, seed, l.hon,
                     l.hon ? 0.05 : 0.0};
    f.w = cw;
    // fails only when interrupted: ntree is checked by clab_dmlx(), mtry
    // is in range and the training set has two rows or more (one row is a
    // constant)
    const int rc = lrn::forest(x, n, p, y, tr, mt, x, n, te, me, f, eta, nullptr, w + n, iw);
    if (rc != CLAB_OK) return rc;
    for (int i = 0; i < me; ++i) out[te[i]] = eta[i];
    return CLAB_OK;
  }
  if (l.kind == 0) {
    double *cf = eta + n, *se = cf + p + 1, dev;
    const int rc = lrn::glm(d, fam, 1e-10, 50, cf, se, &dev, se + p + 1);
    if (rc != CLAB_OK) return rc;
    lrn::lpred(x, n, p, te, me, cf[0], cf + 1, eta);
  } else {
    // the inner folds: a seeded shuffle of the training rows dealt round
    // robin, so each fold differs in size by at most one
    const int nl = l.nlam, k = l.nfold;
    int *f = iw, *pm = f + mt, *ciw = pm + mt;
    kutil::rng g(seed);
    deal(mt, k, g, f, pm);
    double *lam = eta + n, *a0 = lam + nl, *cv = a0 + nl, *beta = cv + 2 * nl;
    double *cw = beta + static_cast<std::int64_t>(p) * nl;
    int best[2];
    const double lmr = mt > p ? 1e-4 : 1e-2;
    int nfit;
    const int rc = lrn::cvnet(d, fam, l.alpha, lam, nl, lmr, l.tol, 100000, l.scr, f, k,
                              a0, beta, cv, best, &nfit, cw, ciw);
    if (rc != CLAB_OK) return rc;
    lrn::lpred(x, n, p, te, me, a0[best[0]], beta + static_cast<std::int64_t>(p) * best[0], eta);
  }
  for (int i = 0; i < me; ++i) out[te[i]] = fam == 1 ? expit(eta[i]) : eta[i];
  return CLAB_OK;
}

// The nuisances of each model: what is learned (the outcome y, the
// treatment d, the instrument z, the selection s, or a working target),
// with which family and learner, on which training rows.
enum Tgt { TY, TD, TZ, TS, TW };
struct Nu {
  Tgt tgt;
  int fam;    // 0 regression, 1 probability
  int out;    // 1: the outcome learner, 0: the treatment learner
  int cond;   // the training rows: see keep()
  int aug;    // 1: the design is x with d appended
};
// training-row conditions: 0 all; 1 d == 0; 2 d == 1; 3 z == 0; 4 z == 1;
// 5..8 (d, t) = (0, 0), (0, 1), (1, 0), (1, 1); 9 d == 0 and s == 1;
// 10 d == 1 and s == 1
bool keep(int c, int i, const double *d, const double *z, const double *s) {
  switch (c) {
    case 1: return d[i] == 0.0;
    case 2: return d[i] == 1.0;
    case 3: return z[i] == 0.0;
    case 4: return z[i] == 1.0;
    case 5: return d[i] == 0.0 && s[i] == 0.0;
    case 6: return d[i] == 0.0 && s[i] == 1.0;
    case 7: return d[i] == 1.0 && s[i] == 0.0;
    case 8: return d[i] == 1.0 && s[i] == 1.0;
    case 9: return d[i] == 0.0 && s[i] == 1.0;
    case 10: return d[i] == 1.0 && s[i] == 1.0;
    default: return true;
  }
}

const Nu kplr[] = {{TY, 0, 1, 0, 0}, {TD, 0, 0, 0, 0}, {TW, 0, 1, 0, 0}};
const Nu kpliv[] = {{TY, 0, 1, 0, 0}, {TZ, 0, 0, 0, 0}, {TD, 0, 0, 0, 0},
                    {TW, 0, 1, 0, 0}};
const Nu kirm[] = {{TY, 0, 1, 1, 0}, {TY, 0, 1, 2, 0}, {TD, 1, 0, 0, 0}};
const Nu kiivm[] = {{TY, 0, 1, 3, 0}, {TY, 0, 1, 4, 0}, {TZ, 1, 0, 0, 0},
                    {TD, 1, 0, 3, 0}, {TD, 1, 0, 4, 0}};
const Nu kdid[] = {{TY, 0, 1, 1, 0}, {TD, 1, 0, 0, 0}};
const Nu kdidcs[] = {{TY, 0, 1, 5, 0}, {TY, 0, 1, 6, 0}, {TY, 0, 1, 7, 0},
                     {TY, 0, 1, 8, 0}, {TD, 1, 0, 0, 0}};
const Nu kssm[] = {{TS, 1, 0, 0, 1}, {TD, 1, 0, 0, 0}, {TY, 0, 1, 9, 0},
                   {TY, 0, 1, 10, 0}};

// the experimental scores of difference in differences need no propensity
const Nu kdidx[] = {{TY, 0, 1, 1, 0}, {TY, 0, 1, 2, 0}};

const Nu *spec(int model, int sc) {
  switch (model) {
    case 0: return kplr;
    case 1: return kpliv;
    case 6: return sc == 1 ? kdidx : kdid;
    case 7: return kdidcs;
    case 8: return kssm;
    case 3: return kiivm;
    default: return kirm;  // irm, aipw, tmle
  }
}

// -sum(psi_b) / sum(psi_a): the root of the mean of a linear score
double root(const double *pa, const double *pb, int n) {
  double sa = 0.0, sb = 0.0;
  for (int i = 0; i < n; ++i) {
    sa += pa[i];
    sb += pb[i];
  }
  return -sb / sa;
}

// The fluctuation of the tmle package (see score(), model 5): the range
// of y, the logit of Q scaled to it, and eps of each arm.
struct Tmf {
  double a, ab, qlo, qhi, eps[2];
  double lq(double q) const {
    const double u = clip((clip(q, qlo, qhi) - a) / ab, 5e-4, 1.0 - 5e-4);
    return std::log(u / (1.0 - u));
  }
  // the fluctuated prediction of arm `arm` from q, g its bounded score
  double q(double q0, int arm, double g) const {
    return a + ab * expit(lq(q0) + eps[arm] / g);
  }
};

Tmf tmfit(const double *y, const double *d, const double *p0, const double *p1,
          const double *p2, int n, double trim) {
  Tmf t{};
  double b = y[0];
  t.a = y[0];
  for (int i = 1; i < n; ++i) {
    t.a = std::fmin(t.a, y[i]);
    b = std::fmax(b, y[i]);
  }
  const double a = t.a;
  t.ab = b - a;
  t.qlo = a - 0.01 * std::fabs(a);
  t.qhi = b + 0.01 * std::fabs(b);
  const double ab = t.ab;
  for (int arm = 0; arm < 2; ++arm) {
    const double *q = arm == 0 ? p0 : p1;
    // the score in eps is decreasing; Newton from 0, 100 steps at most
    for (int it = 0; it < 100; ++it) {
      double u = 0.0, h = 0.0;
      for (int i = 0; i < n; ++i) {
        if (d[i] != arm) continue;
        const double g = std::fmax(arm == 1 ? p2[i] : 1.0 - p2[i], trim);
        const double c = 1.0 / g, e = expit(t.lq(q[i]) + t.eps[arm] * c);
        u += c * ((y[i] - a) / ab - e);
        h += c * c * e * (1.0 - e);
      }
      const double st = u / h;
      t.eps[arm] += st;
      if (std::fabs(st) <= 1e-13 * (1.0 + std::fabs(t.eps[arm]))) break;
    }
  }
  return t;
}

// The score elements psi_a, psi_b of one repetition from its predictions
// (pr: k columns of n), and theta and its variance as DoubleML computes
// them (dml2): theta = -mean(psi_b) / mean(psi_a), var = mean(psi^2) /
// mean(psi_a)^2 / n; clustered (one-way, fold constant within cluster) as
// Chiang et al. (2022, doi:10.1080/07350015.2021.1895815). The variance of
// aipw and tmle is var(IC) / n with the n - 1 divisor, as the AIPW and
// tmle packages compute it.
// Two-way clusters (Chiang et al. 2022; DoubleML's two-way form): rows
// carry clusters c1 = clu[i], c2 = clu[n + i] and the folds of their
// clusters, f1 = fold[i], f2 = fold[n + i]; the test set of block (k, l)
// is f1 = k and f2 = l. With I_k, J_l the clusters of each kind in fold k
// or l, theta = -sum_b sum psi_b / (|I_k| |J_l|) over the same with psi_a;
// gamma sums, block by block, min(|I_k|, |J_l|) / (|I_k| |J_l|)^2 times
// the squared sums of psi by c1 over rows with f2 = l and by c2 over rows
// with f1 = k; var = gamma / K^2 / (j / K^2)^2 / min(C1, C2).
int twoway(const double *pa, const double *pb, int n, const int *fold, int nf,
           const int *clu, int nc, int nc2, double *th, double *var, double *w) {
  const int *c2 = clu + n, *f2 = fold + n;
  double *k1 = w, *k2 = k1 + nf, *g1 = k2 + nf, *g2 = g1 + nc, *s1 = g2 + nc2,
         *s2 = s1 + static_cast<std::int64_t>(nc) * nf;
  for (int k = 0; k < nf; ++k) k1[k] = k2[k] = 0.0;
  for (int c = 0; c < nc; ++c) g1[c] = -1.0;
  for (int c = 0; c < nc2; ++c) g2[c] = -1.0;
  for (int i = 0; i < n; ++i) {
    if (g1[clu[i]] < 0.0) {
      g1[clu[i]] = fold[i];
      k1[fold[i]] += 1.0;
    }
    if (g2[c2[i]] < 0.0) {
      g2[c2[i]] = f2[i];
      k2[f2[i]] += 1.0;
    }
  }
  double sa = 0.0, sb = 0.0;
  for (int i = 0; i < n; ++i) {
    const double q = k1[fold[i]] * k2[f2[i]];
    sa += pa[i] / q;
    sb += pb[i] / q;
  }
  *th = -sb / sa;
  if (!std::isfinite(*th)) return CLAB_EDOM;
  for (std::int64_t c = 0; c < static_cast<std::int64_t>(nc) * nf; ++c) s1[c] = 0.0;
  for (std::int64_t c = 0; c < static_cast<std::int64_t>(nc2) * nf; ++c) s2[c] = 0.0;
  for (int i = 0; i < n; ++i) {
    const double ps = pa[i] * *th + pb[i];
    s1[static_cast<std::int64_t>(clu[i]) * nf + f2[i]] += ps;
    s2[static_cast<std::int64_t>(c2[i]) * nf + fold[i]] += ps;
  }
  double gam = 0.0;
  for (int c = 0; c < nc; ++c) {
    const int k = static_cast<int>(g1[c]);
    for (int l = 0; l < nf; ++l) {
      const double q = k1[k] * k2[l], v = s1[static_cast<std::int64_t>(c) * nf + l];
      gam += std::fmin(k1[k], k2[l]) / (q * q) * v * v;
    }
  }
  for (int c = 0; c < nc2; ++c) {
    const int l = static_cast<int>(g2[c]);
    for (int k = 0; k < nf; ++k) {
      const double q = k1[k] * k2[l], v = s2[static_cast<std::int64_t>(c) * nf + k];
      gam += std::fmin(k1[k], k2[l]) / (q * q) * v * v;
    }
  }
  const double kk = static_cast<double>(nf) * nf;
  gam /= kk;
  const double j = sa / kk;
  *var = gam / (j * j) / std::fmin(nc, nc2);
  return CLAB_OK;
}

int score(int model, int sc, const double *y, const double *d,
          const double *z, const double *s, const double *pr, int n,
          const int *fold, int nf, const int *clu, int nc, int nc2,
          double trim, double *pa, double *pb, double *th, double *var,
          double *w) {
  const double *p0 = pr, *p1 = pr + n, *p2 = pr + std::int64_t{2} * n, *p3 = pr + std::int64_t{3} * n,
               *p4 = pr + std::int64_t{4} * n;
  switch (model) {
    case 0:
      for (int i = 0; i < n; ++i) {
        const double v = d[i] - p1[i];
        pa[i] = sc == 0 ? -v * v : -v * d[i];
        pb[i] = sc == 0 ? v * (y[i] - p0[i]) : v * (y[i] - p2[i]);
      }
      break;
    case 1:
      for (int i = 0; i < n; ++i) {
        const double v = z[i] - p1[i];
        pa[i] = sc == 0 ? -(d[i] - p2[i]) * v : -d[i] * v;
        pb[i] = sc == 0 ? v * (y[i] - p0[i]) : v * (y[i] - p3[i]);
      }
      break;
    case 2:
    case 4: {
      // ATTE: the treated share of each test fold
      double *ph = w, *cnt = w + nf;
      for (int k = 0; k < nf; ++k) ph[k] = cnt[k] = 0.0;
      for (int i = 0; i < n; ++i) {
        ph[fold[i]] += d[i];
        cnt[fold[i]] += 1.0;
      }
      for (int i = 0; i < n; ++i) {
        const double m = clip(p2[i], trim, 1.0 - trim);
        if (sc == 0) {
          pa[i] = -1.0;
          pb[i] = p1[i] - p0[i] + d[i] * (y[i] - p1[i]) / m -
                  (1.0 - d[i]) * (y[i] - p0[i]) / (1.0 - m);
        } else {
          const double q = ph[fold[i]] / cnt[fold[i]];
          pa[i] = -d[i] / q;
          pb[i] = d[i] * (y[i] - p0[i]) / q -
                  m * (1.0 - d[i]) * (y[i] - p0[i]) / (q * (1.0 - m));
        }
      }
      break;
    }
    case 3:
      for (int i = 0; i < n; ++i) {
        const double m = clip(p2[i], trim, 1.0 - trim);
        pb[i] = p1[i] - p0[i] + z[i] * (y[i] - p1[i]) / m -
                (1.0 - z[i]) * (y[i] - p0[i]) / (1.0 - m);
        pa[i] = -(p4[i] - p3[i] + z[i] * (d[i] - p4[i]) / m -
                  (1.0 - z[i]) * (d[i] - p3[i]) / (1.0 - m));
      }
      break;
    case 6: {
      if (sc == 1) {
        // the experimental score (treatment at random): p0 = g0, p1 = g1
        double md = 0.0;
        for (int i = 0; i < n; ++i) md += d[i] / n;
        if (!(md > 0.0 && md < 1.0)) return CLAB_EDOM;
        for (int i = 0; i < n; ++i) {
          const double q = d[i] / md;
          pa[i] = -1.0;
          pb[i] = (q - 1.0) * p0[i] + (1.0 - q) * p1[i] +
                  (q - (1.0 - d[i]) / (1.0 - md)) * (y[i] - p0[i]);
        }
        break;
      }
      // in-sample normalised weights (DoubleML for Python's default)
      double md = 0.0, mw = 0.0;
      for (int i = 0; i < n; ++i) {
        const double m = clip(p1[i], trim, 1.0 - trim);
        md += d[i] / n;
        mw += (1.0 - d[i]) * m / (1.0 - m) / n;
      }
      if (!(md > 0.0 && mw > 0.0)) return CLAB_EDOM;
      for (int i = 0; i < n; ++i) {
        const double m = clip(p1[i], trim, 1.0 - trim);
        pa[i] = -d[i] / md;
        pb[i] = (d[i] / md - (1.0 - d[i]) * m / (1.0 - m) / mw) * (y[i] - p0[i]);
      }
      break;
    }
    case 7: {
      // t is passed in s; p0..p3: g(d, t) at (0,0), (0,1), (1,0), (1,1)
      if (sc == 1) {
        // experimental: cell shares in place of propensities
        double c[4] = {0.0, 0.0, 0.0, 0.0};
        for (int i = 0; i < n; ++i) c[static_cast<int>(2 * d[i] + s[i])] += 1.0 / n;
        if (!(c[0] > 0.0 && c[1] > 0.0 && c[2] > 0.0 && c[3] > 0.0)) return CLAB_EDOM;
        for (int i = 0; i < n; ++i) {
          const int cell = static_cast<int>(2 * d[i] + s[i]);
          const double *g = cell == 0 ? p0 : (cell == 1 ? p1 : (cell == 2 ? p2 : p3));
          const double sg = cell == 0 || cell == 3 ? 1.0 : -1.0;
          pa[i] = -1.0;
          pb[i] = p3[i] - p2[i] - p1[i] + p0[i] + sg * (y[i] - g[i]) / c[cell];
        }
        break;
      }
      double md = 0.0, m11 = 0.0, m10 = 0.0, m01 = 0.0, m00 = 0.0;
      for (int i = 0; i < n; ++i) {
        const double m = clip(p4[i], trim, 1.0 - trim), r = m / (1.0 - m);
        md += d[i];
        m11 += d[i] * s[i];
        m10 += d[i] * (1.0 - s[i]);
        m01 += (1.0 - d[i]) * s[i] * r;
        m00 += (1.0 - d[i]) * (1.0 - s[i]) * r;
      }
      if (!(md > 0.0 && m11 > 0.0 && m10 > 0.0 && m01 > 0.0 && m00 > 0.0))
        return CLAB_EDOM;
      md /= n;
      m11 /= n;
      m10 /= n;
      m01 /= n;
      m00 /= n;
      for (int i = 0; i < n; ++i) {
        const double m = clip(p4[i], trim, 1.0 - trim), r = m / (1.0 - m);
        const double wa = d[i] / md;
        pa[i] = -wa;
        pb[i] = wa * (p3[i] - p2[i] - p1[i] + p0[i]) +
                d[i] * s[i] / m11 * (y[i] - p3[i]) -
                d[i] * (1.0 - s[i]) / m10 * (y[i] - p2[i]) +
                (1.0 - d[i]) * (1.0 - s[i]) * r / m00 * (y[i] - p0[i]) -
                (1.0 - d[i]) * s[i] * r / m01 * (y[i] - p1[i]);
      }
      break;
    }
    case 8:
      // p0 = P(s = 1 | d, x), p1 = P(d = 1 | x), p2, p3: E[y | d, s = 1, x]
      for (int i = 0; i < n; ++i) {
        const double m = clip(p1[i], trim, 1.0 - trim);
        pa[i] = -1.0;
        const double a = s[i] == 1.0 ? (y[i] - p3[i]) : 0.0;
        const double b = s[i] == 1.0 ? (y[i] - p2[i]) : 0.0;
        pb[i] = d[i] * s[i] * a / (m * p0[i]) + p3[i] -
                (1.0 - d[i]) * s[i] * b / ((1.0 - m) * p0[i]) - p2[i];
      }
      break;
    default: {
      // tmle: the fluctuation of the tmle package. Y scaled to [0, 1] by
      // its range; Q to the range widened by 1 per cent, then scaled and
      // kept in [5e-4, 1 - 5e-4]; g bounded below by trim; one logistic
      // fluctuation per arm (the two clever covariates have disjoint
      // support), solved by Newton's method.
      const Tmf t = tmfit(y, d, p0, p1, p2, n, trim);
      double m1 = 0.0, m0 = 0.0;
      for (int i = 0; i < n; ++i) {
        const double g1 = std::fmax(p2[i], trim), g0 = std::fmax(1.0 - p2[i], trim);
        const double q1 = t.q(p1[i], 1, g1), q0 = t.q(p0[i], 0, g0);
        const double qa = d[i] == 1.0 ? q1 : q0;
        pa[i] = -1.0;
        // the influence function, plus the estimate (added below)
        pb[i] = (d[i] / g1 - (1.0 - d[i]) / g0) * (y[i] - qa) + q1 - q0;
        m1 += q1 / n;
        m0 += q0 / n;
      }
      *th = m1 - m0;
      double v = 0.0, mu = 0.0;
      for (int i = 0; i < n; ++i) mu += (pb[i] - *th) / n;
      for (int i = 0; i < n; ++i) v += (pb[i] - *th - mu) * (pb[i] - *th - mu);
      // psi_b = IC + theta, so that theta = -mean(psi_b) / mean(psi_a)
      // would give mean(IC) + theta: the IC has mean 0 only up to the
      // fluctuation's tolerance; theta is the plug-in mean, as tmle
      for (int i = 0; i < n; ++i) pb[i] -= mu;
      *var = v / (n - 1) / n;
      return CLAB_OK;
    }
  }
  if (clu == nullptr || model > 1) {
    *th = root(pa, pb, n);
    if (!std::isfinite(*th)) return CLAB_EDOM;
    if (model == 4) {
      double v = 0.0;
      for (int i = 0; i < n; ++i) v += (pb[i] - *th) * (pb[i] - *th);
      *var = v / (n - 1) / n;
      return CLAB_OK;
    }
    double sa = 0.0, sp = 0.0;
    for (int i = 0; i < n; ++i) {
      const double ps = pa[i] * *th + pb[i];
      sa += pa[i];
      sp += ps * ps;
    }
    sa /= n;
    *var = sp / n / (sa * sa) / n;
    return CLAB_OK;
  }
  if (nc2 > 0) return twoway(pa, pb, n, fold, nf, clu, nc, nc2, th, var, w);
  // one-way clusters: each fold's clusters counted, sums scaled by them
  double *ck = w, *cs = w + nf;
  for (int k = 0; k < nf; ++k) ck[k] = 0.0;
  for (int c = 0; c < nc; ++c) cs[c] = -1.0;
  for (int i = 0; i < n; ++i) {
    if (cs[clu[i]] < 0.0) {
      cs[clu[i]] = fold[i];
      ck[fold[i]] += 1.0;
    }
  }
  double sa = 0.0, sb = 0.0;
  for (int i = 0; i < n; ++i) {
    sa += pa[i] / ck[fold[i]];
    sb += pb[i] / ck[fold[i]];
  }
  *th = -sb / sa;
  if (!std::isfinite(*th)) return CLAB_EDOM;
  // gamma: per-cluster sums of psi, squared, over the fold's cluster count
  for (int c = 0; c < nc; ++c) cs[c] = 0.0;
  for (int i = 0; i < n; ++i) cs[clu[i]] += pa[i] * *th + pb[i];
  double gam = 0.0;
  // the fold of each cluster, found again from its first row
  double *cf = cs + nc;
  for (int c = 0; c < nc; ++c) cf[c] = -1.0;
  for (int i = 0; i < n; ++i) {
    if (cf[clu[i]] < 0.0) cf[clu[i]] = fold[i];
  }
  for (int c = 0; c < nc; ++c) {
    gam += cs[c] * cs[c] / ck[static_cast<int>(cf[c])];
  }
  gam /= nf;
  const double j = sa / nf;
  *var = gam / (j * j) / nc;
  return CLAB_OK;
}

}  // namespace

extern "C" {

std::int64_t clab_dmlxsz(int model, int n, int p, int nf, int nrep,
                const clab_lrn *ly, const clab_lrn *ld, std::int64_t *niw) CLAB_TRY {
  const int pa = model == 8 ? p + 1 : p;
  std::int64_t a = lw(*ly, n, pa), b = lw(*ld, n, pa);
  std::int64_t ia = liw(*ly, n, pa), ib = liw(*ld, n, pa);
  *niw = std::int64_t{2} * n + (ia > ib ? ia : ib);
  const std::int64_t m = (a > b ? a : b) + std::int64_t{2} * n + nf + (model == 8 ? static_cast<std::int64_t>(n) * (p + 1) : 0) +
                 std::int64_t{2} * nf + std::int64_t{2} * n * (nf + 1);
  return m > nrep ? m : nrep;
} CLAB_CATCH(-1)

int clab_dmlx(int model, int sc, const double *x, int n, int p,
             const double *y, const double *d, const double *z,
             const double *s, const int *fold, int nf, int nrep,
             const int *clu, int nc, int nc2, const clab_lrn *ly,
             const clab_lrn *ld, double trim, int fit, double *pred,
             double *est, double *psi, double *work, int *iwork) CLAB_TRY {
  // with the nuisances given (fit 0), x is not read and one fold is allowed
  if (model < 0 || model > 8 || sc < 0 || sc > 1 || n < 2 || p < (fit ? 1 : 0) ||
      nf < (fit ? 2 : 1) || nf > n || nrep < 1 || (clu != nullptr && (model > 1 || nc < 2)) ||
      (nc2 != 0 && (clu == nullptr || nc2 < 2 || nrep != 1)))
    return CLAB_EARG;
  const int nw = nc2 > 0 ? 2 : 1;  // two-way: fold and clu hold two columns
  const int k = clab_dmlxk(model, sc);
  for (std::int64_t i = 0; i < static_cast<std::int64_t>(n) * nrep * nw; ++i) {
    if (fold[i] < 0 || fold[i] >= nf) return CLAB_EARG;
  }
  if (clu != nullptr) {
    for (std::int64_t i = 0; i < static_cast<std::int64_t>(n) * nw; ++i) {
      if (clu[i] < 0 || clu[i] >= (i < n ? nc : nc2)) return CLAB_EARG;
    }
  }
  for (const clab_lrn *l : {ly, ld}) {
    const int rc = lok(*l, true);
    if (rc != CLAB_OK) return rc;
  }
  if (!(trim >= 0.0 && trim < 0.5)) return CLAB_EDOM;
  const Nu *nu = spec(model, sc);
  int *tr = iwork, *te = tr + n, *liwk = te + n;
  double *tw = work + std::int64_t{2} * n + nf, *xa = nullptr;
  double *tgt = work;  // the working target of the IV-type score
  if (model == 8) {
    xa = tw;
    tw = xa + static_cast<std::int64_t>(n) * (p + 1);
    for (std::int64_t i = 0; i < static_cast<std::int64_t>(n) * p; ++i) xa[i] = x[i];
    for (int i = 0; i < n; ++i) xa[static_cast<std::int64_t>(n) * p + i] = d[i];
  }
  double *th = est + 2, *se = est + 2 + nrep;
  for (int r = 0; r < nrep; ++r) {
    const int *fr = fold + static_cast<std::int64_t>(r) * n;
    double *pr = pred + static_cast<std::int64_t>(r) * k * n;
    for (int j = 0; fit && j < k; ++j) {
      const Nu &u = nu[j];
      const clab_lrn &l = u.out ? *ly : *ld;
      const double *tv = u.tgt == TY ? y : u.tgt == TD ? d : u.tgt == TZ ? z : u.tgt == TS ? s : tgt;
      if (u.tgt == TW) {
        // y - theta0 d, theta0 from the partialling-out score
        const double *pd = pr + (model == 0 ? std::int64_t{1} : std::int64_t{2}) * n;
        const double *pz = pr + n;
        double sa = 0.0, sb = 0.0;
        for (int i = 0; i < n; ++i) {
          const double v = model == 0 ? d[i] - pd[i] : z[i] - pz[i];
          const double w = model == 0 ? v : d[i] - pd[i];
          sa += v * w;
          sb += v * (y[i] - pr[i]);
        }
        const double t0 = sb / sa;
        for (int i = 0; i < n; ++i) tgt[i] = y[i] - t0 * d[i];
      }
      // one block per fold; two-way, one per pair of folds, whose training
      // rows share neither cluster with its test rows
      for (std::size_t f = 0; f < static_cast<std::size_t>(nf) * static_cast<std::size_t>((nw == 2 ? nf : 1)); ++f) {
        const int f1 = static_cast<int>(nw == 2 ? f / static_cast<std::size_t>(nf) : f),
                  f2 = static_cast<int>(f % static_cast<std::size_t>(nf));
        int mt = 0, me = 0;
        for (int i = 0; i < n; ++i) {
          const bool in = fr[i] == f1 && (nw == 1 || fr[n + i] == f2);
          if (in) {
            te[me++] = i;
          } else if ((nw == 1 || (fr[i] != f1 && fr[n + i] != f2)) &&
                     keep(u.cond, i, d, z, s)) {
            tr[mt++] = i;
          }
        }
        const unsigned int sd = l.seed + 7919U * static_cast<unsigned int>(r * 64 + j * 8 + f);
        const int rc = nfit(l, u.fam, u.aug ? xa : x, n, u.aug ? p + 1 : p, tv, tr, mt,
                            te, me, sd, pr + static_cast<std::int64_t>(j) * n, tw, liwk);
        if (rc != CLAB_OK) return rc;
      }
    }
    double *pa = psi + static_cast<std::int64_t>(r) * n, *pb = psi + static_cast<std::int64_t>(nrep + r) * n;
    double v;
    const int rc = score(model, sc, y, d, z, s, pr, n, fr, nf, clu, nc, nc2, trim, pa,
                         pb, th + r, &v, work + n);
    if (rc != CLAB_OK) return rc;
    se[r] = std::sqrt(v);
  }
  // the median over repetitions, and the spread of the repetitions added
  // to the variance (DoubleML's aggregation): n, or the cluster count
  const double sf = clu == nullptr ? n : (nc2 > 0 ? std::fmin(nc, nc2) : nc);
  double *t = work;
  for (int r = 0; r < nrep; ++r) t[r] = th[r];
  kutil::hsort(t, nrep, [](double a, double b) { return a < b; });
  est[0] = nrep % 2 ? t[nrep / 2] : 0.5 * (t[nrep / 2 - 1] + t[nrep / 2]);
  for (int r = 0; r < nrep; ++r) {
    t[r] = sf * se[r] * se[r] + (th[r] - est[0]) * (th[r] - est[0]);
  }
  kutil::hsort(t, nrep, [](double a, double b) { return a < b; });
  const double md = nrep % 2 ? t[nrep / 2] : 0.5 * (t[nrep / 2 - 1] + t[nrep / 2]);
  est[1] = std::sqrt(md / sf);
  return CLAB_OK;
} CLAB_CATCH(CLAB_ENOMEM)

int clab_dmlarm(int model, int sc, const double *y, const double *d,
                const double *pred, int n, const int *fold, int nf, double trim,
                double *out, double *work, double *score) CLAB_TRY {
  if (!(model == 2 || model == 4 || model == 5) || sc < 0 || sc > (model == 2 ? 1 : 0) ||
      n < 2 || nf < 1 || nf > n)
    return CLAB_EARG;
  for (int i = 0; i < n; ++i) {
    if (fold[i] < 0 || fold[i] >= nf) return CLAB_EARG;
  }
  if (!(trim >= 0.0 && trim < 0.5)) return CLAB_EDOM;
  const double *p0 = pred, *p1 = pred + n, *p2 = pred + std::int64_t{2} * n;
  if (model == 5) {
    // the plug-in means of the fluctuated predictions, and the standard
    // deviation of each arm's influence function, as score() for the effect
    const Tmf t = tmfit(y, d, p0, p1, p2, n, trim);
    double m[2] = {0.0, 0.0}, mu[2] = {0.0, 0.0}, v[2] = {0.0, 0.0};
    for (int pass = 0; pass < 3; ++pass) {
      for (int i = 0; i < n; ++i) {
        const double g1 = std::fmax(p2[i], trim), g0 = std::fmax(1.0 - p2[i], trim);
        const double q1 = t.q(p1[i], 1, g1), q0 = t.q(p0[i], 0, g0);
        const double e[2] = {(1.0 - d[i]) / g0 * (y[i] - q0) + q0 - m[0],
                             d[i] / g1 * (y[i] - q1) + q1 - m[1]};
        if (pass == 2 && score != nullptr) {
          score[i] = e[0] + m[0];
          score[n + i] = e[1] + m[1];
        }
        for (int a = 0; a < 2; ++a) {
          if (pass == 0) m[a] += (a == 1 ? q1 : q0) / n;
          else if (pass == 1) mu[a] += e[a] / n;
          else v[a] += (e[a] - mu[a]) * (e[a] - mu[a]);
        }
      }
    }
    out[0] = m[1];
    out[1] = std::sqrt(v[1] / (n - 1) / n);
    out[2] = m[0];
    out[3] = std::sqrt(v[0] / (n - 1) / n);
    return std::isfinite(out[0] + out[1] + out[2] + out[3]) ? CLAB_OK : CLAB_EDOM;
  }
  // the treated share of each fold (the effect on the treated)
  double *ph = work, *cnt = work + nf;
  for (int k = 0; k < nf; ++k) ph[k] = cnt[k] = 0.0;
  for (int i = 0; i < n; ++i) {
    ph[fold[i]] += d[i];
    cnt[fold[i]] += 1.0;
  }
  // psi_a, and the psi_b of each arm (the effect's psi_b is b1 - b0)
  auto term = [&](int i, double &a, double &b1, double &b0) {
    const double m = clip(p2[i], trim, 1.0 - trim);
    if (sc == 0) {
      a = -1.0;
      b1 = p1[i] + d[i] * (y[i] - p1[i]) / m;
      b0 = p0[i] + (1.0 - d[i]) * (y[i] - p0[i]) / (1.0 - m);
    } else {
      const double q = ph[fold[i]] / cnt[fold[i]];
      a = -d[i] / q;
      b1 = d[i] * y[i] / q;
      b0 = d[i] * p0[i] / q + m * (1.0 - d[i]) * (y[i] - p0[i]) / (q * (1.0 - m));
    }
  };
  double sa = 0.0, s1 = 0.0, s0 = 0.0, a, b1, b0;
  for (int i = 0; i < n; ++i) {
    term(i, a, b1, b0);
    sa += a;
    s1 += b1;
    s0 += b0;
    // the average effect's scores; on the treated they are not arm scores
    if (score != nullptr && sc == 0) {
      score[i] = b0;
      score[n + i] = b1;
    }
  }
  const double mu1 = -s1 / sa, mu0 = -s0 / sa;
  if (!std::isfinite(mu1) || !std::isfinite(mu0)) return CLAB_EDOM;
  double v1 = 0.0, v0 = 0.0;
  for (int i = 0; i < n; ++i) {
    term(i, a, b1, b0);
    v1 += (a * mu1 + b1) * (a * mu1 + b1);
    v0 += (a * mu0 + b0) * (a * mu0 + b0);
  }
  // AIPW: var(IC) / n with the n - 1 divisor; IRM: DoubleML's form
  const double ma = sa / n;
  const double f = model == 4 ? 1.0 / (n - 1) / n : 1.0 / n / (ma * ma) / n;
  out[0] = mu1;
  out[1] = std::sqrt(v1 * f);
  out[2] = mu0;
  out[3] = std::sqrt(v0 * f);
  return CLAB_OK;
} CLAB_CATCH(CLAB_ENOMEM)

int clab_dmlxk(int model, int sc) CLAB_TRY {
  static const int k[] = {2, 3, 3, 5, 3, 3, 2, 5, 4};
  if (model < 0 || model > 8) return 0;
  // IV-type adds g; the experimental cross-sections drop m
  return k[model] + (model <= 1 && sc == 1 ? 1 : 0) - (model == 7 && sc == 1 ? 1 : 0);
} CLAB_CATCH(CLAB_ENOMEM)

int clab_kfold(int n, int k, unsigned int seed, int *fold, int *iwork) CLAB_TRY {
  if (n < 1 || k < 1 || k > n) return CLAB_EARG;
  kutil::rng g(seed);
  deal(n, k, g, fold, iwork);
  return CLAB_OK;
} CLAB_CATCH(CLAB_ENOMEM)

std::int64_t clab_stksz(int n, int p, int nt, const clab_lrn *l, std::int64_t *niw) CLAB_TRY {
  // sizes clab_stack() refuses need no workspace; the sum is not formed in
  // a long, which is 32 bits on Windows and in WebAssembly
  if (n < 0 || nt < 0 || nt > 2147483647 - n) {
    *niw = 0;
    return 0;
  }
  const std::int64_t nn = static_cast<std::int64_t>(n) + nt;
  *niw = 2 * nn + liw(*l, static_cast<int>(nn), p);
  return nn * (p + 3) + lw(*l, static_cast<int>(nn), p);
} CLAB_CATCH(-1)

int clab_stack(const double *x, int n, int p, const double *y, int fam,
               const clab_lrn *l, const int *fold, const double *xt, int nt,
               double *oof, double *risk, double *wt, double *pred,
               double *work, int *iwork) CLAB_TRY {
  return clab_stackw(x, n, p, y, nullptr, fam, l, fold, xt, nt, oof, risk, wt, pred, work, iwork);
} CLAB_CATCH(CLAB_ENOMEM)

int clab_stackw(const double *x, int n, int p, const double *y, const double *cw, int fam,
                const clab_lrn *l, const int *fold, const double *xt, int nt,
                double *oof, double *risk, double *wt, double *pred,
                double *work, int *iwork) CLAB_TRY {
  if (n < 2 || p < 1 || nt < 0 || (fam != 0 && fam != 1) || l->kind != 3) return CLAB_EARG;
  // n >= 2 and nt >= 0 here: the sum is tested without forming it (long is
  // 32 bits on Windows and in WebAssembly)
  if (nt > 2147483647 - n) return CLAB_EARG;
  const int rc = lok(*l, true);
  if (rc != CLAB_OK) return rc;
  for (int i = 0; i < n; ++i) {
    if (fold[i] < 0 || fold[i] >= l->nstk) return CLAB_EARG;
    if (!std::isfinite(y[i]) || (fam == 1 && y[i] != 0.0 && y[i] != 1.0)) return CLAB_EDOM;
    if (cw != nullptr && !(std::isfinite(cw[i]) && cw[i] > 0.0)) return CLAB_EDOM;
  }
  const int N = n + nt;
  double *xa = work, *ya = xa + static_cast<std::int64_t>(N) * p, *out = ya + N, *wa = out + N,
         *w = wa + N;
  // the weights of the rows of xa: those of x, then 1 for the rows to
  // predict (never read)
  for (int i = 0; cw != nullptr && i < N; ++i) wa[i] = i < n ? cw[i] : 1.0;
  for (int j = 0; j < p; ++j) {
    for (int i = 0; i < n; ++i) xa[static_cast<std::int64_t>(j) * N + i] = x[static_cast<std::int64_t>(j) * n + i];
    for (int i = 0; i < nt; ++i) {
      xa[static_cast<std::int64_t>(j) * N + n + i] = xt[static_cast<std::int64_t>(j) * nt + i];
    }
  }
  for (std::int64_t q = 0; q < static_cast<std::int64_t>(N) * p; ++q) {
    if (!std::isfinite(xa[q])) return CLAB_EDOM;
  }
  for (int i = 0; i < N; ++i) ya[i] = i < n ? y[i] : 0.0;
  int *tr = iwork, *te = tr + N;
  for (int i = 0; i < n; ++i) tr[i] = i;
  for (int i = 0; i < nt; ++i) te[i] = n + i;
  const int r2 = sfit(*l, fam, xa, N, p, ya, tr, n, te, nt, fold, l->seed, out, w, te + nt,
                      risk, wt, cw != nullptr ? wa : nullptr);
  if (r2 != CLAB_OK) return r2;
  for (int j = 0; j < l->nsub; ++j) {
    for (int i = 0; i < n; ++i) oof[static_cast<std::int64_t>(j) * n + i] = w[static_cast<std::int64_t>(j) * N + i];
  }
  for (int i = 0; i < nt; ++i) pred[i] = out[n + i];
  return CLAB_OK;
} CLAB_CATCH(CLAB_ENOMEM)


std::int64_t clab_ulcsz(int n, int p, const clab_lrn *ly, const clab_lrn *ld, const clab_lrn *lt,
                        std::int64_t *niw) CLAB_TRY {
  std::int64_t a = 0, b = 0;
  for (const clab_lrn *l : {ly, ld, lt}) {
    const std::int64_t u = lw(*l, n, p), v = liw(*l, n, p);
    a = u > a ? u : a;
    b = v > b ? v : b;
  }
  *niw = std::int64_t{2} * n + b;
  return a;
}
CLAB_CATCH(-1)

int clab_ulcate(const double *x, int n, int p, const double *y, const double *d, const int *fold, int nf,
                const clab_lrn *ly, const clab_lrn *ld, const clab_lrn *lt, double clip, int fit, double *pred,
                double *u, double *tau, double *work, int *iwork) CLAB_TRY {
  if (n < 2 || p < 1 || nf < 2 || nf > n || fit < 0 || fit > 3) return CLAB_EARG;
  const bool oof = (fit & 2) != 0;
  fit &= 1;
  for (int i = 0; i < n; ++i) {
    if (fold[i] < 0 || fold[i] >= nf) return CLAB_EARG;
    if (d[i] != 0.0 && d[i] != 1.0) return CLAB_EDOM;
  }
  for (const clab_lrn *l : {ly, ld, lt}) {
    const int rc = lok(*l, true);
    if (rc != CLAB_OK) return rc;
  }
  if (!(clip > 0.0 && clip < 0.5)) return CLAB_EDOM;
  int *tr = iwork, *te = tr + n, *liwk = te + n;
  // the outcome and the propensity, each fold predicted by the learners
  // fitted on the others
  for (int j = 0; fit && j < 2; ++j) {
    const clab_lrn &l = j == 0 ? *ly : *ld;
    for (int f = 0; f < nf; ++f) {
      int mt = 0, me = 0;
      for (int i = 0; i < n; ++i) {
        if (fold[i] == f) {
          te[me++] = i;
        } else {
          tr[mt++] = i;
        }
      }
      const unsigned int sd = l.seed + 7919U * static_cast<unsigned int>(j * 8 + f);
      const int rc = nfit(l, j, x, n, p, j == 0 ? y : d, tr, mt, te, me, sd, pred + static_cast<std::int64_t>(j) * n,
                          work, liwk);
      if (rc != CLAB_OK) return rc;
    }
  }
  // the pseudo-outcome (y - m) / (d - e), its denominator kept clip from 0
  for (int i = 0; i < n; ++i) {
    double r = d[i] - pred[n + i];
    if (!std::isfinite(r) || !std::isfinite(pred[i])) return CLAB_EDOM;
    if (std::fabs(r) < clip) r = r >= 0 ? clip : -clip;
    u[i] = (y[i] - pred[i]) / r;
  }
  if (oof) {
    // tau of each fold from lt fitted to u on the other folds
    for (int f = 0; f < nf; ++f) {
      int mt = 0, me = 0;
      for (int i = 0; i < n; ++i) {
        if (fold[i] == f) {
          te[me++] = i;
        } else {
          tr[mt++] = i;
        }
      }
      const unsigned int sd = lt->seed + 7919U * static_cast<unsigned int>(16 + f);
      const int rc = nfit(*lt, 0, x, n, p, u, tr, mt, te, me, sd, tau, work, liwk);
      if (rc != CLAB_OK) return rc;
    }
  } else {
    for (int i = 0; i < n; ++i) tr[i] = i;
    const int rc = nfit(*lt, 0, x, n, p, u, tr, n, tr, n, lt->seed, tau, work, liwk);
    if (rc != CLAB_OK) return rc;
  }
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(tau[i])) return CLAB_EDOM;
  }
  return CLAB_OK;
}
CLAB_CATCH(CLAB_ENOMEM)

}  // extern "C"
