// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, learning: Bayesian additive regression trees (Chipman,
// George and McCulloch 2010, doi:10.1214/09-AOAS285) for a numeric outcome
// and, through latent normals (Albert and Chib 1993), for two classes.
// Bayesian backfitting: each tree in turn gets a birth or death proposal
// (or, with pchg and pswp, a change or swap proposal: Chipman, George and
// McCulloch 1998, doi:10.1080/01621459.1998.10473750) accepted by
// Metropolis-Hastings on the leaf parameters integrated out,
// then its leaf means drawn; then sigma^2 (numeric) or the latent values
// (classes). Every draw from kutil::rng.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "crimlab.h"
#include "kutil.h"
#include "lrn.h"

namespace lrx {

namespace {

double nrm(kutil::rng &g) {
  // Marsaglia's polar method, one of the pair kept
  double u, v, s;
  do {
    u = 2.0 * g.unif() - 1.0;
    v = 2.0 * g.unif() - 1.0;
    s = u * u + v * v;
  } while (s >= 1.0 || s == 0.0);
  return u * std::sqrt(-2.0 * std::log(s) / s);
}

// Gamma(a, 1) by Marsaglia and Tsang (2000); a < 1 by the boost u^(1/a)
double gam(kutil::rng &g, double a) {
  if (a < 1.0) return gam(g, a + 1.0) * std::pow(1.0 - g.unif(), 1.0 / a);
  const double d = a - 1.0 / 3.0, c = 1.0 / std::sqrt(9.0 * d);
  for (;;) {
    double z, v;
    do {
      z = nrm(g);
      v = 1.0 + c * z;
    } while (v <= 0.0);
    v = v * v * v;
    const double u = 1.0 - g.unif();
    if (std::log(u) < 0.5 * z * z + d - d * v + d * std::log(v)) return d * v;
  }
}

// N(0, 1) restricted to (a, inf): normal rejection for a <= 0.45, else the
// exponential rejection of Robert (1995)
double tnrm(kutil::rng &g, double a) {
  if (a <= 0.45) {
    for (;;) {
      const double z = nrm(g);
      if (z > a) return z;
    }
  }
  const double al = 0.5 * (a + std::sqrt(a * a + 4.0));
  for (;;) {
    const double z = a - std::log(1.0 - g.unif()) / al;
    if (std::log(1.0 - g.unif()) <= -0.5 * (z - al) * (z - al)) return z;
  }
}

struct Nd {
  int v = -1, c = 0, l = -1, r = -1, par = -1, dep = 0;
  double mu = 0.0;
};

struct Bart {
  const BartIn &in;
  std::vector<std::vector<double>> cut;  // the cut points of each column
  std::vector<std::vector<Nd>> tr;
  std::vector<int> at, bot, nog;
  double tau = 0.0;

  explicit Bart(const BartIn &i) : in(i) {}

  int leaf(const std::vector<Nd> &t, const double *x, std::int64_t ld, int i) const {
    int k = 0;
    while (t[k].v >= 0) k = x[t[k].v * ld + i] <= cut[t[k].v][t[k].c] ? t[k].l : t[k].r;
    return k;
  }
  // the cut indices still open to column v at node k
  void rng(const std::vector<Nd> &t, int k, int v, int &lo, int &hi) const {
    lo = 0;
    hi = static_cast<int>(cut[v].size()) - 1;
    for (int q = k; t[q].par >= 0; q = t[q].par) {
      const Nd &p = t[t[q].par];
      if (p.v != v) continue;
      if (p.l == q) hi = std::min(hi, p.c - 1);
      else lo = std::max(lo, p.c + 1);
    }
  }
  int nvar(const std::vector<Nd> &t, int k) const {
    int m = 0, lo, hi;
    for (int v = 0; v < in.p; ++v) {
      rng(t, k, v, lo, hi);
      m += lo <= hi;
    }
    return m;
  }
  void lists(const std::vector<Nd> &t, int &ngood) {
    bot.clear();
    nog.clear();
    ngood = 0;
    for (int k = 0; k < static_cast<int>(t.size()); ++k) {
      if (t[k].par == -2) continue;  // removed
      if (t[k].v < 0) {
        bot.push_back(k);
        ngood += nvar(t, k) > 0;
      } else if (t[t[k].l].v < 0 && t[t[k].r].v < 0) {
        nog.push_back(k);
      }
    }
  }
  double pg(int d) const { return in.base * std::pow(1.0 + d, -in.power); }
  // the log prior of the rules in the subtree of k (each: 1 / (columns open
  // at its node x cuts open to its column)); -inf when one is out of range
  double lpr(const std::vector<Nd> &t, int k) const {
    double s = 0.0;
    std::vector<int> st{k};
    while (!st.empty()) {
      const int q = st.back();
      st.pop_back();
      if (t[q].v < 0) continue;
      int lo, hi;
      rng(t, q, t[q].v, lo, hi);
      const int nv = nvar(t, q);
      if (t[q].c < lo || t[q].c > hi || nv < 1) return -HUGE_VAL;
      s -= std::log(static_cast<double>(nv)) + std::log(hi - lo + 1.0);
      st.push_back(t[q].l);
      st.push_back(t[q].r);
    }
    return s;
  }
  // the integrated log likelihood of the residuals r over the leaves of t;
  // false when a leaf holds no row of positive weight
  bool lik(const std::vector<Nd> &t, const std::vector<double> &r, double s2, double t2, double &L) const {
    std::vector<double> W(t.size(), 0.0), S(t.size(), 0.0);
    for (int i = 0; i < in.n; ++i) {
      if (!(in.w[i] > 0.0)) continue;
      const int q = leaf(t, in.x, in.n, i);
      W[q] += in.w[i];
      S[q] += in.w[i] * r[i];
    }
    L = 0.0;
    for (std::size_t q = 0; q < t.size(); ++q) {
      if (t[q].par == -2 || t[q].v >= 0) continue;
      if (!(W[q] > 0.0)) return false;
      L += ll(W[q], S[q], s2, t2);
    }
    return true;
  }
  static double ll(double W, double S, double s2, double t2) {
    return 0.5 * std::log(s2 / (s2 + t2 * W)) + t2 * S * S / (2.0 * s2 * (s2 + t2 * W));
  }
};

}  // namespace

int bartfx(const BartIn &in, BartOut &o) {
  const int n = in.n, p = in.p, m = in.ntree;
  if (n < 2 || p < 1 || m < 1 || in.ndpost < 1 || in.nskip < 0 || in.numcut < 1 || !(in.base > 0.0 && in.base < 1.0) ||
      !(in.power >= 0.0) || !(in.k > 0.0) || !(in.nu > 0.0) || !(in.q > 0.0 && in.q < 1.0) || in.nt < 0) {
    return CLAB_EARG;
  }
  Bart B(in);
  // cut points: the midpoints of the distinct values when there are at
  // most numcut + 1 of them, else numcut evenly spaced over the range
  B.cut.resize(static_cast<std::size_t>(p));
  for (int j = 0; j < p; ++j) {
    std::vector<double> u(in.x + static_cast<std::int64_t>(j) * n, in.x + static_cast<std::int64_t>(j + 1) * n);
    std::sort(u.begin(), u.end());
    u.erase(std::unique(u.begin(), u.end()), u.end());
    const int du = static_cast<int>(u.size());
    if (du <= in.numcut + 1) {
      for (int q = 0; q + 1 < du; ++q) B.cut[j].push_back(u[q] + 0.5 * (u[q + 1] - u[q]));
    } else {
      for (int q = 1; q <= in.numcut; ++q) B.cut[j].push_back(u[0] + q * (u[du - 1] - u[0]) / (in.numcut + 1));
    }
    if (B.cut[j].empty()) B.cut[j].push_back(u[0]);  // never chosen: rng() leaves it open, but all rows go left
  }
  // the outcome: numbers scaled to [-0.5, 0.5]; classes by latent z
  std::vector<double> yz(static_cast<std::size_t>(n)), sw;
  double ymin = HUGE_VAL, ymax = -HUGE_VAL, off = 0.0, s2 = 1.0, lam = 0.0;
  int npos = 0;
  for (int i = 0; i < n; ++i) {
    if (!(in.w[i] > 0.0)) continue;
    ++npos;
    ymin = std::fmin(ymin, in.y[i]);
    ymax = std::fmax(ymax, in.y[i]);
  }
  if (npos < 2) return CLAB_EARG;
  const double sc = ymax - ymin;
  if (in.bin) {
    double s = 0.0, W = 0.0;
    for (int i = 0; i < n; ++i) {
      s += in.w[i] * in.y[i];
      W += in.w[i];
    }
    off = clab_qnorm(s / W);
    B.tau = 3.0 / (in.k * std::sqrt(static_cast<double>(m)));
    for (int i = 0; i < n; ++i) yz[i] = in.y[i] > 0.5 ? 1.0 : -1.0;
  } else {
    if (!(sc > 0.0) || !(in.sigest > 0.0)) return CLAB_EDOM;
    for (int i = 0; i < n; ++i) yz[i] = (in.y[i] - ymin) / sc - 0.5;
    B.tau = 0.5 / (in.k * std::sqrt(static_cast<double>(m)));
    s2 = (in.sigest / sc) * (in.sigest / sc);
    lam = s2 * clab_qchisq(1.0 - in.q, in.nu, 1) / in.nu;
  }
  const double t2 = B.tau * B.tau;
  B.tr.assign(static_cast<std::size_t>(m), std::vector<Nd>(1));
  std::vector<double> fit(static_cast<std::size_t>(n), 0.0), r(static_cast<std::size_t>(n)), z(yz);
  std::vector<int> lf(static_cast<std::size_t>(n));
  std::vector<double> W, S;
  const int nit = in.nskip + in.ndpost;
  o = BartOut();
  o.ftr.reserve(static_cast<std::size_t>(in.ndpost) * n);
  o.fte.reserve(static_cast<std::size_t>(in.ndpost) * in.nt);
  o.acc = 0;
  kutil::rng g(static_cast<std::uint64_t>(in.seed) * 1000003ULL + 17ULL);
  for (int it = 0; it < nit; ++it) {
    if (kutil::stop(static_cast<double>(n) * m * 4)) return CLAB_EINTR;
    if (in.bin) {
      // the latent values: z_i ~ N(off + fit_i, 1 / w_i) on the side of y_i
      for (int i = 0; i < n; ++i) {
        if (!(in.w[i] > 0.0)) continue;
        const double mu = off + fit[i], sd = 1.0 / std::sqrt(in.w[i]);
        z[i] = yz[i] > 0.0 ? mu + sd * tnrm(g, -mu / sd) : mu - sd * tnrm(g, mu / sd);
      }
    }
    for (int t = 0; t < m; ++t) {
      std::vector<Nd> &T = B.tr[t];
      // the partial residual of tree t
      for (int i = 0; i < n; ++i) {
        lf[i] = B.leaf(T, in.x, n, i);
        const double old = T[lf[i]].mu;
        fit[i] -= old;
        r[i] = (in.bin ? z[i] - off : z[i]) - fit[i];
      }
      int ngood = 0;
      B.lists(T, ngood);
      const double pb = ngood == 0 ? 0.0 : (B.bot.size() == 1 ? 1.0 : 0.5);
      const double pm = in.pchg + in.pswp;
      const double um = pm > 0.0 ? g.unif() : 1.0;
      if (um < pm) {
        // change the rule of an internal node, or swap the rules of an
        // internal node and an internal child; a move impossible in this
        // tree leaves it as it is
        std::vector<int> inn, pc;
        for (int q = 0; q < static_cast<int>(T.size()); ++q) {
          if (T[q].par == -2 || T[q].v < 0) continue;
          inn.push_back(q);
          if (T[q].par >= 0) pc.push_back(q);
        }
        const bool chg = um < in.pchg;
        if (chg ? !inn.empty() : !pc.empty()) {
          std::vector<Nd> T2 = T;
          int k;
          double lq = 0.0;
          if (chg) {
            k = inn[g.below(static_cast<int>(inn.size()))];
            std::vector<int> vs;
            int lo, hi;
            for (int v = 0; v < p; ++v) {
              B.rng(T, k, v, lo, hi);
              if (lo <= hi) vs.push_back(v);
            }
            B.rng(T, k, T[k].v, lo, hi);
            const double nold = hi - lo + 1.0;
            const int v = vs[g.below(static_cast<int>(vs.size()))];
            B.rng(T, k, v, lo, hi);
            T2[k].v = v;
            T2[k].c = lo + g.below(hi - lo + 1);
            // the proposal ratio q(old | new) / q(new | old)
            lq = std::log(hi - lo + 1.0) - std::log(nold);
          } else {
            const int ch = pc[g.below(static_cast<int>(pc.size()))];
            k = T[ch].par;
            std::swap(T2[k].v, T2[ch].v);
            std::swap(T2[k].c, T2[ch].c);
          }
          double L1 = 0.0, L2 = 0.0;
          const double lp2 = B.lpr(T2, k);
          if (std::isfinite(lp2) && B.lik(T2, r, s2, t2, L2) && B.lik(T, r, s2, t2, L1) &&
              std::log(1.0 - g.unif()) < L2 - L1 + lp2 - B.lpr(T, k) + lq) {
            T = T2;
            ++o.acc;
          }
        }
      } else if (g.unif() < pb) {
        // birth at a leaf of positive choice among the good ones
        std::vector<int> gd;
        for (int k : B.bot) {
          if (B.nvar(T, k) > 0) gd.push_back(k);
        }
        const int k = gd[g.below(static_cast<int>(gd.size()))];
        std::vector<int> vs;
        int lo, hi;
        for (int v = 0; v < p; ++v) {
          B.rng(T, k, v, lo, hi);
          if (lo <= hi) vs.push_back(v);
        }
        const int v = vs[g.below(static_cast<int>(vs.size()))];
        B.rng(T, k, v, lo, hi);
        const int c = lo + g.below(hi - lo + 1);
        double Wl = 0, Sl = 0, Wr = 0, Sr = 0;
        for (int i = 0; i < n; ++i) {
          if (lf[i] != k || !(in.w[i] > 0.0)) continue;
          if (in.x[static_cast<std::int64_t>(v) * n + i] <= B.cut[v][c]) {
            Wl += in.w[i];
            Sl += in.w[i] * r[i];
          } else {
            Wr += in.w[i];
            Sr += in.w[i] * r[i];
          }
        }
        if (Wl > 0.0 && Wr > 0.0) {
          const int d = T[k].dep;
          // the new tree: the nog nodes lose k's parent if it was one
          const int par = T[k].par;
          int nnog = static_cast<int>(B.nog.size()) + 1;
          if (par >= 0 && std::find(B.nog.begin(), B.nog.end(), par) != B.nog.end()) --nnog;
          // P(birth) at the new tree: 0.5 when it has a good leaf, else 0
          std::vector<Nd> T2 = T;
          Nd L, R;
          L.par = R.par = k;
          L.dep = R.dep = d + 1;
          T2[k].v = v;
          T2[k].c = c;
          T2[k].l = static_cast<int>(T2.size());
          T2[k].r = T2[k].l + 1;
          T2.push_back(L);
          T2.push_back(R);
          int ng2 = 0;
          std::vector<int> b0 = B.bot, n0 = B.nog;
          B.lists(T2, ng2);
          B.bot = b0;
          B.nog = n0;
          const double pdeath2 = ng2 > 0 ? 0.5 : 1.0;
          const double la = std::log(B.pg(d)) + 2.0 * std::log(1.0 - B.pg(d + 1)) - std::log(1.0 - B.pg(d)) +
                            std::log(pdeath2 / nnog) - std::log(pb / static_cast<double>(gd.size())) +
                            Bart::ll(Wl, Sl, s2, t2) + Bart::ll(Wr, Sr, s2, t2) - Bart::ll(Wl + Wr, Sl + Sr, s2, t2);
          if (std::log(1.0 - g.unif()) < la) {
            T = T2;
            ++o.acc;
          }
        }
      } else if (!B.nog.empty()) {
        // death at a node whose children are both leaves
        const int k = B.nog[g.below(static_cast<int>(B.nog.size()))];
        const int l = T[k].l, rr = T[k].r, d = T[k].dep;
        double Wl = 0, Sl = 0, Wr = 0, Sr = 0;
        for (int i = 0; i < n; ++i) {
          if (!(in.w[i] > 0.0)) continue;
          if (lf[i] == l) {
            Wl += in.w[i];
            Sl += in.w[i] * r[i];
          } else if (lf[i] == rr) {
            Wr += in.w[i];
            Sr += in.w[i] * r[i];
          }
        }
        std::vector<Nd> T2 = T;
        T2[k].v = -1;
        T2[k].l = T2[k].r = -1;
        T2[l].par = T2[rr].par = -2;
        int ng2 = 0;
        B.lists(T2, ng2);
        const double pb2 = ng2 == 0 ? 0.0 : (B.bot.size() == 1 ? 1.0 : 0.5);
        const double pd = 1.0 - pb;
        int nnog = 0;
        {
          int ngx = 0;
          B.lists(T, ngx);
          nnog = static_cast<int>(B.nog.size());
        }
        const double lb = -(std::log(B.pg(d)) + 2.0 * std::log(1.0 - B.pg(d + 1)) - std::log(1.0 - B.pg(d))) +
                          std::log(pb2 / ng2) - std::log(pd / nnog) + Bart::ll(Wl + Wr, Sl + Sr, s2, t2) -
                          Bart::ll(Wl, Sl, s2, t2) - Bart::ll(Wr, Sr, s2, t2);
        if (ng2 > 0 && std::log(1.0 - g.unif()) < lb) {
          // compact: drop the two children
          std::vector<Nd> T3;
          std::vector<int> map(T2.size(), -1);
          for (std::size_t q = 0; q < T2.size(); ++q) {
            if (T2[q].par == -2) continue;
            map[q] = static_cast<int>(T3.size());
            T3.push_back(T2[q]);
          }
          for (Nd &e : T3) {
            if (e.par >= 0) e.par = map[e.par];
            if (e.l >= 0) e.l = map[e.l];
            if (e.r >= 0) e.r = map[e.r];
          }
          T = T3;
          ++o.acc;
        }
      }
      // the leaf means
      const int nn = static_cast<int>(T.size());
      W.assign(static_cast<std::size_t>(nn), 0.0);
      S.assign(static_cast<std::size_t>(nn), 0.0);
      for (int i = 0; i < n; ++i) {
        lf[i] = B.leaf(T, in.x, n, i);
        if (!(in.w[i] > 0.0)) continue;
        W[lf[i]] += in.w[i];
        S[lf[i]] += in.w[i] * r[i];
      }
      for (int q = 0; q < nn; ++q) {
        if (T[q].v >= 0) continue;
        const double pr = W[q] / s2 + 1.0 / t2;
        T[q].mu = S[q] / s2 / pr + nrm(g) / std::sqrt(pr);
      }
      for (int i = 0; i < n; ++i) fit[i] += T[lf[i]].mu;
    }
    if (!in.bin) {
      double ss = 0.0;
      for (int i = 0; i < n; ++i) {
        if (in.w[i] > 0.0) ss += in.w[i] * (yz[i] - fit[i]) * (yz[i] - fit[i]);
      }
      s2 = 0.5 * (in.nu * lam + ss) / gam(g, 0.5 * (in.nu + npos));
    }
    if (it < in.nskip) continue;
    // a kept draw, on the scale of y (numbers) or of the probit (classes)
    for (int i = 0; i < n; ++i) o.ftr.push_back(in.bin ? off + fit[i] : (fit[i] + 0.5) * sc + ymin);
    for (int i = 0; i < in.nt; ++i) {
      double f = 0.0;
      for (const std::vector<Nd> &T : B.tr) f += T[B.leaf(T, in.xt, in.nt, i)].mu;
      o.fte.push_back(in.bin ? off + f : (f + 0.5) * sc + ymin);
    }
    o.sig.push_back(in.bin ? 1.0 : std::sqrt(s2) * sc);
    // the splits on each column in this draw (variable inclusion)
    const std::size_t v0 = o.vcnt.size();
    o.vcnt.resize(v0 + static_cast<std::size_t>(p), 0.0);
    for (const std::vector<Nd> &T : B.tr) {
      for (const Nd &e : T) {
        if (e.par != -2 && e.v >= 0) o.vcnt[v0 + static_cast<std::size_t>(e.v)] += 1.0;
      }
    }
  }
  o.off = off;
  return CLAB_OK;
}

}  // namespace lrx
