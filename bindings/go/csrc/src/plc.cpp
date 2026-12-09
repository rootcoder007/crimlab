// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// plncar(): Poisson-lognormal regression with an intrinsic CAR area effect
// by MCMC (Levine 2015, CrimeStat IV ch. 17-19; Lord, Qin and Geedipally
// 2021 ch. 7, 9; Besag, York and Mollie 1991): y_i ~ Poisson(E_i mu_i),
// log mu_i = x_i'b + phi_i + e_i, e_i ~ N(0, 1 / tau_e), phi ~ ICAR(tau_p).
// Metropolis steps (random walk, step sizes tuned during the burn-in to
// an acceptance near 0.44) for b, e and phi; Gibbs steps for tau_e and
// tau_p (gamma priors); phi centred to sum 0 in each connected component.
#include <algorithm>
#include <cmath>
#include <limits>

#include "kutil.h"
#include "sp4.h"

namespace svk {

namespace {

using sp4::z;

struct Pl {
  int n = 0, p = 0;
  std::vector<double> y, lo;  // counts, log exposure
  Mat X;
  std::vector<std::vector<int>> nb;
  // the log likelihood of area i at linear predictor eta
  double ll(int i, double eta) const { return y[z(i)] * eta - std::exp(lo[z(i)] + eta); }
};

void tune(std::vector<double> &s, std::vector<int> &acc, int nt) {
  for (std::size_t k = 0; k < s.size(); ++k) {
    const double r = static_cast<double>(acc[k]) / nt;
    s[k] *= r > 0.44 ? 1.2 : 0.83;
    acc[k] = 0;
  }
}

// connected components of the neighbour graph (labels from 0)
int comps(const std::vector<std::vector<int>> &nb, std::vector<int> &cp) {
  const int n = static_cast<int>(nb.size());
  cp.assign(z(n), -1);
  int k = 0;
  std::vector<int> st;
  for (int s = 0; s < n; ++s) {
    if (cp[z(s)] >= 0) continue;
    cp[z(s)] = k;
    st.push_back(s);
    while (!st.empty()) {
      const int i = st.back();
      st.pop_back();
      for (int j : nb[z(i)]) {
        if (cp[z(j)] < 0) {
          cp[z(j)] = k;
          st.push_back(j);
        }
      }
    }
    ++k;
  }
  return k;
}

}  // namespace

bool k_plncar(const Node &a, Node &out, std::string &err) {
  Pl m;
  std::vector<double> ex;
  Mat W;
  if (!getv(a, "y", m.y, err) || !getm(a, "x", m.X, err, false, true) || !getv(a, "e", ex, err, false, true) ||
      !getm(a, "w", W, err)) {
    return false;
  }
  // x left out (the command line; R passes a matrix of no columns): no covariates
  if (m.X.r == 0 && m.X.c == 0) m.X = Mat(static_cast<int>(m.y.size()), 0);
  const int n = static_cast<int>(m.y.size()), p = m.X.c;
  m.n = n;
  m.p = p;
  int ns = 0, nb = 0, th = 0, sd = 0;
  double a0 = 0, b0 = 0, lev = 0;
  if (!geti(a, "nsamp", ns, err, 1) || !geti(a, "burn", nb, err, 0) || !geti(a, "thin", th, err, 1) ||
      !geti(a, "seed", sd, err, -2147483647) || !getd(a, "a0", a0, err, 0, HUGE_VAL) ||
      !getd(a, "b0", b0, err, 0, HUGE_VAL) || !getd(a, "level", lev, err, 0, 1)) {
    return false;
  }
  if (!(a0 > 0 && b0 > 0) || !(lev > 0 && lev < 1)) {
    err = "`a0` and `b0` must be positive and `level` strictly between 0 and 1.";
    return false;
  }
  if (n < 3 || m.X.r != n || W.r != n || W.c != n) {
    err = msg("`x` must have one row and `w` one row and column per count (at least 3), %d.", n);
    return false;
  }
  for (double v : m.y) {
    if (v < 0 || v != std::floor(v)) {
      err = "`y` must hold whole counts from 0.";
      return false;
    }
  }
  for (int i = 0; i < n; ++i) {
    if (m.X(i, 0) != 1) {
      err = "the first column of `x` must be the intercept (all 1).";
      return false;
    }
  }
  if (ex.empty()) ex.assign(z(n), 1.0);
  if (static_cast<int>(ex.size()) != n) {
    err = msg("`e` must have one exposure per count, %d.", n);
    return false;
  }
  double sy = 0, se = 0;
  for (int i = 0; i < n; ++i) {
    if (!(ex[z(i)] > 0)) {
      err = "`e` must hold positive exposures.";
      return false;
    }
    m.lo.push_back(std::log(ex[z(i)]));
    sy += m.y[z(i)];
    se += ex[z(i)];
  }
  m.nb.resize(z(n));
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) {
      if (W(i, j) != W(j, i)) {
        err = "`w` must be symmetric.";
        return false;
      }
      if (i != j && W(i, j) != 0) m.nb[z(i)].push_back(j);
    }
    if (m.nb[z(i)].empty()) {
      err = msg("area %d has no neighbour: the intrinsic CAR needs every area joined.", i + 1);
      return false;
    }
  }
  std::vector<int> cp;
  if (comps(m.nb, cp) > 1) {
    err = "the neighbour graph must be connected (one intercept per component is not offered).";
    return false;
  }
  if (!cap(static_cast<double>(ns) * (n + p + 2), kutil::maxcell, "`nsamp` times the parameters", err)) return false;
  // state
  std::vector<double> b(z(p), 0.0), ph(z(n), 0.0), e(z(n), 0.0), eta(z(n));
  b[0] = std::log((sy + 0.5) / se);
  double te = 1, tp = 1;
  std::vector<double> sb(z(p), 0.1), sv(z(2 * n), 0.5);
  std::vector<int> ab(z(p), 0), av(z(2 * n), 0), tab(z(p), 0), tav(z(2 * n), 0);
  auto lin = [&](int i) {
    double s = ph[z(i)] + e[z(i)];
    for (int j = 0; j < p; ++j) s += m.X(i, j) * b[z(j)];
    return s;
  };
  for (int i = 0; i < n; ++i) eta[z(i)] = lin(i);
  rng r(sd);
  const int nk = ns;
  std::vector<double> dB(z(nk) * z(p)), dT(z(nk) * 2), dR(z(nk) * z(n)), dD(z(nk)), em(z(n), 0.0);
  int kept = 0;
  const long tot = static_cast<long>(nb) + static_cast<long>(ns) * th;
  std::vector<double> en(z(n));
  for (long t = 1; t <= tot; ++t) {
    for (int j = 0; j < p; ++j) {
      const double d = sb[z(j)] * r.norm();
      double dl = 0;
      for (int i = 0; i < n; ++i) {
        en[z(i)] = eta[z(i)] + m.X(i, j) * d;
        dl += m.ll(i, en[z(i)]) - m.ll(i, eta[z(i)]);
      }
      if (std::log(r.unif()) < dl) {
        b[z(j)] += d;
        eta = en;
        ++ab[z(j)];
        ++tab[z(j)];
      }
    }
    for (int i = 0; i < n; ++i) {
      // the iid lognormal effect
      double d = sv[z(i)] * r.norm(), en1 = eta[z(i)] + d, nv = e[z(i)] + d;
      double dl = m.ll(i, en1) - m.ll(i, eta[z(i)]) - 0.5 * te * (nv * nv - e[z(i)] * e[z(i)]);
      if (std::log(r.unif()) < dl) {
        e[z(i)] = nv;
        eta[z(i)] = en1;
        ++av[z(i)];
        ++tav[z(i)];
      }
      // the CAR effect: prior N(mean of neighbours, 1 / (tau_p m_i))
      double mb = 0;
      for (int k : m.nb[z(i)]) mb += ph[z(k)];
      const double mi = static_cast<double>(m.nb[z(i)].size());
      mb /= mi;
      d = sv[z(n + i)] * r.norm();
      en1 = eta[z(i)] + d;
      nv = ph[z(i)] + d;
      dl = m.ll(i, en1) - m.ll(i, eta[z(i)]) -
           0.5 * tp * mi * ((nv - mb) * (nv - mb) - (ph[z(i)] - mb) * (ph[z(i)] - mb));
      if (std::log(r.unif()) < dl) {
        ph[z(i)] = nv;
        eta[z(i)] = en1;
        ++av[z(n + i)];
        ++tav[z(n + i)];
      }
    }
    // centre phi; the intercept takes the mean (eta unchanged)
    double mp = 0;
    for (double v : ph) mp += v;
    mp /= n;
    for (double &v : ph) v -= mp;
    b[0] += mp;
    double se2 = 0, sp2 = 0;
    for (int i = 0; i < n; ++i) {
      se2 += e[z(i)] * e[z(i)];
      for (int k : m.nb[z(i)]) {
        if (k > i) sp2 += (ph[z(i)] - ph[z(k)]) * (ph[z(i)] - ph[z(k)]);
      }
    }
    te = r.gamma(a0 + 0.5 * n, 1.0 / (b0 + 0.5 * se2));
    tp = r.gamma(a0 + 0.5 * (n - 1), 1.0 / (b0 + 0.5 * sp2));
    if (t <= nb && t % 50 == 0) {
      tune(sb, ab, 50);
      tune(sv, av, 50);
    }
    if (t > nb && (t - nb) % th == 0 && kept < nk) {
      double dev = 0;
      for (int i = 0; i < n; ++i) {
        dev -= 2 * (m.ll(i, eta[z(i)]) - std::lgamma(m.y[z(i)] + 1));
        dR[z(kept) * z(n) + z(i)] = std::exp(ph[z(i)] + e[z(i)]);
        em[z(i)] += eta[z(i)];
      }
      for (int j = 0; j < p; ++j) dB[z(kept) * z(p) + z(j)] = b[z(j)];
      dT[z(kept) * 2] = te;
      dT[z(kept) * 2 + 1] = tp;
      dD[z(kept)] = dev;
      ++kept;
    }
  }
  // summaries: mean, sd and the equal-tailed interval of each draw column
  const double ql = (1 - lev) / 2, qh = (1 + lev) / 2;
  auto summ = [&](const std::vector<double> &d, int k, int stride, Node &o) {
    std::vector<double> mn(z(k)), s(z(k)), lo(z(k)), hi(z(k)), col(z(kept));
    for (int j = 0; j < k; ++j) {
      double a1 = 0, a2 = 0;
      for (int q = 0; q < kept; ++q) {
        col[z(q)] = d[z(q) * z(stride) + z(j)];
        a1 += col[z(q)];
      }
      a1 /= kept;
      for (double c : col) a2 += (c - a1) * (c - a1);
      mn[z(j)] = a1;
      s[z(j)] = kept > 1 ? std::sqrt(a2 / (kept - 1)) : 0.0;
      lo[z(j)] = quant(col, ql);
      hi[z(j)] = quant(col, qh);
    }
    o = list();
    o.add("mean", vec(mn));
    o.add("sd", vec(s));
    o.add("lo", vec(lo));
    o.add("hi", vec(hi));
  };
  Node cb, rrn, tn;
  summ(dB, p, p, cb);
  summ(dR, n, n, rrn);
  summ(dT, 2, 2, tn);
  double dbar = 0, dhat = 0;
  for (int q = 0; q < kept; ++q) dbar += dD[z(q)];
  dbar /= kept;
  for (int i = 0; i < n; ++i) dhat -= 2 * (m.ll(i, em[z(i)] / kept) - std::lgamma(m.y[z(i)] + 1));
  Mat DB(kept, p);
  for (int q = 0; q < kept; ++q) {
    for (int j = 0; j < p; ++j) DB(q, j) = dB[z(q) * z(p) + z(j)];
  }
  std::vector<double> acc(z(p + 2 * n));
  for (int j = 0; j < p; ++j) acc[z(j)] = static_cast<double>(tab[z(j)]) / static_cast<double>(tot);
  for (int i = 0; i < 2 * n; ++i) acc[z(p + i)] = static_cast<double>(tav[z(i)]) / static_cast<double>(tot);
  // tables as R gives them: coefficients by term with rr = exp(mean),
  // the area risks, the precisions by name
  std::vector<std::string> tm;
  if (!getnms(a, "nm", p, tm, err)) return false;
  Node cf = list();
  cf.df = true;
  cf.add("term", strs(tm));
  for (std::size_t j = 0; j < cb.l.size(); ++j) cf.add(cb.nm[j].c_str(), cb.l[j]);
  std::vector<double> er = cb.at("mean")->d;
  for (double &v : er) v = std::exp(v);
  cf.add("rr", vec(er));
  rrn.df = true;
  Node tf = list();
  tf.df = true;
  tf.add("par", strs({"tau_e", "tau_phi"}));
  for (std::size_t j = 0; j < tn.l.size(); ++j) tf.add(tn.nm[j].c_str(), tn.l[j]);
  Node dc = vec({dbar + (dbar - dhat), dbar - dhat, dbar});
  dc.nm = {"dic", "pd", "dbar"};
  out.add("coef", std::move(cf));
  out.add("rr", std::move(rrn));
  out.add("tau", std::move(tf));
  out.add("draws", mnode(DB));
  out.add("dic", std::move(dc));
  out.add("acc", vec(acc));
  out.add("nsamp", num(kept));
  return true;
}

}  // namespace svk
