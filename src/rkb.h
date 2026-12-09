// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// More kernels of R functions for .Call(C_clab_r_svk), read into rk.cpp:
// the R front ends check the arguments and keep R's words; the arithmetic
// is R's, in R's order. NA comes in and goes out as NaN.
#ifndef CLAB_RKB_H
#define CLAB_RKB_H

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "crimlab.h"
#include "erk.h"
#include "svk.h"

namespace svk {

// lrverb(): the grade of each ratio lr on scale sc (.lvenf(), .lvnor()
// and .lvjef() of R/lrverb.R, findInterval() counts of the bands).
bool k_lvgrd(const Node &a, Node &out, std::string &) {
  const std::vector<double> &lr = a.at("lr")->d;
  const std::string sc = a.at("sc")->s[0];
  std::vector<double> g(lr.size());
  for (std::size_t i = 0; i < lr.size(); ++i) {
    const double x = lr[i];
    if (std::isnan(x)) {
      g[i] = NAN;
      continue;
    }
    int k = 0;
    if (sc == "enfsi") {
      const double l = std::log10(x), b = std::fabs(l);
      for (double v : {0.0, 1.0, 2.0, 3.0, 4.0, 6.0}) k += v < b;
      if (l < 0) k = -k;
    } else if (sc == "nordgaard") {
      for (double v : {1.0 / 6, 6.0, 100.0, 6000.0, 1e6}) k += v <= x;
      k -= 1;
      if (x < 1.0 / 6) {
        int j = 0;
        for (double v : {-(1.0 / 100), -(1.0 / 6000), -1e-6}) j += v <= -x;
        k = -1 - j;
      }
    } else {
      for (double e : {0.0, 1.0, 2.0, 3.0, 4.0}) k += std::pow(10.0, e / 2) < x;
    }
    g[i] = k;
  }
  out = ivec(g);
  return true;
}

// predict.marsfit(): the basis of z (n x p) from the hinge terms (term,
// sign, knot and variable vi of each) times coef; the product summed as R's
// %*% (in long double where a value is not finite, else in BLAS order).
bool k_mrspr(const Node &a, Node &out, std::string &) {
  const Node *zn = a.at("z");
  const std::vector<double> &z = zn->d, &tm = a.at("term")->d, &sg = a.at("sign")->d, &kn = a.at("knot")->d,
                            &vi = a.at("vi")->d, &cf = a.at("coef")->d;
  const std::size_t n = static_cast<std::size_t>(zn->dim[0]), m = cf.size();
  std::vector<double> b(n * m, 1.0), y(n);
  for (std::size_t q = 0; q < tm.size(); ++q) {
    const std::size_t k = static_cast<std::size_t>(tm[q]) - 1, v = static_cast<std::size_t>(vi[q]) - 1;
    for (std::size_t i = 0; i < n; ++i) {
      const double h = sg[q] * (z[v * n + i] - kn[q]);
      b[k * n + i] *= std::isnan(h) ? NAN : std::fmax(0.0, h);
    }
  }
  bool fin = true;
  for (double e : b) fin = fin && std::isfinite(e);
  for (double e : cf) fin = fin && std::isfinite(e);
  for (std::size_t i = 0; i < n; ++i) {
    long double ls = 0;
    double s = 0;
    for (std::size_t l = 0; l < m; ++l) {
      if (fin) s += cf[l] * b[l * n + i];
      else ls += static_cast<long double>(b[l * n + i]) * cf[l];
    }
    y[i] = fin ? s : static_cast<double>(ls);
  }
  out = vec(y);
  return true;
}

// mean() of R: a long double sum over n, then the correction pass.
double rmean(const std::vector<double> &x) {
  const std::size_t n = x.size();
  long double s = 0;
  for (double e : x) s += e;
  s /= n;
  if (std::isfinite(static_cast<double>(s))) {
    long double t = 0;
    for (double e : x) t += e - s;
    s += t / n;
  }
  return static_cast<double>(s);
}

namespace {

// One fit of mcnnm() (.pqmc1(), .pqfe() and .pqsvt() of R/mcnnm.R) on the
// cells o of y (N x T, column-major), from L and the effects at zero.
struct Mc {
  std::vector<double> l, u, t, fit;
  int rank = 0, iter = 0;
  bool conv = false;
};

// A unit or time with no observed cell takes the mean of the others.
void mcfill(std::vector<double> &v) {
  std::vector<double> f;
  for (double e : v) {
    if (std::isfinite(e)) f.push_back(e);
  }
  const double m = rmean(f);
  for (double &e : v) {
    if (!std::isfinite(e)) e = m;
  }
}

Mc mc1(const std::vector<double> &y, const std::vector<double> &o, int nu, int nt, double lam, double tol,
       int maxit, const Mc *st = nullptr) {
  const std::size_t N = static_cast<std::size_t>(nu), T = static_cast<std::size_t>(nt);
  Mc f;
  if (st) {
    f.l = st->l;
    f.u = st->u;
    f.t = st->t;
  } else {
    f.l.assign(N * T, 0.0);
    f.u.assign(N, 0.0);
    f.t.assign(T, 0.0);
  }
  long double no = 0;
  for (double e : o) no += e;
  const double s = lam * static_cast<double>(no) / 2;
  f.fit.assign(N * T, 0.0);
  for (std::size_t j = 0; j < T; ++j) {
    for (std::size_t i = 0; i < N; ++i) f.fit[j * N + i] = f.l[j * N + i] + (f.u[i] + f.t[j]);
  }
  std::vector<double> a(N * T), nf(N * T);
  while (f.iter < maxit) {
    ++f.iter;
    // .pqfe(y - l, o, t): rowMeans() then colMeans() over the observed cells
    std::vector<double> gu(N), dt(T);
    for (std::size_t i = 0; i < N; ++i) {
      long double sm = 0;
      int c = 0;
      for (std::size_t j = 0; j < T; ++j) {
        const std::size_t e = j * N + i;
        if (o[e] == 0) continue;
        sm += (y[e] - f.l[e]) - f.t[j];
        ++c;
      }
      gu[i] = static_cast<double>(sm / c);
    }
    mcfill(gu);
    for (std::size_t j = 0; j < T; ++j) {
      long double sm = 0;
      int c = 0;
      for (std::size_t i = 0; i < N; ++i) {
        const std::size_t e = j * N + i;
        if (o[e] == 0) continue;
        sm += (y[e] - f.l[e]) - gu[i];
        ++c;
      }
      dt[j] = static_cast<double>(sm / c);
    }
    mcfill(dt);
    f.u = gu;
    f.t = dt;
    for (std::size_t j = 0; j < T; ++j) {
      for (std::size_t i = 0; i < N; ++i) {
        const std::size_t e = j * N + i;
        a[e] = o[e] != 0 ? y[e] - (f.u[i] + f.t[j]) : f.l[e];
      }
    }
    // .pqsvt(a, s): the singular values soft-thresholded
    Mat m(nu, nt), uu, vv;
    m.v = a;
    std::vector<double> d;
    svd(m, uu, d, vv);
    f.l.assign(N * T, 0.0);
    f.rank = 0;
    for (std::size_t k = 0; k < d.size(); ++k) {
      const double e = std::fmax(d[k] - s, 0.0);
      if (!(e > 0)) continue;
      ++f.rank;
      for (int j = 0; j < nt; ++j) {
        for (int i = 0; i < nu; ++i) f.l[j * N + i] += uu(i, static_cast<int>(k)) * (e * vv(j, static_cast<int>(k)));
      }
    }
    long double dn = 0, fn = 0;
    for (std::size_t j = 0; j < T; ++j) {
      for (std::size_t i = 0; i < N; ++i) {
        const std::size_t e = j * N + i;
        nf[e] = f.l[e] + (f.u[i] + f.t[j]);
        dn += static_cast<long double>(nf[e] - f.fit[e]) * (nf[e] - f.fit[e]);
        fn += static_cast<long double>(nf[e]) * nf[e];
      }
    }
    f.fit = nf;
    if (std::sqrt(static_cast<double>(dn)) / std::fmax(1.0, std::sqrt(static_cast<double>(fn))) < tol) {
      f.conv = true;
      break;
    }
  }
  return f;
}

Node mcnode(const Mc &f, int nu, int nt) {
  Node o = list(), fe = list(), l = vec(f.l), fit = vec(f.fit);
  l.dim = fit.dim = {nu, nt};
  fe.add("u", vec(f.u));
  fe.add("t", vec(f.t));
  o.add("l", l);
  o.add("fe", fe);
  o.add("fit", fit);
  o.add("rank", ivec({static_cast<double>(f.rank)}));
  o.add("iter", ivec({static_cast<double>(f.iter)}));
  o.add("conv", lgl(f.conv));
  return o;
}

}  // namespace

// mcnnm(): the fit at lam (.pqmc1()); y and o N x T.
bool k_pqmc1(const Node &a, Node &out, std::string &) {
  const Node *yn = a.at("y");
  const int nu = yn->dim[0], nt = yn->dim[1];
  out = mcnode(mc1(yn->d, a.at("o")->d, nu, nt, a.at("lam")->d[0], a.at("tol")->d[0],
                   static_cast<int>(a.at("maxit")->d[0])),
               nu, nt);
  return true;
}

// mcnnm(): the RMSE of each penalty lams over the folds fo of the observed
// cells (which(o) order), the path warm-started (.pqmccv()).
bool k_pqmccv(const Node &a, Node &out, std::string &) {
  const Node *yn = a.at("y");
  const int nu = yn->dim[0], nt = yn->dim[1];
  const std::vector<double> &y = yn->d, &o = a.at("o")->d, &lams = a.at("lams")->d, &fo = a.at("fo")->d;
  const int nfold = static_cast<int>(a.at("nfold")->d[0]), maxit = static_cast<int>(a.at("maxit")->d[0]);
  const double tol = a.at("tol")->d[0];
  std::vector<std::size_t> oc;
  for (std::size_t e = 0; e < o.size(); ++e) {
    if (o[e] != 0) oc.push_back(e);
  }
  const std::size_t L = lams.size();
  std::vector<double> mse(static_cast<std::size_t>(nfold) * L);
  for (int k = 1; k <= nfold; ++k) {
    std::vector<double> ok = o;
    for (std::size_t i = 0; i < oc.size(); ++i) {
      if (fo[i] == k) ok[oc[i]] = 0;
    }
    // each fit starts where the one before stopped
    Mc st;
    for (std::size_t j = 0; j < L; ++j) {
      st = mc1(y, ok, nu, nt, lams[j], tol, maxit, j ? &st : nullptr);
      std::vector<double> r;
      for (std::size_t i = 0; i < oc.size(); ++i) {
        if (fo[i] == k) r.push_back((y[oc[i]] - st.fit[oc[i]]) * (y[oc[i]] - st.fit[oc[i]]));
      }
      mse[j * static_cast<std::size_t>(nfold) + static_cast<std::size_t>(k - 1)] = rmean(r);
    }
  }
  std::vector<double> rm(L);
  for (std::size_t j = 0; j < L; ++j) {
    long double s = 0;
    for (int k = 0; k < nfold; ++k) s += mse[j * static_cast<std::size_t>(nfold) + static_cast<std::size_t>(k)];
    rm[j] = std::sqrt(static_cast<double>(s / nfold));
  }
  out = vec(rm);
  return true;
}

// plot() of an MDS fit: the stress per point of the pairs (i, j) with
// their d-hats and distances (.mdsspp() of R/mdsplot.R).
bool k_mdsspp(const Node &a, Node &out, std::string &) {
  const std::vector<double> &pi = a.at("i")->d, &pj = a.at("j")->d, &dh = a.at("dhat")->d, &ds = a.at("dist")->d;
  const double n = a.at("n")->d[0];
  long double q = 0;
  for (double e : dh) q += static_cast<long double>(e) * e;
  const double f = std::sqrt(n * (n - 1) / 2 / static_cast<double>(q));
  std::vector<double> s(static_cast<std::size_t>(n), 0.0);
  for (std::size_t k = 0; k < dh.size(); ++k) {
    const double e = f * (dh[k] - ds[k]), e2 = e * e;
    s[static_cast<std::size_t>(pi[k]) - 1] += e2;
    s[static_cast<std::size_t>(pj[k]) - 1] += e2;
  }
  for (double &e : s) e /= n - 1;
  out = vec(s);
  return true;
}

namespace {

// The plug-in estimates of medpth() for one pair (.mdpsi() and .mdcde()):
// the state of .mdplug(), arrays G x K x S column-major.
struct Md {
  int G = 0, K = 0, S = 0;
  std::vector<double> W, mu, pm, Was, Pas, Ws, y, w;
  std::vector<int> a, m, s;
  double N = 0;
  std::vector<std::string> la, lm, ls, ms;
  double &at(std::vector<double> &v, int g, int k, int t) { return v[static_cast<std::size_t>(g + G * (k + K * t))]; }
  double ga(const std::vector<double> &v, int g, int k, int t) const {
    return v[static_cast<std::size_t>(g + G * (k + K * t))];
  }
  double g2(const std::vector<double> &v, int g, int t) const { return v[static_cast<std::size_t>(g + G * t)]; }
};

struct Ef {
  double est = NAN;
  std::vector<double> phi;
};

Ef mdna(const Md &z) {
  Ef e;
  e.phi.assign(z.y.size(), NAN);
  return e;
}

Ef mdpsi(Md &z, int g, int h) {
  std::vector<double> th(static_cast<std::size_t>(z.S));
  bool na = false;
  for (int k = 0; k < z.S; ++k) {
    if (z.g2(z.Was, h, k) <= 0 || z.g2(z.Was, g, k) <= 0) {
      th[k] = NAN;
    } else {
      long double t = 0;
      for (int j = 0; j < z.K; ++j) {
        const double p = z.ga(z.pm, h, j, k);
        if (p > 0) t += static_cast<long double>(z.ga(z.mu, g, j, k)) * p;
      }
      th[k] = static_cast<double>(t);
    }
    na = na || std::isnan(th[k]);
  }
  if (na) {
    for (int k = 0; k < z.S; ++k) {
      for (int j = 0; j < z.K; ++j) {
        const double p = z.ga(z.pm, h, j, k);
        if (z.g2(z.Was, h, k) <= 0 || ((p > 0 || std::isnan(p)) && z.ga(z.W, g, j, k) <= 0)) {
          z.ms.push_back("a = " + z.la[g] + ", m = " + z.lm[j] + ", x = " + z.ls[k]);
        }
      }
    }
    return mdna(z);
  }
  long double P = 0;
  for (int k = 0; k < z.S; ++k) P += static_cast<long double>(z.Ws[k] / z.N) * th[k];
  Ef e;
  e.est = static_cast<double>(P);
  e.phi.resize(z.y.size());
  for (std::size_t i = 0; i < z.y.size(); ++i) {
    const int m = z.m[i], t = z.s[i];
    const double ma = z.ga(z.mu, g, m, t);
    const double f = z.a[i] == g ? z.ga(z.pm, h, m, t) / (z.g2(z.Pas, g, t) * z.ga(z.pm, g, m, t)) * (z.y[i] - ma) : 0;
    const double t2 = z.a[i] == h ? 1 / z.g2(z.Pas, h, t) * (ma - th[t]) : 0;
    e.phi[i] = f + t2 + th[t] - e.est;
  }
  return e;
}

Ef mdcde(Md &z, int g, int h, int j) {
  bool ok = true;
  for (int k = 0; k < z.S; ++k) {
    if (!(z.ga(z.W, g, j, k) > 0 && z.ga(z.W, h, j, k) > 0)) {
      ok = false;
      z.ms.push_back("a = " + z.la[g] + " or " + z.la[h] + ", m = " + z.lm[j] + ", x = " + z.ls[k]);
    }
  }
  if (!ok) return mdna(z);
  std::vector<double> dk(static_cast<std::size_t>(z.S));
  long double e0 = 0;
  for (int k = 0; k < z.S; ++k) {
    dk[k] = z.ga(z.mu, g, j, k) - z.ga(z.mu, h, j, k);
    e0 += static_cast<long double>(z.Ws[k] / z.N) * dk[k];
  }
  Ef e;
  e.est = static_cast<double>(e0);
  e.phi.resize(z.y.size());
  auto f = [&](int q, std::size_t i) {
    const int t = z.s[i];
    return z.a[i] == q && z.m[i] == j ? 1 / (z.g2(z.Pas, q, t) * z.ga(z.pm, q, j, t)) * (z.y[i] - z.ga(z.mu, q, j, t))
                                      : 0.0;
  };
  for (std::size_t i = 0; i < z.y.size(); ++i) e.phi[i] = f(g, i) - f(h, i) + dk[z.s[i]] - e.est;
  return e;
}

Ef mddf(const Ef &u, const Ef &v) {
  Ef e;
  e.est = u.est - v.est;
  e.phi.resize(u.phi.size());
  for (std::size_t i = 0; i < u.phi.size(); ++i) e.phi[i] = u.phi[i] - v.phi[i];
  return e;
}

}  // namespace

// medpth(est = "plug"): the effects of each group against r and their
// standard errors, the cells and the cells no one is in (.mdplug(),
// .mdpsi(), .mdcde() of R/medpth.R); a, m and s are codes from 1.
bool k_mdplug(const Node &a, Node &out, std::string &) {
  Md z;
  z.la = a.at("la")->s;
  z.lm = a.at("lm")->s;
  z.ls = a.at("ls")->s;
  z.G = static_cast<int>(z.la.size());
  z.K = static_cast<int>(z.lm.size());
  z.S = static_cast<int>(z.ls.size());
  z.y = a.at("y")->d;
  z.w = a.at("w")->d;
  for (double e : a.at("a")->d) z.a.push_back(static_cast<int>(e) - 1);
  for (double e : a.at("m")->d) z.m.push_back(static_cast<int>(e) - 1);
  for (double e : a.at("s")->d) z.s.push_back(static_cast<int>(e) - 1);
  const int r = static_cast<int>(a.at("r")->d[0]) - 1;
  const std::size_t n = z.y.size(), C = static_cast<std::size_t>(z.G * z.K * z.S);
  // rowsum() of w and w * y by cell, in the order of the cases
  z.W.assign(C, 0.0);
  std::vector<double> Sy(C, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    z.at(z.W, z.a[i], z.m[i], z.s[i]) += z.w[i];
    z.at(Sy, z.a[i], z.m[i], z.s[i]) += z.w[i] * z.y[i];
  }
  long double N = 0;
  for (double e : z.w) N += e;
  z.N = static_cast<double>(N);
  z.mu.resize(C);
  for (std::size_t c = 0; c < C; ++c) z.mu[c] = Sy[c] / z.W[c];
  z.Was.assign(static_cast<std::size_t>(z.G * z.S), 0.0);
  for (int t = 0; t < z.S; ++t) {
    for (int g = 0; g < z.G; ++g) {
      long double v = 0;
      for (int k = 0; k < z.K; ++k) v += z.ga(z.W, g, k, t);
      z.Was[static_cast<std::size_t>(g + z.G * t)] = static_cast<double>(v);
    }
  }
  z.Ws.resize(static_cast<std::size_t>(z.S));
  z.Pas.resize(z.Was.size());
  for (int t = 0; t < z.S; ++t) {
    long double v = 0;
    for (int g = 0; g < z.G; ++g) v += z.g2(z.Was, g, t);
    z.Ws[t] = static_cast<double>(v);
    for (int g = 0; g < z.G; ++g) z.Pas[static_cast<std::size_t>(g + z.G * t)] = z.g2(z.Was, g, t) / z.Ws[t];
  }
  z.pm.resize(C);
  for (int t = 0; t < z.S; ++t) {
    for (int k = 0; k < z.K; ++k) {
      for (int g = 0; g < z.G; ++g) z.at(z.pm, g, k, t) = z.ga(z.W, g, k, t) / z.g2(z.Was, g, t);
    }
  }
  const std::vector<double> &mv = a.at("mvj") ? a.at("mvj")->d : std::vector<double>();
  std::vector<double> est, se;
  for (int g = 0; g < z.G; ++g) {
    if (g == r) continue;
    const Ef p11 = mdpsi(z, g, g), p10 = mdpsi(z, g, r), p01 = mdpsi(z, r, g), p00 = mdpsi(z, r, r);
    std::vector<Ef> e = {mddf(p11, p00), mddf(p10, p00), mddf(p11, p10), mddf(p11, p01), mddf(p01, p00)};
    e.push_back(mddf(e[3], e[1]));
    for (double j : mv) e.push_back(mdcde(z, g, r, static_cast<int>(j) - 1));
    for (const Ef &u : e) {
      est.push_back(u.est);
      long double q = 0;
      for (std::size_t i = 0; i < n; ++i) {
        const double v = std::sqrt(z.w[i]) * u.phi[i] / z.N;
        q += static_cast<long double>(v) * v;
      }
      se.push_back(std::sqrt(static_cast<double>(q)));
    }
  }
  auto arr = [&](const std::vector<double> &v) {
    Node x = vec(v);
    x.dim = {z.G, z.K, z.S};
    return x;
  };
  out.add("est", vec(est));
  out.add("se", vec(se));
  out.add("W", arr(z.W));
  out.add("mu", arr(z.mu));
  out.add("pm", arr(z.pm));
  out.add("ms", strs(z.ms));
  return true;
}

// Erlang C, C(c, r) (.w6erc() of R/mgq.R): erk::w6erc().
using erk::w6erc;

bool k_w6erc(const Node &a, Node &out, std::string &) {
  out = num(w6erc(a.at("r")->d[0], a.at("c")->d[0]));
  return true;
}

// mgq(): the waits and lengths of G/G/c at r = lam / mu, rho = r / c.
bool k_mgq(const Node &a, Node &out, std::string &) {
  const double lam = a.at("lam")->d[0], mu = a.at("mu")->d[0], cs2 = a.at("cs2")->d[0], c = a.at("c")->d[0],
               ca2 = a.at("ca2")->d[0], r = a.at("r")->d[0], rho = a.at("rho")->d[0];
  const double pw = w6erc(r, c), wq = (ca2 + cs2) / 2 * pw / (c * (1 - rho)) / mu, w = wq + 1 / mu;
  out.add("pw", num(pw));
  out.add("wq", num(wq));
  out.add("w", num(w));
  out.add("lq", num(lam * wq));
  out.add("l", num(lam * w));
  return true;
}

// ncntst(): the exact tail P(LR >= lr) over the loci's genotype ratios v
// and probabilities p, lists of one vector per locus (.ncex()).
bool k_ncex(const Node &a, Node &out, std::string &) {
  const Node *vl = a.at("v"), *pl = a.at("p");
  const double lr = a.at("lr")->d[0];
  std::vector<double> v = {1.0}, p = {1.0};
  for (std::size_t j = 0; j < vl->l.size(); ++j) {
    const std::vector<double> &zv = vl->l[j].d, &zp = pl->l[j].d;
    std::vector<double> nv, np;
    for (std::size_t c = 0; c < zv.size(); ++c) {
      for (std::size_t r = 0; r < v.size(); ++r) {
        nv.push_back(v[r] * zv[c]);
        np.push_back(p[r] * zp[c]);
      }
    }
    v.swap(nv);
    p.swap(np);
  }
  const double t = lr * (1 - 1e-9);
  long double s = 0;
  for (std::size_t i = 0; i < v.size(); ++i) {
    if (v[i] >= t) s += p[i];
  }
  out = num(static_cast<double>(s));
  return true;
}

// ncntst(): the draws whose LR reaches lr, the genotype of each locus j
// from the uniform u[j + nl * s] of draw s (.ncsim()).
bool k_ncsim(const Node &a, Node &out, std::string &) {
  const Node *vl = a.at("v"), *pl = a.at("p");
  const std::vector<double> &u = a.at("u")->d;
  const double lr = a.at("lr")->d[0];
  const std::size_t nl = vl->l.size(), ns = nl ? u.size() / nl : 0;
  std::vector<double> tot(ns, 1.0);
  for (std::size_t j = 0; j < nl; ++j) {
    const std::vector<double> &zv = vl->l[j].d, &zp = pl->l[j].d;
    std::vector<double> cp(zp.size());
    long double c = 0;
    for (std::size_t i = 0; i < zp.size(); ++i) {
      c += zp[i];
      cp[i] = static_cast<double>(c);
    }
    for (std::size_t r = 0; r < ns; ++r) {
      const double x = u[j + nl * r];
      std::size_t k = 0;
      while (k < cp.size() && cp[k] <= x) ++k;
      tot[r] *= k < zv.size() ? zv[k] : 0.0;
    }
  }
  const double t = lr * (1 - 1e-9);
  double n = 0;
  for (double e : tot) n += e >= t;
  out = num(n);
  return true;
}

// .frpx() of R/frau.R: P(all of the alleles of total frequency P and none
// besides, the alleles pu unseen) for x people, by inclusion and exclusion
// over the subsets of pu, by size and then in the order of combn().
double frpx(double P, const std::vector<double> &pu, double x) {
  const int k = static_cast<int>(pu.size());
  if (k > 2 * x) return 0;
  double s = 0;
  for (int m = 0; m <= k; ++m) {
    std::vector<int> t(static_cast<std::size_t>(m));
    for (int i = 0; i < m; ++i) t[i] = i;
    for (;;) {
      long double q = 0;
      for (int i : t) q += pu[i];
      s = s + std::pow(-1.0, m) * std::pow(P - static_cast<double>(q), 2 * x);
      int i = m - 1;
      while (i >= 0 && t[i] == k - m + i) --i;
      if (i < 0) break;
      ++t[i];
      for (int j = i + 1; j < m; ++j) t[j] = t[j - 1] + 1;
    }
  }
  return std::isnan(s) ? s : std::fmax(s, 0.0);
}

// ncpost(): the log10 likelihood of each number of contributors x, the
// loci given by their total frequency pt and unseen frequencies pu (ok 0
// where the known alleles are not all seen), with the prior's posterior.
bool k_ncpll(const Node &a, Node &out, std::string &) {
  const Node *pu = a.at("pu");
  const std::vector<double> &pt = a.at("pt")->d, &ok = a.at("ok")->d, &x = a.at("x")->d, &pr = a.at("prior")->d;
  std::vector<double> ll(x.size(), 0.0), lw(x.size()), w(x.size()), po(x.size());
  for (std::size_t l = 0; l < pt.size(); ++l) {
    for (std::size_t i = 0; i < x.size(); ++i) {
      ll[i] = ok[l] != 0 ? ll[i] + std::log10(frpx(pt[l], pu->l[l].d, x[i])) : ll[i] - HUGE_VAL;
    }
  }
  double mx = -HUGE_VAL;
  bool na = false;
  for (std::size_t i = 0; i < x.size(); ++i) {
    lw[i] = ll[i] + std::log10(pr[i]);
    na = na || std::isnan(lw[i]);
    mx = std::fmax(mx, lw[i]);
  }
  if (na) mx = NAN;
  long double sw = 0;
  for (std::size_t i = 0; i < x.size(); ++i) {
    w[i] = std::pow(10.0, lw[i] - mx);
    sw += w[i];
  }
  for (std::size_t i = 0; i < x.size(); ++i) po[i] = w[i] / static_cast<double>(sw);
  out.add("ll", vec(ll));
  out.add("lw", vec(lw));
  out.add("post", vec(po));
  return true;
}

// pexcs(): one population's beta prior by the method of moments over the
// sites with x >= 2 (.pxpop() of R/pexcs.R); ps NULL takes sum(x) / sum(n).
bool k_pxpop(const Node &a, Node &out, std::string &) {
  const std::vector<double> &x = a.at("x")->d, &n = a.at("n")->d;
  double ps;
  if (a.at("ps")) {
    ps = a.at("ps")->d[0];
  } else {
    long double sx = 0, sn = 0;
    for (double e : x) sx += e;
    for (double e : n) sn += e;
    ps = static_cast<double>(sx) / static_cast<double>(sn);
  }
  std::vector<double> p;
  long double s1 = 0, sp = 0;
  for (std::size_t i = 0; i < x.size(); ++i) {
    if (!(x[i] >= 2)) continue;
    const double xx = x[i], nn = n[i];
    p.push_back(xx / nn);
    s1 += (xx * xx - xx) / (nn * nn - nn);
    sp += p.back();
  }
  const double m = static_cast<double>(p.size()), spd = static_cast<double>(sp);
  const double s2 = (static_cast<double>(s1) - spd * spd / m) / (m - 1), pb = rmean(p);
  const double al = (pb * pb - std::pow(pb, 3.0) - s2 * pb) / s2, be = al / pb - al;
  out.add("ps", num(ps));
  out.add("s2", num(s2));
  out.add("pb", num(pb));
  out.add("a", num(al));
  out.add("b", num(be));
  return true;
}

// pexcs(): each site's P(true proportion > pstar) under its population's
// beta prior, the excess where that reaches lim, and the rank by the
// probability then the excess, ties in site order (.pexcs2()).
bool k_pexcs(const Node &a, Node &out, std::string &) {
  const std::vector<double> &x = a.at("x")->d, &n = a.at("n")->d, &al = a.at("a")->d, &be = a.at("b")->d,
                            &pt = a.at("pt")->d;
  const double lim = a.at("lim")->d[0];
  const std::size_t m = x.size();
  std::vector<double> pr(m), p(m), ex(m), rk(m);
  for (std::size_t i = 0; i < m; ++i) {
    const bool ok = x[i] >= 2;
    pr[i] = ok ? clab_pbeta(pt[i], al[i] + x[i], be[i] + n[i] - x[i], 0) : NAN;
    p[i] = n[i] > 0 ? x[i] / n[i] : NAN;
    ex[i] = ok && pr[i] >= lim ? p[i] - pt[i] : NAN;
  }
  std::vector<std::size_t> o(m);
  for (std::size_t i = 0; i < m; ++i) o[i] = i;
  auto key = [](double v) { return std::isnan(v) ? HUGE_VAL : -v; };
  std::stable_sort(o.begin(), o.end(), [&](std::size_t u, std::size_t v) {
    const double a1 = key(pr[u]), b1 = key(pr[v]);
    if (a1 != b1) return a1 < b1;
    return key(ex[u]) < key(ex[v]);
  });
  for (std::size_t k = 0; k < m; ++k) rk[o[k]] = static_cast<double>(k + 1);
  for (std::size_t i = 0; i < m; ++i) {
    if (std::isnan(pr[i])) rk[i] = NAN;
  }
  out.add("pr", vec(pr));
  out.add("p", vec(p));
  out.add("ex", vec(ex));
  out.add("rk", ivec(rk));
  return true;
}

namespace {

// The dosing of pkconc() (the list p of R/pkc.R): dose times td, amounts
// amt, bioavailability f, volume vol, rates ka and ke, iv and the half-life.
struct Pk {
  std::vector<double> td, amt;
  double f = 0, vol = 0, ka = 0, ke = 0, th = 0;
  bool iv = false;
  explicit Pk(const Node &p) {
    td = p.at("td")->d;
    amt = p.at("amt")->d;
    f = p.at("f")->d[0];
    vol = p.at("vol")->d[0];
    ke = p.at("ke")->d[0];
    iv = p.at("iv")->d[0] != 0;
    if (!iv) ka = p.at("ka")->d[0];
    if (p.at("thalf")) th = p.at("thalf")->d[0];
  }
  // .pkc(): the concentration at t, or its derivative in t
  double c(double t, bool der) const {
    double o = 0;
    for (std::size_t j = 0; j < td.size(); ++j) {
      const double s = t - td[j];
      if (!(s >= 0)) continue;
      const double c0 = f * amt[j] / vol;
      double v;
      if (iv) {
        v = c0 * std::exp(-ke * s) * (der ? -ke : 1);
      } else {
        // -exp(-ke s) h, h = expm1(-(ka - ke) s) / (ka - ke) and -s in the
        // limit: no cancellation when the two rates are close
        const double dk = ka - ke, h = dk == 0 ? -s : std::expm1(-dk * s) / dk;
        v = c0 * ka * std::exp(-ke * s) * (der ? ka * h + 1 : -h);
      }
      o = o + v;
    }
    return o;
  }
  // .pktm1(): the time from a dose to its peak
  double tm1() const {
    if (iv) return 0;
    if (ka == ke) return 1 / ke;
    return std::log1p((ka - ke) / ke) / (ka - ke);
  }
};

}  // namespace

// pkconc(): the concentrations (or their derivatives) at tt (.pkc()).
bool k_pkc(const Node &a, Node &out, std::string &) {
  const Pk p(*a.at("p"));
  const bool der = a.at("der")->d[0] != 0;
  std::vector<double> o;
  for (double t : a.at("tt")->d) o.push_back(p.c(t, der));
  out = vec(o);
  return true;
}

// pkconc(): the time and the concentration of the highest peak, each
// dose's peak found by bisection of the derivative (.pkpeak()).
bool k_pkpeak(const Node &a, Node &out, std::string &) {
  const Pk p(*a.at("p"));
  const double m1 = p.tm1();
  const std::size_t nd = p.td.size();
  std::vector<double> cand;
  for (std::size_t j = 0; j < nd; ++j) {
    double x = p.td[j], b = j + 1 < nd ? std::fmin(x + m1, p.td[j + 1]) : x + m1;
    if (!(b > x && p.c(x, true) > 0 && p.c(b, true) < 0)) {
      cand.push_back(x);
      cand.push_back(b);
      continue;
    }
    for (int i = 0; i < 100; ++i) {
      const double m = (x + b) / 2;
      if (p.c(m, true) > 0) x = m;
      else b = m;
    }
    cand.push_back((x + b) / 2);
  }
  // which.max(): the first largest, NaN passed over
  std::size_t k = cand.size();
  double best = 0;
  for (std::size_t i = 0; i < cand.size(); ++i) {
    const double v = p.c(cand[i], false);
    if (!std::isnan(v) && (k == cand.size() || v > best)) {
      k = i;
      best = v;
    }
  }
  if (k == cand.size()) out = vec({NAN, NAN});
  else out = vec({cand[k], best});
  return true;
}

// pkconc(): the time the concentration falls below thr after the last
// dose's peak, NA when it is below there already (.pkbelow()).
bool k_pkbelow(const Node &a, Node &out, std::string &) {
  const Pk p(*a.at("p"));
  const double thr = a.at("thr")->d[0];
  double x = p.td.back() + p.tm1();
  if (p.c(x, false) < thr) {
    out = num(NAN);
    return true;
  }
  double h = p.th;
  while (p.c(x + h, false) >= thr) h = 2 * h;
  double b = x + h;
  for (int i = 0; i < 100; ++i) {
    const double m = (x + b) / 2;
    if (p.c(m, false) >= thr) x = m;
    else b = m;
  }
  out = num((x + b) / 2);
  return true;
}

}  // namespace svk

#endif
