// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// More kernels of R functions for .Call(C_clab_r_svk), read into rk.cpp:
// the R front ends check the arguments and keep R's words; the arithmetic
// is R's, in R's order. NA comes in and goes out as NaN.
#ifndef CLAB_RKB_H
#define CLAB_RKB_H

#include <cmath>
#include <string>
#include <vector>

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
        dn += (nf[e] - f.fit[e]) * (nf[e] - f.fit[e]);
        fn += nf[e] * nf[e];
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
  for (double e : dh) q += e * e;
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

}  // namespace svk

#endif
