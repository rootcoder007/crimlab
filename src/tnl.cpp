// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, scaling: the tunnelling method for global minimisation of
// Minkowski STRESS and the census of local minima of Groenen and Heiser
// (1996), Psychometrika 61(3), 529-550: smxtnl() (the method, their
// sections 3-4, Figures 1-2, Table 1), smxtun() (one tunnelling step over
// pole strengths and widths, Figure 3), smxtau() (the tunnelling function,
// its majorizer and update at given configurations), smxloc() (local
// minima of random starts, Figures 4-6), smxlsm() (their simulation,
// Tables 2-3) and smxgrv() (the gravity model, eqs. 29-30). It uses
// tunnel(), tstep(), tauv(), tuw() and fit() of smx.cpp (smx.h).
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <limits>
#include <vector>

#include "kutil.h"
#include "smx.h"
#include "svk.h"

namespace svk {

namespace tnl {

using smx::z;

// D and w: square, symmetric, NA or w = 0 for a missing pair (weight 0,
// dissimilarity 0), diagonal weight 0.
bool dwin(const Node &a, Mat &D, Mat &W, std::string &err) {
  Mat Wi;
  if (!getm(a, "D", D, err, true) || !getm(a, "w", Wi, err, false, true)) return false;
  const int n = D.r;
  if (D.r != D.c || n < 2 || (!Wi.v.empty() && (Wi.r != n || Wi.c != n))) {
    err = "`D` must be square (at least 2 objects) and `w` of its size.";
    return false;
  }
  W = Mat(n, n, 1.0);
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) {
      if (!Wi.v.empty()) W(i, j) = Wi(i, j);
      if (std::isnan(D(i, j)) || std::isnan(D(j, i)) || i == j) W(i, j) = 0;
      if (W(i, j) == 0) D(i, j) = 0;
      if (!(W(i, j) >= 0 && std::isfinite(W(i, j)))) {
        err = "`w` must hold finite non-negative weights.";
        return false;
      }
    }
  }
  if (!smx::square(D, "D", err)) return false;
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < i; ++j) {
      if (W(i, j) != W(j, i) || D(i, j) != D(j, i)) {
        err = "`D` and `w` must be symmetric.";
        return false;
      }
    }
  }
  return true;
}

// p within the paper's range 1 <= p <= 2.
bool getq(const Node &a, double &p, std::string &err) {
  if (!getd(a, "p", p, err, 1, 2)) {
    err = "`p` must be a number from 1 to 2 (the Minkowski range of the paper).";
    return false;
  }
  return true;
}

// Tucker's congruence of the distances of two configurations (their eq.
// 28): sum w d(X1) d(X2) / (sum w d(X1)^2 sum w d(X2)^2)^(1/2).
double tcong(const Mat &E1, const Mat &E2, const Mat &W) {
  double a = 0, b = 0, c = 0;
  for (int j = 1; j < W.r; ++j) {
    for (int i = 0; i < j; ++i) {
      a += W(i, j) * E1(i, j) * E2(i, j);
      b += W(i, j) * E1(i, j) * E1(i, j);
      c += W(i, j) * E2(i, j) * E2(i, j);
    }
  }
  return b > 0 && c > 0 ? a / std::sqrt(b * c) : (b == c ? 1.0 : 0.0);
}

// Two dimensions: object a at the origin, b on the positive first axis,
// c with a positive second coordinate (their Figure 5); other ndim: the
// centred configuration. a, b, c 0-based; -1 for none.
Mat anchor(Mat X, int a, int b, int c) {
  X = smx::ccen(X);
  if (X.c != 2 || a < 0 || b < 0 || a >= X.r || b >= X.r) return X;
  const double x0 = X(a, 0), y0 = X(a, 1);
  for (int i = 0; i < X.r; ++i) {
    X(i, 0) -= x0;
    X(i, 1) -= y0;
  }
  const double th = std::atan2(X(b, 1), X(b, 0)), cs = std::cos(th), sn = std::sin(th);
  for (int i = 0; i < X.r; ++i) {
    const double u = cs * X(i, 0) + sn * X(i, 1), v = -sn * X(i, 0) + cs * X(i, 1);
    X(i, 0) = u;
    X(i, 1) = v;
  }
  if (c >= 0 && c < X.r && X(c, 1) < 0) {
    for (int i = 0; i < X.r; ++i) X(i, 1) = -X(i, 1);
  }
  return X;
}

// The local minima of ns SMACOF runs from standard normal starts (their
// section 6): st the stress sigma / eta_delta^2 of each start, cl its
// class (0-based, classes ordered by stress), ms the stress of each
// class, nc its starts, Xm its first solution. Two solutions are one
// minimum when the congruence of their distances exceeds 1 - tol (their
// 1e-7). SMACOF to a change below 1e-10 in sigma / eta_delta^2 or mi
// iterations, the relaxed update when it is lower (fit()).
bool census(const Mat &D, const Mat &W, int nd, double p, int ns, int mi, rng &g, std::vector<double> &st,
            std::vector<int> &cl, std::vector<double> &ms, std::vector<int> &nc, std::vector<Mat> &Xm,
            double tol, bool &stop) {
  double sw;
  const double c = smx::tscale(D, W, sw);
  double sc = 0;
  for (double e : D.v) sc = std::max(sc, e);
  const double eps = 1e-10 * std::max(sc, 1e-300);
  std::vector<Mat> E;
  std::vector<double> m0;
  std::vector<int> k0, n0;
  std::vector<Mat> X0;
  stop = false;
  for (int s = 0; s < ns; ++s) {
    const Mat S = smx::rnormm(g, D.r, nd);
    const smx::Fit f = smx::fit(D, W, S, p, Mat(), mi, 1e-10 * sw / (c * c), eps, 0, 0, true);
    if (f.stop) {
      stop = true;
      return false;
    }
    if (f.it < 0) return false;
    const Mat Ef = smx::dmat(f.X, p);
    const double sv = smx::rstress(f.X, D, W, p) * c * c / sw;
    int k = -1;
    for (std::size_t q = 0; q < E.size() && k < 0; ++q) {
      if (tcong(Ef, E[q], W) > 1 - tol) k = static_cast<int>(q);
    }
    if (k < 0) {
      k = static_cast<int>(E.size());
      E.push_back(Ef);
      m0.push_back(sv);
      n0.push_back(0);
      X0.push_back(f.X);
    }
    m0[z(k)] = std::min(m0[z(k)], sv);
    ++n0[z(k)];
    k0.push_back(k);
    st.push_back(sv);
  }
  std::vector<int> o(m0.size()), rk(m0.size());
  for (std::size_t q = 0; q < o.size(); ++q) o[q] = static_cast<int>(q);
  std::stable_sort(o.begin(), o.end(), [&](int x, int y) { return m0[z(x)] < m0[z(y)]; });
  for (std::size_t q = 0; q < o.size(); ++q) rk[z(o[q])] = static_cast<int>(q);
  for (int k : k0) cl.push_back(rk[z(k)]);
  for (int k : o) {
    ms.push_back(m0[z(k)]);
    nc.push_back(n0[z(k)]);
    Xm.push_back(X0[z(k)]);
  }
  return true;
}

// One gauge of their section 6: n points uniform on [0, 1)^nd, the
// Minkowski distances times exp(err e / 100), e standard normal per pair.
Mat gauge(int n, int nd, double p, double err, rng &g) {
  Mat X(n, nd), D(n, n);
  for (double &e : X.v) e = g.unif();
  for (int j = 1; j < n; ++j) {
    for (int i = 0; i < j; ++i) {
      const double f = std::exp(err * g.norm() / 100);
      D(i, j) = D(j, i) = smx::mdist(X, i, j, p) * f;
    }
  }
  return D;
}

}  // namespace tnl

namespace tnl {

double fin(double x) { return std::isfinite(x) ? x : std::numeric_limits<double>::quiet_NaN(); }

// The elements as a list e1, e2, ... (in R a named vector, in JSON an
// object, as R writes the named vector).
Node nmd(const std::vector<double> &v) {
  Node o = list();
  for (std::size_t i = 0; i < v.size(); ++i) o.add(("e" + std::to_string(i + 1)).c_str(), num(v[i]));
  return o;
}

// The elements of their Table 1 at X for the pole X* (first) and the
// poles Pk, on the scale of tscale(): s - ss, |s - ss|, |s - ss| / P,
// P, |s - ss|^lam / P, |s - ss|^lam (1 + 1/P), |s - ss|^lam (1 + om/P)
// and tau with all poles; s = sigma(X) / eta_delta^2, P = P_1(X).
std::vector<double> elem(const Mat &X, const std::vector<Mat> &Dk, const Mat &D, const Mat &W, double p, double ss,
                         double lam, double om) {
  const smx::Tv v = smx::tauv(X, D, W, p, Dk, ss, lam, om);
  // a stress equal to ss up to rounding (64 epsilons of the larger) is ss:
  // at the pole itself s - ss is 0 or one unit in the last place by the
  // order of the sums, and the elements divided by P (itself rounding
  // there) would carry that unit up to 1e15
  double a = v.s - ss;
  if (std::fabs(a) <= 64 * DBL_EPSILON * std::max(std::fabs(v.s), std::fabs(ss))) a = 0;
  const double b = std::fabs(a), q = v.P[0], bl = std::pow(b, lam);
  return {a, b, b / q, q, bl / q, bl * (1 + 1 / q), bl * (1 + om / q), fin(std::exp(v.lt))};
}

// The slice of their Figures 1 and 2 on the scale of tscale(): X(t) = X1
// + t (Xo - X1) at nt points t in [-0.5, 2.5]; columns t, log tau (pole
// at X1), s(X(t)), and the SMACOF majorizers at X(t0), t0 = 2, and at
// X(t1), t1 the grid minimum of the first: s(Y) + (mjq(X, Y) - mjq(Y, Y))
// / eta_delta^2.
Mat slice(const Mat &X1, const Mat &Xo, const Mat &D, const Mat &W, double p, double ss, double lam, double om,
          double sw, double eps, double &t0, double &t1) {
  const int nt = 241;
  std::vector<Mat> Dk{smx::dmat(X1, p)};
  Mat S(nt, 5);
  auto at = [&](double t) {
    Mat X = X1;
    for (std::size_t e = 0; e < X.v.size(); ++e) X.v[e] += t * (Xo.v[e] - X1.v[e]);
    return X;
  };
  auto maj = [&](const Mat &Y, int col) {
    const double sy = smx::rstress(Y, D, W, p) / sw, qy = smx::mjq(Y, Y, D, W, p, eps);
    int best = 0;
    for (int k = 0; k < nt; ++k) {
      S(k, col) = sy + (smx::mjq(at(S(k, 0)), Y, D, W, p, eps) - qy) / sw;
      if (S(k, col) < S(best, col)) best = k;
    }
    return S(best, 0);
  };
  for (int k = 0; k < nt; ++k) {
    S(k, 0) = -0.5 + 3.0 * k / (nt - 1);
    const smx::Tv v = smx::tauv(at(S(k, 0)), D, W, p, Dk, ss, lam, om);
    S(k, 1) = fin(v.lt);
    S(k, 2) = v.s;
  }
  t0 = 2;
  t1 = maj(at(t0), 3);
  maj(at(t1), 4);
  return S;
}

}  // namespace tnl

// smxtnl(): the tunnelling method from one start (X, or a random or the
// classical start), its trace, Table 1 at the first tunnelling start and
// the slice of Figures 1-2.
namespace tnl {
// A two-dimensional Euclidean configuration in one orientation: its stress
// is the same under every rotation and reflection, and where the stress is
// flat the minimiser stops at a rotation that rounding picks (machines
// differed in the fourth digit). Rotated about the origin so that the
// object farthest from it (the first of those equally far up to rounding)
// lies on the positive first axis, and reflected so that the first object
// off that axis has a positive second coordinate.
void orient(Mat &X) {
  if (X.c != 2) return;
  double mx = 0;
  for (int i = 0; i < X.r; ++i) mx = std::max(mx, std::hypot(X(i, 0), X(i, 1)));
  if (!(mx > 0)) return;
  int a = 0;
  while (std::hypot(X(a, 0), X(a, 1)) < mx * (1 - 1e-9)) ++a;
  const double r = std::hypot(X(a, 0), X(a, 1)), c = X(a, 0) / r, s = X(a, 1) / r;
  for (int i = 0; i < X.r; ++i) {
    const double x1 = X(i, 0), x2 = X(i, 1);
    X(i, 0) = c * x1 + s * x2;
    X(i, 1) = c * x2 - s * x1;
  }
  X(a, 1) = 0;
  for (int i = 0; i < X.r; ++i) {
    if (std::fabs(X(i, 1)) > 1e-9 * mx) {
      if (X(i, 1) < 0) {
        for (int k = 0; k < X.r; ++k) X(k, 1) = -X(k, 1);
      }
      break;
    }
  }
}
}  // namespace tnl

bool k_smxtnl(const Node &a, Node &out, std::string &err) {
  Mat D, W, X0;
  int nd, mi, seed, nt, tm, np;
  double p;
  bool rx;
  std::string in;
  smx::Tun tn;
  if (!tnl::dwin(a, D, W, err) || !getm(a, "X", X0, err, false, true) || !geti(a, "ndim", nd, err, 1) ||
      !tnl::getq(a, p, err) || !smx::getstr(a, "init", in, {"random", "classical"}, err) ||
      !getd(a, "lambda", tn.lam, err, 1e-6, 1) || !getd(a, "omega", tn.om, err, 0, HUGE_VAL) ||
      !geti(a, "ntun", nt, err, 0) || !geti(a, "maxit", mi, err, 1) || !geti(a, "seed", seed, err, -2147483647) ||
      !getb(a, "relax", rx, err) || !geti(a, "tmax", tm, err, 1) || !geti(a, "npole", np, err, 1)) {
    return false;
  }
  const int n = D.r;
  if (!X0.v.empty() && (X0.r != n || X0.c < 1)) {
    err = "`X` must have one row per object.";
    return false;
  }
  rng g(seed), tg(seed + 7919);
  if (X0.v.empty()) X0 = in == "classical" ? smx::cstart(D, nd) : smx::rnormm(g, n, nd);
  tn.nt = nt;
  tn.tmax = tm;
  tn.np = np;
  tn.g = &tg;
  if (!(tn.om > 0)) tn.om = n / 4.0;
  std::vector<double> tr;
  Mat y0, xo, x1;
  tn.tr = &tr;
  tn.y0 = &y0;
  tn.xo = &xo;
  tn.x1 = &x1;
  double sc = 0, sw;
  for (double e : D.v) sc = std::max(sc, e);
  bool stop;
  Mat X = smx::tunnel(D, W, X0, p, mi, 1e-10 * std::max(sc, 1e-300), 0, rx, tn, stop);
  if (stop) return smx::intr(err, 0);
  if (!X.v.empty()) {
    // the minimum where tunnelling ended, iterated on until the stress no
    // longer falls (tolerance 0, at most maxit steps): stopped at a change
    // of 1e-8 its points were known to about 1e-5 only, which rounding
    // moved between processors
    const smx::Fit f = smx::fit(D, W, X, p, Mat(), mi, 0, 1e-10 * std::max(sc, 1e-300), 0, 0, rx);
    if (f.stop) return smx::intr(err, 0);
    if (f.it >= 0) X = f.X;
  }
  if (p == 2 && !X.v.empty()) tnl::orient(X);
  if (X.v.empty()) {
    err = "the dissimilarities and `w` must connect all the objects (missing values or zero weights split them).";
    return false;
  }
  const double c = smx::tscale(D, W, sw);
  Mat Ds = D, Xc = x1;
  for (double &e : Ds.v) e *= c;
  for (double &e : Xc.v) e *= c;
  const double ss = smx::rstress(Xc, Ds, W, p) / sw;
  Mat T(static_cast<int>(tr.size() / 7), 7);
  for (int i = 0; i < T.r; ++i) {
    for (int j = 0; j < 7; ++j) T(i, j) = tr[smx::z(i) * 7 + smx::z(j)];
  }
  out.add("X", mnode(X));
  out.add("stress", num(smx::rstress(X, D, W, p) * c * c / sw));
  out.add("stress1", num(smx::kst1(X, D, p, &W)));
  out.add("trace", mnode(T));
  out.add("x1", mnode(x1));
  if (!y0.v.empty()) {
    Mat Yc = y0, Oc = xo.v.empty() ? y0 : xo;
    for (double &e : Yc.v) e *= c;
    for (double &e : Oc.v) e *= c;
    double t0, t1;
    out.add("y0", mnode(y0));
    if (!xo.v.empty()) out.add("xo", mnode(xo));
    out.add("elements", tnl::nmd(tnl::elem(Yc, {smx::dmat(Xc, p)}, Ds, W, p, ss, tn.lam, tn.om)));
    out.add("slice", mnode(tnl::slice(Xc, Oc, Ds, W, p, ss, tn.lam, tn.om, sw, 1e-10 * c * sc, t0, t1)));
    out.add("tsup", vec({t0, t1}));
  }
  out.add("lambda", num(tn.lam));
  out.add("omega", num(tn.om));
  out.add("scale", num(c));
  return true;
}

// smxtun(): their Figure 3, the iterations of one tunnelling step from the
// local minimum reached by SMACOF from X, for every pole strength and
// width, each from the same perturbed start (the generator restarted from
// seed in every cell).
bool k_smxtun(const Node &a, Node &out, std::string &err) {
  Mat D, W, X0;
  int mi, seed, tm, np;
  double p;
  bool rx;
  std::vector<double> lv, ov;
  if (!tnl::dwin(a, D, W, err) || !getm(a, "X", X0, err) || !tnl::getq(a, p, err) || !getv(a, "lambda", lv, err) ||
      !getv(a, "omega", ov, err) || !geti(a, "maxit", mi, err, 1) || !geti(a, "seed", seed, err, -2147483647) ||
      !getb(a, "relax", rx, err) || !geti(a, "tmax", tm, err, 1) || !geti(a, "npole", np, err, 1)) {
    return false;
  }
  bool ok = !lv.empty() && !ov.empty() && X0.r == D.r;
  for (double v : lv) ok = ok && v > 0 && v <= 1;
  for (double v : ov) ok = ok && v > 0 && std::isfinite(v);
  if (!ok) {
    err = "`lambda` must be in (0, 1], `omega` positive and `X` one row per object.";
    return false;
  }
  double sw, sc = 0;
  const double c = smx::tscale(D, W, sw);
  for (double e : D.v) sc = std::max(sc, e);
  const double eps = 1e-10 * std::max(sc, 1e-300) * c;
  Mat Ds = D, Xc = X0;
  for (double &e : Ds.v) e *= c;
  for (double &e : Xc.v) e *= c;
  const smx::Fit f = smx::fit(Ds, W, Xc, p, Mat(), mi, 1e-8 * sw, eps, 0, 0, rx);
  if (f.stop) return smx::intr(err, 0);
  if (f.it < 0) {
    err = "the dissimilarities and `w` must connect all the objects (missing values or zero weights split them).";
    return false;
  }
  const double ss = smx::rstress(f.X, Ds, W, p) / sw;
  const int nl = static_cast<int>(lv.size()), no = static_cast<int>(ov.size());
  Mat Z(nl, no), K(nl, no), S(nl, no), P(nl, no);
  std::vector<double> il;
  for (int i = 0; i < nl; ++i) {
    il.push_back(1 / lv[smx::z(i)]);
    for (int j = 0; j < no; ++j) {
      rng g(seed);
      smx::Tun tn;
      tn.lam = lv[smx::z(i)];
      tn.om = ov[smx::z(j)];
      tn.tmax = tm;
      tn.np = np;
      tn.g = &g;
      Mat Y;
      int it, npo;
      const int r = smx::tstep(Ds, W, f.X, ss, p, eps, tn, Y, it, npo);
      if (r == -1) return smx::intr(err, 0);
      if (r == -2) {
        err = "the dissimilarities and `w` must connect all the objects (missing values or zero weights split them).";
        return false;
      }
      Z(i, j) = it;
      K(i, j) = r;
      P(i, j) = npo;
      S(i, j) = smx::rstress(Y, Ds, W, p) / sw;
    }
  }
  out.add("x", vec(il));
  out.add("y", vec(ov));
  out.add("z", mnode(Z));
  out.add("ok", mnode(K));
  out.add("poles", mnode(P));
  out.add("send", mnode(S));
  out.add("sstar", num(ss));
  return true;
}

// smxtau(): the tunnelling function at X for the poles Xs (r stacked n-row
// configurations; the first is X*), on the scale of tscale(); with Y also
// e F(q, X) for q = tau(Y)^(1/2), the majorizer difference of their eq. 25
// at Y and the update of their eq. 27 from Y.
bool k_smxtau(const Node &a, Node &out, std::string &err) {
  Mat D, W, X, Xs, Y;
  double p, lam, om;
  if (!tnl::dwin(a, D, W, err) || !tnl::getq(a, p, err) || !getm(a, "X", X, err) || !getm(a, "Xs", Xs, err) ||
      !getm(a, "Y", Y, err, false, true) || !getd(a, "lambda", lam, err, 1e-6, 1) ||
      !getd(a, "omega", om, err, 0, HUGE_VAL)) {
    return false;
  }
  const int n = D.r, m = X.c;
  if (X.r != n || Xs.c != m || Xs.r % n != 0 || Xs.r == 0 || (!Y.v.empty() && (Y.r != n || Y.c != m))) {
    err = "`X`, `Y` and each pole in `Xs` must have one row per object and the same columns.";
    return false;
  }
  if (!(om > 0)) om = n / 4.0;
  double sw;
  const double c = smx::tscale(D, W, sw);
  for (double &e : D.v) e *= c;
  for (double &e : X.v) e *= c;
  for (double &e : Xs.v) e *= c;
  for (double &e : Y.v) e *= c;
  std::vector<Mat> Dk;
  Mat X1;
  for (int k = 0; k < Xs.r / n; ++k) {
    Mat B(n, m);
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < m; ++j) B(i, j) = Xs(k * n + i, j);
    }
    Dk.push_back(smx::dmat(B, p));
    if (k == 0) X1 = B;
  }
  Xs = X1;
  const double ss = smx::rstress(Xs, D, W, p) / sw;
  const smx::Tv v = smx::tauv(X, D, W, p, Dk, ss, lam, om);
  out.add("s", num(v.s));
  out.add("sstar", num(ss));
  out.add("P", vec(v.P));
  out.add("ltau", num(tnl::fin(v.lt)));
  out.add("tau", num(tnl::fin(std::exp(v.lt))));
  out.add("elements", tnl::nmd(tnl::elem(X, Dk, D, W, p, ss, lam, om)));
  if (Y.v.empty()) return true;
  const smx::Tv u = smx::tauv(Y, D, W, p, Dk, ss, lam, om);
  bool okp = u.s > ss;
  for (double q : u.P) okp = okp && q > 0;
  if (!okp) {
    err = "`Y` must have a higher stress than the first pole and lie on no pole.";
    return false;
  }
  // e F(q, X) = 2 [(N(X) G(X) / (N(Y) G(Y)))^(1/2) - (H(X) / H(Y))^(1/2)]
  const double r = static_cast<double>(Dk.size());
  double lg = lam * (std::log(std::fabs(v.s - ss)) - std::log(u.s - ss)), lh = 0;
  for (std::size_t k = 0; k < Dk.size(); ++k) {
    lg += (std::log(om + v.P[k]) - std::log(om + u.P[k])) / r;
    lh += (std::log(v.P[k]) - std::log(u.P[k])) / r;
  }
  Mat W2, D2, Xn, C;
  smx::tuw(D, W, Y, p, Dk, u, ss, lam, om, W2, D2);
  const double eps = 1e-10 * c;
  if (!smx::mstep(D2, W2, Y, p, Mat(), Xn, C, eps)) {
    err = "the dissimilarities and `w` must connect all the objects (missing values or zero weights split them).";
    return false;
  }
  out.add("ef", num(2 * (std::exp(lg / 2) - std::exp(lh / 2))));
  out.add("dq", num(smx::mjq(X, Y, D2, W2, p, eps) - smx::mjq(Y, Y, D2, W2, p, eps)));
  out.add("tauy", num(tnl::fin(std::exp(u.lt))));
  out.add("taun", num(tnl::fin(std::exp(smx::tauv(Xn, D, W, p, Dk, ss, lam, om).lt))));
  for (double &e : Xn.v) e /= c;
  out.add("upd", mnode(Xn));
  return true;
}

// smxloc(): the local minima of SMACOF from random starts (their section
// 6 and Case 4): per start its stress and minimum; per minimum its stress,
// starts and first configuration (anchored as their Figure 5).
bool k_smxloc(const Node &a, Node &out, std::string &err) {
  Mat D, W;
  int nd, ns, mi, seed;
  double p, tol;
  std::vector<double> an;
  if (!tnl::dwin(a, D, W, err) || !geti(a, "ndim", nd, err, 1) || !tnl::getq(a, p, err) ||
      !geti(a, "nstart", ns, err, 1) || !geti(a, "maxit", mi, err, 1) || !geti(a, "seed", seed, err, -2147483647) ||
      !getd(a, "tol", tol, err, 0, 1) || !getv(a, "anchor", an, err, false, true)) {
    return false;
  }
  const int n = D.r;
  int ia[3] = {-1, -1, -1};
  for (std::size_t k = 0; k < an.size() && k < 3; ++k) {
    if (!(an[k] >= 1 && an[k] <= n && an[k] == std::floor(an[k]))) {
      err = "`anchor` must hold object numbers from 1 to the number of objects.";
      return false;
    }
    ia[k] = static_cast<int>(an[k]) - 1;
  }
  if (!cap(static_cast<double>(n) * n * nd * ns, kutil::maxcell, "points^2 times `ndim` and `nstart`", err)) {
    return false;
  }
  rng g(seed);
  std::vector<double> st, ms;
  std::vector<int> cl, nc;
  std::vector<Mat> Xm;
  bool stop;
  if (!tnl::census(D, W, nd, p, ns, mi, g, st, cl, ms, nc, Xm, tol, stop)) {
    if (stop) return smx::intr(err, 0);
    err = "the dissimilarities and `w` must connect all the objects (missing values or zero weights split them).";
    return false;
  }
  const int nm = static_cast<int>(ms.size());
  Mat C(nm * n, nd);
  std::vector<double> cv, nv, pv;
  for (int k = 0; k < nm; ++k) {
    const Mat X = tnl::anchor(Xm[smx::z(k)], ia[0], ia[1], ia[2]);
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < nd; ++j) C(k * n + i, j) = X(i, j);
    }
    nv.push_back(nc[smx::z(k)]);
    pv.push_back(100.0 * nc[smx::z(k)] / ns);
  }
  for (int k : cl) cv.push_back(k + 1);
  out.add("stress", vec(st));
  out.add("class", ivec(cv));
  out.add("mstress", vec(ms));
  out.add("count", ivec(nv));
  out.add("pct", vec(pv));
  out.add("conf", mnode(C));
  out.add("nmin", num(nm));
  out.add("nbest", num(nc.empty() ? 0 : nc[0]));
  // the object labels 1, ..., n (R replaces them by the row names of D)
  std::vector<std::string> lb;
  for (int i = 0; i < D.r; ++i) lb.push_back(std::to_string(i + 1));
  out.add("lab", strs(lb));
  return true;
}

// smxlsm(): their section 6 simulation (Tables 2 and 3): per cell (ndim,
// n, err) one gauge and nstart SMACOF starts; the number of local minima
// and the starts ending in the lowest.
bool k_smxlsm(const Node &a, Node &out, std::string &err) {
  std::vector<double> nv, dv, ev;
  int ns, mi, seed;
  double p, tol;
  if (!getv(a, "n", nv, err) || !getv(a, "ndim", dv, err) || !getv(a, "err", ev, err) || !tnl::getq(a, p, err) ||
      !geti(a, "nstart", ns, err, 1) || !geti(a, "maxit", mi, err, 1) || !geti(a, "seed", seed, err, -2147483647) ||
      !getd(a, "tol", tol, err, 0, 1)) {
    return false;
  }
  bool ok = !nv.empty() && !dv.empty() && !ev.empty();
  for (double v : nv) ok = ok && v >= 3 && v <= 200 && v == std::floor(v);
  for (double v : dv) ok = ok && v >= 1 && v <= 50 && v == std::floor(v);
  for (double v : ev) ok = ok && v >= 0 && std::isfinite(v);
  if (!ok) {
    err = "`n` must be whole numbers 3-200, `ndim` whole numbers 1-50 and `err` non-negative percentages.";
    return false;
  }
  double work = 0;
  for (double n : nv) {
    for (double d : dv) work += n * n * d * ns * static_cast<double>(ev.size());
  }
  if (!cap(work, kutil::maxcell, "the design times `nstart`", err)) return false;
  rng g(seed);
  std::vector<double> cd, cn, ce, cm, cb, cs;
  for (double d : dv) {
    for (double n : nv) {
      for (double e : ev) {
        const int ni = static_cast<int>(n), di = static_cast<int>(d);
        const Mat D = tnl::gauge(ni, di, p, e, g);
        const Mat W(ni, ni, 1.0);
        Mat Wd = W;
        for (int i = 0; i < ni; ++i) Wd(i, i) = 0;
        std::vector<double> st, ms;
        std::vector<int> cl, nc;
        std::vector<Mat> Xm;
        bool stop;
        if (!tnl::census(D, Wd, di, p, ns, mi, g, st, cl, ms, nc, Xm, tol, stop)) {
          if (stop) return smx::intr(err, 0);
          err = "the dissimilarities and `w` must connect all the objects (missing values or zero weights split them).";
          return false;
        }
        cd.push_back(d);
        cn.push_back(n);
        ce.push_back(e);
        cm.push_back(static_cast<double>(ms.size()));
        cb.push_back(nc[0]);
        cs.push_back(ms[0]);
      }
    }
  }
  Node cl = list();
  cl.add("ndim", ivec(cd));
  cl.add("n", ivec(cn));
  cl.add("err", vec(ce));
  cl.add("nmin", ivec(cm));
  cl.add("nbest", ivec(cb));
  cl.add("best", vec(cs));
  cl.df = true;
  out.add("cells", cl);
  out.add("p", num(p));
  return true;
}

// smxgrv(): the gravity model of their eqs. 29-30 for a square table of
// counts N (rows cited, columns citing): the symmetric part S = (N + N')
// / 2 without the diagonal, m_i = sum_j S_ij, delta_ij = (m_i m_j /
// S_ij)^(1/2) and w_ij = 1 where S_ij > 0; NaN and w_ij = 0 where S_ij = 0.
bool k_smxgrv(const Node &a, Node &out, std::string &err) {
  Mat N;
  if (!getm(a, "N", N, err)) return false;
  const int n = N.r;
  bool ok = n >= 2 && N.c == n;
  for (double e : N.v) ok = ok && e >= 0 && std::isfinite(e);
  if (!ok) {
    err = "`N` must be a square table (at least 2 rows) of finite non-negative counts.";
    return false;
  }
  Mat S(n, n), D(n, n), W(n, n);
  std::vector<double> m(smx::z(n), 0.0);
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) {
      if (i != j) S(i, j) = (N(i, j) + N(j, i)) / 2;
      m[smx::z(i)] += S(i, j);
    }
  }
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) {
      if (i == j) continue;
      W(i, j) = S(i, j) > 0 ? 1.0 : 0.0;
      D(i, j) = S(i, j) > 0 ? std::sqrt(m[smx::z(i)] * m[smx::z(j)] / S(i, j)) : std::numeric_limits<double>::quiet_NaN();
    }
  }
  out.add("D", mnode(D));
  out.add("w", mnode(W));
  out.add("S", mnode(S));
  out.add("m", vec(m));
  return true;
}

}  // namespace svk
