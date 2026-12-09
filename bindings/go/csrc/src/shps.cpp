// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, scaling: the numerical studies of Van Deun and Groenen (2005,
// section 3) for the circle (p = 2) fit of shpfit(): a plain Newton-Raphson
// iteration on L(x) beside the majorisation from a grid of starts (their
// Figure 4) and from starts near the optimum (Table 2), and the simulation
// of the distance of the centre found to the true one (Figures 5, 6) with
// its analysis of variance (Table 3).
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "svk.h"
#include "kutil.h"

namespace svk {

namespace smx {
void box5(std::vector<double> v, double *b);
}  // namespace smx

namespace shps {

std::size_t sz(int i) { return static_cast<std::size_t>(i); }
const double NA = std::numeric_limits<double>::quiet_NaN();

// L(x) = sum d_i^2 - (sum d_i)^2 / n with its gradient g and Hessian H.
double lgh(const Mat &Z, const double *x, double *g, double *H) {
  const int n = Z.r;
  double s1 = 0, s2 = 0, a[2] = {0, 0}, Q[4] = {0, 0, 0, 0};
  for (int i = 0; i < n; ++i) {
    const double u0 = x[0] - Z(i, 0), u1 = x[1] - Z(i, 1), d = std::hypot(u0, u1);
    s1 += d;
    s2 += d * d;
    if (!(d > 0)) continue;
    a[0] += u0 / d;
    a[1] += u1 / d;
    const double d3 = d * d * d;
    Q[0] += 1 / d - u0 * u0 / d3;
    Q[1] += -u0 * u1 / d3;
    Q[3] += 1 / d - u1 * u1 / d3;
  }
  Q[2] = Q[1];
  if (g) {
    g[0] = g[1] = 0;
    for (int i = 0; i < n; ++i) {
      g[0] += 2 * (x[0] - Z(i, 0));
      g[1] += 2 * (x[1] - Z(i, 1));
    }
    g[0] -= 2 * s1 * a[0] / n;
    g[1] -= 2 * s1 * a[1] / n;
  }
  if (H) {
    for (int k = 0; k < 4; ++k) H[k] = (k == 0 || k == 3 ? 2.0 * n : 0.0) - 2.0 / n * (a[k / 2] * a[k % 2] + s1 * Q[k]);
  }
  // L as the sum of squared deviations from the mean distance: s2 - s1^2 / n
  // cancels far from the points
  (void)s2;
  double L = 0;
  for (int i = 0; i < n; ++i) {
    const double e = std::hypot(x[0] - Z(i, 0), x[1] - Z(i, 1)) - s1 / n;
    L += e * e;
  }
  return L;
}

// Newton-Raphson from x: x <- x - H^-1 g until the centre moves less than
// tol (cr = 0) or L changes less than tol (cr = 1); NaN when H is singular
// or the iterate leaves the finite numbers or walks off (below). it: the
// iterations.
double newton(const Mat &Z, double *x, double tol, int mi, int cr, int &it) {
  // far from the points L flattens towards its limit at infinity, and an
  // iterate walking off stopped where |dL| < tol, at a place rounding fixed
  // (machines differed): leaving 1000 spreads of the points is failure
  const int n = Z.r;
  double c0 = 0, c1 = 0, sp = 0;
  for (int i = 0; i < n; ++i) {
    c0 += Z(i, 0) / n;
    c1 += Z(i, 1) / n;
  }
  for (int i = 0; i < n; ++i) sp = std::max(sp, std::hypot(Z(i, 0) - c0, Z(i, 1) - c1));
  const double far = 1000 * (sp + std::hypot(x[0] - c0, x[1] - c1));
  double L = lgh(Z, x, nullptr, nullptr);
  for (it = 1; it <= mi; ++it) {
    double g[2], H[4];
    lgh(Z, x, g, H);
    const double det = H[0] * H[3] - H[1] * H[2];
    if (!(std::fabs(det) > 1e-300)) return NA;
    const double s0 = (H[3] * g[0] - H[1] * g[1]) / det, s1 = (H[0] * g[1] - H[2] * g[0]) / det;
    x[0] -= s0;
    x[1] -= s1;
    const double Ln = lgh(Z, x, nullptr, nullptr);
    if (!std::isfinite(Ln) || !(std::hypot(x[0] - c0, x[1] - c1) <= far)) return NA;
    const bool done = cr == 0 ? std::hypot(s0, s1) < tol : std::fabs(Ln - L) < tol;
    L = Ln;
    if (done) return L;
  }
  it = mi;
  return L;
}

// The majorisation of shpfit() (p = 2) from x, the same stopping rules.
double mjrz(const Mat &Z, double *x, double tol, int mi, int cr, int &it) {
  const int n = Z.r;
  double L = lgh(Z, x, nullptr, nullptr);
  for (it = 1; it <= mi; ++it) {
    double r0 = 0, xn[2] = {0, 0};
    std::vector<double> d(sz(n));
    for (int i = 0; i < n; ++i) {
      d[sz(i)] = std::hypot(x[0] - Z(i, 0), x[1] - Z(i, 1));
      r0 += d[sz(i)] / n;
    }
    // their eq. 16: x+ = mean_i (z_i + r0 u_i0 / d_i0), then relaxed
    for (int i = 0; i < n; ++i) {
      for (int s = 0; s < 2; ++s) {
        const double u = x[s] - Z(i, s);
        xn[s] += (Z(i, s) + (d[sz(i)] > 0 ? r0 * u / d[sz(i)] : 0)) / n;
      }
    }
    const double s0 = 2 * (xn[0] - x[0]), s1 = 2 * (xn[1] - x[1]);
    const double o[2] = {x[0], x[1]};
    x[0] += s0;
    x[1] += s1;
    double Ln = lgh(Z, x, nullptr, nullptr);
    if (Ln > L) {  // the relaxed step rose: the plain update
      x[0] = xn[0];
      x[1] = xn[1];
      Ln = lgh(Z, x, nullptr, nullptr);
    }
    const bool done = cr == 0 ? std::hypot(x[0] - o[0], x[1] - o[1]) < tol : std::fabs(Ln - L) < tol;
    L = Ln;
    if (done) return L;
  }
  it = mi;
  return L;
}

}  // namespace shps

// shpnr(): Newton-Raphson beside majorisation for the circle through z.
// From every start of the grid lim[0]..lim[1] by step (their Figure 4: the
// final L / n, stopped when L changes by less than tol), and from nst
// starts uniform on the disc of radius rad round the optimum (Table 2:
// minimum and range of the final L / n, fewest and most iterations,
// stopped when the centre moves by less than tol).
bool k_shpnr(const Node &a, Node &out, std::string &err) {
  using namespace shps;
  Mat Z;
  std::vector<double> lim;
  double st, tol, rad;
  int mi, ns, seed;
  if (!getm(a, "z", Z, err) || !getv(a, "lim", lim, err) || !getd(a, "step", st, err, 1e-9, HUGE_VAL) ||
      !getd(a, "tol", tol, err, 0, HUGE_VAL) || !geti(a, "maxit", mi, err, 1) || !geti(a, "nstart", ns, err, 0) ||
      !getd(a, "rad", rad, err, 0, HUGE_VAL) || !geti(a, "seed", seed, err, -2147483647)) {
    return false;
  }
  const int n = Z.r;
  if (Z.c != 2 || n < 3 || lim.size() != 2 || !(lim[1] > lim[0]) || (lim[1] - lim[0]) / st > 400) {
    err = "`z` must have two columns and three rows, `lim` two increasing numbers at most 400 steps apart.";
    return false;
  }
  std::vector<double> g;
  for (double v = lim[0]; v <= lim[1] + st * 1e-9; v += st) g.push_back(v);
  const int ng = static_cast<int>(g.size());
  Mat Fn(ng, ng), Fm(ng, ng);
  for (int i = 0; i < ng; ++i) {
    kutil::intr(static_cast<double>(ng));
    for (int j = 0; j < ng; ++j) {
      double x[2] = {g[sz(i)], g[sz(j)]}, y[2] = {g[sz(i)], g[sz(j)]};
      int it;
      Fn(i, j) = newton(Z, x, tol, mi, 1, it) / n;
      Fm(i, j) = mjrz(Z, y, tol, mi, 1, it) / n;
    }
  }
  out.add("x", vec(g));
  out.add("y", vec(g));
  out.add("znr", mnode(Fn));
  out.add("zmaj", mnode(Fm));
  // the optimum: majorisation from the centroid, run to 1e-12
  double c[2] = {0, 0};
  for (int i = 0; i < n; ++i) {
    c[0] += Z(i, 0) / n;
    c[1] += Z(i, 1) / n;
  }
  int it;
  mjrz(Z, c, 1e-13, 100000, 0, it);
  rng r(seed);
  double lo[2] = {HUGE_VAL, HUGE_VAL}, hi[2] = {-HUGE_VAL, -HUGE_VAL}, imn[2] = {HUGE_VAL, HUGE_VAL},
         imx[2] = {0, 0};
  for (int s = 0; s < ns; ++s) {
    const double ang = 2 * 3.14159265358979323846 * r.unif(), rr = rad * std::sqrt(r.unif());
    for (int m = 0; m < 2; ++m) {
      double x[2] = {c[0] + rr * std::cos(ang), c[1] + rr * std::sin(ang)};
      const double L = (m == 0 ? newton(Z, x, tol, mi, 0, it) : mjrz(Z, x, tol, mi, 0, it)) / n;
      if (!std::isfinite(L)) continue;
      lo[m] = std::min(lo[m], L);
      hi[m] = std::max(hi[m], L);
      imn[m] = std::min(imn[m], static_cast<double>(it));
      imx[m] = std::max(imx[m], static_cast<double>(it));
    }
  }
  Node t = list();
  Node mth;
  mth.k = Node::STR;
  mth.s = {"newton", "major"};
  t.add("method", mth);
  t.add("minfit", vec({lo[0], lo[1]}));
  t.add("range", vec({hi[0] - lo[0], hi[1] - lo[1]}));
  t.add("miniter", ivec({imn[0], imn[1]}));
  t.add("maxiter", ivec({imx[0], imx[1]}));
  out.add("table", t);
  out.add("center", vec({c[0], c[1]}));
  out.add("pts", mnode(Z));
  return true;
}

namespace shps {

// The balanced three-way analysis of variance of y (index ((i A-level * B
// + j) * C + k) * r + rep): sums of squares from the cell and margin means,
// F of A, B, AB against AC, BC, ABC (C random), of C, AC, BC, ABC against
// the residual; the effect size SS / SS total.
bool shpaov(const std::vector<double> &y, int A, int B, int C, int r, Node &out) {
  auto at = [&](int i, int j, int k, int q) { return y[sz(((i * B + j) * C + k) * r + q)]; };
  double m = 0;
  for (double v : y) m += v / y.size();
  std::vector<double> ma(sz(A)), mb(sz(B)), mc(sz(C)), mab(sz(A * B)), mac(sz(A * C)), mbc(sz(B * C)),
      mabc(sz(A * B * C));
  for (int i = 0; i < A; ++i) for (int j = 0; j < B; ++j) for (int k = 0; k < C; ++k) {
    double s = 0;
    for (int q = 0; q < r; ++q) s += at(i, j, k, q) / r;
    mabc[sz((i * B + j) * C + k)] = s;
    ma[sz(i)] += s / (B * C);
    mb[sz(j)] += s / (A * C);
    mc[sz(k)] += s / (A * B);
    mab[sz(i * B + j)] += s / C;
    mac[sz(i * C + k)] += s / B;
    mbc[sz(j * C + k)] += s / A;
  }
  double ss[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};  // a b c ab ac bc abc res tot
  for (int i = 0; i < A; ++i) for (int j = 0; j < B; ++j) for (int k = 0; k < C; ++k) {
    const double ea = ma[sz(i)] - m, eb = mb[sz(j)] - m, ec = mc[sz(k)] - m;
    const double eab = mab[sz(i * B + j)] - ma[sz(i)] - mb[sz(j)] + m;
    const double eac = mac[sz(i * C + k)] - ma[sz(i)] - mc[sz(k)] + m;
    const double ebc = mbc[sz(j * C + k)] - mb[sz(j)] - mc[sz(k)] + m;
    const double eabc = mabc[sz((i * B + j) * C + k)] - m - ea - eb - ec - eab - eac - ebc;
    const double e[7] = {ea, eb, ec, eab, eac, ebc, eabc};
    for (int t = 0; t < 7; ++t) ss[t] += r * e[t] * e[t];
    for (int q = 0; q < r; ++q) {
      const double d = at(i, j, k, q) - mabc[sz((i * B + j) * C + k)];
      ss[7] += d * d;
      ss[8] += (at(i, j, k, q) - m) * (at(i, j, k, q) - m);
    }
  }
  const double df[9] = {A - 1.0, B - 1.0, C - 1.0, (A - 1.0) * (B - 1), (A - 1.0) * (C - 1), (B - 1.0) * (C - 1),
                        (A - 1.0) * (B - 1) * (C - 1), A * B * C * (r - 1.0), A * B * C * r - 1.0};
  std::vector<double> S(ss, ss + 9), Df(df, df + 9), Ms(9, NA), F(9, NA), Ef(9, NA);
  for (int t = 0; t < 8; ++t) Ms[sz(t)] = df[t] > 0 ? ss[t] / df[t] : NA;
  // denominators: a / ac, b / bc, ab / abc, the rest / residual
  const int den[7] = {4, 5, 7, 6, 7, 7, 7};
  for (int t = 0; t < 7; ++t) {
    F[sz(t)] = Ms[sz(den[t])] > 0 ? Ms[sz(t)] / Ms[sz(den[t])] : NA;
    Ef[sz(t)] = ss[8] > 0 ? ss[t] / ss[8] : NA;
  }
  Node t = list(), src;
  src.k = Node::STR;
  src.s = {"e", "a", "n", "e x a", "e x n", "a x n", "e x a x n", "Residual", "Total"};
  t.add("source", src);
  t.add("SS", vec(S));
  t.add("df", ivec(Df));
  t.add("MS", vec(Ms));
  t.add("F", vec(F));
  t.add("effect", vec(Ef));
  out.add("table", t);
  return true;
}

}  // namespace shps

// shpsim(): their simulation (section 3). Per n, e and a, nrep times: n
// points at angles uniform on [0, a] degrees and radius 1 + e N(0, 1) about
// the origin, a start uniform on the unit disc, the majorisation stopped
// when the centre moves by less than tol; the distance of the centre found
// to the origin. The table: the analysis of variance of log distance with
// e and a fixed and n random (their Table 3): e, a and e x a are tested
// against their interactions with n, the rest against the residual.
bool k_shpsim(const Node &a, Node &out, std::string &err) {
  using namespace shps;
  std::vector<double> nv, ev, av;
  int nr, mi, seed;
  double tol;
  if (!getv(a, "n", nv, err) || !getv(a, "err", ev, err) || !getv(a, "angle", av, err) ||
      !geti(a, "nrep", nr, err, 2) || !getd(a, "tol", tol, err, 0, HUGE_VAL) || !geti(a, "maxit", mi, err, 1) ||
      !geti(a, "seed", seed, err, -2147483647)) {
    return false;
  }
  for (double v : nv) {
    if (!(v >= 3 && v <= 10000 && v == std::floor(v))) { err = "`n` must be whole numbers from 3."; return false; }
  }
  for (double v : ev) {
    if (!(v >= 0 && v < 1)) { err = "`err` must lie in [0, 1)."; return false; }
  }
  for (double v : av) {
    if (!(v > 0 && v <= 360)) { err = "`angle` must lie in (0, 360]."; return false; }
  }
  rng g(seed);
  const int A = static_cast<int>(ev.size()), B = static_cast<int>(av.size()), C = static_cast<int>(nv.size());
  std::vector<double> cn, ce, ca, cd, y;
  for (int ie = 0; ie < A; ++ie) for (int ia = 0; ia < B; ++ia) for (int in = 0; in < C; ++in) {
    const int n = static_cast<int>(nv[sz(in)]);
    for (int r = 0; r < nr; ++r) {
      Mat Z(n, 2);
      for (int i = 0; i < n; ++i) {
        const double t = av[sz(ia)] * 3.14159265358979323846 / 180 * g.unif(), rr = 1 + ev[sz(ie)] * g.norm();
        Z(i, 0) = rr * std::cos(t);
        Z(i, 1) = rr * std::sin(t);
      }
      const double ang = 2 * 3.14159265358979323846 * g.unif(), rs = std::sqrt(g.unif());
      double x[2] = {rs * std::cos(ang), rs * std::sin(ang)};
      int it;
      mjrz(Z, x, tol, mi, 0, it);
      const double d = std::max(std::hypot(x[0], x[1]), 1e-300);
      cn.push_back(n); ce.push_back(ev[sz(ie)]); ca.push_back(av[sz(ia)]); cd.push_back(d);
      y.push_back(std::log(d));
    }
  }
  Node cs = list();
  cs.add("n", ivec(cn)); cs.add("err", vec(ce)); cs.add("angle", vec(ca)); cs.add("dist", vec(cd));
  out.add("runs", cs);
  // box statistics of log10 distance per cell (their Figures 5, 6)
  std::vector<double> bn, be, ba, bx, ov, oc;
  for (std::size_t c0 = 0; c0 < cd.size(); c0 += sz(nr)) {
    std::vector<double> v;
    for (int q = 0; q < nr; ++q) v.push_back(std::log10(cd[c0 + sz(q)]));
    double b[5];
    smx::box5(v, b);
    // the values beyond the whiskers, drawn one by one as boxplot() does
    for (double e : v) {
      if (e < b[0] || e > b[4]) {
        ov.push_back(e);
        oc.push_back(static_cast<double>(bn.size() + 1));
      }
    }
    bx.insert(bx.end(), b, b + 5);
    bn.push_back(cn[c0]);
    be.push_back(ce[c0]);
    ba.push_back(ca[c0]);
  }
  Node bc = list();
  bc.add("n", ivec(bn)); bc.add("err", vec(be)); bc.add("angle", vec(ba));
  Mat BX(5, static_cast<int>(bn.size()));
  BX.v = bx;
  out.add("cells", bc);
  out.add("box", mnode(BX));
  out.add("out", vec(ov));
  out.add("outc", ivec(oc));
  return shpaov(y, A, B, C, nr, out);
}

}  // namespace svk
