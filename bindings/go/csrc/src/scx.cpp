// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, scaling: correspondence analysis (Borg and Groenen 2005,
// section 24.2; Greenacre 1984), the weighted Euclidean biplot (Greenacre
// and Groenen 2016), the vector model of unfolding (Tucker 1960; Borg and
// Groenen 2005, section 16.2) and the additive constant of Cailliez (1983)
// that makes dissimilarities Euclidean (Borg and Groenen 2005, section
// 19.3).
#include <algorithm>
#include <cmath>
#include <limits>

#include "kutil.h"
#include "svk.h"

namespace svk {

namespace scx {

std::size_t zc(int i) { return static_cast<std::size_t>(i); }

// sum over k < dims of the squared columns of m, row by row
std::vector<double> rss(const Mat &m, int dims) {
  std::vector<double> r(zc(m.r));
  for (int k = 0; k < dims; ++k) {
    for (int i = 0; i < m.r; ++i) r[zc(i)] += m(i, k) * m(i, k);
  }
  return r;
}

// The SVD of a with the dimensions of singular value above a relative 1e-12
// kept (at most kmax).
// scale: a size the singular values are measured against when all of them
// are small (corran: 1, the largest a singular value of its S can be), so
// that rounding noise of an exactly rank-deficient matrix (a few ulp, more
// or fewer where a compiler fuses a*b + c) is not taken for a dimension
int tsvd(const Mat &a, int kmax, Mat &u, std::vector<double> &d, Mat &v, double scale = 1e-300) {
  svd(a, u, d, v);
  int K = 0;
  while (K < static_cast<int>(d.size()) && K < kmax && d[zc(K)] > 1e-12 * std::max(d[0], scale)) ++K;
  return K;
}

}  // namespace scx

using scx::zc;

// --- correspondence analysis ------------------------------------------------------

bool k_corran(const Node &a, Node &out, std::string &err) {
  Mat F;
  if (!getm(a, "tbl", F, err)) return false;
  const int I = F.r, J = F.c;
  if (I < 2 || J < 2) {
    err = "`tbl` must be a table of two rows and two columns at least.";
    return false;
  }
  double n = 0;
  for (double e : F.v) {
    if (!(e >= 0)) {
      err = "`tbl` must hold non-negative numbers (counts or rates).";
      return false;
    }
    n += e;
  }
  std::vector<double> r(zc(I)), c(zc(J));
  for (int j = 0; j < J; ++j) {
    for (int i = 0; i < I; ++i) {
      r[zc(i)] += F(i, j) / n;
      c[zc(j)] += F(i, j) / n;
    }
  }
  for (int i = 0; i < I; ++i) {
    if (!(r[zc(i)] > 0)) {
      err = msg("`tbl` row %d is all zero: it has no profile.", i + 1);
      return false;
    }
  }
  for (int j = 0; j < J; ++j) {
    if (!(c[zc(j)] > 0)) {
      err = msg("`tbl` column %d is all zero: it has no profile.", j + 1);
      return false;
    }
  }
  // S = Dr^-1/2 (P - r c') Dc^-1/2 = U Phi V'
  Mat S(I, J);
  for (int j = 0; j < J; ++j) {
    for (int i = 0; i < I; ++i) S(i, j) = (F(i, j) / n - r[zc(i)] * c[zc(j)]) / std::sqrt(r[zc(i)] * c[zc(j)]);
  }
  Mat U, V;
  std::vector<double> ph;
  const int K = scx::tsvd(S, std::min(I, J) - 1, U, ph, V, 1.0);
  if (K == 0) {
    err = "`tbl` has independent rows and columns exactly: no dimension to show.";
    return false;
  }
  Mat rp(I, K), rs(I, K), cp(J, K), cs(J, K);
  double ti = 0;
  std::vector<double> in(zc(K)), sh(zc(K));
  for (int k = 0; k < K; ++k) {
    in[zc(k)] = ph[zc(k)] * ph[zc(k)];
    ti += in[zc(k)];
    for (int i = 0; i < I; ++i) {
      rs(i, k) = U(i, k) / std::sqrt(r[zc(i)]);
      rp(i, k) = rs(i, k) * ph[zc(k)];
    }
    for (int j = 0; j < J; ++j) {
      cs(j, k) = V(j, k) / std::sqrt(c[zc(j)]);
      cp(j, k) = cs(j, k) * ph[zc(k)];
    }
  }
  for (int k = 0; k < K; ++k) sh[zc(k)] = in[zc(k)] / ti;
  // inertia of a point (mass times squared chi-square distance to the
  // centroid), its contributions to the axes and the axes' to it
  const std::vector<double> rd = scx::rss(rp, K), cd = scx::rss(cp, K);
  Mat rct(I, K), rco(I, K), cct(J, K), cco(J, K);
  std::vector<double> rin(zc(I)), cin(zc(J));
  for (int i = 0; i < I; ++i) {
    rin[zc(i)] = r[zc(i)] * rd[zc(i)];
    for (int k = 0; k < K; ++k) {
      rct(i, k) = r[zc(i)] * rp(i, k) * rp(i, k) / in[zc(k)];
      rco(i, k) = rd[zc(i)] > 0 ? rp(i, k) * rp(i, k) / rd[zc(i)] : 0.0;
    }
  }
  for (int j = 0; j < J; ++j) {
    cin[zc(j)] = c[zc(j)] * cd[zc(j)];
    for (int k = 0; k < K; ++k) {
      cct(j, k) = c[zc(j)] * cp(j, k) * cp(j, k) / in[zc(k)];
      cco(j, k) = cd[zc(j)] > 0 ? cp(j, k) * cp(j, k) / cd[zc(j)] : 0.0;
    }
  }
  out.add("sv", vec(std::vector<double>(ph.begin(), ph.begin() + K)));
  out.add("inertia", vec(in));
  out.add("share", vec(sh));
  out.add("total", num(ti));
  out.add("chisq", num(n * ti));
  out.add("df", ival(static_cast<double>(I - 1) * (J - 1)));
  out.add("rmass", vec(r));
  out.add("cmass", vec(c));
  out.add("rowp", mnode(rp));
  out.add("rows", mnode(rs));
  out.add("colp", mnode(cp));
  out.add("cols", mnode(cs));
  out.add("rin", vec(rin));
  out.add("cin", vec(cin));
  out.add("rctr", mnode(rct));
  out.add("rcor", mnode(rco));
  out.add("cctr", mnode(cct));
  out.add("ccor", mnode(cco));
  return true;
}

// --- weighted Euclidean biplot -------------------------------------------------------

bool k_webip(const Node &a, Node &out, std::string &err) {
  Mat X, D;
  std::vector<double> r;
  int mi;
  double tol;
  if (!getm(a, "X", X, err) || !getm(a, "D", D, err) || !getv(a, "mass", r, err, false, true) ||
      !geti(a, "maxit", mi, err, 1) || !getd(a, "tol", tol, err, 0, HUGE_VAL)) {
    return false;
  }
  const int n = X.r, m = X.c;
  if (n < 3 || m < 1) {
    err = "`X` must have three rows (cases) at least.";
    return false;
  }
  if (D.r != n || D.c != n) {
    err = msg("`D` must be a %d by %d matrix of dissimilarities between the rows of `X`.", n, n);
    return false;
  }
  for (double e : D.v) {
    if (!(e >= 0) || !std::isfinite(e)) {
      err = "`D` must hold finite non-negative dissimilarities.";
      return false;
    }
  }
  if (r.empty()) r.assign(zc(n), 1.0 / n);
  if (static_cast<int>(r.size()) != n) {
    err = msg("`mass` must be NULL or %d non-negative numbers, one per row of `X`.", n);
    return false;
  }
  double rt = 0;
  for (double e : r) {
    if (!(e >= 0)) {
      err = "`mass` must hold non-negative numbers.";
      return false;
    }
    rt += e;
  }
  if (!(rt > 0)) {
    err = "`mass` must not be all zero.";
    return false;
  }
  for (double &e : r) e /= rt;
  // a_k = sum_{i<j} r_i r_j (x_ik - x_jk)^2; the update w_k <- b_k(s) / a_k
  // with b_k(s) = s_k sum_{i<j} r_i r_j c_ij (x_ik - x_jk)^2, c_ij = delta /
  // d_ij(s) (0 when d_ij(s) = 0): Greenacre and Groenen (2016, Appendix 1).
  std::vector<double> ak(zc(m));
  double ed = 0;
  for (int j = 1; j < n; ++j) {
    for (int i = 0; i < j; ++i) {
      const double rr = r[zc(i)] * r[zc(j)];
      ed += rr * D(i, j) * D(i, j);
      for (int k = 0; k < m; ++k) ak[zc(k)] += rr * (X(i, k) - X(j, k)) * (X(i, k) - X(j, k));
    }
  }
  for (int k = 0; k < m; ++k) {
    if (!(ak[zc(k)] > 0)) {
      err = msg("`X` column %d is constant (over the rows with mass): it gets no weight.", k + 1);
      return false;
    }
  }
  if (!(ed > 0)) {
    err = "`D` must not be all zero.";
    return false;
  }
  std::vector<double> w(zc(m), 1.0);
  auto dist = [&](const std::vector<double> &s, int i, int j) {
    double v = 0;
    for (int k = 0; k < m; ++k) v += s[zc(k)] * s[zc(k)] * (X(i, k) - X(j, k)) * (X(i, k) - X(j, k));
    return std::sqrt(v);
  };
  auto stress = [&](const std::vector<double> &s) {
    double v = 0;
    for (int j = 1; j < n; ++j) {
      for (int i = 0; i < j; ++i) {
        const double e = D(i, j) - dist(s, i, j);
        v += r[zc(i)] * r[zc(j)] * e * e;
      }
    }
    return v / ed;
  };
  double st = stress(w);
  int it = 0;
  for (it = 1; it <= mi; ++it) {
    if (kutil::stop(static_cast<double>(n) * n * m)) {
      err.clear();
      return false;
    }
    std::vector<double> b(zc(m));
    for (int j = 1; j < n; ++j) {
      for (int i = 0; i < j; ++i) {
        const double d = dist(w, i, j);
        if (!(d > 0)) continue;
        const double cc = r[zc(i)] * r[zc(j)] * D(i, j) / d;
        for (int k = 0; k < m; ++k) b[zc(k)] += cc * (X(i, k) - X(j, k)) * (X(i, k) - X(j, k));
      }
    }
    std::vector<double> wn(zc(m));
    for (int k = 0; k < m; ++k) wn[zc(k)] = w[zc(k)] * b[zc(k)] / ak[zc(k)];
    const double sn = stress(wn);
    const bool done = std::fabs(st - sn) <= tol * std::max(st, 1e-300);
    w = wn;
    st = sn;
    if (done) break;
  }
  if (it > mi) it = mi;
  double sdd = 0, sdl = 0;
  Mat Dw(n, n);
  for (int j = 0; j < n; ++j) {
    kutil::intr(static_cast<double>(n));
    for (int i = 0; i < n; ++i) Dw(i, j) = i == j ? 0.0 : dist(w, i, j);
  }
  for (int j = 1; j < n; ++j) {
    for (int i = 0; i < j; ++i) {
      sdl += r[zc(i)] * r[zc(j)] * D(i, j) * Dw(i, j);
      sdd += r[zc(i)] * r[zc(j)] * Dw(i, j) * Dw(i, j);
    }
  }
  // the biplot: Y = (I - 1 r')X, S = Dr^1/2 Y Dw^1/2 = U Dalpha V', with
  // Dw = diag(w^2); F = Dr^-1/2 U Dalpha, A = Dw^-1/2 V, Gamma = Dw^1/2 V,
  // Gamma* = V (Greenacre and Groenen 2016, eqs. 4-9)
  std::vector<double> xm(zc(m));
  for (int k = 0; k < m; ++k) {
    for (int i = 0; i < n; ++i) xm[zc(k)] += r[zc(i)] * X(i, k);
  }
  Mat S(n, m);
  for (int k = 0; k < m; ++k) {
    for (int i = 0; i < n; ++i) S(i, k) = std::sqrt(r[zc(i)]) * (X(i, k) - xm[zc(k)]) * w[zc(k)];
  }
  Mat U, V;
  std::vector<double> al;
  const int K = scx::tsvd(S, std::min(n - 1, m), U, al, V);
  Mat Fr(n, K), A(m, K), G(m, K), Gs(m, K), rct(n, K), rco(n, K), cct(m, K), cco(m, K);
  std::vector<double> in(zc(K));
  double ti = 0;
  for (int k = 0; k < K; ++k) {
    in[zc(k)] = al[zc(k)] * al[zc(k)];
    ti += in[zc(k)];
  }
  for (int k = 0; k < K; ++k) {
    for (int i = 0; i < n; ++i) Fr(i, k) = r[zc(i)] > 0 ? U(i, k) * al[zc(k)] / std::sqrt(r[zc(i)]) : 0.0;
    for (int j = 0; j < m; ++j) {
      Gs(j, k) = V(j, k);
      G(j, k) = w[zc(j)] * V(j, k);
      A(j, k) = w[zc(j)] > 0 ? V(j, k) / w[zc(j)] : std::numeric_limits<double>::quiet_NaN();
    }
  }
  for (int i = 0; i < n; ++i) {
    double t = 0;
    for (int k = 0; k < K; ++k) t += r[zc(i)] * Fr(i, k) * Fr(i, k);
    for (int k = 0; k < K; ++k) {
      const double e = r[zc(i)] * Fr(i, k) * Fr(i, k);
      rct(i, k) = e / in[zc(k)];
      rco(i, k) = t > 0 ? e / t : 0.0;
    }
  }
  for (int j = 0; j < m; ++j) {
    double t = 0;
    for (int k = 0; k < K; ++k) t += in[zc(k)] * V(j, k) * V(j, k);
    for (int k = 0; k < K; ++k) {
      cct(j, k) = V(j, k) * V(j, k);
      cco(j, k) = t > 0 ? in[zc(k)] * V(j, k) * V(j, k) / t : 0.0;
    }
  }
  std::vector<double> sh(zc(K));
  for (int k = 0; k < K; ++k) sh[zc(k)] = in[zc(k)] / ti;
  out.add("w", vec(w));
  out.add("stress", num(st));
  out.add("tucker", num(sdd > 0 ? sdl * sdl / (ed * sdd) : 0.0));
  out.add("iter", ival(it));
  out.add("conv", lgl(it < mi));
  out.add("dw", mnode(Dw));
  out.add("mass", vec(r));
  out.add("sv", vec(std::vector<double>(al.begin(), al.begin() + K)));
  out.add("inertia", vec(in));
  out.add("share", vec(sh));
  out.add("rowp", mnode(Fr));
  out.add("axes", mnode(A));
  out.add("cols", mnode(G));
  out.add("colc", mnode(Gs));
  out.add("rctr", mnode(rct));
  out.add("rcor", mnode(rco));
  out.add("cctr", mnode(cct));
  out.add("ccor", mnode(cco));
  return true;
}

// --- vector model of unfolding --------------------------------------------------------

namespace scx {

// min over ||y|| = 1 of y'My - 2h'y (M = X'X): with M = V diag(l) V' and
// g = V'h the minimiser is y = (M - mu I)^-1 h, mu <= l_min the root of
// sum g_k^2 / (l_k - mu)^2 = 1 (bisection on [l_min - ||h||, l_min]); when
// g has no weight on the smallest eigenvector and the other terms sum to at
// most 1 at mu = l_min, that eigenvector takes the rest of the unit length.
std::vector<double> sphls(const Mat &M, const std::vector<double> &h) {
  const int m = M.r;
  std::vector<double> l, g(zc(m), 0.0), y(zc(m), 0.0), c(zc(m), 0.0);
  Mat V;
  eigsym(M, l, V);
  double hn = 0;
  for (int k = 0; k < m; ++k) {
    kutil::intr(static_cast<double>(m));
    for (int i = 0; i < m; ++i) g[zc(k)] += V(i, k) * h[zc(i)];
    hn += h[zc(k)] * h[zc(k)];
  }
  hn = std::sqrt(hn);
  const double lm = l.back(), sc = std::max(1.0, std::fabs(l[0]));
  auto f = [&](double mu, bool skip) {
    double s = 0;
    for (int k = 0; k < m; ++k) {
      if (skip && std::fabs(l[zc(k)] - lm) <= 1e-12 * sc) continue;
      s += g[zc(k)] * g[zc(k)] / ((l[zc(k)] - mu) * (l[zc(k)] - mu));
    }
    return s;
  };
  double wm = 0;  // the weight of h on the eigenvectors of l_min
  for (int k = 0; k < m; ++k) {
    if (std::fabs(l[zc(k)] - lm) <= 1e-12 * sc) wm += g[zc(k)] * g[zc(k)];
  }
  if (wm <= 1e-24 * std::max(1.0, hn * hn) && f(lm, true) <= 1) {
    double s = 0;
    int kk = m - 1;
    for (int k = 0; k < m; ++k) {
      if (std::fabs(l[zc(k)] - lm) <= 1e-12 * sc) {
        kk = k;
        continue;
      }
      c[zc(k)] = g[zc(k)] / (l[zc(k)] - lm);
      s += c[zc(k)] * c[zc(k)];
    }
    c[zc(kk)] = std::sqrt(std::max(0.0, 1 - s));
  } else {
    double lo = lm - std::max(hn, 1e-300), hi = lm;
    for (int it = 0; it < 300 && hi - lo > 1e-15 * std::max(1.0, std::fabs(lo)); ++it) {
      const double mu = 0.5 * (lo + hi);
      (f(mu, false) > 1 ? hi : lo) = mu;
    }
    for (int k = 0; k < m; ++k) c[zc(k)] = g[zc(k)] / (l[zc(k)] - lo);
  }
  double nn = 0;
  for (int k = 0; k < m; ++k) {
    kutil::intr(static_cast<double>(m));
    for (int i = 0; i < m; ++i) y[zc(i)] += V(i, k) * c[zc(k)];
  }
  for (double e : y) nn += e * e;
  nn = std::sqrt(nn);
  for (double &e : y) e = nn > 0 ? e / nn : 0.0;
  if (!(nn > 0)) y[0] = 1;
  return y;
}

// Rows of Y set by sphls() against the columns of P, X fixed.
void ystep(const Mat &P, const Mat &X, Mat &Y) {
  const Mat M = tmul(X, X), H = tmul(P, X);  // H(j, .) = (X' p_j)'
  std::vector<double> h(zc(X.c));
  for (int j = 0; j < P.c; ++j) {
    for (int q = 0; q < X.c; ++q) h[zc(q)] = H(j, q);
    const std::vector<double> y = sphls(M, h);
    for (int q = 0; q < X.c; ++q) Y(j, q) = y[zc(q)];
  }
}

double vrss(const Mat &P, const Mat &X, const Mat &Y) {
  const Mat F = mult(X, Y);
  double s = 0;
  for (std::size_t e = 0; e < F.v.size(); ++e) s += (F.v[e] - P.v[e]) * (F.v[e] - P.v[e]);
  return s;
}

}  // namespace scx

bool k_vecunf(const Node &a, Node &out, std::string &err) {
  Mat P, XS;
  int nd, mi;
  bool ct, un;
  double tl;
  if (!getm(a, "P", P, err) || !geti(a, "ndim", nd, err, 1) || !getb(a, "ctr", ct, err) ||
      !getm(a, "xs", XS, err, false, true) || !getb(a, "unit", un, err) || !geti(a, "maxit", mi, err, 1) ||
      !getd(a, "tol", tl, err, 0, HUGE_VAL)) {
    return false;
  }
  const int n = P.r, N = P.c;
  if (n < 2 || N < 1) {
    err = "`P` must have two rows (objects) at least.";
    return false;
  }
  if (ct) {
    for (int j = 0; j < N; ++j) {
      double s = 0;
      for (int i = 0; i < n; ++i) s += P(i, j) / n;
      for (int i = 0; i < n; ++i) P(i, j) -= s;
    }
  }
  double tss = 0;
  for (double e : P.v) tss += e * e;
  if (!(tss > 0)) {
    err = "`P` is all zero (after centring): no preference to show.";
    return false;
  }
  Mat X, Y;
  std::vector<double> sv;
  double rs = 0;
  if (XS.v.empty()) {
    // L(X; Y) = ||X Y' - P||^2: P = K Lambda L', X = K Lambda, Y = L
    if (nd > std::min(n, N)) {
      err = msg("`ndim` must be at most %d, the smaller side of `P`.", std::min(n, N));
      return false;
    }
    Mat K, L;
    svd(P, K, sv, L);
    X = Mat(n, nd);
    Y = Mat(N, nd);
    for (int q = 0; q < nd; ++q) {
      for (int i = 0; i < n; ++i) X(i, q) = K(i, q) * sv[zc(q)];
      for (int j = 0; j < N; ++j) Y(j, q) = L(j, q);
    }
    for (std::size_t q = zc(nd); q < sv.size(); ++q) rs += sv[q] * sv[q];
  } else {
    // external: Y = P' X (X'X)^-1, least squares for the given objects
    if (XS.r != n) {
      err = msg("`xs` must have %d rows, one per object (row of `P`).", n);
      return false;
    }
    X = XS;
    Mat Xi;
    if (!inv(tmul(X, X), Xi)) {
      err = "`xs` must have columns that are not collinear.";
      return false;
    }
    Y = mul(tmul(P, X), Xi);
    const Mat H = mult(X, Y);
    for (std::size_t e = 0; e < H.v.size(); ++e) rs += (H.v[e] - P.v[e]) * (H.v[e] - P.v[e]);
  }
  double rs0 = rs;
  int it = 0;
  bool cv = true;
  if (un && XS.v.empty()) {
    // Mdpref (Chang and Carroll 1969): the SVD, then rows of Y set to unit
    // length; then alternating least squares on (16.2)
    for (int j = 0; j < N; ++j) {
      double s = 0;
      for (int q = 0; q < nd; ++q) s += Y(j, q) * Y(j, q);
      if (!(s > 1e-24)) {
        err = msg("column %d of `P` has no part in the first %d dimensions: its unit vector is undefined.", j + 1, nd);
        return false;
      }
      for (int q = 0; q < nd; ++q) Y(j, q) /= std::sqrt(s);
    }
    rs0 = scx::vrss(P, X, Y);
    double r = rs0;
    cv = false;
    while (it < mi && !cv) {
      if (kutil::stop(static_cast<double>(n) * N * nd)) {
        err.clear();
        return false;
      }
      Mat Yi;
      if (!inv(tmul(Y, Y), Yi)) {
        err = "the unit vectors span fewer than `ndim` dimensions: lower `ndim`.";
        return false;
      }
      X = mul(mul(P, Y), Yi);
      scx::ystep(P, X, Y);
      const double rn = scx::vrss(P, X, Y);
      cv = r - rn <= tl * std::max(rn, 1e-300);
      r = rn;
      ++it;
    }
    rs = r;
  } else if (un) {
    scx::ystep(P, X, Y);
    rs = scx::vrss(P, X, Y);
  }
  out.add("coords", mnode(X));
  out.add("vectors", mnode(Y));
  out.add("sv", vec(sv));
  out.add("rss", num(rs));
  out.add("fit", num(1 - rs / tss));
  if (un) {
    out.add("rss0", num(rs0));
    out.add("iter", ival(it));
    out.add("conv", lgl(cv));
  }
  return true;
}

// --- additive constant ------------------------------------------------------------------

namespace scx {

// The smallest eigenvalue of B*(c) = -1/2 J ((delta + c)^2, 0 diagonal) J
// over its largest absolute eigenvalue.
double lmin(const Mat &D, double c, std::vector<double> &ev) {
  const int n = D.r;
  Mat A(n, n);
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) A(i, j) = i == j ? 0.0 : (D(i, j) + c) * (D(i, j) + c);
  }
  std::vector<double> rm(zc(n));
  double gm = 0;
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) rm[zc(i)] += A(i, j) / n;
    gm += rm[zc(i)] / n;
  }
  Mat B(n, n);
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) B(i, j) = -0.5 * (A(i, j) - rm[zc(i)] - rm[zc(j)] + gm);
  }
  Mat vc;
  eigsym(B, ev, vc);
  double mx = 0;
  for (double e : ev) mx = std::max(mx, std::fabs(e));
  return mx > 0 ? ev.back() / mx : 0.0;
}

}  // namespace scx

namespace scx {

// -1/2 J A J for a symmetric A with a zero diagonal.
Mat dcen(const Mat &A) {
  const int n = A.r;
  std::vector<double> rm(zc(n));
  double gm = 0;
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) rm[zc(i)] += A(i, j) / n;
    gm += rm[zc(i)] / n;
  }
  Mat B(n, n);
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) B(i, j) = -0.5 * (A(i, j) - rm[zc(i)] - rm[zc(j)] + gm);
  }
  return B;
}

// sum over the first r columns q of Q of q' M q.
double qtr(const Mat &M, const Mat &Q, int r) {
  const int n = M.r;
  double s = 0;
  for (int k = 0; k < r; ++k) {
    for (int i = 0; i < n; ++i) {
      double t = 0;
      for (int j = 0; j < n; ++j) t += M(i, j) * Q(j, k);
      s += Q(i, k) * t;
    }
  }
  return s;
}

// Messick and Abelson (1956), Borg and Groenen (2005) eq. 19.7: with the
// first r eigenvectors q of B*(c_k), c_(k+1) is the larger real root of
// tr B*(c) = sum q' B*(c) q, a quadratic in c since
// B*(c) = B + 2 c B_r + (c^2 / 2) J.
bool maest(const Mat &D, int r, double c0, int mi, double tol, Node &out, std::string &err) {
  const int n = D.r;
  Mat A2(n, n), A1(n, n), Jm(n, n);
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) {
      A1(i, j) = i == j ? 0.0 : D(i, j);
      A2(i, j) = A1(i, j) * A1(i, j);
      Jm(i, j) = (i == j ? 1.0 : 0.0) - 1.0 / n;
    }
  }
  const Mat B = dcen(A2), Br = dcen(A1);
  double tB = 0, tR = 0;
  for (int i = 0; i < n; ++i) {
    tB += B(i, i);
    tR += Br(i, i);
  }
  std::vector<double> cs{c0}, ev, rt(2, 0.0);
  double c = c0;
  bool conv = false;
  int it = 0;
  while (it < mi && !conv) {
    if (kutil::stop(static_cast<double>(n) * n * n)) {
      err.clear();
      return false;
    }
    Mat Bs(n, n), Q;
    for (std::size_t e = 0; e < Bs.v.size(); ++e) Bs.v[e] = B.v[e] + 2 * c * Br.v[e] + 0.5 * c * c * Jm.v[e];
    eigsym(Bs, ev, Q);
    const double qa = 0.5 * ((n - 1) - qtr(Jm, Q, r)), qb = 2 * (tR - qtr(Br, Q, r)), qc = tB - qtr(B, Q, r);
    const double ds = qb * qb - 4 * qa * qc;
    if (!(qa > 0) || ds < 0) {
      err = msg("eq. 19.7 has no real root at step %d (c = %g): start from a larger `c0`.", it + 1, c);
      return false;
    }
    const double sq = std::sqrt(ds);
    rt[0] = (-qb - sq) / (2 * qa);
    rt[1] = (-qb + sq) / (2 * qa);
    const double cn = rt[1];
    conv = std::fabs(cn - c) <= tol * std::max(1.0, std::fabs(c));
    c = cn;
    cs.push_back(c);
    ++it;
  }
  Mat Dc(n, n);
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) Dc(i, j) = i == j ? 0.0 : D(i, j) + c;
  }
  std::vector<double> e0;
  lmin(D, c, ev);
  lmin(D, 0.0, e0);
  out.add("c", num(c));
  out.add("D", mnode(Dc));
  out.add("ev", vec(ev));
  out.add("ev0", vec(e0));
  out.add("floor", lgl(false));
  out.add("type", str("ma"));
  out.add("ndim", ival(r));
  out.add("c0", num(c0));
  out.add("cs", vec(cs));
  out.add("roots", vec(rt));
  out.add("iter", ival(it));
  out.add("conv", lgl(conv));
  return true;
}

// The triangle-inequality constant max(0, max_(i,j,k) delta_ij - delta_ik
// - delta_kj) over distinct i, j, k (Borg and Groenen 2005, p. 424).
double tric(const Mat &D) {
  const int n = D.r;
  double m = 0;
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) {
      kutil::intr(static_cast<double>(n));
      for (int k = 0; k < n; ++k) {
        if (i != j && j != k && i != k) m = std::max(m, D(i, j) - D(i, k) - D(k, j));
      }
    }
  }
  return m;
}

}  // namespace scx

bool k_addcst(const Node &a, Node &out, std::string &err) {
  Mat D;
  if (!getm(a, "D", D, err)) return false;
  const int n = D.r;
  if (D.c != n || n < 3) {
    err = "`D` must be a square matrix with three rows at least.";
    return false;
  }
  double mn = HUGE_VAL, mx = 0;
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) {
      if (i == j) continue;
      const double e = D(i, j);
      if (!std::isfinite(e) || std::fabs(e - D(j, i)) > 1e-10 * std::max(1.0, std::fabs(e))) {
        err = "`D` must be a symmetric matrix of finite dissimilarities.";
        return false;
      }
      mn = std::min(mn, e);
      mx = std::max(mx, std::fabs(e));
    }
  }
  std::string ty = "cailliez";
  if (const Node *tn = a.at("type")) {
    if (!(tn->k == Node::STR && tn->s.size() == 1 && (tn->s[0] == "cailliez" || tn->s[0] == "ma"))) {
      err = "`type` must be one of \"cailliez\", \"ma\".";
      return false;
    }
    ty = tn->s[0];
  }
  if (ty == "ma") {
    int r, mi;
    double tol, c0 = scx::tric(D);
    if (!geti(a, "ndim", r, err, 1) || !geti(a, "maxit", mi, err, 1) || !getd(a, "tol", tol, err, 0, HUGE_VAL) ||
        (a.at("c0") && !getd(a, "c0", c0, err, -mn, HUGE_VAL))) {
      return false;
    }
    if (r > n - 2) {
      err = msg("`ndim` must be at most %d (n - 2) with type = \"ma\".", n - 2);
      return false;
    }
    return scx::maest(D, r, c0, mi, tol, out, err);
  }
  // Euclidean at c iff B*(c) is positive semidefinite, which holds for every
  // c >= c* (Cailliez 1983): bisection on c over [-min delta, hi], hi
  // doubled until B*(hi) is positive semidefinite.
  const double tol = -1e-12;
  std::vector<double> ev;
  double lo = -mn, hi = std::max(1.0, mx);
  int k = 0;
  while (scx::lmin(D, hi, ev) < tol) {
    hi *= 2;
    if (++k > 200) {
      err = "no additive constant was found below 2^200: the dissimilarities are not finite enough.";
      return false;
    }
  }
  const bool floor = scx::lmin(D, lo, ev) >= tol;
  if (!floor) {
    for (int it = 0; it < 200 && hi - lo > 1e-13 * std::max(1.0, std::fabs(hi)); ++it) {
      if (kutil::stop(static_cast<double>(n) * n * n)) {
        err.clear();
        return false;
      }
      const double c = 0.5 * (lo + hi);
      (scx::lmin(D, c, ev) >= tol ? hi : lo) = c;
    }
  }
  const double c = floor ? lo : hi;
  scx::lmin(D, c, ev);
  Mat Dc(n, n);
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) Dc(i, j) = i == j ? 0.0 : D(i, j) + c;
  }
  std::vector<double> e0;
  scx::lmin(D, 0.0, e0);
  out.add("c", num(c));
  out.add("D", mnode(Dc));
  out.add("ev", vec(ev));
  out.add("ev0", vec(e0));
  out.add("floor", lgl(floor));
  return true;
}

}  // namespace svk
