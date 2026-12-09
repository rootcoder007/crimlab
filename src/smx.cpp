// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, scaling: SMACOF with linear constraints on the configuration
// (De Leeuw and Heiser 1980), Minkowski distances for p >= 1 with distance
// smoothing (Groenen, Mathar and Heiser 1995; Groenen, Heiser and Meulman
// 1999) and several random starts (smacf()
// with cons, p or nstart); unfolding with an interval transformation, the
// PREFSCAL penalty of Busing, Groenen and Heiser (2005) and fixed stimuli
// (smunf() with type, pen or xs); unidimensional scaling by local pairwise
// interchange (udscl()); and the Gower and slide-vector models of
// asymmetric proximities (asymds()). Borg and Groenen (2005), chapters 10,
// 13, 15, 16, 17 and 23.
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <utility>

#include "kutil.h"
#include "smx.h"
#include "svk.h"

namespace svk {

namespace smx {

std::size_t z(int i) { return static_cast<std::size_t>(i); }

bool intr(std::string &err, double w) {
  if (!kutil::stop(w)) return false;
  err.clear();
  return true;
}

// Minkowski distance of rows i and j of x.
double mdist(const Mat &x, int i, int j, double p) {
  if (p == 2.0) {
    double s = 0;
    for (int k = 0; k < x.c; ++k) s += (x(i, k) - x(j, k)) * (x(i, k) - x(j, k));
    return std::sqrt(s);
  }
  double s = 0;
  if (std::isinf(p)) {
    for (int k = 0; k < x.c; ++k) s = std::max(s, std::fabs(x(i, k) - x(j, k)));
    return s;
  }
  for (int k = 0; k < x.c; ++k) s += std::pow(std::fabs(x(i, k) - x(j, k)), p);
  return std::pow(s, 1.0 / p);
}

// The smoother of |t| of Groenen, Heiser and Meulman (1999, eq. 5),
// h_e(t) = t^2 / (2e) + e/2 for |t| < e and |t| otherwise, and its slope.
double hs(double t, double e) {
  const double a = std::fabs(t);
  return e > 0 && a < e ? 0.5 * t * t / e + 0.5 * e : a;
}

double hd(double t, double e) {
  if (e > 0 && std::fabs(t) < e) return t / e;
  return t > 0 ? 1.0 : (t < 0 ? -1.0 : 0.0);
}

// The Minkowski norm (p = Inf: the largest) of the h_e of the vector u.
double snorm(const std::vector<double> &u, double p, double e) {
  double s = 0;
  for (double t : u) s = std::isinf(p) ? std::max(s, hs(t, e)) : s + std::pow(hs(t, e), p);
  return std::isinf(p) ? s : std::pow(s, 1.0 / p);
}

// Distance of rows i and j: Minkowski, or smoothed (eq. 7) when e > 0.
double sdist(const Mat &x, int i, int j, double p, double e) {
  if (!(e > 0)) return mdist(x, i, j, p);
  std::vector<double> u(static_cast<std::size_t>(x.c));
  for (int k = 0; k < x.c; ++k) u[static_cast<std::size_t>(k)] = x(i, k) - x(j, k);
  return snorm(u, p, e);
}

// Raw stress over i < j: sum w (delta - d)^2.
double rstress(const Mat &X, const Mat &D, const Mat &W, double p, double sm) {
  double s = 0;
  for (int j = 1; j < X.r; ++j) {
    for (int i = 0; i < j; ++i) {
      if (W(i, j) == 0) continue;
      const double e = D(i, j) - sdist(X, i, j, p, sm);
      s += W(i, j) * e * e;
    }
  }
  return s;
}

// Column-centred copy.
Mat ccen(Mat x) {
  for (int k = 0; k < x.c; ++k) {
    double m = 0;
    for (int i = 0; i < x.r; ++i) m += x(i, k);
    m /= x.r;
    for (int i = 0; i < x.r; ++i) x(i, k) -= m;
  }
  return x;
}

Mat rnormm(rng &g, int r, int c) {
  Mat m(r, c);
  for (double &e : m.v) e = g.norm();
  return m;
}

// (struct Fit: smx.h)

// The majorising coefficients of one pair at the coordinate differences u
// of the current Z, for p > 2, p = Inf or a smoothing e > 0 (Groenen,
// Heiser and Meulman 1999, sections 3.2 and 4, Appendices B and C, with
// the tight constants a = p - 1 and 2 for h_e^2): q[s] multiplies
// (x_is - x_js)^2 and l[s] gives the term -2 l[s] (x_is - x_js) of the
// bound of w (delta - d)^2 less its constant; del is delta. With v_s =
// h_e(u_s) (|u_s| when e = 0) and dv its norm, d^2 <= sum al_s v_s^2 - 2
// sum be_s v_s + c (Hoelder for p <= 2; the Hessian bound 2(p - 1) for
// p > 2; the two-point touch for Inf, the gap of the two largest v kept
// at gap at least) and -d <= -sum ga_s v_s; then h_e^2(t) <= 2 t^2 - 2 t
// (2 u - h_e(u) h_e'(u)) + c and -h_e(t) <= -t h_e'(u) + c (h_e convex).
void pcoef(const std::vector<double> &u, double p, double e, double del, double gap, std::vector<double> &q,
           std::vector<double> &l) {
  const std::size_t m = u.size();
  std::vector<double> v(m), hp(m), al(m), be(m, 0.0), ga(m, 0.0);
  for (std::size_t s = 0; s < m; ++s) {
    v[s] = hs(u[s], e);
    hp[s] = hd(u[s], e);
  }
  const double dv = snorm(u, p, e);
  if (!(dv > 0)) {
    // all differences zero (e = 0 only): d^2 <= sum_s t_s^2 for p >= 2
    for (std::size_t s = 0; s < m; ++s) {
      q[s] = 1.0;
      l[s] = 0.0;
    }
    return;
  }
  if (std::isinf(p)) {
    std::size_t k = 0;
    for (std::size_t s = 1; s < m; ++s) {
      if (v[s] > v[k]) k = s;
    }
    double v2 = 0;
    for (std::size_t s = 0; s < m; ++s) {
      if (s != k) v2 = std::max(v2, v[s]);
    }
    const double v1 = std::max(v[k], v2 + gap);
    const double a = v1 / (v1 - v2);
    for (std::size_t s = 0; s < m; ++s) {
      al[s] = a;
      be[s] = s == k ? a * v2 : a * v[s];
    }
    ga[k] = 1.0;
  } else {
    for (std::size_t s = 0; s < m; ++s) {
      const double r = v[s] / dv;
      ga[s] = std::pow(r, p - 1.0);
      if (p <= 2) {
        al[s] = std::pow(r, p - 2.0);
      } else {
        al[s] = p - 1.0;
        be[s] = (p - 1.0 - std::pow(r, p - 2.0)) * v[s];
      }
    }
  }
  for (std::size_t s = 0; s < m; ++s) {
    if (e > 0) {
      q[s] = 2.0 * al[s];
      l[s] = al[s] * (2.0 * u[s] - v[s] * hp[s]) + (be[s] + del * ga[s]) * hp[s];
    } else {
      q[s] = al[s];
      l[s] = (be[s] + del * ga[s]) * hp[s];
    }
  }
}

// One majorisation step of weighted Minkowski stress (1 <= p <= 2), per
// dimension s: x_s minimises x' A_s x - 2 x' g_s, the upper bound
// d(x)^2 <= dz^(2-p) sum_s |z_s|^(p-2) x_s^2 (Hoelder) and the lower bound
// d(x) >= sum_s x_s sign(z_s) |z_s|^(p-1) / d(z)^(p-1) (the norm's
// supporting hyperplane). With E (centred, q columns) X = E C and c_s =
// (E' A_s E)^+ E' g_s; else x_s = (A_s + 11'/n)^-1 g_s, which is centred.
bool mstep(const Mat &D, const Mat &W, const Mat &Z, double p, const Mat &E, Mat &X, Mat &C, double eps,
           double sm, int up) {
  const int n = Z.r, m = Z.c;
  // p > 2, p = Inf or smoothing: the coefficients of pcoef(), per pair
  const bool gen = p > 2 || sm > 0;
  std::vector<double> qq, ll;
  if (gen) {
    qq.assign(z(n) * z(n) * z(m), 0.0);
    ll.assign(z(n) * z(n) * z(m), 0.0);
    std::vector<double> u(z(m)), q(z(m)), l(z(m));
    for (int j = 0; j < n; ++j) {
      kutil::intr(static_cast<double>(n));
      for (int i = 0; i < n; ++i) {
        if (i == j || W(i, j) == 0) continue;
        double um = 0;
        for (int k = 0; k < m; ++k) {
          u[z(k)] = Z(i, k) - Z(j, k);
          um = std::max(um, std::fabs(u[z(k)]));
        }
        pcoef(u, p, sm, D(i, j), sm > 0 ? sm : 1e-3 * um + eps, q, l);
        for (int k = 0; k < m; ++k) {
          qq[(z(i) + z(n) * z(j)) * z(m) + z(k)] = q[z(k)];
          ll[(z(i) + z(n) * z(j)) * z(m) + z(k)] = l[z(k)];
        }
      }
    }
  }
  std::vector<double> dz(z(n) * z(n));
  for (int j = 0; j < n; ++j) {
    kutil::intr(static_cast<double>(n));
    for (int i = 0; i < n; ++i) dz[z(i) + z(n) * z(j)] = i == j ? 0.0 : mdist(Z, i, j, p);
  }
  X = Mat(n, m);
  if (!E.v.empty()) C = Mat(E.c, m);
  const double fl = std::pow(static_cast<double>(m), 2.0 / p - 1.0);
  for (int s = 0; s < m; ++s) {
    Mat A(n, n);
    std::vector<double> g(z(n));
    for (int i = 0; i < n; ++i) {
      kutil::intr(static_cast<double>(n));
      for (int j = 0; j < n; ++j) {
        if (i == j || W(i, j) == 0) continue;
        if (gen) {
          const double a = qq[(z(i) + z(n) * z(j)) * z(m) + z(s)];
          A(i, j) -= W(i, j) * a;
          A(i, i) += W(i, j) * a;
          g[z(i)] += W(i, j) * ll[(z(i) + z(n) * z(j)) * z(m) + z(s)];
          continue;
        }
        const double d = dz[z(i) + z(n) * z(j)];
        const double e = Z(i, s) - Z(j, s);
        double a = 1.0;
        if (p != 2.0) {
          if (d > 0) {
            double dh = 0;
            for (int k = 0; k < m; ++k) dh += std::pow(std::max(std::fabs(Z(i, k) - Z(j, k)), eps), p);
            dh = std::pow(dh, 1.0 / p);
            a = std::pow(std::max(std::fabs(e), eps), p - 2.0) * std::pow(dh, 2.0 - p);
          } else {
            a = fl;
          }
        }
        A(i, j) -= W(i, j) * a;
        A(i, i) += W(i, j) * a;
        // two points closer than eps (1e-10 of the largest dissimilarity
        // where the callers set it) coincide: a distance of rounding size
        // would give the pair the full pull of D(i, j) in a direction its
        // rounding picked (in one dimension SMACOF then ended in another
        // local minimum on another processor)
        if (d > eps) {
          const double ae = std::fabs(e);
          const double sg = e > 0 ? 1.0 : (e < 0 ? -1.0 : 0.0);
          g[z(i)] += W(i, j) * D(i, j) * sg * (p == 2.0 ? ae / d : std::pow(ae, p - 1.0) / std::pow(d, p - 1.0));
        }
      }
    }
    // up = 1: one more majorisation with lambda = 2 max_i a_ii >= the
    // largest eigenvalue of A (Gerschgorin): x = (g + (lambda I - A) y) /
    // lambda (their eqs. 19-22), no system solved
    double lam = 0;
    for (int i = 0; i < n && up == 1; ++i) lam = std::max(lam, 2 * A(i, i));
    if (E.v.empty() && lam > 0) {
      for (int i = 0; i < n; ++i) {
        double ay = 0;
        for (int j = 0; j < n; ++j) ay += A(i, j) * Z(j, s);
        X(i, s) = (g[z(i)] + lam * Z(i, s) - ay) / lam;
      }
    } else if (E.v.empty()) {
      Mat Aj = A, b(n, 1), x;
      for (double &v : Aj.v) v += 1.0 / n;
      for (int i = 0; i < n; ++i) b(i, 0) = g[z(i)];
      if (!solve(Aj, b, x)) return false;
      for (int i = 0; i < n; ++i) X(i, s) = x(i, 0);
    } else {
      const Mat AE = mul(A, E);
      const Mat M = tmul(E, AE);
      Mat u, v;
      std::vector<double> dd;
      svd(M, u, dd, v);
      const Mat Mi = pinv(M, M.r * (dd.empty() ? 0.0 : dd[0]) * 1e-12);
      std::vector<double> eg(z(E.c));
      for (int q = 0; q < E.c; ++q) {
        for (int i = 0; i < n; ++i) eg[z(q)] += E(i, q) * g[z(i)];
      }
      for (int q = 0; q < E.c; ++q) {
        double c = 0;
        for (int r = 0; r < E.c; ++r) c += Mi(q, r) * eg[z(r)];
        C(q, s) = c;
      }
      for (int i = 0; i < n; ++i) {
        double x = 0;
        for (int q = 0; q < E.c; ++q) x += E(i, q) * C(q, s);
        X(i, s) = x;
      }
    }
  }
  return true;
}

// The least-squares projection of X0 onto the span of E (centred).
Mat eproj(const Mat &E, const Mat &X0, Mat &C) {
  const Mat M = tmul(E, E);
  Mat u, v;
  std::vector<double> dd;
  svd(M, u, dd, v);
  C = mul(pinv(M, M.r * (dd.empty() ? 0.0 : dd[0]) * 1e-12), tmul(E, X0));
  return mul(E, C);
}

// sm > 0: the stress of the distances smoothed by h_sm (eq. 8). With p > 2,
// p = Inf or sm > 0 the lowest stress met is kept (a gap repair for Inf
// may let one step rise).
// up: the update of mstep(); rx: the relaxed update 2 X+ - X (De Leeuw and
// Heiser 1980), taken when its stress is the lower.
Fit fit(const Mat &D, const Mat &W, Mat X, double p, const Mat &E, int mi, double tol, double eps, double sm,
        int up, bool rx) {
  Fit f;
  if (!E.v.empty()) X = eproj(E, ccen(X), f.C);
  const bool gen = p > 2 || sm > 0;
  double st = rstress(X, D, W, p, sm);
  Mat bx = X, bc = f.C;
  double bs = st;
  int it = 0;
  for (it = 1; it <= mi; ++it) {
    if (kutil::stop(static_cast<double>(X.r) * X.r * X.c)) {
      f.stop = true;
      return f;
    }
    Mat Xn, Cn;
    if (!mstep(D, W, X, p, E, Xn, Cn, eps, sm, up)) {
      f.it = -1;
      return f;
    }
    double sn = rstress(Xn, D, W, p, sm);
    if (rx && E.v.empty()) {
      Mat Xr = Xn;
      for (std::size_t q = 0; q < Xr.v.size(); ++q) Xr.v[q] = 2 * Xn.v[q] - X.v[q];
      const double sr = rstress(Xr, D, W, p, sm);
      if (sr < sn) {
        Xn = Xr;
        sn = sr;
      }
    }
    const bool done = std::fabs(st - sn) < tol;
    X = Xn;
    if (!E.v.empty()) f.C = Cn;
    st = sn;
    if (gen && sn < bs) {
      bs = sn;
      bx = X;
      bc = f.C;
    }
    if (done) break;
  }
  if (it > mi) it = mi;
  if (gen && bs < st) {
    X = bx;
    f.C = bc;
    st = bs;
  }
  f.X = X;
  f.stress = st;
  f.it = it;
  f.conv = it < mi;
  return f;
}

bool getstr(const Node &a, const char *nm, std::string &s, std::initializer_list<const char *> ok, std::string &err) {
  const Node *n = a.at(nm);
  std::string all;
  for (const char *o : ok) {
    if (n && n->k == Node::STR && n->s.size() == 1 && n->s[0] == o) {
      s = o;
      return true;
    }
    all += all.empty() ? "" : ", ";
    all += "\"";
    all += o;
    all += "\"";
  }
  err = msg("`%s` must be one of %s.", nm, all.c_str());
  return false;
}

bool square(const Mat &d, const char *nm, std::string &err) {
  if (d.r != d.c || d.r < 2) {
    err = msg("`%s` must be a square matrix with two rows at least.", nm);
    return false;
  }
  for (double e : d.v) {
    if (!(e >= 0) || !std::isfinite(e)) {
      err = msg("`%s` must hold finite non-negative dissimilarities.", nm);
      return false;
    }
  }
  return true;
}

// Distinct values of v up to a relative 1e-6.
int ndist(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  int k = 0;
  for (std::size_t i = 0; i < v.size(); ++i) {
    if (i == 0 || std::fabs(v[i] - v[i - 1]) > 1e-6 * std::max(1.0, std::fabs(v[i]))) ++k;
  }
  return k;
}

}  // namespace smx

using smx::z;

// --- smacf(cons =, p =, nstart =) ------------------------------------------------

bool smxwant(const Node &a) {
  const Node *c = a.at("cons"), *ns = a.at("nstart"), *p = a.at("p"), *sm = a.at("smooth");
  const Node *e0 = a.at("eps0"), *up = a.at("upd"), *rx = a.at("relax");
  return c || (ns && !(ns->d.size() == 1 && ns->d[0] == 1)) || (p && !(p->d.size() == 1 && p->d[0] == 2)) ||
         (sm && !(sm->d.size() == 1 && sm->d[0] == 0)) || (e0 && e0->k != Node::NUL) ||
         (up && !(up->s.size() == 1 && up->s[0] == "exact")) || (rx && rx->d.size() == 1 && rx->d[0] != 0);
}

bool smacx(const Node &a, Node &out, std::string &err) {
  Mat D, W, X0, E;
  int nd, mi, ns, seed;
  double tol, p;
  if (!getm(a, "D", D, err) || !smx::square(D, "D", err) || !geti(a, "ndim", nd, err, 1) ||
      !geti(a, "maxit", mi, err, 1) || !getd(a, "tol", tol, err, 0, HUGE_VAL) || !getm(a, "w", W, err, false, true) ||
      !getm(a, "init", X0, err, false, true) || !getm(a, "cons", E, err, false, true) ||
      !geti(a, "nstart", ns, err, 1) || !getd(a, "p", p, err, 1, HUGE_VAL) || !geti(a, "seed", seed, err, -2147483647)) {
    return false;
  }
  int sr = 0;
  if (has(a, "smooth") && !geti(a, "smooth", sr, err, 0)) return false;
  std::string us = "exact";
  bool rx = false;
  double e0u = -1;
  if ((has(a, "upd") && !smx::getstr(a, "upd", us, {"exact", "bound", "auto"}, err)) ||
      (has(a, "relax") && !getb(a, "relax", rx, err)) ||
      (has(a, "eps0") && a.at("eps0")->k != Node::NUL && !getd(a, "eps0", e0u, err, 1e-300, HUGE_VAL))) {
    return false;
  }
  const int n = D.r;
  if (W.v.empty()) {
    W = Mat(n, n, 1.0);
  } else if (W.r != n || W.c != n) {
    err = msg("`w` must be a %d by %d matrix.", n, n);
    return false;
  }
  for (int i = 0; i < n; ++i) W(i, i) = 0;
  if (!X0.v.empty() && (X0.r != n || X0.c != nd)) {
    err = msg("`init` must be a %d by %d matrix.", n, nd);
    return false;
  }
  if (!E.v.empty()) {
    if (E.r != n) {
      err = msg("`cons` must have %d rows, one per object.", n);
      return false;
    }
    E = smx::ccen(E);
    for (int q = 0; q < E.c; ++q) {
      double s = 0;
      for (int i = 0; i < n; ++i) s += E(i, q) * E(i, q);
      if (!(s > 1e-24)) {
        err = msg("`cons` column %d is constant: a constant moves no point.", q + 1);
        return false;
      }
    }
  }
  if (!cap(static_cast<double>(n) * nd * ns, kutil::maxcell, "`ndim` times the points times `nstart`", err)) {
    return false;
  }
  if ((p > 2 || sr > 0) &&
      !cap(static_cast<double>(n) * n * nd, kutil::maxcell, "`ndim` times the squared number of points", err)) {
    return false;
  }
  double sc = 0;
  for (double e : D.v) sc = std::max(sc, e);
  const double eps = 1e-10 * std::max(sc, 1e-300);
  // e0 = sqrt(p) .6922 max_i sum_j w_ij delta_ij / sum_j w_ij, at most
  // e_max = 2 ndim^(-1/p) max delta (section 2: above it X = 0 is optimal)
  double e0 = 0;
  if (sr > 0) {
    for (int i = 0; i < n; ++i) {
      double sw = 0, sd = 0;
      for (int j = 0; j < n; ++j) {
        sw += W(i, j);
        sd += W(i, j) * D(i, j);
      }
      if (sw > 0) e0 = std::max(e0, sd / sw);
    }
    const double em = 2.0 * std::pow(static_cast<double>(nd), std::isinf(p) ? 0.0 : -1.0 / p) * sc;
    e0 = std::isinf(p) ? em : std::min(std::sqrt(p) * 0.6922 * e0, em);
    if (e0u > 0) e0 = e0u;
  }
  const int up = us == "bound" || (us == "auto" && n > 50) ? 1 : 0;
  rng g(seed);
  smx::Fit best;
  std::vector<double> st;
  for (int s = 0; s < ns; ++s) {
    const Mat Xs = (s == 0 && !X0.v.empty()) ? X0 : smx::rnormm(g, n, nd);
    smx::Fit f;
    Mat Xr = Xs;
    // distance smoothing (Groenen, Heiser and Meulman 1999, section 2):
    // e_r = e0 (R - r + 1) / R, r = 1..R, each fit started from the last,
    // then the unsmoothed fit
    for (int r = 1; r <= sr; ++r) {
      f = smx::fit(D, W, Xr, p, E, mi, tol, eps, e0 * (sr - r + 1) / sr, up, rx);
      if (f.stop) return smx::intr(err, 0);
      if (f.it < 0) break;
      Xr = f.X;
    }
    if (f.it >= 0) f = smx::fit(D, W, Xr, p, E, mi, tol, eps, 0, up, rx);
    if (f.stop) return smx::intr(err, 0);
    if (f.it < 0) {
      err = "the dissimilarities and `w` must connect all the objects (missing values or zero weights split them).";
      return false;
    }
    st.push_back(f.stress);
    if (s == 0 || f.stress < best.stress) best = f;
  }
  out.add("coords", mnode(best.X));
  out.add("stress", num(best.stress));
  out.add("iter", ival(best.it));
  out.add("conv", lgl(best.conv));
  out.add("p", num(p));
  if (sr > 0) {
    out.add("smooth", ival(sr));
    out.add("eps0", num(e0));
  }
  if (!E.v.empty()) {
    out.add("C", mnode(best.C));
    if (p == 2.0) {
      // Borg and Groenen (2005, eq. 10.2): sigma_r(X) = (eta_d^2 - tr Xb'VXb)
      // + tr (X - Xb)'V(X - Xb), Xb the Guttman transform of X.
      Mat Xb, Cb;
      smx::mstep(D, W, best.X, 2.0, Mat(), Xb, Cb, eps);
      double ed = 0, xv = 0, cv = 0;
      for (int j = 1; j < n; ++j) {
        for (int i = 0; i < j; ++i) {
          ed += W(i, j) * D(i, j) * D(i, j);
          double a = 0, b = 0;
          for (int k = 0; k < nd; ++k) {
            a += (Xb(i, k) - Xb(j, k)) * (Xb(i, k) - Xb(j, k));
            const double e = (best.X(i, k) - Xb(i, k)) - (best.X(j, k) - Xb(j, k));
            b += e * e;
          }
          xv += W(i, j) * a;
          cv += W(i, j) * b;
        }
      }
      out.add("lackfit", num(ed - xv));
      out.add("lackcon", num(cv));
    }
  }
  if (ns > 1) {
    out.add("starts", vec(st));
    const int nm = smx::ndist(st);
    out.add("nlocal", ival(nm));
    out.add("nexp", num(ns > nm + 2 ? static_cast<double>(nm) * (ns - 1) / (ns - nm - 2)
                                    : std::numeric_limits<double>::quiet_NaN()));
  }
  return true;
}

// --- smxcmp(), smxsim(): the comparisons of Groenen, Heiser and Meulman --------
// (1999, section 5): distance smoothing, SMACOF and a steepest-descent
// method in the manner of KYST from the same random starts.

namespace smx {

double lpn(const std::vector<double> &u, double p);

// Kruskal's stress-1 at the optimal dilation b of X: sqrt(1 - (sum delta
// d)^2 / (sum d^2 sum delta^2)) over i < j (their sigma, p. 238).
// With weights W the sums run over w_ij > 0, each term times w_ij.
double kst1(const Mat &X, const Mat &D, double p, const Mat *W) {
  double a = 0, b = 0, c = 0;
  for (int j = 1; j < X.r; ++j) {
    for (int i = 0; i < j; ++i) {
      const double w = W ? (*W)(i, j) : 1.0;
      if (w == 0) continue;
      const double d = mdist(X, i, j, p);
      a += w * D(i, j) * d;
      b += w * d * d;
      c += w * D(i, j) * D(i, j);
    }
  }
  // 1 - a^2 / (b c) of an exact fit is 0 or a few epsilons by the order
  // of the sums, and its square root 0 or 1.5e-8 by the processor: below
  // 16 epsilons it is 0
  const double q = 1 - a * a / (b * c);
  return b > 0 && c > 0 ? std::sqrt(q > 16 * DBL_EPSILON ? q : 0.0) : 1.0;
}

// Steepest descent on S(X) = 1 - (sum delta d)^2 / (sum d^2 sum delta^2)
// with q-Minkowski distances (q = 21 for the dominance metric, as their
// KYST runs), step doubled after a success and halved until S falls;
// stops when S_new / S_old lies in [.999999, 1] or after mi steps. A
// heuristic in the manner of KYST (Kruskal 1964), not the KYST program.
Mat kdesc(const Mat &D, Mat X, double q, int mi) {
  const int n = X.r, m = X.c;
  auto val = [&](const Mat &Y, Mat *G) {
    double a = 0, b = 0, c = 0;
    Mat ga(n, m), gb(n, m);
    for (int j = 1; j < n; ++j) {
      for (int i = 0; i < j; ++i) {
        const double d = mdist(Y, i, j, q);
        a += D(i, j) * d;
        b += d * d;
        c += D(i, j) * D(i, j);
        if (!G || !(d > 0)) continue;
        for (int s = 0; s < m; ++s) {
          const double u = Y(i, s) - Y(j, s), au = std::fabs(u);
          const double dd = (u > 0 ? 1 : u < 0 ? -1 : 0) * std::pow(au / d, q - 1);
          ga(i, s) += D(i, j) * dd;
          ga(j, s) -= D(i, j) * dd;
          gb(i, s) += 2 * d * dd;
          gb(j, s) -= 2 * d * dd;
        }
      }
    }
    if (!(b > 0 && c > 0)) return 1.0;
    if (G) {
      *G = Mat(n, m);
      for (std::size_t k = 0; k < G->v.size(); ++k) G->v[k] = -(2 * a * ga.v[k] * b - a * a * gb.v[k]) / (b * b * c);
    }
    return 1 - a * a / (b * c);
  };
  Mat G;
  double S = val(X, &G), st = 1e-2;
  for (int it = 0; it < mi; ++it) {
    double gn = 0;
    for (double e : G.v) gn += e * e;
    if (!(gn > 0)) break;
    Mat Y = X;
    double Sn = S;
    for (int h = 0; h < 60; ++h) {
      for (std::size_t k = 0; k < Y.v.size(); ++k) Y.v[k] = X.v[k] - st * G.v[k] / std::sqrt(gn);
      Sn = val(Y, nullptr);
      if (Sn < S) break;
      st /= 2;
    }
    if (!(Sn < S)) break;
    const double r = Sn / S;
    X = Y;
    S = val(X, &G);
    st *= 2;
    if (r >= 0.999999) break;
  }
  return X;
}

}  // namespace smx

namespace smx {

// e0 of section 2 (as smacx()): .6922 sqrt(p) max_i mean_j delta_ij, at
// most e_max = 2 m^(-1/p) max delta; e_max for p = Inf.
double e0of(const Mat &D, double p, int nd, const Mat *W = nullptr) {
  double e0 = 0, sc = 0;
  for (int i = 0; i < D.r; ++i) {
    double sd = 0, nj = 0;
    for (int j = 0; j < D.r; ++j) {
      // the mean over the observed pairs (w_ij > 0) of row i
      if (i == j || (W && (*W)(i, j) == 0)) continue;
      sd += D(i, j);
      nj += 1;
      sc = std::max(sc, D(i, j));
    }
    if (nj > 0) e0 = std::max(e0, sd / nj);
  }
  const double em = 2.0 * std::pow(static_cast<double>(nd), std::isinf(p) ? 0.0 : -1.0 / p) * sc;
  return std::isinf(p) ? em : std::min(std::sqrt(p) * 0.6922 * e0, em);
}

// The tunnelling method of Groenen and Heiser (1996) for Minkowski
// exponents 1 <= p <= 2 (their q). lam the pole strength lambda, om the
// pole width omega (0: n / 4, their section 5), nt the most tunnelling
// steps, tmax the most iterations of one step (1000, their section 5), np
// the most poles of one step (10, Groenen 1993, p. 79), g the generator
// of the start perturbations. When set: tr receives a row per local
// search (step, iterations, poles, stress where the step ended, stress of
// the local minimum after it, its SMACOF iterations, success 1/0); y0 and
// xo the start and end of the first tunnelling step, x1 the first local
// minimum (input scale).
// (struct Tun: smx.h)

// The n x n Minkowski distances of X.
Mat dmat(const Mat &X, double p) {
  Mat E(X.r, X.r);
  for (int j = 1; j < X.r; ++j) {
    for (int i = 0; i < j; ++i) E(i, j) = E(j, i) = mdist(X, i, j, p);
  }
  return E;
}

// The factor c that scales D to eta_delta^2 = sum_{i<j} w_ij delta_ij^2
// = sum_{i<j} w_ij (Groenen 1993, p. 79: n (n - 1) / 2 for unit weights);
// sw = sum_{i<j} w_ij.
double tscale(const Mat &D, const Mat &W, double &sw) {
  double e2 = 0;
  sw = 0;
  for (int j = 1; j < D.r; ++j) {
    for (int i = 0; i < j; ++i) {
      sw += W(i, j);
      e2 += W(i, j) * D(i, j) * D(i, j);
    }
  }
  return e2 > 0 && sw > 0 ? std::sqrt(sw / e2) : 1.0;
}

// The tunnelling function with r poles X*_k (their eq. 12; Table 1, item
// 8) at X, D scaled by tscale(): s = sigma(X) / eta_delta^2, P[k] =
// sum_{i<j} w_ij (d_ij(X*_k) - d_ij(X))^2 (Dk[k] the distances of X*_k)
// and lt = log tau = lam log|s - ss| + (1/r) sum_k log(1 + om / P_k):
// -Inf at a zero, +Inf on a pole (some P_k = 0).
// (struct Tv: smx.h)

Tv tauv(const Mat &X, const Mat &D, const Mat &W, double p, const std::vector<Mat> &Dk, double ss, double lam,
        double om) {
  Tv v;
  double sw = 0;
  v.P.assign(Dk.size(), 0.0);
  std::vector<double> dn(Dk.size(), 0.0);
  for (int j = 1; j < X.r; ++j) {
    for (int i = 0; i < j; ++i) {
      if (W(i, j) == 0) continue;
      const double d = mdist(X, i, j, p), w = W(i, j);
      sw += w;
      v.s += w * (D(i, j) - d) * (D(i, j) - d);
      for (std::size_t k = 0; k < Dk.size(); ++k) {
        v.P[k] += w * (Dk[k](i, j) - d) * (Dk[k](i, j) - d);
        dn[k] += w * Dk[k](i, j) * Dk[k](i, j);
      }
    }
  }
  v.s /= sw;
  const double r = static_cast<double>(Dk.size());
  double lp = 0;
  bool pole = false;
  // X is on pole k when its distances are those of X*_k up to rounding:
  // P_k <= 1e-26 sum w d_ij(X*_k)^2 (a relative error of about 400
  // machine epsilons in each distance), as at a rotation of X*_k
  for (std::size_t k = 0; k < Dk.size(); ++k) {
    const double q = v.P[k];
    if (!(q > 1e-26 * dn[k])) {
      pole = true;
    } else {
      lp += std::log1p(om / q) / r;
    }
  }
  v.lt = pole ? HUGE_VAL : lam * std::log(std::fabs(v.s - ss)) + lp;
  return v;
}

// The weights w_ij t_ij and dissimilarities u_ij / t_ij whose SMACOF
// matrices (their eq. 5, as mstep() builds them) are A_s(T, Y) and
// B_s(U, Y) of their eq. 25: t_ij = alpha + sum_k [beta_k + phi_k +
// phi~_k d_ij(X*_k) / d_ij(Y)], u_ij = alpha delta_ij + sum_k [(beta_k +
// phi_k) d_ij(X*_k) + phi~_k d_ij(Y)], alpha = lam / ((s(Y) - ss)
// eta_delta^2), beta_k = 1 / (r (om + P_k(Y))), phi_k = 2 (1 - 1/r) /
// P_k(Y), phi~_k = (2 - 1/r) / P_k(Y); d_ij(Y) = 0 is replaced by 1e-8 in
// t_ij (Heiser 1991, as the paper says). Needs s(Y) > ss and P_k(Y) > 0.
void tuw(const Mat &D, const Mat &W, const Mat &Y, double p, const std::vector<Mat> &Dk, const Tv &v, double ss,
         double lam, double om, Mat &W2, Mat &D2) {
  const int n = Y.r;
  const double r = static_cast<double>(Dk.size());
  double sw = 0;
  for (int j = 1; j < n; ++j) {
    for (int i = 0; i < j; ++i) sw += W(i, j);
  }
  const double al = lam / ((v.s - ss) * sw);
  W2 = Mat(n, n);
  D2 = Mat(n, n);
  for (int j = 1; j < n; ++j) {
    for (int i = 0; i < j; ++i) {
      if (W(i, j) == 0) continue;
      const double dy = mdist(Y, i, j, p), de = std::max(dy, 1e-8);
      double t = al, u = al * D(i, j);
      for (std::size_t k = 0; k < Dk.size(); ++k) {
        const double q = v.P[k], be = 1 / (r * (om + q)), ph = 2 * (1 - 1 / r) / q, pt = (2 - 1 / r) / q;
        t += be + ph + pt * Dk[k](i, j) / de;
        u += (be + ph) * Dk[k](i, j) + pt * dy;
      }
      W2(i, j) = W2(j, i) = W(i, j) * t;
      D2(i, j) = D2(j, i) = u / t;
    }
  }
}

// The part of the SMACOF majorizer at Y (their eq. 4) that depends on X,
// with the coefficients of mstep() (1 <= p <= 2): sum_{i<j} w_ij sum_s
// [a_ijs (x_is - x_js)^2 - 2 delta_ij g_ijs (x_is - x_js)], a_ijs =
// |y_is - y_js|^(p-2) / d_ij(Y)^(p-2) (1 for p = 2), g_ijs = sign(y_is -
// y_js) |y_is - y_js|^(p-1) / d_ij(Y)^(p-1) (0 when d_ij(Y) = 0). With
// the weights and dissimilarities of tuw() it is the quadratic of their
// eq. 25; a majorizer at Y is f(Y) + mjq(X) - mjq(Y).
double mjq(const Mat &X, const Mat &Y, const Mat &D, const Mat &W, double p, double eps) {
  const int n = Y.r, m = Y.c;
  const double fl = std::pow(static_cast<double>(m), 2.0 / p - 1.0);
  double q = 0;
  for (int j = 1; j < n; ++j) {
    for (int i = 0; i < j; ++i) {
      if (W(i, j) == 0) continue;
      const double d = mdist(Y, i, j, p);
      double dh = 0;
      for (int k = 0; k < m && p != 2.0; ++k) dh += std::pow(std::max(std::fabs(Y(i, k) - Y(j, k)), eps), p);
      dh = std::pow(dh, 1.0 / p);
      for (int s = 0; s < m; ++s) {
        const double e = Y(i, s) - Y(j, s), x = X(i, s) - X(j, s), ae = std::fabs(e);
        double a = 1, g = 0;
        if (p != 2.0) a = d > 0 ? std::pow(std::max(ae, eps), p - 2.0) * std::pow(dh, 2.0 - p) : fl;
        if (d > 0) g = (e > 0 ? 1.0 : e < 0 ? -1.0 : 0.0) * (p == 2.0 ? ae / d : std::pow(ae / d, p - 1.0));
        q += W(i, j) * (a * x * x - 2 * D(i, j) * g * x);
      }
    }
  }
  return q;
}

// The start of a tunnelling step from B: B plus independent N(0, h^2)
// noise, h one tenth of the root mean square coordinate of B (neither
// source gives the size of the perturbation: this implementation's
// choice).
Mat tpert(const Mat &B, rng &g) {
  double h = 0;
  for (double e : B.v) h += e * e / static_cast<double>(B.v.size());
  h = 0.1 * std::sqrt(h);
  Mat Z = B;
  for (double &e : Z.v) e += h * g.norm();
  return Z;
}

// One tunnelling step from the local minimum Xs (stress ss = sigma /
// eta_delta^2), D scaled by tscale(): from Y = tpert(Xs) the update of
// their eq. 27 (A_s(T, Y)^- B_s(U, Y) y_s by mstep() with tuw()) is
// iterated. Ends: s(Y) <= ss, a configuration with the stress of Xs or
// lower (success, 1); |F(q, Y)| < 1e-7 with s(Y) > ss, F(q, X) = H(X)^(1/2)
// (tau(X)^(1/2) - tau(Y_prev)^(1/2)), H = prod_k P_k^(1/r) (their eq. 14
// for tau^(1/2)): a stationary point of tau, where a pole is added and the
// step goes on from tpert() of it (Table 1, item 8; Groenen 1993, p. 79);
// failure (0) after tmax iterations or when more than np poles are needed;
// -1 when interrupted, -2 when a system fails. it, npo: iterations and
// poles used; Y the end.
int tstep(const Mat &D, const Mat &W, const Mat &Xs, double ss, double p, double eps, const Tun &tn, Mat &Y,
          int &it, int &npo) {
  std::vector<Mat> Dk{dmat(Xs, p)};
  Y = tpert(Xs, *tn.g);
  if (tn.y0 && tn.y0->v.empty()) *tn.y0 = Y;
  Tv v = tauv(Y, D, W, p, Dk, ss, tn.lam, tn.om);
  it = 0;
  npo = 1;
  while (v.s > ss) {
    if (it >= tn.tmax) return 0;
    if (kutil::stop(static_cast<double>(Y.r) * Y.r * Y.c * static_cast<double>(npo))) return -1;
    Mat W2, D2, X, C;
    tuw(D, W, Y, p, Dk, v, ss, tn.lam, tn.om, W2, D2);
    if (!mstep(D2, W2, Y, p, Mat(), X, C, eps)) return -2;
    ++it;
    const Tv u = tauv(X, D, W, p, Dk, ss, tn.lam, tn.om);
    double lh = 0;
    for (double q : u.P) lh += std::log(q) / static_cast<double>(u.P.size());
    const double F = std::exp(lh / 2) * (std::exp(u.lt / 2) - std::exp(v.lt / 2));
    Y = X;
    v = u;
    if (v.s > ss && std::fabs(F) < 1e-7) {
      if (npo >= tn.np) return 0;
      Dk.push_back(dmat(Y, p));
      ++npo;
      Y = tpert(Y, *tn.g);
      v = tauv(Y, D, W, p, Dk, ss, tn.lam, tn.om);
    }
  }
  return 1;
}

// The tunnelling method (Groenen and Heiser 1996, sections 3-4): D scaled
// by tscale() (sigma / eta_delta^2 does not change; omega is the pole
// width on this scale), SMACOF (fit(), tolerance 1e-8 on sigma /
// eta_delta^2) from X0 gives the local minimum X*; then tunnelling steps
// (tstep()), each success followed by SMACOF from its end, which gives the
// next X* (not higher: majorization does not raise the stress); stops at
// the first failed step (X* is the candidate global minimum), at zero
// stress or after nt steps. Returns X* on the input scale (empty when an
// iteration fails; stop when interrupted).
Mat tunnel(const Mat &D0, const Mat &W, const Mat &X0, double p, int mi, double eps0, int up, bool rx,
           const Tun &tn, bool &stop) {
  double sw;
  const double c = tscale(D0, W, sw), eps = eps0 * c;
  Mat D = D0, Xc = X0;
  for (double &e : D.v) e *= c;
  for (double &e : Xc.v) e *= c;
  Tun t2 = tn;
  if (!(t2.om > 0)) t2.om = X0.r / 4.0;
  auto row = [&](double st, double a, double b, double s1, double s2, double li, double ok) {
    if (tn.tr) tn.tr->insert(tn.tr->end(), {st, a, b, s1, s2, li, ok});
  };
  Fit f = fit(D, W, Xc, p, Mat(), mi, 1e-8 * sw, eps, 0, up, rx);
  stop = f.stop;
  if (f.stop || f.it < 0) return Mat();
  Mat Xs = f.X;
  double ss = rstress(Xs, D, W, p) / sw;
  if (tn.x1) {
    *tn.x1 = Xs;
    for (double &e : tn.x1->v) e /= c;
  }
  row(0, 0, 0, std::numeric_limits<double>::quiet_NaN(), ss, f.it, 1);
  for (int t = 1; t <= t2.nt && ss > 1e-14; ++t) {
    Mat Y;
    int it, np;
    const int ok = tstep(D, W, Xs, ss, p, eps, t2, Y, it, np);
    if (ok == -1) {
      stop = true;
      return Mat();
    }
    if (t == 1 && tn.y0) {
      for (double &e : tn.y0->v) e /= c;
    }
    const double sy = rstress(Y, D, W, p) / sw;
    // note: a singular majorization system (-2) ends the step as failed,
    // as at an X* that no point of lower stress can be tunnelled to
    if (ok <= 0) {
      row(t, it, np, sy, std::numeric_limits<double>::quiet_NaN(), 0, 0);
      break;
    }
    if (tn.xo && tn.xo->v.empty()) {
      *tn.xo = Y;
      for (double &e : tn.xo->v) e /= c;
    }
    Fit f2 = fit(D, W, Y, p, Mat(), mi, 1e-8 * sw, eps, 0, up, rx);
    stop = f2.stop;
    if (f2.stop || f2.it < 0) return Mat();
    const double s2 = rstress(f2.X, D, W, p) / sw;
    row(t, it, np, sy, s2, f2.it, 1);
    if (s2 <= ss) {
      Xs = f2.X;
      ss = s2;
    }
  }
  for (double &e : Xs.v) e /= c;
  return Xs;
}

// Classical scaling (Torgerson 1958; Gower 1966) in nd dimensions: the
// top eigenvectors of B = -J Delta^2 J / 2 times the square roots of the
// eigenvalues (0 for a negative one). D complete.
Mat cstart(const Mat &D, int nd) {
  const int n = D.r;
  std::vector<double> rm(z(n)), ev;
  double gm = 0;
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) rm[z(i)] += D(i, j) * D(i, j) / n;
    gm += rm[z(i)] / n;
  }
  Mat B(n, n), V;
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) B(i, j) = -0.5 * (D(i, j) * D(i, j) - rm[z(i)] - rm[z(j)] + gm);
  }
  eigsym(B, ev, V);
  Mat X(n, nd);
  for (int k = 0; k < nd; ++k) {
    const double l = k < n ? std::sqrt(std::max(ev[z(k)], 0.0)) : 0.0;
    for (int i = 0; i < n; ++i) X(i, k) = k < n ? V(i, k) * l : 0.0;
  }
  return X;
}

// One start X0 by method k (0 smoothing, 1 SMACOF, 2 descent, 3 tunnelling): Kruskal's
// stress-1; their stopping rules (p. 238), the tolerances on sigma^2 /
// eta_delta^2. -1 when the iteration fails.
double run1(int k, const Mat &D, const Mat &W, const Mat &X0, double p, int sr, double e0, int mi, int up, bool rx,
            double eta, double eps, bool &stop, Tun &tn) {
  stop = false;
  Mat X = X0;
  Fit f;
  if (k == 2) return kst1(kdesc(D, X0, std::isinf(p) ? 21.0 : p, mi), D, p);
  if (k == 3) {
    const Mat T = tunnel(D, W, X0, p, mi, eps, up, rx, tn, stop);
    return stop || T.v.empty() ? -1 : kst1(T, D, p, &W);
  }
  for (int r = 1; k == 0 && r <= sr; ++r) {
    f = fit(D, W, X, p, Mat(), mi, 1e-6 * eta, eps, e0 * (sr - r + 1) / sr, up, rx);
    if (f.stop || f.it < 0) {
      stop = f.stop;
      return -1;
    }
    X = f.X;
  }
  f = fit(D, W, X, p, Mat(), mi, (k == 0 ? 1e-6 : 1e-8) * eta, eps, 0, up, rx);
  stop = f.stop;
  return f.it < 0 || f.stop ? -1 : kst1(f.X, D, p, &W);
}

// The methods named in a (a string vector), as 0, 1, 2.
bool meths(const Node &a, std::vector<int> &k, std::string &err) {
  const Node *m = a.at("methods");
  k.clear();
  // a default from the table arrives as one text with commas
  std::vector<std::string> ms;
  for (const std::string &t : m && !m->s.empty() ? m->s : std::vector<std::string>{"smooth,smacof,kyst"}) {
    std::size_t b = 0;
    for (std::size_t e = t.find(','); ; e = t.find(',', b)) {
      ms.push_back(t.substr(b, e == std::string::npos ? std::string::npos : e - b));
      if (e == std::string::npos) break;
      b = e + 1;
    }
  }
  for (const std::string &s : ms) {
    const int v = s == "smooth" ? 0 : s == "smacof" ? 1 : s == "kyst" ? 2 : s == "tunnel" ? 3 : -1;
    if (v < 0 || std::find(k.begin(), k.end(), v) != k.end()) {
      err = "`methods` must be distinct names among smooth, smacof, kyst, tunnel.";
      return false;
    }
    k.push_back(v);
  }
  // never empty: an absent `methods` is the default list, and "" fails the
  // name check above
  return true;
}

// Mean, sd (divisor nr - 1), minimum and the count within btol of best.
void summ(const std::vector<double> &v, double best, double btol, double &mu, double &sd, double &mn, double &nb) {
  mu = sd = nb = 0;
  mn = HUGE_VAL;
  for (double e : v) {
    mu += e / v.size();
    mn = std::min(mn, e);
    nb += e <= best + btol;
  }
  for (double e : v) sd += v.size() > 1 ? (e - mu) * (e - mu) / (v.size() - 1) : 0;
  sd = std::sqrt(sd);
}

}  // namespace smx

namespace smx {

// The stress-1 of each start (rows) by each method (columns).
// The options of a comparison: smoothing steps, iterations, update rule,
// relaxation, the classical start (one start, cls) and the tunnelling.
struct Cmo {
  int sr = 20, mi = 1000, up = 0;
  bool rx = true, cls = false;
  Tun tn;
};

// The stress-1 of each start (rows) by each method (columns); method k
// uses the first ns[k] starts (NaN below); W the weights (0: missing).
bool cmps(const Mat &D, const Mat &W, int nd, double p, const std::vector<int> &ns, const std::vector<int> &mk,
          Cmo &o, rng &g, Mat &S, double &e0, std::string &err) {
  const int n = D.r, nm = static_cast<int>(mk.size());
  const int nx = o.cls ? 1 : *std::max_element(ns.begin(), ns.end());
  if (!cap(static_cast<double>(n) * n * nd * nx * nm, kutil::maxcell, "points^2 times `ndim`, `nstart` and methods",
           err)) {
    return false;
  }
  double eta = 0, sc = 0;
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n - i));
    for (int j = i + 1; j < n; ++j) eta += W(i, j) * D(i, j) * D(i, j);
  }
  for (double e : D.v) sc = std::max(sc, e);
  const double eps = 1e-10 * std::max(sc, 1e-300);
  e0 = e0of(D, p, nd, &W);
  S = Mat(nx, nm, std::numeric_limits<double>::quiet_NaN());
  for (int s = 0; s < nx; ++s) {
    const Mat X0 = o.cls ? cstart(D, nd) : rnormm(g, n, nd);
    for (int k = 0; k < nm; ++k) {
      if (!o.cls && s >= ns[z(k)]) continue;
      bool stop;
      S(s, k) = run1(mk[z(k)], D, W, X0, p, o.sr, e0, o.mi, o.up, o.rx, eta, eps, stop, o.tn);
      if (stop) return intr(err, 0);
      if (S(s, k) < 0) {
        err = "the dissimilarities and `w` must connect all the objects (missing values or zero weights split them).";
        return false;
      }
    }
  }
  return true;
}

// Column k of S without the unused (NaN) rows.
std::vector<double> scol(const Mat &S, int k) {
  std::vector<double> v;
  for (int s = 0; s < S.r; ++s) {
    if (!std::isnan(S(s, k))) v.push_back(S(s, k));
  }
  return v;
}

// The quantile of type 7 (R's default) of the sorted v at probability q.
double qt7(const std::vector<double> &v, double q) {
  const double h = (static_cast<double>(v.size()) - 1) * q;
  const std::size_t lo = static_cast<std::size_t>(std::floor(h));
  const std::size_t hi = std::min(lo + 1, v.size() - 1);
  return v[lo] + (h - std::floor(h)) * (v[hi] - v[lo]);
}

// The box of v as boxplot() draws it (boxplot.stats()): Tukey's hinges and
// median (fivenum()) and the whisker ends, the most extreme values within
// 1.5 times the hinge spread of the hinges.
void box5(std::vector<double> v, double *b) {
  std::sort(v.begin(), v.end());
  const double n = static_cast<double>(v.size()), n4 = std::floor((n + 3) / 2) / 2;
  const double d[3] = {n4, (n + 1) / 2, n + 1 - n4};
  for (int k = 0; k < 3; ++k) {
    b[k + 1] = 0.5 * (v[static_cast<std::size_t>(std::floor(d[k])) - 1] + v[static_cast<std::size_t>(std::ceil(d[k])) - 1]);
  }
  const double r = 1.5 * (b[3] - b[1]);
  b[0] = b[1];
  b[4] = b[3];
  for (double e : v) {
    if (e >= b[1] - r) b[0] = std::min(b[0], e);
    if (e <= b[3] + r) b[4] = std::max(b[4], e);
  }
}

const char *mname(double k) { return k == 0 ? "smooth" : k == 1 ? "smacof" : k == 2 ? "kyst" : "tunnel"; }

Node mnames(const std::vector<int> &mk) {
  Node nmz;
  nmz.k = Node::STR;
  for (int k : mk) nmz.s.push_back(mname(k));
  return nmz;
}

}  // namespace smx

namespace smx {

// The options shared by smxcmp() and smxsim(); up is set per data set.
bool cmopt(const Node &a, Cmo &o, std::string &us, std::string &err) {
  std::string in;
  double nt;
  if (!geti(a, "smooth", o.sr, err, 1) || !geti(a, "maxit", o.mi, err, 1) ||
      !getstr(a, "upd", us, {"exact", "bound", "auto"}, err) || !getb(a, "relax", o.rx, err) ||
      !getstr(a, "init", in, {"random", "classical"}, err) || !getd(a, "lambda", o.tn.lam, err, 1e-6, 1) ||
      !getd(a, "omega", o.tn.om, err, 0, HUGE_VAL) || !getd(a, "ntun", nt, err, 0, 1e4)) {
    return false;
  }
  o.cls = in == "classical";
  o.tn.nt = static_cast<int>(nt);
  return true;
}

// p as given (Inf allowed), each at least 1.
bool getp(const Node &a, std::vector<double> &pv, std::string &err) {
  const Node *pn = a.at("p");
  pv.clear();
  if (pn && (pn->k == Node::NUM || pn->k == Node::INT)) pv = pn->d;
  for (double v : pv) {
    if (!(v >= 1)) pv.clear();
  }
  if (pv.empty()) err = "`p` must be numbers of at least 1 (Inf allowed).";
  return !pv.empty();
}

}  // namespace smx

// smxcmp(): each method from the same random starts (or the classical
// start); several p: the best stress per p and method (ptab), the other
// results for p[1]; quantiles of the stress per method (qtab).
bool k_smxcmp(const Node &a, Node &out, std::string &err) {
  Mat D, Wi;
  int nd, seed;
  double btol;
  std::string us;
  std::vector<int> mk;
  std::vector<double> pv, nv;
  smx::Cmo o;
  if (!getm(a, "D", D, err, true) || !getm(a, "w", Wi, err, false, true) || !geti(a, "ndim", nd, err, 1) ||
      !smx::getp(a, pv, err) || !getv(a, "nstart", nv, err) || !smx::meths(a, mk, err) ||
      !smx::cmopt(a, o, us, err) || !geti(a, "seed", seed, err, -2147483647) ||
      !getd(a, "btol", btol, err, 0, HUGE_VAL)) {
    return false;
  }
  const int n = D.r, nm = static_cast<int>(mk.size());
  if (D.r != D.c || (!Wi.v.empty() && (Wi.r != n || Wi.c != n))) {
    err = "`D` must be square and `w` of its size.";
    return false;
  }
  Mat W(n, n, 1.0);
  bool miss = false;
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) {
      if (!Wi.v.empty()) W(i, j) = Wi(i, j);
      if (std::isnan(D(i, j)) || std::isnan(D(j, i))) W(i, j) = 0;
      if (i == j || W(i, j) == 0) D(i, j) = 0;
      if (i == j) W(i, j) = 0;
      miss = miss || (i != j && W(i, j) == 0);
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
  std::vector<int> ns;
  bool okn = !nv.empty();
  for (double v : nv) {
    okn = okn && v >= 1 && v == std::floor(v) && v <= 1e6;
    ns.push_back(okn ? static_cast<int>(v) : 1);
  }
  if (nv.size() == 1) {
    // by value: assign() frees the storage ns[0] lives in before it copies
    // (libc++ read it after the free: a crash on macOS and Windows)
    const int n0 = ns[0];
    ns.assign(smx::z(nm), n0);
  }
  if (!okn || static_cast<int>(ns.size()) != nm) {
    err = "`nstart` must be one whole number >= 1, or one per method.";
    return false;
  }
  for (int k : mk) {
    if ((k == 2 && miss) || (k == 3 && *std::max_element(pv.begin(), pv.end()) > 2) || (o.cls && miss)) {
      err = k == 2 || o.cls ? "`D` must be complete for the kyst method and the classical start."
                            : "the tunnel method needs 1 <= `p` <= 2.";
      return false;
    }
  }
  o.up = us == "bound" || (us == "auto" && n > 50);
  rng tg(seed + 7919);
  o.tn.g = &tg;
  Mat S, P(static_cast<int>(pv.size()), nm);
  double e0 = 0;
  for (std::size_t h = pv.size(); h-- > 0;) {
    // the same starts for every p
    rng g(seed);
    if (!smx::cmps(D, W, nd, pv[h], ns, mk, o, g, S, e0, err)) return false;
    for (int k = 0; k < nm; ++k) {
      const std::vector<double> v = smx::scol(S, k);
      P(static_cast<int>(h), k) = *std::min_element(v.begin(), v.end());
    }
  }
  double best = HUGE_VAL;
  for (double e : S.v) best = std::isnan(e) ? best : std::min(best, e);
  std::vector<double> mu(smx::z(nm)), sd(mu), mn(mu), nb(mu), bx;
  Mat Q(9, nm);
  for (int k = 0; k < nm; ++k) {
    std::vector<double> v = smx::scol(S, k);
    smx::summ(v, best, btol, mu[smx::z(k)], sd[smx::z(k)], mn[smx::z(k)], nb[smx::z(k)]);
    double b[5];
    smx::box5(v, b);
    bx.insert(bx.end(), b, b + 5);
    std::sort(v.begin(), v.end());
    const double pr[7] = {1, .9, .75, .5, .25, .1, 0};
    for (int r = 0; r < 7; ++r) Q(r, k) = smx::qt7(v, pr[r]);
    Q(7, k) = mu[smx::z(k)];
    Q(8, k) = sd[smx::z(k)];
  }
  out.add("methods", smx::mnames(mk));
  out.add("stress", mnode(S));
  out.add("mean", vec(mu));
  out.add("sd", vec(sd));
  out.add("min", vec(mn));
  out.add("nbest", ivec(nb));
  Mat B(5, nm);
  B.v = bx;
  out.add("box", mnode(B));
  out.add("best", num(best));
  out.add("eps0", num(e0));
  out.add("p", vec(pv));
  out.add("ptab", mnode(P));
  out.add("qtab", mnode(Q));
  return true;
}

namespace smx {

// Position of x in v (exact match; -1 if absent).
int pos(const std::vector<double> &v, double x) {
  for (std::size_t k = 0; k < v.size(); ++k) {
    if (v[k] == x) return static_cast<int>(k);
  }
  return -1;
}

// The analysis of variance of the stress of all starts (their Table 2):
// fa[f][o] the level of factor f of observation o, L[f] its levels; terms
// the main effects and the pairs in tm; SS of a main effect sum_l N_l
// (ybar_l - ybar)^2, of a pair sum_lm N_lm (ybar_lm - ybar_l - ybar_m +
// ybar)^2 (orthogonal in the balanced crossed design); a term with no
// degrees of freedom is left out.
Node aovt(const std::vector<std::vector<int>> &fa, const std::vector<int> &L, const std::vector<std::string> &fn,
          const std::vector<std::pair<int, int>> &tm, const std::vector<double> &y) {
  const double N = static_cast<double>(y.size());
  double G = 0, tot = 0, mss = 0, mdf = 0;
  for (double e : y) G += e / N;
  for (double e : y) tot += (e - G) * (e - G);
  auto means = [&](const std::vector<int> &c, int nl, std::vector<double> &m, std::vector<double> &k) {
    m.assign(z(nl), 0);
    k.assign(z(nl), 0);
    for (std::size_t o = 0; o < y.size(); ++o) {
      m[z(c[o])] += y[o];
      k[z(c[o])] += 1;
    }
    for (int l = 0; l < nl; ++l) m[z(l)] = k[z(l)] > 0 ? m[z(l)] / k[z(l)] : G;
  };
  std::vector<std::string> src;
  std::vector<double> ss, df;
  for (const std::pair<int, int> &t : tm) {
    const int f1 = t.first, f2 = t.second;
    std::vector<double> m1, k1, m2, k2, m, k;
    means(fa[z(f1)], L[z(f1)], m1, k1);
    const double d1 = L[z(f1)] - 1;
    double s = 0, d = d1;
    if (f2 < 0) {
      for (int l = 0; l < L[z(f1)]; ++l) s += k1[z(l)] * (m1[z(l)] - G) * (m1[z(l)] - G);
    } else {
      means(fa[z(f2)], L[z(f2)], m2, k2);
      std::vector<int> c(y.size());
      for (std::size_t o = 0; o < y.size(); ++o) c[o] = fa[z(f1)][o] * L[z(f2)] + fa[z(f2)][o];
      means(c, L[z(f1)] * L[z(f2)], m, k);
      for (int l = 0; l < L[z(f1)]; ++l) {
        for (int h = 0; h < L[z(f2)]; ++h) {
          const int q = l * L[z(f2)] + h;
          if (k[z(q)] > 0) s += k[z(q)] * std::pow(m[z(q)] - m1[z(l)] - m2[z(h)] + G, 2);
        }
      }
      d = d1 * (L[z(f2)] - 1);
    }
    if (!(d > 0)) continue;
    src.push_back(f2 < 0 ? fn[z(f1)] : fn[z(f1)] + ":" + fn[z(f2)]);
    ss.push_back(s);
    df.push_back(d);
    mss += s;
    mdf += d;
  }
  const double rdf = N - 1 - mdf, rms = rdf > 0 ? (tot - mss) / rdf : std::numeric_limits<double>::quiet_NaN();
  src.insert(src.end(), {"(Model)", "Residual", "(Total)"});
  ss.insert(ss.end(), {mss, tot - mss, tot});
  df.insert(df.end(), {mdf, rdf, N - 1});
  std::vector<double> ms, F;
  for (std::size_t r = 0; r < ss.size(); ++r) {
    ms.push_back(df[r] > 0 ? ss[r] / df[r] : std::numeric_limits<double>::quiet_NaN());
    F.push_back(r + 2 < ss.size() ? ms[r] / rms : std::numeric_limits<double>::quiet_NaN());
  }
  Node o = list(), sn;
  sn.k = Node::STR;
  sn.s = src;
  o.add("source", sn);
  o.add("ss", vec(ss));
  o.add("df", ivec(df));
  o.add("ms", vec(ms));
  o.add("F", vec(F));
  return o;
}

}  // namespace smx

// smxsim(): the design of their section 5 over every n, ndim, p and err
// given, nrep configurations each. err = 0 (5.1): coordinates uniform on
// [0, 1], delta the true distances; err > 0 (5.2): points uniform in the
// unit ball, delta_ij = (sum_s |x_is + e_ijs - x_js - f_ijs|^p)^(1/p) with
// e, f independent N(0, err) for each i, j, s (their eq. 15).
bool k_smxsim(const Node &a, Node &out, std::string &err) {
  std::vector<double> nv, dv, pv, ev;
  int ns, nr, seed;
  double btol;
  std::string us;
  std::vector<int> mk;
  smx::Cmo o;
  // p may hold Inf (the dominance metric): read as it is, checked below
  const Node *pn = a.at("p");
  if (pn && (pn->k == Node::NUM || pn->k == Node::INT)) pv = pn->d;
  if (pv.empty()) {
    err = "`p` must be numbers of at least 1 (Inf allowed).";
    return false;
  }
  if (!getv(a, "n", nv, err) || !getv(a, "ndim", dv, err) || !getv(a, "err", ev, err) ||
      !geti(a, "nstart", ns, err, 1) || !geti(a, "nrep", nr, err, 1) || !smx::meths(a, mk, err) ||
      !smx::cmopt(a, o, us, err) || !geti(a, "seed", seed, err, -2147483647) ||
      !getd(a, "btol", btol, err, 0, HUGE_VAL)) {
    return false;
  }
  for (int k : mk) {
    for (double v : pv) {
      if (k == 3 && v > 2) {
        err = "the tunnel method needs 1 <= `p` <= 2.";
        return false;
      }
    }
  }
  if (o.cls) ns = 1;
  rng tg(seed + 7919);
  o.tn.g = &tg;
  for (double v : nv) {
    if (!(v >= 3 && v <= 500 && v == std::floor(v))) { err = "`n` must be whole numbers from 3 to 500."; return false; }
  }
  for (double v : dv) {
    if (!(v >= 1 && v <= 10 && v == std::floor(v))) { err = "`ndim` must be whole numbers from 1 to 10."; return false; }
  }
  for (double v : pv) {
    if (!(v >= 1)) { err = "`p` must be at least 1 (Inf allowed)."; return false; }
  }
  for (double v : ev) {
    if (!(v >= 0 && std::isfinite(v))) { err = "`err` must be finite and >= 0."; return false; }
  }
  rng g(seed);
  const int nm = static_cast<int>(mk.size());
  std::vector<double> cn, cd, cp, ce, cr, cm, mu, sd, mn, nb, bx, sc, sv, ov, oc;
  for (double n : nv) for (double nd : dv) for (double p : pv) for (double e : ev) for (int r = 1; r <= nr; ++r) {
    const int ni = static_cast<int>(n), di = static_cast<int>(nd);
    Mat X(ni, di), D(ni, ni);
    for (int i = 0; i < ni; ++i) {
      double q;
      do {
        q = 0;
        for (int s = 0; s < di; ++s) {
          X(i, s) = e > 0 ? 2 * g.unif() - 1 : g.unif();
          q += X(i, s) * X(i, s);
        }
      } while (e > 0 && q > 1);
    }
    for (int j = 1; j < ni; ++j) {
      for (int i = 0; i < j; ++i) {
        std::vector<double> u(smx::z(di));
        for (int s = 0; s < di; ++s) {
          u[smx::z(s)] = X(i, s) - X(j, s);
          if (e > 0) u[smx::z(s)] += std::sqrt(e) * (g.norm() - g.norm());
        }
        D(i, j) = D(j, i) = smx::lpn(u, p);
      }
    }
    Mat S;
    double e0;
    Mat W(ni, ni, 1.0);
    for (int i = 0; i < ni; ++i) W(i, i) = 0;
    o.up = us == "bound" || (us == "auto" && ni > 50);
    if (!smx::cmps(D, W, di, p, std::vector<int>(mk.size(), ns), mk, o, g, S, e0, err)) {
      return false;
    }
    double best = HUGE_VAL;
    for (double v : S.v) best = std::min(best, v);
    for (int k = 0; k < nm; ++k) {
      std::vector<double> v(S.v.begin() + static_cast<std::ptrdiff_t>(k) * ns,
                            S.v.begin() + static_cast<std::ptrdiff_t>(k + 1) * ns);
      double m1, s1, n1, b1, b[5];
      smx::summ(v, best, btol, m1, s1, n1, b1);
      smx::box5(v, b);
      // the starts beyond the whiskers, drawn one by one
      for (double e : v) {
        if (e < b[0] || e > b[4]) {
          ov.push_back(e);
          oc.push_back(static_cast<double>(cn.size() + 1));
        }
      }
      cn.push_back(n); cd.push_back(nd); cp.push_back(p); ce.push_back(e); cr.push_back(r);
      cm.push_back(mk[smx::z(k)]);
      mu.push_back(m1); sd.push_back(s1); mn.push_back(n1); nb.push_back(b1);
      bx.insert(bx.end(), b, b + 5);
      for (double x : v) { sc.push_back(static_cast<double>(cn.size())); sv.push_back(x); }
    }
  }
  Node cs = list();
  cs.add("n", ivec(cn)); cs.add("ndim", ivec(cd)); cs.add("p", vec(cp)); cs.add("err", vec(ce)); cs.add("rep", ivec(cr));
  Node ms;
  ms.k = Node::STR;
  for (double k : cm) ms.s.push_back(smx::mname(k));
  cs.add("method", ms);
  cs.add("mean", vec(mu)); cs.add("sd", vec(sd)); cs.add("min", vec(mn)); cs.add("nbest", ivec(nb));
  Mat B(5, static_cast<int>(cn.size()));
  B.v = bx;
  out.add("cells", cs);
  out.add("box", mnode(B));
  out.add("out", vec(ov));
  out.add("outc", ivec(oc));
  Node st = list();
  st.add("cell", ivec(sc));
  st.add("stress", vec(sv));
  out.add("starts", st);
  // Table 2: the analysis of variance of all starts; factors n, err,
  // method, p, ndim; pairs method:p and ndim:p (their Method by q, p by q)
  std::vector<std::vector<int>> fa(5);
  std::vector<double> mkd(mk.begin(), mk.end());
  for (double c : sc) {
    const std::size_t i = static_cast<std::size_t>(c) - 1;
    fa[0].push_back(smx::pos(nv, cn[i]));
    fa[1].push_back(smx::pos(ev, ce[i]));
    fa[2].push_back(smx::pos(mkd, cm[i]));
    fa[3].push_back(smx::pos(pv, cp[i]));
    fa[4].push_back(smx::pos(dv, cd[i]));
  }
  const std::vector<int> L = {static_cast<int>(nv.size()), static_cast<int>(ev.size()), nm,
                              static_cast<int>(pv.size()), static_cast<int>(dv.size())};
  out.add("aov", smx::aovt(fa, L, {"n", "err", "method", "p", "ndim"},
                           {{0, -1}, {1, -1}, {2, -1}, {3, -1}, {4, -1}, {2, 3}, {4, 3}}, sv));
  // Tables 1, 3 and 4 in the papers' layout: rows ndim, n, err; columns
  // p, method; mean, sd and minimum over all starts (and replications)
  const int nrw = static_cast<int>(dv.size() * nv.size() * ev.size()), ncl = static_cast<int>(pv.size()) * nm;
  Mat Wm(nrw, ncl), Ws(nrw, ncl), Wn(nrw, ncl, HUGE_VAL), Wk(nrw, ncl);
  std::vector<double> rd, rn, re, kp, km;
  for (double d : dv) for (double n : nv) for (double e : ev) { rd.push_back(d); rn.push_back(n); re.push_back(e); }
  for (double p : pv) for (int k : mk) { kp.push_back(p); km.push_back(k); }
  auto cell = [&](std::size_t o, int &r, int &c) {
    r = (fa[4][o] * static_cast<int>(nv.size()) + fa[0][o]) * static_cast<int>(ev.size()) + fa[1][o];
    c = fa[3][o] * nm + fa[2][o];
  };
  for (int pass = 0; pass < 2; ++pass) {
    for (std::size_t o = 0; o < sv.size(); ++o) {
      int r, c;
      cell(o, r, c);
      if (pass == 0) {
        Wm(r, c) += sv[o];
        Wk(r, c) += 1;
        Wn(r, c) = std::min(Wn(r, c), sv[o]);
      } else if (Wk(r, c) > 1) {
        Ws(r, c) += std::pow(sv[o] - Wm(r, c), 2) / (Wk(r, c) - 1);
      }
    }
    for (std::size_t e = 0; pass == 0 && e < Wm.v.size(); ++e) Wm.v[e] /= Wk.v[e];
  }
  for (double &e : Ws.v) e = std::sqrt(e);
  Node wd = list(), wm;
  wd.add("ndim", ivec(rd)); wd.add("n", ivec(rn)); wd.add("err", vec(re)); wd.add("p", vec(kp));
  wm.k = Node::STR;
  for (double k : km) wm.s.push_back(smx::mname(k));
  wd.add("method", wm);
  wd.add("mean", mnode(Wm)); wd.add("sd", mnode(Ws)); wd.add("min", mnode(Wn));
  out.add("wide", wd);
  return true;
}

// --- smunf(type =, pen =, xs =) --------------------------------------------------

namespace smx {

// Pearson's variation coefficient of the d-hats (sd with divisor K over the
// mean) and the normalised stress over the observed cells.
double vcoef(const std::vector<double> &h) {
  double m = 0, s = 0;
  for (double e : h) m += e;
  m /= static_cast<double>(h.size());
  for (double e : h) s += (e - m) * (e - m);
  s = std::sqrt(s / static_cast<double>(h.size()));
  return m > 0 ? s / m : 0.0;
}

struct Uf {
  std::vector<double> del, dis;  // observed dissimilarities and distances
  double lam = 0.5, om = 0.5;
  bool pen = false;
};

// Penalised normalised stress of the d-hats b (delta + t), b chosen to
// minimise normalised stress: sigma_n = 1 - (g'd)^2 / (g'g d'd).
double pst(const Uf &u, double t, double &sn, double &nu, double &b) {
  double gd = 0, gg = 0, dd = 0;
  std::vector<double> gv(u.del.size());
  for (std::size_t k = 0; k < u.del.size(); ++k) {
    gv[k] = u.del[k] + t;
    gd += gv[k] * u.dis[k];
    gg += gv[k] * gv[k];
    dd += u.dis[k] * u.dis[k];
  }
  if (!(gd > 0) || !(gg > 0) || !(dd > 0)) {
    sn = 1;
    nu = 0;
    b = 1;
    return HUGE_VAL;
  }
  sn = std::max(0.0, 1.0 - gd * gd / (gg * dd));
  b = dd / gd;
  nu = vcoef(gv);
  if (!u.pen) return sn;
  if (!(nu > 0)) return HUGE_VAL;
  return std::pow(sn, u.lam) * (1.0 + u.om / (nu * nu));
}

// The intercept t in [lo, hi] minimising the criterion: a grid of 201
// points (t = lo + (hi - lo) u^2) and golden-section search between the
// neighbours of the best grid point; t0 (the current value) is kept unless
// a value with a lower criterion is found.
double tbest(const Uf &u, double lo, double hi, double t0) {
  double sn, nu, b;
  double bt = t0, bv = pst(u, t0, sn, nu, b);
  int bk = -1;
  const int K = 200;
  auto tt = [&](int k) { return lo + (hi - lo) * (static_cast<double>(k) / K) * (static_cast<double>(k) / K); };
  for (int k = 0; k <= K; ++k) {
    const double v = pst(u, tt(k), sn, nu, b);
    if (v < bv) {
      bv = v;
      bt = tt(k);
      bk = k;
    }
  }
  if (bk < 0) return bt;
  double a = tt(std::max(bk - 1, 0)), c = tt(std::min(bk + 1, K));
  const double r = 0.5 * (std::sqrt(5.0) - 1.0);
  double x1 = c - r * (c - a), x2 = a + r * (c - a);
  double f1 = pst(u, x1, sn, nu, b), f2 = pst(u, x2, sn, nu, b);
  for (int it = 0; it < 100 && c - a > 1e-12 * (1.0 + std::fabs(c)); ++it) {
    if (f1 < f2) {
      c = x2;
      x2 = x1;
      f2 = f1;
      x1 = c - r * (c - a);
      f1 = pst(u, x1, sn, nu, b);
    } else {
      a = x1;
      x1 = x2;
      f1 = f2;
      x2 = a + r * (c - a);
      f2 = pst(u, x2, sn, nu, b);
    }
  }
  const double xm = f1 < f2 ? x1 : x2, fm = std::min(f1, f2);
  return fm < bv ? xm : bt;
}

}  // namespace smx

namespace smx {

// The cells of each transformation group (all cells, or one row each with
// cond = "row") in increasing order of delta.
std::vector<std::vector<int>> ogrp(const std::vector<double> &del, const std::vector<int> &oi, bool row, int nr) {
  std::vector<std::vector<int>> gr(z(row ? nr : 1));
  for (std::size_t k = 0; k < del.size(); ++k) gr[z(row ? oi[k] : 0)].push_back(static_cast<int>(k));
  for (auto &v : gr) {
    std::stable_sort(v.begin(), v.end(), [&](int x, int y) { return del[z(x)] < del[z(y)]; });
  }
  return gr;
}

// Least-squares projection of g onto the non-negative vectors that are
// non-decreasing in delta within each group, tied deltas sharing one value
// (secondary approach to ties): pool-adjacent-violators on the tie blocks.
void iproj(const std::vector<double> &del, const std::vector<std::vector<int>> &gr, std::vector<double> &g) {
  for (const auto &v : gr) {
    std::vector<double> bv, bw;
    std::vector<int> bs;  // first position of each pooled block in v
    for (std::size_t p = 0; p < v.size(); ++p) {
      const bool tie = p > 0 && del[z(v[p])] == del[z(v[p - 1])];
      if (tie) {
        bv.back() = (bv.back() * bw.back() + g[z(v[p])]) / (bw.back() + 1);
        bw.back() += 1;
      } else {
        bv.push_back(g[z(v[p])]);
        bw.push_back(1);
        bs.push_back(static_cast<int>(p));
      }
      while (bv.size() > 1 && bv[bv.size() - 2] > bv.back()) {
        const std::size_t e = bv.size() - 1;
        bv[e - 1] = (bv[e - 1] * bw[e - 1] + bv[e] * bw[e]) / (bw[e - 1] + bw[e]);
        bw[e - 1] += bw[e];
        bv.pop_back();
        bw.pop_back();
        bs.pop_back();
      }
    }
    for (std::size_t b = 0; b < bv.size(); ++b) {
      const std::size_t e = b + 1 < bs.size() ? z(bs[b + 1]) : v.size();
      for (std::size_t p = z(bs[b]); p < e; ++p) g[z(v[p])] = std::max(0.0, bv[b]);
    }
  }
}

// Penalised stress of d-hats g at the distances u.dis: sigma_n = 1 -
// (g'd)^2 / (g'g d'd) times the mean over groups of 1 + omega / nu_G^2
// (eq. 15.5, or 15.6 with one group per row), with its gradient in g when
// gd is given; nur gets nu of each group.
double ocrit(const Uf &u, const std::vector<double> &g, const std::vector<std::vector<int>> &gr,
             std::vector<double> *gd, double &sn, std::vector<double> &nur) {
  const std::size_t K = g.size();
  double s = 0, q = 0, dd = 0;
  for (std::size_t k = 0; k < K; ++k) {
    s += g[k] * u.dis[k];
    q += g[k] * g[k];
    dd += u.dis[k] * u.dis[k];
  }
  nur.assign(gr.size(), 0.0);
  if (!(s > 0) || !(q > 0) || !(dd > 0)) return HUGE_VAL;
  // sigma_n = sum (b g - d)^2 / sum (b g)^2 with b = d'd / g'd, which
  // equals 1 - (g'd)^2 / (g'g d'd) without its cancellation near 0
  const double bb = dd / s;
  double e2 = 0;
  for (std::size_t k = 0; k < K; ++k) e2 += (bb * g[k] - u.dis[k]) * (bb * g[k] - u.dis[k]);
  sn = e2 / (bb * bb * q);
  std::vector<double> dp(K, 0.0);
  double pb = 1;
  if (u.pen) pb = 0;
  for (std::size_t h = 0; h < gr.size(); ++h) {
    double S = 0, Q = 0;
    const double m = static_cast<double>(gr[h].size());
    for (int k : gr[h]) {
      S += g[z(k)];
      Q += g[z(k)] * g[z(k)];
    }
    const double v2 = S > 0 ? m * Q / (S * S) - 1 : 0.0;
    nur[h] = std::sqrt(std::max(0.0, v2));
    if (!u.pen) continue;
    if (!(v2 > 1e-300)) return HUGE_VAL;
    pb += (1 + u.om / v2) / static_cast<double>(gr.size());
    for (int k : gr[h]) {
      const double dv = 2 * m * g[z(k)] / (S * S) - 2 * m * Q / (S * S * S);
      dp[z(k)] = -u.om / (v2 * v2) * dv / static_cast<double>(gr.size());
    }
  }
  const double lam = u.pen ? u.lam : 1.0, f = std::pow(sn, lam) * pb;
  if (gd) {
    gd->assign(K, 0.0);
    if (sn > 0) {
      for (std::size_t k = 0; k < K; ++k) {
        const double ds = -2 * s * u.dis[k] / (q * dd) + 2 * s * s * g[k] / (q * q * dd);
        (*gd)[k] = lam * std::pow(sn, lam - 1) * pb * ds + std::pow(sn, lam) * dp[k];
      }
    }
  }
  return f;
}

// One projected-gradient step on ocrit() over the monotone cone, step
// length a halved until the criterion falls (at most 60 halvings) and
// doubled after a success; then g is scaled by d'd / g'd. Returns ocrit().
double ostep(const Uf &u, const std::vector<double> &del, const std::vector<std::vector<int>> &gr,
             std::vector<double> &g, double &a, double &sn, std::vector<double> &nur) {
  std::vector<double> gd, gn;
  double f0 = ocrit(u, g, gr, &gd, sn, nur);
  double gg = 0, nn = 0;
  for (std::size_t k = 0; k < g.size(); ++k) {
    gg += g[k] * g[k];
    nn += gd[k] * gd[k];
  }
  if (std::isfinite(f0) && f0 > 0 && nn > 0) {
    if (!(a > 0)) a = 0.1 * std::sqrt(gg / nn);
    for (int h = 0; h < 60; ++h, a *= 0.5) {
      gn = g;
      for (std::size_t k = 0; k < g.size(); ++k) gn[k] -= a * gd[k];
      iproj(del, gr, gn);
      double s1, f1;
      std::vector<double> n1;
      f1 = ocrit(u, gn, gr, nullptr, s1, n1);
      if (f1 < f0) {
        g = gn;
        a *= 2;
        break;
      }
    }
  }
  double s = 0, dd = 0;
  for (std::size_t k = 0; k < g.size(); ++k) {
    s += g[k] * u.dis[k];
    dd += u.dis[k] * u.dis[k];
  }
  if (s > 0) {
    for (double &e : g) e *= dd / s;
  }
  return ocrit(u, g, gr, nullptr, sn, nur);
}

}  // namespace smx

bool smuxwant(const Node &a) {
  const Node *t = a.at("type");
  const Node *c = a.at("cond");
  return a.at("pen") || a.at("xs") || (t && !(t->k == Node::STR && t->s.size() == 1 && t->s[0] == "ratio")) ||
         (c && !(c->k == Node::STR && c->s.size() == 1 && c->s[0] == "matrix"));
}

bool smunfx(const Node &a, Node &out, std::string &err) {
  Mat D, XS;
  std::vector<double> pv;
  int nd, mi;
  double tol;
  std::string ty, cn = "matrix";
  if (!getm(a, "D", D, err, true) || !geti(a, "ndim", nd, err, 1) || !geti(a, "maxit", mi, err, 1) ||
      !getd(a, "tol", tol, err, 0, HUGE_VAL) || !smx::getstr(a, "type", ty, {"ratio", "interval", "ordinal"}, err) ||
      (a.at("cond") && !smx::getstr(a, "cond", cn, {"matrix", "row"}, err)) ||
      !getv(a, "pen", pv, err, false, true) || !getm(a, "xs", XS, err, false, true)) {
    return false;
  }
  smx::Uf u;
  if (!pv.empty()) {
    if (pv.size() != 2 || !(pv[0] > 0 && pv[0] <= 1) || !(pv[1] > 0)) {
      err = "`pen` must be NULL or two numbers: lambda in (0, 1] and omega > 0.";
      return false;
    }
    if (ty == "ratio") {
      err = "`pen` needs `type = \"interval\"` or `\"ordinal\"`: with ratio d-hats the penalty is a constant.";
      return false;
    }
    u.pen = true;
    u.lam = pv[0];
    u.om = pv[1];
  }
  const bool row = cn == "row";
  if (row && ty != "ordinal") {
    err = "`cond = \"row\"` needs `type = \"ordinal\"`: row-conditional ratio and interval d-hats are not done.";
    return false;
  }
  const int nr = D.r, nc = D.c, n = nr + nc;
  for (int i = 0; i < nr; ++i) {
    for (int j = 0; j < nc; ++j) {
      const double e = D(i, j);
      if (!std::isnan(e) && (!(e >= 0) || !std::isfinite(e))) {
        err = "`D` must hold finite non-negative dissimilarities (NA for missing).";
        return false;
      }
    }
  }
  const bool ext = !XS.v.empty();
  if (ext && (XS.r != nc || XS.c != nd)) {
    err = msg("`xs` must be a %d by %d matrix: a row per stimulus (column of `D`), a column per dimension.", nc, nd);
    return false;
  }
  if (!cap(2.0 * n * nd, kutil::maxcell, "`ndim` times the points scaled", err)) return false;
  rng g(42);
  Mat xr = smx::rnormm(g, nr, nd);
  Mat xs = ext ? XS : smx::rnormm(g, nc, nd);
  std::vector<int> oi, oj;
  for (int j = 0; j < nc; ++j) {
    for (int i = 0; i < nr; ++i) {
      if (std::isnan(D(i, j))) continue;
      oi.push_back(i);
      oj.push_back(j);
      u.del.push_back(D(i, j));
    }
  }
  const std::size_t K = u.del.size();
  if (K < 2) {
    err = "`D` must hold two observed dissimilarities at least.";
    return false;
  }
  double dmn = HUGE_VAL, dmx = -HUGE_VAL;
  for (double e : u.del) {
    dmn = std::min(dmn, e);
    dmx = std::max(dmx, e);
  }
  const std::vector<std::vector<int>> gr = smx::ogrp(u.del, oi, row, nr);
  for (std::size_t h = 0; row && h < gr.size(); ++h) {
    const bool flat = gr[h].size() < 2 || u.del[z(gr[h].front())] == u.del[z(gr[h].back())];
    if (flat && u.pen) {
      err = msg("row %d of `D` has fewer than two distinct observed dissimilarities: its penalty is infinite.", static_cast<int>(h) + 1);
      return false;
    }
  }
  if ((ty == "interval" || (ty == "ordinal" && u.pen)) && !(dmx > dmn)) {
    err = "`D` must not be constant for `type = \"interval\"` or a penalised `\"ordinal\"`.";
    return false;
  }
  const double tlo = -dmn, thi = -dmn + 100.0 * (dmx - dmn);
  std::vector<double> dh = u.del;
  double t = 0, b = 1, sn = 0, nu = 0, crit = 0, al = 0;
  std::vector<double> nur;
  auto dists = [&]() {
    u.dis.assign(K, 0.0);
    for (std::size_t k = 0; k < K; ++k) {
      double s = 0;
      for (int q = 0; q < nd; ++q) s += (xr(oi[k], q) - xs(oj[k], q)) * (xr(oi[k], q) - xs(oj[k], q));
      u.dis[k] = std::sqrt(s);
    }
  };
  auto raw = [&]() {
    double s = 0;
    for (std::size_t k = 0; k < K; ++k) s += (dh[k] - u.dis[k]) * (dh[k] - u.dis[k]);
    return s;
  };
  auto setdh = [&]() {
    if (ty == "ratio") {
      dh = u.del;
      double s1 = 0, s2 = 0;
      for (std::size_t k = 0; k < K; ++k) {
        s1 += (dh[k] - u.dis[k]) * (dh[k] - u.dis[k]);
        s2 += dh[k] * dh[k];
      }
      sn = s2 > 0 ? s1 / s2 : 0;
      nu = smx::vcoef(dh);
      crit = s1;
      return;
    }
    if (ty == "ordinal") {
      crit = smx::ostep(u, u.del, gr, dh, al, sn, nur);
      nu = smx::vcoef(dh);
      return;
    }
    t = smx::tbest(u, tlo, thi, t);
    crit = smx::pst(u, t, sn, nu, b);
    for (std::size_t k = 0; k < K; ++k) dh[k] = b * (u.del[k] + t);
  };
  // The Guttman transform of the joint configuration (weights 1 on observed
  // respondent-stimulus cells, 0 elsewhere) with V^+ computed once; with
  // fixed stimuli each respondent's update is x_i <- (1 / m_i) sum_j (z_j +
  // dhat_ij (x_i - z_j) / d_ij), m_i its observed cells.
  Mat Vi;
  if (!ext) {
    Mat V(n, n);
    for (std::size_t k = 0; k < K; ++k) {
      const int i = oi[k], j = nr + oj[k];
      V(i, j) -= 1;
      V(j, i) -= 1;
      V(i, i) += 1;
      V(j, j) += 1;
    }
    Mat uu, vv;
    std::vector<double> dd;
    svd(V, uu, dd, vv);
    Vi = pinv(V, n * dd[0] * std::numeric_limits<double>::epsilon());
  }
  dists();
  setdh();
  double old = crit;
  int it = 0;
  for (it = 1; it <= mi; ++it) {
    if (smx::intr(err, static_cast<double>(n) * n * nd)) return false;
    if (ext) {
      Mat nx(nr, nd);
      std::vector<double> m(z(nr));
      for (std::size_t k = 0; k < K; ++k) {
        const int i = oi[k], j = oj[k];
        m[z(i)] += 1;
        const double r = u.dis[k] > 1e-12 ? dh[k] / u.dis[k] : 0.0;
        for (int q = 0; q < nd; ++q) nx(i, q) += xs(j, q) + r * (xr(i, q) - xs(j, q));
      }
      for (int i = 0; i < nr; ++i) {
        for (int q = 0; q < nd; ++q) xr(i, q) = nx(i, q) / m[z(i)];
      }
    } else {
      Mat X(n, nd), BX(n, nd);
      for (int q = 0; q < nd; ++q) {
        for (int i = 0; i < nr; ++i) X(i, q) = xr(i, q);
        for (int j = 0; j < nc; ++j) X(nr + j, q) = xs(j, q);
      }
      for (std::size_t k = 0; k < K; ++k) {
        const int i = oi[k], j = nr + oj[k];
        if (!(u.dis[k] > 1e-12)) continue;
        const double r = dh[k] / u.dis[k];
        for (int q = 0; q < nd; ++q) {
          const double e = r * (X(i, q) - X(j, q));
          BX(i, q) += e;
          BX(j, q) -= e;
        }
      }
      const Mat Xn = mul(Vi, BX);
      for (int q = 0; q < nd; ++q) {
        for (int i = 0; i < nr; ++i) xr(i, q) = Xn(i, q);
        for (int j = 0; j < nc; ++j) xs(j, q) = Xn(nr + j, q);
      }
    }
    dists();
    setdh();
    const bool done = std::fabs(old - crit) <= tol * std::max(std::fabs(old), 1e-300);
    old = crit;
    if (done) break;
  }
  if (it > mi) it = mi;
  Mat H(nr, nc, std::numeric_limits<double>::quiet_NaN());
  for (std::size_t k = 0; k < K; ++k) H(oi[k], oj[k]) = dh[k];
  out.add("xr", mnode(xr));
  out.add("xs", mnode(xs));
  out.add("stress", num(raw()));
  out.add("iter", ival(it));
  out.add("conv", lgl(it < mi));
  out.add("nstress", num(sn));
  const double na = std::numeric_limits<double>::quiet_NaN();
  out.add("pstress", num(u.pen ? crit : na));
  out.add("dhat", mnode(H));
  out.add("int", num(ty == "ratio" ? 0.0 : ty == "ordinal" ? na : b * t));
  out.add("slope", num(ty == "ratio" ? 1.0 : ty == "ordinal" ? na : b));
  out.add("nu", num(nu));
  if (row) out.add("nur", vec(nur));
  return true;
}

// --- unidimensional scaling --------------------------------------------------------

namespace smx {

// s_i = sum_j w_ij delta_ij sign(rank_i - rank_j), t = s' V^+ s.
double tpsi(const Mat &WD, const Mat &Vp, const std::vector<int> &rk, std::vector<double> &s) {
  const int n = WD.r;
  s.assign(z(n), 0.0);
  for (int i = 0; i < n; ++i) {
    double v = 0;
    for (int j = 0; j < n; ++j) {
      if (rk[z(j)] < rk[z(i)]) v += WD(i, j);
      if (rk[z(j)] > rk[z(i)]) v -= WD(i, j);
    }
    s[z(i)] = v;
  }
  double t = 0;
  for (int i = 0; i < n; ++i) {
    double r = 0;
    for (int j = 0; j < n; ++j) r += Vp(i, j) * s[z(j)];
    t += s[z(i)] * r;
  }
  return t;
}

// Local pairwise interchange from the order ord (ord[r] = object at rank
// r): the first interchange of two ranks that raises t is taken, until
// none does.
double lopi(const Mat &WD, const Mat &Vp, std::vector<int> &ord, std::string &err, bool &stop) {
  const int n = WD.r;
  std::vector<int> rk(z(n));
  std::vector<double> s;
  for (int r = 0; r < n; ++r) rk[z(ord[z(r)])] = r;
  double t = tpsi(WD, Vp, rk, s);
  bool imp = true;
  while (imp) {
    imp = false;
    if (intr(err, static_cast<double>(n) * n * n * n)) {
      stop = true;
      return t;
    }
    for (int a = 0; a < n - 1 && !imp; ++a) {
      for (int b = a + 1; b < n && !imp; ++b) {
        std::swap(rk[z(ord[z(a)])], rk[z(ord[z(b)])]);
        const double tn = tpsi(WD, Vp, rk, s);
        if (tn > t * (1 + 1e-13) + 1e-300) {
          std::swap(ord[z(a)], ord[z(b)]);
          t = tn;
          imp = true;
        } else {
          std::swap(rk[z(ord[z(a)])], rk[z(ord[z(b)])]);
        }
      }
    }
  }
  return t;
}

}  // namespace smx

bool k_udscl(const Node &a, Node &out, std::string &err) {
  Mat D, W;
  int ns, seed;
  bool ex;
  if (!getm(a, "D", D, err) || !smx::square(D, "D", err) || !getm(a, "w", W, err, false, true) ||
      !geti(a, "nstart", ns, err, 0) || !geti(a, "seed", seed, err, -2147483647) || !getb(a, "exact", ex, err)) {
    return false;
  }
  const int n = D.r;
  if (W.v.empty()) {
    W = Mat(n, n, 1.0);
  } else if (W.r != n || W.c != n) {
    err = msg("`w` must be a %d by %d matrix.", n, n);
    return false;
  }
  if (ex && n > 10) {
    err = "`exact = TRUE` tries every order: at most 10 objects.";
    return false;
  }
  if (!cap(static_cast<double>(ns) * n, kutil::maxcell, "`nstart` times the objects", err)) return false;
  Mat V(n, n), WD(n, n);
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) {
      if (i == j) continue;
      const double w = 0.5 * (W(i, j) + W(j, i)), d = 0.5 * (D(i, j) + D(j, i));
      V(i, j) = -w;
      V(i, i) += w;
      WD(i, j) = w * d;
    }
  }
  Mat uu, vv;
  std::vector<double> dd;
  svd(V, uu, dd, vv);
  if (!(dd[0] > 0)) {
    err = "`w` must have a positive weight off the diagonal.";
    return false;
  }
  const Mat Vp = pinv(V, n * dd[0] * std::numeric_limits<double>::epsilon() * 16);
  std::vector<std::vector<int>> starts;
  {
    // the order of the first dimension of classical scaling
    Mat B(n, n);
    for (int i = 0; i < n; ++i) {
      kutil::intr(static_cast<double>(n));
      for (int j = 0; j < n; ++j) B(i, j) = D(i, j) * D(i, j);
    }
    std::vector<double> rm(z(n));
    double gm = 0;
    for (int i = 0; i < n; ++i) {
      kutil::intr(static_cast<double>(n));
      for (int j = 0; j < n; ++j) rm[z(i)] += B(i, j) / n;
      gm += rm[z(i)] / n;
    }
    for (int i = 0; i < n; ++i) {
      kutil::intr(static_cast<double>(n));
      for (int j = 0; j < n; ++j) B(i, j) = -0.5 * (B(i, j) - rm[z(i)] - rm[z(j)] + gm);
    }
    std::vector<double> ev;
    Mat vc;
    eigsym(B, ev, vc);
    std::vector<int> o(z(n));
    std::iota(o.begin(), o.end(), 0);
    std::stable_sort(o.begin(), o.end(), [&](int p, int q) { return vc(p, 0) < vc(q, 0); });
    starts.push_back(o);
  }
  rng g(seed);
  for (int s = 0; s < ns; ++s) {
    // sample.int(n): R's partial Fisher-Yates with R_unif_index
    std::vector<int> x(z(n)), o(z(n));
    std::iota(x.begin(), x.end(), 0);
    int m = n;
    for (int i = 0; i < n; ++i) {
      const int j = static_cast<int>(g.index(m));
      o[z(i)] = x[z(j)];
      x[z(j)] = x[z(--m)];
    }
    starts.push_back(o);
  }
  std::vector<int> bo;
  double bt = -HUGE_VAL;
  std::vector<double> sts;
  auto xof = [&](const std::vector<int> &ord, std::vector<double> &x) {
    std::vector<int> rk(z(n));
    for (int r = 0; r < n; ++r) rk[z(ord[z(r)])] = r;
    std::vector<double> s;
    const double t = smx::tpsi(WD, Vp, rk, s);
    x.assign(z(n), 0.0);
    for (int i = 0; i < n; ++i) {
      kutil::intr(static_cast<double>(n));
      for (int j = 0; j < n; ++j) x[z(i)] += Vp(i, j) * s[z(j)];
    }
    return t;
  };
  auto rstr = [&](const std::vector<double> &x) {
    double r = 0;
    for (int j = 1; j < n; ++j) {
      for (int i = 0; i < j; ++i) {
        const double w = 0.5 * (W(i, j) + W(j, i)), d = 0.5 * (D(i, j) + D(j, i));
        const double e = d - std::fabs(x[z(i)] - x[z(j)]);
        r += w * e * e;
      }
    }
    return r;
  };
  if (ex) {
    std::vector<int> o(z(n));
    std::iota(o.begin(), o.end(), 0);
    do {
      if (o[0] > o[z(n - 1)]) continue;  // an order and its reverse give one t
      if (smx::intr(err, static_cast<double>(n) * n)) return false;
      std::vector<double> x;
      const double t = xof(o, x);
      if (t > bt) {
        bt = t;
        bo = o;
      }
    } while (std::next_permutation(o.begin(), o.end()));
  } else {
    for (std::vector<int> o : starts) {
      bool stop = false;
      double t = 0;
      for (int round = 0; round < 100; ++round) {
        t = smx::lopi(WD, Vp, o, err, stop);
        if (stop) return false;
        std::vector<double> x;
        xof(o, x);
        std::vector<int> o2(o);
        std::stable_sort(o2.begin(), o2.end(), [&](int p, int q) { return x[z(p)] < x[z(q)]; });
        if (o2 == o) break;
        o = o2;
      }
      std::vector<double> x;
      t = xof(o, x);
      sts.push_back(rstr(x));
      if (t > bt) {
        bt = t;
        bo = o;
      }
    }
  }
  std::vector<double> x;
  xof(bo, x);
  double ed = 0;
  for (int j = 1; j < n; ++j) {
    for (int i = 0; i < j; ++i) ed += 0.5 * (W(i, j) + W(j, i)) * 0.25 * (D(i, j) + D(j, i)) * (D(i, j) + D(j, i));
  }
  const double rs = rstr(x);
  std::vector<double> ord(z(n));
  for (int r = 0; r < n; ++r) ord[z(r)] = bo[z(r)] + 1;
  out.add("coords", vec(x));
  out.add("stress", num(rs));
  out.add("nstress", num(ed > 0 ? rs / ed : 0.0));
  out.add("order", ivec(ord));
  out.add("t", num(bt));
  if (!ex) {
    out.add("starts", vec(sts));
    out.add("nlocal", ival(smx::ndist(sts)));
  }
  return true;
}

// --- asymmetric proximities -----------------------------------------------------------

bool k_asymds(const Node &a, Node &out, std::string &err) {
  Mat P;
  int nd, mi;
  double tol;
  std::string md;
  if (!getm(a, "P", P, err, true) || !smx::getstr(a, "model", md, {"gower", "slide"}, err) ||
      !geti(a, "ndim", nd, err, 1) || !geti(a, "maxit", mi, err, 1) || !getd(a, "tol", tol, err, 0, HUGE_VAL)) {
    return false;
  }
  const int n = P.r;
  if (P.c != n || n < 2) {
    err = "`P` must be a square matrix with two rows at least.";
    return false;
  }
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) {
      if (i != j && !std::isfinite(P(i, j))) {
        err = "`P` must hold finite numbers off the diagonal (NA only on the diagonal).";
        return false;
      }
    }
  }
  if (md == "gower") {
    // P = M + N, M = (P + P')/2, N = (P - P')/2; the sums of squares off the
    // diagonal add: sum p^2 = sum m^2 + sum n^2 (Borg and Groenen 2005,
    // section 23.1). Bimension k of N: u the left singular vector 2k - 1,
    // v = -N u / phi, coordinates sqrt(phi) (u, v), so that the bimension
    // gives n_ij = x_i1 x_j2 - x_i2 x_j1 (twice the signed area of the
    // triangle of the origin, i and j).
    Mat M(n, n), N(n, n);
    double sp = 0, sm = 0, sk = 0;
    for (int i = 0; i < n; ++i) {
      kutil::intr(static_cast<double>(n));
      for (int j = 0; j < n; ++j) {
        if (i == j) continue;
        M(i, j) = 0.5 * (P(i, j) + P(j, i));
        N(i, j) = 0.5 * (P(i, j) - P(j, i));
        sp += P(i, j) * P(i, j);
        sm += M(i, j) * M(i, j);
        sk += N(i, j) * N(i, j);
      }
    }
    Mat u, v;
    std::vector<double> d;
    svd(N, u, d, v);
    const int nb = n / 2;
    Mat X(n, 2 * nb);
    std::vector<double> phi, sh;
    for (int k = 0; k < nb; ++k) {
      const double f = d[z(2 * k)];
      phi.push_back(f);
      sh.push_back(sk > 0 ? 2.0 * f * f / sk : 0.0);
      if (!(f > 1e-14 * std::max(d[0], 1e-300))) continue;
      const double r = std::sqrt(f);
      for (int i = 0; i < n; ++i) {
        double y = 0;
        for (int j = 0; j < n; ++j) y -= N(i, j) * u(j, 2 * k);
        X(i, 2 * k) = r * u(i, 2 * k);
        X(i, 2 * k + 1) = r * y / f;
      }
    }
    // the two singular values of a bimension are equal, so the plane is
    // fixed but its axes are any rotation of each other: the SVD picks one
    // by rounding (other processors gave other axes). Rotated (which keeps
    // every n_ij) so that the farthest object from the origin lies on the
    // positive first axis; of objects equally far up to rounding, the first.
    for (int k = 0; k < nb; ++k) {
      double mx = 0;
      for (int i = 0; i < n; ++i) mx = std::max(mx, std::hypot(X(i, 2 * k), X(i, 2 * k + 1)));
      if (!(mx > 0)) continue;
      int a = 0;
      while (std::hypot(X(a, 2 * k), X(a, 2 * k + 1)) < mx * (1 - 1e-9)) ++a;
      const double c = X(a, 2 * k) / std::hypot(X(a, 2 * k), X(a, 2 * k + 1)),
                   sn = X(a, 2 * k + 1) / std::hypot(X(a, 2 * k), X(a, 2 * k + 1));
      for (int i = 0; i < n; ++i) {
        const double x1 = X(i, 2 * k), x2 = X(i, 2 * k + 1);
        X(i, 2 * k) = c * x1 + sn * x2;
        X(i, 2 * k + 1) = c * x2 - sn * x1;
      }
      X(a, 2 * k + 1) = 0;
    }
    out.add("M", mnode(M));
    out.add("N", mnode(N));
    out.add("sstot", num(sp));
    out.add("sssym", num(sm));
    out.add("ssskew", num(sk));
    out.add("sv", vec(phi));
    out.add("share", vec(sh));
    out.add("coords", mnode(X));
    return true;
  }
  // slide vector: unfolding of the 2n joint points, rows x_i, columns
  // y_j = x_j - z, X = E C with E = [I 0; I -1] (Borg and Groenen 2005,
  // section 23.7); the start is classical scaling of M with z = 0.
  const int m = 2 * n;
  if (nd > n) {
    err = msg("`ndim` must be at most the number of objects, %d.", n);
    return false;
  }
  Mat Df(m, m), W(m, m), E(m, n + 1);
  for (int i = 0; i < n; ++i) {
    E(i, i) = 1;
    E(n + i, i) = 1;
    E(n + i, n) = -1;
    for (int j = 0; j < n; ++j) {
      if (std::isnan(P(i, j))) continue;
      if (P(i, j) < 0) {
        err = "`P` must hold non-negative dissimilarities for the slide-vector model.";
        return false;
      }
      Df(i, n + j) = Df(n + j, i) = P(i, j);
      W(i, n + j) = W(n + j, i) = 1;
    }
  }
  E = smx::ccen(E);
  Mat B(n, n);
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) {
      const double s = i == j ? 0.0 : 0.5 * (P(i, j) + P(j, i));
      B(i, j) = s * s;
    }
  }
  std::vector<double> rm(z(n));
  double gm = 0;
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) rm[z(i)] += B(i, j) / n;
    gm += rm[z(i)] / n;
  }
  for (int i = 0; i < n; ++i) {
    kutil::intr(static_cast<double>(n));
    for (int j = 0; j < n; ++j) B(i, j) = -0.5 * (B(i, j) - rm[z(i)] - rm[z(j)] + gm);
  }
  std::vector<double> ev;
  Mat vc;
  eigsym(B, ev, vc);
  Mat X0(m, nd);
  for (int k = 0; k < nd; ++k) {
    const double r = std::sqrt(std::max(ev[z(k)], 0.0));
    for (int i = 0; i < n; ++i) X0(i, k) = X0(n + i, k) = vc(i, k) * r;
  }
  double sc = 0;
  for (double e : Df.v) sc = std::max(sc, e);
  smx::Fit f = smx::fit(Df, W, X0, 2.0, E, mi, tol, 1e-10 * std::max(sc, 1e-300));
  // every cell is observed (non-finite ones are refused above), so the
  // joint points are connected and the SMACOF steps never fail
  if (f.stop) return smx::intr(err, 0);
  Mat X(n, nd), Y(n, nd);
  std::vector<double> zv(z(nd));
  for (int k = 0; k < nd; ++k) {
    zv[z(k)] = f.C(n, k);
    for (int i = 0; i < n; ++i) {
      X(i, k) = f.X(i, k);
      Y(i, k) = f.X(n + i, k);
    }
  }
  out.add("coords", mnode(X));
  out.add("cols", mnode(Y));
  out.add("slide", vec(zv));
  out.add("stress", num(f.stress));
  out.add("iter", ival(f.it));
  out.add("conv", lgl(f.conv));
  return true;
}


// --- shpfit(): circles, ellipses, squares, rectangles, rhombi ------------------
// Van Deun and Groenen (2005): the centre x (and dimension weights w and an
// orthonormal T) minimising L = sum_i d_i^2 - (sum_i d_i)^2 / n, d_i the
// l_p distance of x to the transformed point v_i (v_is = w_s z_i't_s),
// by iterative majorisation (their eqs. 6-16 and the Appendix).

namespace smx {

// The coefficients a_is and b_is of their eqs. 10-12 and 13 at u (one point),
// r0 the mean distance; ep the small constant of the repairs.
void shcoef(const std::vector<double> &u, double p, double r0, double ep, std::vector<double> &a,
            std::vector<double> &b) {
  const std::size_t m = u.size();
  std::vector<double> au(m);
  double d = 0;
  bool zero = true;
  for (std::size_t s = 0; s < m; ++s) {
    au[s] = std::fabs(u[s]);
    if (au[s] > 0) zero = false;
  }
  // all |u| = 0: |u| replaced by ep (the paper's repair) and the linear
  // terms dropped (their factor u_is0 is 0)
  if (zero) std::fill(au.begin(), au.end(), ep);
  if (std::isinf(p)) {
    for (double t : au) d = std::max(d, t);
  } else {
    for (double t : au) d += std::pow(t, p);
    d = std::pow(d, 1.0 / p);
  }
  std::vector<double> b1(m, 0.0), b2(m, 0.0);
  if (std::isinf(p)) {
    std::size_t k = 0;
    for (std::size_t s = 1; s < m; ++s) {
      if (au[s] > au[k]) k = s;
    }
    double u2 = 0;
    for (std::size_t s = 0; s < m; ++s) {
      if (s != k) u2 = std::max(u2, au[s]);
    }
    const double u1 = au[k];
    const double aa = u1 - u2 > ep ? u1 / (u1 - u2) : (u1 + ep) / ep;
    for (std::size_t s = 0; s < m; ++s) {
      a[s] = aa;
      b2[s] = s == k ? aa * u2 / u1 : aa;
    }
    b1[k] = 1.0 / u1;
  } else {
    for (std::size_t s = 0; s < m; ++s) {
      if (p <= 2) {
        a[s] = std::pow(std::max(au[s], ep), p - 2.0) / std::pow(d, p - 2.0);
      } else {
        a[s] = 2.0 * (p - 1.0);
        if (au[s] > 0) b2[s] = a[s] - std::pow(au[s], p - 2.0) / std::pow(d, p - 2.0);
      }
      if (au[s] > 0) b1[s] = std::pow(au[s], p - 2.0) / std::pow(d, p - 1.0);
    }
  }
  for (std::size_t s = 0; s < m; ++s) b[s] = zero ? 0.0 : (r0 * b1[s] + b2[s]) * u[s];
}

double lpn(const std::vector<double> &u, double p) {
  double d = 0;
  if (std::isinf(p)) {
    for (double t : u) d = std::max(d, std::fabs(t));
    return d;
  }
  if (p == 2.0) {
    for (double t : u) d += t * t;
    return std::sqrt(d);
  }
  for (double t : u) d += std::pow(std::fabs(t), p);
  return std::pow(d, 1.0 / p);
}

}  // namespace smx

bool k_shpfit(const Node &a, Node &out, std::string &err) {
  Mat Z;
  double p, wmin, tol;
  int mi;
  bool wt, rot;
  std::vector<double> x0;
  if (!getm(a, "z", Z, err) || !getd(a, "p", p, err, 1, HUGE_VAL) || !getb(a, "weight", wt, err) ||
      !getb(a, "rotate", rot, err) || !getd(a, "wmin", wmin, err, 0, 1) || !geti(a, "maxit", mi, err, 1) ||
      !getd(a, "tol", tol, err, 0, HUGE_VAL)) {
    return false;
  }
  const int n = Z.r, m = Z.c;
  if (n < 3 || m < 1) {
    err = "`z` must have three rows (points) at least.";
    return false;
  }
  if (wt && m != 2) {
    err = "`weight` needs two columns in `z`: the bound w_s >= wmin is given for two dimensions only.";
    return false;
  }
  if (has(a, "init") && a.at("init")->k != Node::NUL) {
    if (!getv(a, "init", x0, err) || static_cast<int>(x0.size()) != m) {
      err = msg("`init` must be a centre of %d coordinates.", m);
      return false;
    }
  }
  double sc = 0;
  for (double e : Z.v) sc = std::max(sc, std::fabs(e));
  const double ep = 1e-10 * std::max(sc, 1e-300);
  // start: the centroid (their Step 1), w = 1 (sum w_s^2 = m), T = I
  std::vector<double> x(z(m), 0.0), w(z(m), 1.0);
  Mat T(m, m);
  for (int s = 0; s < m; ++s) T(s, s) = 1.0;
  if (!x0.empty()) {
    x = x0;
  } else {
    for (int s = 0; s < m; ++s) {
      for (int i = 0; i < n; ++i) x[z(s)] += Z(i, s) / n;
    }
  }
  const bool app = wt || rot;  // the Appendix algorithm, else eqs. 15-16 relaxed
  Mat A(n, m), B(n, m), V(n, m), Y(n, m);
  std::vector<double> u(z(m)), ca(z(m)), cb(z(m)), dd(z(n));
  auto proj = [&]() {
    for (int i = 0; i < n; ++i) {
      for (int s = 0; s < m; ++s) {
        double y = 0;
        for (int k = 0; k < m; ++k) y += Z(i, k) * T(k, s);
        Y(i, s) = y;
        V(i, s) = w[z(s)] * y;
      }
    }
  };
  auto loss = [&](const std::vector<double> &c, double &r) {
    double s1 = 0, s2 = 0;
    for (int i = 0; i < n; ++i) {
      for (int s = 0; s < m; ++s) u[z(s)] = c[z(s)] - V(i, s);
      dd[z(i)] = smx::lpn(u, p);
      s1 += dd[z(i)];
      s2 += dd[z(i)] * dd[z(i)];
    }
    r = s1 / n;
    return std::max(0.0, s2 - s1 * s1 / n);
  };
  proj();
  double r0 = 0;
  double L = loss(x, r0);
  int it = 0;
  bool conv = false;
  for (it = 1; it <= mi; ++it) {
    if (kutil::stop(static_cast<double>(n) * m)) return smx::intr(err, 0);
    for (int i = 0; i < n; ++i) {
      for (int s = 0; s < m; ++s) u[z(s)] = x[z(s)] - V(i, s);
      smx::shcoef(u, p, r0, ep, ca, cb);
      for (int s = 0; s < m; ++s) {
        A(i, s) = ca[z(s)];
        B(i, s) = cb[z(s)];
      }
    }
    // centre, eq. 22 (eq. 15 when w = 1 and T = I)
    std::vector<double> xn(z(m));
    for (int s = 0; s < m; ++s) {
      double num = 0, den = 0;
      for (int i = 0; i < n; ++i) {
        num += A(i, s) * V(i, s) + B(i, s);
        den += A(i, s);
      }
      xn[z(s)] = num / den;
    }
    double ch = 0;
    if (!app) {
      // relaxed update 2 x+ - x0 (their Step 4)
      for (int s = 0; s < m; ++s) {
        const double v = 2.0 * xn[z(s)] - x[z(s)];
        ch = std::max(ch, std::fabs(v - x[z(s)]));
        x[z(s)] = v;
      }
    } else {
      for (int s = 0; s < m; ++s) ch = std::max(ch, std::fabs(xn[z(s)] - x[z(s)]));
      x = xn;
    }
    if (wt) {
      // weights, eqs. 24-28: c_s = sum_i a_is y_is^2, r_s = sum_i y_is (x_s
      // a_is - b_is), q = w0 + (r - C w0) / max c, w = sqrt(m) q / |q|
      std::vector<double> c(z(m), 0.0), r(z(m), 0.0), q(z(m));
      double lw = 0, nq = 0;
      for (int s = 0; s < m; ++s) {
        for (int i = 0; i < n; ++i) {
          c[z(s)] += A(i, s) * Y(i, s) * Y(i, s);
          r[z(s)] += Y(i, s) * (x[z(s)] * A(i, s) - B(i, s));
        }
        lw = std::max(lw, c[z(s)]);
      }
      if (lw > 0) {
        for (int s = 0; s < m; ++s) {
          q[z(s)] = w[z(s)] + (r[z(s)] - c[z(s)] * w[z(s)]) / lw;
          nq += q[z(s)] * q[z(s)];
        }
        if (nq > 0) {
          std::vector<double> wn(z(m));
          for (int s = 0; s < m; ++s) wn[z(s)] = std::sqrt(static_cast<double>(m)) * q[z(s)] / std::sqrt(nq);
          const int k1 = wn[0] >= wn[1] ? 0 : 1, k2 = 1 - k1;
          if (wn[z(k2)] < wmin) {
            wn[z(k2)] = wmin;
            wn[z(k1)] = std::sqrt(m - wmin * wmin);
          }
          for (int s = 0; s < m; ++s) ch = std::max(ch, std::fabs(wn[z(s)] - w[z(s)]));
          w = wn;
        }
      }
    }
    if (rot) {
      // rotation, eqs. 29-31: p_s = lambda_s t_s0 + r_s - C_s t_s0 with C_s =
      // w_s^2 sum_i a_is z_i z_i', r_s = w_s sum_i z_i (x_s a_is - b_is);
      // T = K L' from P = K Phi L'
      Mat P(m, m);
      for (int s = 0; s < m; ++s) {
        Mat C(m, m);
        std::vector<double> r(z(m), 0.0);
        for (int i = 0; i < n; ++i) {
          const double e = x[z(s)] * A(i, s) - B(i, s);
          for (int k = 0; k < m; ++k) {
            r[z(k)] += w[z(s)] * Z(i, k) * e;
            for (int l = 0; l < m; ++l) C(k, l) += w[z(s)] * w[z(s)] * A(i, s) * Z(i, k) * Z(i, l);
          }
        }
        Mat cu, cv;
        std::vector<double> ce;
        svd(C, cu, ce, cv);
        double lt = 0;
        for (double e : ce) lt = std::max(lt, e);
        for (int k = 0; k < m; ++k) {
          double ct = 0;
          for (int l = 0; l < m; ++l) ct += C(k, l) * T(l, s);
          P(k, s) = lt * T(k, s) + r[z(k)] - ct;
        }
      }
      Mat K, Lm;
      std::vector<double> ph;
      svd(P, K, ph, Lm);
      Mat Tn(m, m);
      for (int k = 0; k < m; ++k) {
        kutil::intr(static_cast<double>(m));
        for (int l = 0; l < m; ++l) {
          double t = 0;
          for (int q = 0; q < m; ++q) t += K(k, q) * Lm(l, q);
          Tn(k, l) = t;
          ch = std::max(ch, std::fabs(t - T(k, l)));
        }
      }
      T = Tn;
    }
    proj();
    L = loss(x, r0);
    if (ch < tol) {
      conv = true;
      break;
    }
  }
  if (it > mi) it = mi;
  // the centre in the coordinates of z: c = T W^-1 x
  std::vector<double> c(z(m), 0.0);
  for (int k = 0; k < m; ++k) {
    kutil::intr(static_cast<double>(m));
    for (int s = 0; s < m; ++s) c[z(k)] += T(k, s) * x[z(s)] / w[z(s)];
  }
  out.add("center", vec(c));
  out.add("x", vec(x));
  out.add("radius", num(r0));
  out.add("loss", num(L));
  out.add("var", num(L / n));
  out.add("svar", num(r0 > 0 ? L / n / (r0 * r0) : std::numeric_limits<double>::quiet_NaN()));
  out.add("d", vec(dd));
  out.add("w", vec(w));
  out.add("T", mnode(T));
  double ang = std::numeric_limits<double>::quiet_NaN();
  if (m == 2 && T(0, 0) * T(1, 1) - T(0, 1) * T(1, 0) > 0) {
    ang = std::atan2(T(1, 0), T(0, 0)) * 180.0 / 3.14159265358979323846;
    if (ang < 0) ang += 360.0;
  }
  out.add("angle", num(ang));
  out.add("p", num(p));
  out.add("iter", ival(it));
  out.add("conv", lgl(conv));
  return true;
}


// --- losord(): the line-of-sight ordering of object pairs ----------------------
// Rabinowitz (1976), section "Procedure": S* and D* (sums and absolute
// differences of the two ratings, per individual and pair), S sorted up and
// D sorted down within each pair, B = S + D cumulated over levels; the row
// g of the cumulative B with the largest DISCRIM * DENSE^expo orders pairs.

namespace smx {

// Average ranks (1-based) of v, ties sharing the mean of their positions.
std::vector<double> avrank(const std::vector<double> &v) {
  const std::size_t n = v.size();
  std::vector<std::size_t> o(n);
  std::iota(o.begin(), o.end(), std::size_t{0});
  std::stable_sort(o.begin(), o.end(), [&](std::size_t a, std::size_t b) { return v[a] < v[b]; });
  std::vector<double> r(n);
  for (std::size_t i = 0; i < n;) {
    std::size_t j = i;
    while (j + 1 < n && v[o[j + 1]] == v[o[i]]) ++j;
    for (std::size_t k = i; k <= j; ++k) r[o[k]] = 0.5 * static_cast<double>(i + j) + 1.0;
    i = j + 1;
  }
  return r;
}

// The number of distinct values of v (exact equality).
double ndist0(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  return static_cast<double>(std::unique(v.begin(), v.end()) - v.begin());
}

double pcor(const std::vector<double> &a, const std::vector<double> &b) {
  const double n = static_cast<double>(a.size());
  double ma = 0, mb = 0, sab = 0, saa = 0, sbb = 0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    ma += a[i] / n;
    mb += b[i] / n;
  }
  for (std::size_t i = 0; i < a.size(); ++i) {
    sab += (a[i] - ma) * (b[i] - mb);
    saa += (a[i] - ma) * (a[i] - ma);
    sbb += (b[i] - mb) * (b[i] - mb);
  }
  return saa > 0 && sbb > 0 ? sab / std::sqrt(saa * sbb) : std::numeric_limits<double>::quiet_NaN();
}

}  // namespace smx

bool k_losord(const Node &a, Node &out, std::string &err) {
  Mat R;
  double ex;
  bool rv;
  if (!getm(a, "R", R, err) || !getd(a, "expo", ex, err, 0, HUGE_VAL) || !getb(a, "rev", rv, err)) return false;
  const int p = R.r, q = R.c;
  if (p < 2 || q < 3) {
    err = "`R` must have two rows (individuals) and three columns (objects) at least.";
    return false;
  }
  const int np = q * (q - 1) / 2;
  if (!cap(static_cast<double>(p) * np, kutil::maxcell, "the individuals times the object pairs", err)) return false;
  double top = 0;
  if (rv) {
    top = R.v[0];
    for (double e : R.v) top = std::max(top, e);
  }
  // per pair m (j < k, column by column of the upper triangle): S and D
  Mat S(p, np), D(p, np), Bc(p, np), Sc(p, np), Dc(p, np);
  Mat pr(np, 2);
  int m = 0;
  for (int k = 1; k < q; ++k) {
    for (int j = 0; j < k; ++j, ++m) {
      std::vector<double> s(z(p)), d(z(p));
      for (int i = 0; i < p; ++i) {
        const double x = rv ? top - R(i, j) : R(i, j), y = rv ? top - R(i, k) : R(i, k);
        s[z(i)] = x + y;
        d[z(i)] = std::fabs(x - y);
      }
      std::sort(s.begin(), s.end());
      std::sort(d.begin(), d.end(), std::greater<double>());
      double cs = 0, cd = 0;
      for (int h = 0; h < p; ++h) {
        cs += s[z(h)];
        cd += d[z(h)];
        Sc(h, m) = cs;
        Dc(h, m) = cd;
        Bc(h, m) = cs + cd;
      }
      pr(m, 0) = j + 1;
      pr(m, 1) = k + 1;
    }
  }
  // rows g = 1, 2, ... until max(4, p/150) rows bring no increase
  const double K = std::max(4.0, p / 150.0);
  std::vector<double> ad;
  int best = 0;
  for (int g = 0; g < p; ++g) {
    std::vector<double> b(z(np));
    for (int t = 0; t < np; ++t) b[z(t)] = Bc(g, t);
    const double dis = np > 1 ? (smx::ndist0(b) - 1.0) / (np - 1.0) : 1.0;
    const double den = static_cast<double>(p - 1 - g) / (p - 1);
    ad.push_back(dis * std::pow(den, ex));
    if (ad.back() > ad[z(best)]) best = g;
    if (g - best >= K) break;
  }
  std::vector<double> bh(z(np)), sh(z(np)), dh(z(np));
  for (int t = 0; t < np; ++t) {
    bh[z(t)] = Bc(best, t);
    sh[z(t)] = Sc(best, t);
    dh[z(t)] = Dc(best, t);
  }
  const std::vector<double> rk = smx::avrank(bh);
  Mat Dm(q, q), Rm(q, q);
  for (int t = 0; t < np; ++t) {
    const int j = static_cast<int>(pr(t, 0)) - 1, k = static_cast<int>(pr(t, 1)) - 1;
    Dm(j, k) = Dm(k, j) = bh[z(t)];
    Rm(j, k) = Rm(k, j) = rk[z(t)];
  }
  out.add("rank", mnode(Rm));
  out.add("diss", mnode(Dm));
  out.add("pairs", mnode(pr));
  out.add("bhat", vec(bh));
  out.add("shat", vec(sh));
  out.add("dhat", vec(dh));
  out.add("row", ival(best + 1));
  out.add("adequ", vec(ad));
  out.add("rho", num(smx::pcor(smx::avrank(sh), smx::avrank(dh))));
  out.add("expo", num(ex));
  return true;
}

}  // namespace svk
