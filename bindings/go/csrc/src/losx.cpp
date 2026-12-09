// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, the simulation and the empirical displays of Rabinowitz
// (1976): lossim() runs his Monte Carlo design (Tables 2 and 3, the
// densities of Figure 5); losjnt() takes ratings of objects through the
// line-of-sight order, nonmetric scaling and external unfolding to the
// object configuration (Figure 7), the joint space (Figures 8-12) with
// regions of the vote parallel to the bisectors, and the mean positions
// of groups with their correlations (Table 4, Figure 13).
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "kutil.h"
#include "svk.h"

namespace svk {

namespace smx {
std::vector<double> avrank(const std::vector<double> &v);
double pcor(const std::vector<double> &a, const std::vector<double> &b);
bool intr(std::string &err, double w);
}  // namespace smx

namespace losx {

std::size_t z(int i) { return static_cast<std::size_t>(i); }
std::size_t z7(int c, int k) { return static_cast<std::size_t>(7 * c + k); }

// The pairs j < k of the q by q matrix M (column-major), k outer.
std::vector<double> lower(const Mat &M) {
  std::vector<double> v;
  for (int k = 1; k < M.r; ++k) {
    for (int j = 0; j < k; ++j) v.push_back(M(j, k));
  }
  return v;
}

// Euclidean distances between the rows of A and of B.
Mat dists(const Mat &A, const Mat &B) {
  Mat D(A.r, B.r);
  for (int i = 0; i < A.r; ++i) {
    for (int j = 0; j < B.r; ++j) {
      double s = 0;
      for (int k = 0; k < A.c; ++k) s += (A(i, k) - B(j, k)) * (A(i, k) - B(j, k));
      D(i, j) = std::sqrt(s);
    }
  }
  return D;
}

double spear(const std::vector<double> &a, const std::vector<double> &b) {
  return smx::pcor(smx::avrank(a), smx::avrank(b));
}

// Standard scores over all values, coded 1..9 at -1.75, -1.25, ..., 1.75
// (Rabinowitz 1976, p. 362; a value on a cut point goes up).
void code9(Mat &R) {
  double m = 0, s = 0;
  const double n = static_cast<double>(R.v.size());
  for (double e : R.v) m += e / n;
  for (double e : R.v) s += (e - m) * (e - m) / (n - 1);
  s = std::sqrt(s);
  for (double &e : R.v) {
    const double x = (e - m) / s;
    e = 1 + std::min(8.0, std::max(0.0, std::floor((x + 2.25) / 0.5)));
  }
}

// The sample standard deviation of all values of R.
double sdall(const Mat &R) {
  double m = 0, s = 0;
  const double n = static_cast<double>(R.v.size());
  for (double e : R.v) m += e / n;
  for (double e : R.v) s += (e - m) * (e - m) / (n - 1);
  return std::sqrt(s);
}

}  // namespace losx

namespace losx {

// A q by q matrix from the numbers of node nm of r (column-major).
bool getq(const Node &r, const char *nm, int q, int c, Mat &M, std::string &err) {
  const Node *n = r.at(nm);
  if (!n || n->d.size() != z(q) * z(c)) {
    err = std::string("an internal result (") + nm + ") has the wrong size.";
    return false;
  }
  M = Mat(q, c);
  M.v = n->d;
  return true;
}

// The order of the pairs (Spearman's rho with the true distances T) and
// the metric determinacy (squared Pearson r of the true distances and
// those of nmdsf() of Dis in nd dimensions) of one method.
bool score(const Mat &Dis, const Mat &T, int nd, double &rho, double &det, std::string &err) {
  const std::vector<double> t = lower(T);
  rho = spear(lower(Dis), t);
  Node a = list(), r;
  a.add("D", mnode(Dis));
  a.add("ndim", ival(nd));
  a.add("maxit", ival(300));
  a.add("tol", num(1e-6));
  if (!run("nmdsf", a, r, err)) return false;
  Mat X;
  if (!getq(r, "coords", Dis.r, nd, X, err)) return false;
  const double c = smx::pcor(lower(dists(X, X)), t);
  det = c * c;
  return true;
}

// The three methods on the ratings R (rows individuals): line of sight
// (losord(), expo), sums of squared differences of the columns, and
// 1 - Pearson r of the columns; row: rho and det of each, then the
// difference-sum rho of losord().
bool meth3(const Mat &R, const Mat &T, double ex, int nd, std::vector<double> &row, std::string &err) {
  const int n = R.r, q = R.c;
  Node a = list(), r;
  a.add("R", mnode(R));
  a.add("expo", num(ex));
  a.add("rev", lgl(false));
  if (!run("losord", a, r, err)) return false;
  Mat L, S(q, q), P(q, q);
  if (!getq(r, "diss", q, q, L, err)) return false;
  std::vector<std::vector<double>> col(z(q));
  for (int j = 0; j < q; ++j) col[z(j)].assign(R.v.begin() + static_cast<std::ptrdiff_t>(j) * n,
                                               R.v.begin() + static_cast<std::ptrdiff_t>(j + 1) * n);
  for (int j = 0; j < q; ++j) {
    kutil::intr(static_cast<double>(q));
    for (int k = 0; k < q; ++k) {
      double s = 0;
      for (int i = 0; i < n; ++i) s += (R(i, j) - R(i, k)) * (R(i, j) - R(i, k));
      S(j, k) = s;
      P(j, k) = j == k ? 0 : 1 - smx::pcor(col[z(j)], col[z(k)]);
    }
  }
  row.clear();
  for (const Mat *M : {&L, &S, &P}) {
    double rho, det;
    if (!score(*M, T, nd, rho, det, err)) return false;
    row.push_back(rho);
    row.push_back(det);
  }
  row.push_back(r.at("rho") ? r.at("rho")->d[0] : std::numeric_limits<double>::quiet_NaN());
  return true;
}

}  // namespace losx

// lossim(): Rabinowitz (1976, pp. 361-364). Objects (nobj) and individuals
// (nind) N(0, I) in two dimensions; overlapping, shifted (individuals'
// first coordinate + shift) and stretched (objects' first and individuals'
// second coordinate times stretch) distributions; the distances, their
// logarithms, each with N(0, s^2) error added (s the standard deviation of
// the set); each set coded 1..9; Table 2 (rho, det per method) and
// Table 3 (difference-sum rho) per condition; the ellipses of Figure 5.
bool k_lossim(const Node &a, Node &out, std::string &err) {
  int ni, no, nd, seed;
  double ex, sh, st;
  if (!geti(a, "nind", ni, err, 3) || !geti(a, "nobj", no, err, 3) || !geti(a, "ndim", nd, err, 1) ||
      !geti(a, "seed", seed, err, -2147483647) || !getd(a, "expo", ex, err, 0, 100) ||
      !getd(a, "shift", sh, err, -1e6, 1e6) || !getd(a, "stretch", st, err, 1e-6, 1e6)) {
    return false;
  }
  if (!cap(static_cast<double>(ni) * no, kutil::maxcell, "`nind` times `nobj`", err)) return false;
  if (nd >= no) {
    err = "`ndim` must be below `nobj`.";
    return false;
  }
  rng g(seed);
  Mat O0(no, 2), I0(ni, 2);
  for (double &e : O0.v) e = g.norm();
  for (double &e : I0.v) e = g.norm();
  std::vector<double> tab;
  Node cn;
  cn.k = Node::STR;
  const char *dn[3] = {"Overlapping", "Shifted", "Stretched"};
  for (int er = 0; er < 2; ++er) {
    kutil::intr(static_cast<double>(2));
    for (int lg = 0; lg < 2; ++lg) {
      for (int c = 0; c < 3; ++c) {
        Mat O = O0, I = I0;
        for (int i = 0; c == 1 && i < ni; ++i) I(i, 0) += sh;
        for (int i = 0; c == 2 && i < no; ++i) O(i, 0) *= st;
        for (int i = 0; c == 2 && i < ni; ++i) I(i, 1) *= st;
        Mat R = losx::dists(I, O);
        for (double &e : R.v) e = lg ? std::log(e) : e;
        const double s = losx::sdall(R);
        for (double &e : R.v) e += er ? s * g.norm() : 0.0;
        losx::code9(R);
        if (er == 0 && lg == 0 && c == 0) out.add("R1", mnode(R));
        std::vector<double> row;
        if (kutil::stop(static_cast<double>(ni) * no)) return smx::intr(err, 0);
        if (!losx::meth3(R, losx::dists(O, O), ex, nd, row, err)) return false;
        tab.insert(tab.end(), row.begin(), row.end());
        cn.s.push_back(std::string(lg ? "LN " : "") + dn[c] + (er ? " + E" : ""));
      }
    }
  }
  Mat T(12, 7);
  for (int c = 0; c < 12; ++c) {
    for (int k = 0; k < 7; ++k) T(c, k) = tab[losx::z7(c, k)];
  }
  out.add("O", mnode(O0));
  out.add("cond", cn);
  out.add("tab", mnode(T));
  // Figure 5: the ellipses holding probability .5 of each distribution,
  // semi-axes sqrt(2 ln 2) times the standard deviations; panel 1..3,
  // who 0 objects, 1 individuals (overlapping: one curve for both)
  std::vector<double> ex1, ey1, ep, ew;
  const double r = std::sqrt(2 * std::log(2.0)), pi = std::acos(-1.0);
  const double el[5][6] = {{1, 0, 0, 1, 1, 0}, {2, 0, 0, 1, 1, 0}, {2, sh, 0, 1, 1, 1},
                           {3, 0, 0, st, 1, 0}, {3, 0, 0, 1, st, 1}};
  for (const auto &e : el) {
    for (int k = 0; k <= 72; ++k) {
      const double t = 2 * pi * k / 72;
      ex1.push_back(e[1] + r * e[3] * std::cos(t));
      ey1.push_back(e[2] + r * e[4] * std::sin(t));
      ep.push_back(e[0]);
      ew.push_back(e[5]);
    }
  }
  Node el2 = list();
  el2.add("x", vec(ex1));
  el2.add("y", vec(ey1));
  el2.add("panel", ivec(ep));
  el2.add("who", ivec(ew));
  out.add("ell", el2);
  return true;
}

namespace losx {

// f_j(x) = ||x - c_j||^2 - k_j: the vote goes to the smallest among K.
int pick(const Mat &X, int i, const Mat &C, const std::vector<int> &K, const std::vector<double> &kk, int skip,
         double *fv) {
  int b = -1;
  double bf = HUGE_VAL;
  for (std::size_t h = 0; h < K.size(); ++h) {
    if (K[h] == skip) continue;
    double f = -kk[h];
    for (int s = 0; s < X.c; ++s) f += (X(i, s) - C(K[h], s)) * (X(i, s) - C(K[h], s));
    if (f < bf) {
      bf = f;
      b = K[h];
    }
  }
  if (fv) *fv = bf;
  return b;
}

// Offsets k (k of K[0] fixed at 0) maximising the correct predictions of
// the votes v (0-based, -1 none): for one k_h, voter i goes to K[h] when
// k_h > t_i = ||x_i - c||^2 - min over the others, so the count is a step
// function of k_h, maximised exactly over the midpoints of the sorted t_i
// (ties: the value nearest the current k_h); sweeps over h until no gain.
std::vector<double> offs(const Mat &X, const Mat &C, const std::vector<int> &K, const std::vector<int> &v) {
  std::vector<double> kk(K.size(), 0.0);
  for (int sw = 0; sw < 100; ++sw) {
    bool gain = false;
    for (std::size_t h = 1; h < K.size(); ++h) {
      std::vector<std::pair<double, int>> t;
      int base = 0;
      for (int i = 0; i < X.r; ++i) {
        if (v[z(i)] < 0) continue;
        double fo, fj = 0;
        const int o = pick(X, i, C, K, kk, K[h], &fo);
        for (int s = 0; s < X.c; ++s) fj += (X(i, s) - C(K[h], s)) * (X(i, s) - C(K[h], s));
        const int w = v[z(i)] == K[h] ? 1 : v[z(i)] == o ? -1 : 0;
        if (w != 0) t.push_back({fj - fo, w});
        base += w == -1;
      }
      std::sort(t.begin(), t.end());
      // count(k) = #(w = 1, t < k) + #(w = -1, t > k); k below all: base
      int c = base, bc = -1;
      double bk = kk[h];
      for (std::size_t m = 0; m <= t.size(); ++m) {
        if (m > 0) c += t[m - 1].second == 1 ? 1 : -1;
        if (m > 0 && m < t.size() && t[m].first == t[m - 1].first) continue;
        const double lo = m == 0 ? -HUGE_VAL : t[m - 1].first, hi = m == t.size() ? HUGE_VAL : t[m].first;
        const double k = std::isinf(lo) ? (std::isinf(hi) ? 0.0 : hi - 1) : std::isinf(hi) ? lo + 1 : (lo + hi) / 2;
        const bool in = kk[h] > lo && kk[h] < hi;
        if (c > bc || (c == bc && in)) {
          bc = c;
          bk = in ? kk[h] : k;
        }
      }
      if (bk != kk[h]) {
        // a strict gain only: the count at the current value
        int cur = 0;
        for (const auto &e : t) cur += (e.second == 1 && e.first < kk[h]) || (e.second == -1 && e.first > kk[h]);
        if (bc > cur) {
          kk[h] = bk;
          gain = true;
        }
      }
    }
    if (!gain) break;
  }
  return kk;
}

}  // namespace losx

namespace losx {

// The boundaries of the regions in the box b = (x0, x1, y0, y1): for each
// pair of K the line f_j = f_l (perpendicular to c_l - c_j) clipped to the
// box and to where f_j = f_l <= f_m for every other m (linear in the
// line's parameter): rows x0, y0, x1, y1, j, l (1-based).
std::vector<double> segs(const Mat &C, const std::vector<int> &K, const std::vector<double> &kk, const double *b) {
  std::vector<double> o;
  auto f = [&](std::size_t h, double x, double y) {
    return (x - C(K[h], 0)) * (x - C(K[h], 0)) + (y - C(K[h], 1)) * (y - C(K[h], 1)) - kk[h];
  };
  for (std::size_t j = 0; j < K.size(); ++j) {
    kutil::intr(static_cast<double>(K.size() - j));
    for (std::size_t l = j + 1; l < K.size(); ++l) {
      const double nx = C(K[l], 0) - C(K[j], 0), ny = C(K[l], 1) - C(K[j], 1), nn = nx * nx + ny * ny;
      if (!(nn > 0)) continue;
      const double rhs = C(K[l], 0) * C(K[l], 0) + C(K[l], 1) * C(K[l], 1) - kk[l] -
                         (C(K[j], 0) * C(K[j], 0) + C(K[j], 1) * C(K[j], 1) - kk[j]);
      const double px = nx * rhs / (2 * nn), py = ny * rhs / (2 * nn), ux = -ny, uy = nx;
      double t0 = -HUGE_VAL, t1 = HUGE_VAL;
      // the box
      const double pp[2] = {px, py}, uu[2] = {ux, uy}, lo[2] = {b[0], b[2]}, hi[2] = {b[1], b[3]};
      for (int s = 0; s < 2; ++s) {
        if (uu[s] == 0) {
          if (pp[s] < lo[s] || pp[s] > hi[s]) t1 = -HUGE_VAL;
          continue;
        }
        const double u = (lo[s] - pp[s]) / uu[s], w = (hi[s] - pp[s]) / uu[s];
        t0 = std::max(t0, std::min(u, w));
        t1 = std::min(t1, std::max(u, w));
      }
      // f_j - f_m <= 0 along p + t u: a + c t
      for (std::size_t m = 0; m < K.size() && t0 < t1; ++m) {
        if (m == j || m == l) continue;
        const double a0 = f(j, px, py) - f(m, px, py), c = f(j, px + ux, py + uy) - f(m, px + ux, py + uy) - a0;
        if (c == 0) {
          if (a0 > 0) t1 = -HUGE_VAL;
        } else if (c > 0) {
          t1 = std::min(t1, -a0 / c);
        } else {
          t0 = std::max(t0, -a0 / c);
        }
      }
      if (!(t0 < t1)) continue;
      o.insert(o.end(), {px + t0 * ux, py + t0 * uy, px + t1 * ux, py + t1 * uy, K[j] + 1.0, K[l] + 1.0});
    }
  }
  return o;
}

}  // namespace losx

// losjnt(): Rabinowitz (1976, pp. 364-371) on ratings R (individuals by
// objects): C (objects) = nmdsf() of losord()'s order unless given; X
// (ideal points) = external unfolding of each individual into C
// (smunf(), ordinal, row-conditional) unless given; with votes, regions
// whose boundaries are parallel to the bisectors, placed for the most
// correct predictions; with groups, the mean ideal point of each and the
// Pearson r of the mean rating of the objects with minus (rev) or plus
// the distance of the group point to them (Table 4).
bool k_losjnt(const Node &a, Node &out, std::string &err) {
  Mat R, C, X;
  std::vector<double> vt, gr;
  int nd;
  double ex;
  bool rv;
  if (!getm(a, "R", R, err, true) || !getm(a, "C", C, err, false, true) || !getm(a, "X", X, err, false, true) ||
      !getv(a, "vote", vt, err, true, true) || !getv(a, "grp", gr, err, true, true) ||
      !geti(a, "ndim", nd, err, 1) || !getd(a, "expo", ex, err, 0, 100) || !getb(a, "rev", rv, err)) {
    return false;
  }
  const int n = R.r, q = R.c;
  if (n < 2 || q < 3 || (!C.v.empty() && (C.r != q || C.c != nd)) || (!X.v.empty() && (X.r != n || X.c != nd)) ||
      (!vt.empty() && static_cast<int>(vt.size()) != n) || (!gr.empty() && static_cast<int>(gr.size()) != n)) {
    err = "`R` needs 2 rows and 3 columns; `C` q by `ndim`, `X` n by `ndim`, `vote` and `grp` n long.";
    return false;
  }
  double rho = std::numeric_limits<double>::quiet_NaN(), mx = -HUGE_VAL, mn = HUGE_VAL;
  for (double e : R.v) {
    if (std::isnan(e)) continue;
    mx = std::max(mx, e);
    mn = std::min(mn, e);
  }
  if (C.v.empty()) {
    Node la = list(), lr, ma = list(), mr;
    la.add("R", mnode(R));
    la.add("expo", num(ex));
    la.add("rev", lgl(rv));
    if (!run("losord", la, lr, err)) return false;
    rho = lr.at("rho") ? lr.at("rho")->d[0] : rho;
    ma.add("D", *lr.at("diss"));
    ma.add("ndim", ival(nd));
    ma.add("maxit", ival(300));
    ma.add("tol", num(1e-6));
    if (!run("nmdsf", ma, mr, err) || !losx::getq(mr, "coords", q, nd, C, err)) return false;
  }
  if (X.v.empty()) {
    Mat D = R;
    for (double &e : D.v) e = std::isnan(e) ? e : rv ? mx - e : e - mn;
    Node ua = list(), ur;
    ua.add("D", mnode(D));
    ua.add("ndim", ival(nd));
    ua.add("maxit", ival(300));
    ua.add("tol", num(1e-6));
    ua.add("type", str("ordinal"));
    ua.add("xs", mnode(C));
    ua.add("cond", str("row"));
    if (!run("smunf", ua, ur, err) || !losx::getq(ur, "xr", n, nd, X, err)) return false;
  }
  out.add("C", mnode(C));
  out.add("X", mnode(X));
  out.add("rho", num(rho));
  // the box of all points, 4 percent wider
  double b[4] = {HUGE_VAL, -HUGE_VAL, HUGE_VAL, -HUGE_VAL};
  for (const Mat *M : {&C, &X}) {
    for (int i = 0; i < M->r; ++i) {
      for (int s = 0; s < std::min(2, nd); ++s) {
        b[2 * s] = std::min(b[2 * s], (*M)(i, s));
        b[2 * s + 1] = std::max(b[2 * s + 1], (*M)(i, s));
      }
    }
  }
  for (int s = 0; s < 2; ++s) {
    const double w = (b[2 * s + 1] - b[2 * s]) * 0.04;
    b[2 * s] -= w;
    b[2 * s + 1] += w;
  }
  out.add("box", vec({b[0], b[1], b[2], b[3]}));
  if (!vt.empty()) {
    std::vector<int> v(losx::z(n), -1), K;
    for (int i = 0; i < n; ++i) {
      const double e = vt[losx::z(i)];
      if (std::isnan(e)) continue;
      if (!(e >= 1 && e <= q && e == std::floor(e))) {
        err = "`vote` must hold column numbers of `R` or NA.";
        return false;
      }
      v[losx::z(i)] = static_cast<int>(e) - 1;
      if (std::find(K.begin(), K.end(), v[losx::z(i)]) == K.end()) K.push_back(v[losx::z(i)]);
    }
    std::sort(K.begin(), K.end());
    if (K.size() < 2) {
      err = "`vote` must name two objects at least.";
      return false;
    }
    const std::vector<double> kk = losx::offs(X, C, K, v);
    std::vector<double> pr, kv;
    double ok = 0, nv = 0;
    for (int i = 0; i < n; ++i) {
      const int p = losx::pick(X, i, C, K, kk, -1, nullptr);
      pr.push_back(p + 1.0);
      if (v[losx::z(i)] < 0) continue;
      nv += 1;
      ok += p == v[losx::z(i)];
    }
    for (int k : K) kv.push_back(k + 1.0);
    std::vector<double> sg = nd == 2 ? losx::segs(C, K, kk, b) : std::vector<double>();
    Mat S(static_cast<int>(sg.size() / 6), 6);
    for (std::size_t r = 0; r < sg.size() / 6; ++r) {
      for (int c = 0; c < 6; ++c) S(static_cast<int>(r), c) = sg[6 * r + losx::z(c)];
    }
    out.add("cand", ivec(kv));
    out.add("off", vec(kk));
    out.add("pred", ivec(pr));
    out.add("pcor", num(ok / nv));
    out.add("seg", mnode(S));
  }
  if (!gr.empty()) {
    std::vector<double> cs = {0};
    for (double e : gr) {
      if (std::isnan(e)) continue;
      if (!(e >= 1 && e == std::floor(e))) {
        err = "`grp` must hold group numbers from 1 or NA.";
        return false;
      }
      if (std::find(cs.begin(), cs.end(), e) == cs.end()) cs.push_back(e);
    }
    std::sort(cs.begin() + 1, cs.end());
    std::vector<double> gn, gp, gx, gc, g2;
    for (double c : cs) {
      std::vector<double> mx2(losx::z(nd), 0.0), mr(losx::z(q), 0.0), nr(losx::z(q), 0.0), dd(losx::z(q), 0.0);
      double m = 0;
      for (int i = 0; i < n; ++i) {
        if (c != 0 && gr[losx::z(i)] != c) continue;
        m += 1;
        for (int s = 0; s < nd; ++s) mx2[losx::z(s)] += X(i, s);
        for (int j = 0; j < q; ++j) {
          if (std::isnan(R(i, j))) continue;
          mr[losx::z(j)] += R(i, j);
          nr[losx::z(j)] += 1;
        }
      }
      for (int s = 0; s < nd; ++s) mx2[losx::z(s)] /= m;
      for (int j = 0; j < q; ++j) {
        mr[losx::z(j)] = nr[losx::z(j)] > 0 ? mr[losx::z(j)] / nr[losx::z(j)] : std::numeric_limits<double>::quiet_NaN();
        double s2 = 0;
        for (int s = 0; s < nd; ++s) s2 += (mx2[losx::z(s)] - C(j, s)) * (mx2[losx::z(s)] - C(j, s));
        dd[losx::z(j)] = rv ? -std::sqrt(s2) : std::sqrt(s2);
      }
      const double r = smx::pcor(mr, dd);
      gn.push_back(m);
      gp.push_back(100 * m / n);
      gx.insert(gx.end(), mx2.begin(), mx2.end());
      gc.push_back(r);
      g2.push_back(r * r);
    }
    Mat GX(static_cast<int>(cs.size()), nd);
    for (std::size_t k = 0; k < cs.size(); ++k) {
      for (int s = 0; s < nd; ++s) GX(static_cast<int>(k), s) = gx[k * losx::z(nd) + losx::z(s)];
    }
    Node go = list();
    go.add("grp", ivec(cs));
    go.add("n", ivec(gn));
    go.add("pct", vec(gp));
    go.add("x", mnode(GX));
    go.add("r", vec(gc));
    go.add("r2", vec(g2));
    // "Population", then the group codes (R replaces them by the levels
    // of a factor or character grp)
    std::vector<std::string> lb{"Population"};
    for (std::size_t k = 1; k < cs.size(); ++k) lb.push_back(std::to_string(static_cast<long long>(cs[k])));
    go.add("label", strs(lb));
    out.add("groups", go);
  }
  return true;
}

}  // namespace svk
