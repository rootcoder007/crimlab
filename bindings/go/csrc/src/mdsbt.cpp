// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// libcrimlab, scaling: bootstrap confidence regions for an MDS solution
// (Jacoby and Armstrong 2014: respondents resampled, the dissimilarities
// and the MDS remade, each replicate brought onto the full-data solution
// by the Procrustean similarity transformation of Schonemann and Carroll
// 1970, a confidence ellipsoid per stimulus from the replicates'
// covariance) and generalised Procrustes analysis (Borg and Groenen 2005,
// section 21.3; Gower 1975; Ten Berge 1977).
#include <algorithm>
#include <cmath>
#include <limits>

#include "kutil.h"
#include "svk.h"

namespace svk {

namespace mbt {

std::size_t zb(int i) { return static_cast<std::size_t>(i); }

const double NaN = std::numeric_limits<double>::quiet_NaN();

// Dissimilarities between the columns of V (rows = respondents) over the
// rows observed on both: "rms" sqrt(mean (v_ri - v_rj)^2), "abs"
// mean |v_ri - v_rj|, "cor" 1 - Pearson r. Rows r of idx (a resample).
bool vdiss(const Mat &V, const std::vector<int> &idx, const std::string &how, Mat &D, std::string &err) {
  const int k = V.c;
  D = Mat(k, k);
  for (int j = 1; j < k; ++j) {
    for (int i = 0; i < j; ++i) {
      double s = 0, sa = 0, sb = 0, saa = 0, sbb = 0, sab = 0;
      int m = 0;
      for (int r : idx) {
        const double x = V(r, i), y = V(r, j);
        if (std::isnan(x) || std::isnan(y)) continue;
        ++m;
        s += how == "rms" ? (x - y) * (x - y) : std::fabs(x - y);
        sa += x;
        sb += y;
      }
      if (m < (how == "cor" ? 2 : 1)) {
        err = msg("stimuli %d and %d have too few respondents rating both.", i + 1, j + 1);
        return false;
      }
      double d;
      if (how == "cor") {
        const double ma = sa / m, mb = sb / m;
        for (int r : idx) {
          const double x = V(r, i), y = V(r, j);
          if (std::isnan(x) || std::isnan(y)) continue;
          saa += (x - ma) * (x - ma);
          sbb += (y - mb) * (y - mb);
          sab += (x - ma) * (y - mb);
        }
        if (!(saa > 0) || !(sbb > 0)) {
          err = msg("stimulus %d or %d has constant ratings: no correlation.", i + 1, j + 1);
          return false;
        }
        d = 1 - sab / std::sqrt(saa * sbb);
      } else {
        d = how == "rms" ? std::sqrt(s / m) : s / m;
      }
      D(i, j) = D(j, i) = d;
    }
  }
  return true;
}

bool runmds(const std::string &me, const Mat &D, int nd, int mi, double tol, const Mat *init, int seed, Mat &X,
            double &st, std::string &err) {
  Node a = list();
  a.add("D", mnode(D));
  a.add("ndim", ival(nd));
  const char *k = me == "cmds" ? "cmdsf" : (me == "smacof" ? "smacf" : "nmdsf");
  if (me != "cmds") {
    a.add("maxit", ival(mi));
    a.add("tol", num(tol));
  }
  if (me == "smacof") {
    a.add("w", Node());
    a.add("init", init ? mnode(*init) : Node());
    // the start of a fit without init (run() fills no defaults)
    a.add("seed", ival(seed));
  }
  Node o;
  if (!run(k, a, o, err)) return false;
  const Node *c = o.at("coords");
  X = Mat(c->dim[0], c->dim[1]);
  X.v = c->d;
  st = o.at("stress")->d[0];
  return true;
}

// The Procrustean similarity transformation of Y onto X (Schonemann and
// Carroll 1970): centred X~, Y~, X~'Y~ = A Phi C', T = C A', s = tr(X~'Y~T)
// / tr(Y~'Y~), Y* = s Y~ T + 1 mean(X)'. Reflections are allowed.
Mat scfit(const Mat &X, const Mat &Y) {
  const int n = X.r, m = X.c;
  std::vector<double> mx(zb(m)), my(zb(m));
  for (int k = 0; k < m; ++k) {
    for (int i = 0; i < n; ++i) {
      mx[zb(k)] += X(i, k) / n;
      my[zb(k)] += Y(i, k) / n;
    }
  }
  Mat Xc(n, m), Yc(n, m);
  for (int k = 0; k < m; ++k) {
    for (int i = 0; i < n; ++i) {
      Xc(i, k) = X(i, k) - mx[zb(k)];
      Yc(i, k) = Y(i, k) - my[zb(k)];
    }
  }
  Mat A, C;
  std::vector<double> ph;
  svd(tmul(Xc, Yc), A, ph, C);
  const Mat T = mult(C, A);
  const Mat YT = mul(Yc, T);
  double nu = 0, de = 0;
  for (std::size_t e = 0; e < YT.v.size(); ++e) {
    nu += Xc.v[e] * YT.v[e];
    de += Yc.v[e] * Yc.v[e];
  }
  const double s = de > 0 ? nu / de : 1.0;
  Mat R(n, m);
  for (int k = 0; k < m; ++k) {
    for (int i = 0; i < n; ++i) R(i, k) = s * YT(i, k) + mx[zb(k)];
  }
  return R;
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

}  // namespace mbt

using mbt::zb;

bool k_mdsbt(const Node &a, Node &out, std::string &err) {
  Mat V;
  int nd, nb, seed, mi;
  double lev, tol;
  std::string dv, me;
  if (!getm(a, "V", V, err, true) || !mbt::getstr(a, "diss", dv, {"rms", "abs", "cor"}, err) ||
      !mbt::getstr(a, "method", me, {"cmds", "smacof", "nmds"}, err) || !geti(a, "ndim", nd, err, 1) ||
      !geti(a, "nboot", nb, err, 2) || !getd(a, "level", lev, err, 0, 1) || !geti(a, "seed", seed, err, -2147483647) ||
      !geti(a, "maxit", mi, err, 1) || !getd(a, "tol", tol, err, 0, HUGE_VAL)) {
    return false;
  }
  if (!(lev > 0 && lev < 1)) {
    err = "`level` must be a number between 0 and 1.";
    return false;
  }
  const int n = V.r, k = V.c;
  if (n < 2 || k < 3) {
    err = "`V` must have two respondents (rows) and three stimuli (columns) at least.";
    return false;
  }
  if (nd >= k) {
    err = msg("`ndim` must be less than the number of stimuli, %d.", k);
    return false;
  }
  for (double e : V.v) {
    if (std::isinf(e)) {
      err = "`V` must hold finite numbers or NA.";
      return false;
    }
  }
  if (!cap(static_cast<double>(nb) * k * nd, kutil::maxcell, "`nboot` times the coordinates", err)) return false;
  std::vector<int> all(zb(n));
  for (int i = 0; i < n; ++i) all[zb(i)] = i;
  Mat D0, X;
  double st0;
  if (!mbt::vdiss(V, all, dv, D0, err) || !mbt::runmds(me, D0, nd, mi, tol, nullptr, seed, X, st0, err)) return false;
  rng g(seed);
  std::vector<double> reps(zb(nb) * zb(k) * zb(nd)), sts(zb(nb));
  std::vector<int> idx(zb(n));
  for (int b = 0; b < nb; ++b) {
    if (kutil::stop(static_cast<double>(n) * k * k)) {
      err.clear();
      return false;
    }
    for (int i = 0; i < n; ++i) idx[zb(i)] = static_cast<int>(g.index(n));
    Mat Db, Y;
    double sb;
    if (!mbt::vdiss(V, idx, dv, Db, err)) {
      err = msg("replicate %d: %s", b + 1, err.c_str());
      return false;
    }
    if (!mbt::runmds(me, Db, nd, mi, tol, &X, seed, Y, sb, err)) return false;
    const Mat R = mbt::scfit(X, Y);
    sts[zb(b)] = sb;
    for (int q = 0; q < nd; ++q) {
      for (int i = 0; i < k; ++i) reps[zb(b) + zb(nb) * (zb(i) + zb(k) * zb(q))] = R(i, q);
    }
  }
  // per stimulus: mean, covariance (divisor B - 1), the ellipsoid
  // (z - x_i)' S_i^-1 (z - x_i) = qchisq(level, m) and the share of the
  // replicates inside it
  const double crit = qgamma(lev, nd / 2.0, 0.5);
  Mat mn(k, nd), se(k, nd);
  std::vector<double> cv(zb(nd) * zb(nd) * zb(k)), ins(zb(k));
  for (int i = 0; i < k; ++i) {
    for (int q = 0; q < nd; ++q) {
      double s = 0;
      for (int b = 0; b < nb; ++b) s += reps[zb(b) + zb(nb) * (zb(i) + zb(k) * zb(q))];
      mn(i, q) = s / nb;
    }
    Mat S(nd, nd);
    for (int q = 0; q < nd; ++q) {
      for (int r = 0; r <= q; ++r) {
        double s = 0;
        for (int b = 0; b < nb; ++b) {
          s += (reps[zb(b) + zb(nb) * (zb(i) + zb(k) * zb(q))] - mn(i, q)) *
               (reps[zb(b) + zb(nb) * (zb(i) + zb(k) * zb(r))] - mn(i, r));
        }
        S(q, r) = S(r, q) = s / (nb - 1);
      }
      se(i, q) = std::sqrt(S(q, q));
    }
    for (int q = 0; q < nd; ++q) {
      kutil::intr(static_cast<double>(nd));
      for (int r = 0; r < nd; ++r) cv[zb(q) + zb(nd) * (zb(r) + zb(nd) * zb(i))] = S(q, r);
    }
    Mat Si;
    if (!inv(S, Si) || !(det(S) > 0)) {
      ins[zb(i)] = mbt::NaN;
      continue;
    }
    int c = 0;
    for (int b = 0; b < nb; ++b) {
      double m2 = 0;
      for (int q = 0; q < nd; ++q) {
        kutil::intr(static_cast<double>(nd));
        for (int r = 0; r < nd; ++r) {
          m2 += (reps[zb(b) + zb(nb) * (zb(i) + zb(k) * zb(q))] - X(i, q)) * Si(q, r) *
                (reps[zb(b) + zb(nb) * (zb(i) + zb(k) * zb(r))] - X(i, r));
        }
      }
      c += m2 <= crit;
    }
    ins[zb(i)] = static_cast<double>(c) / nb;
  }
  out.add("est", mnode(X));
  out.add("reps", anode(reps, nb, k, nd));
  out.add("mean", mnode(mn));
  out.add("se", mnode(se));
  out.add("cov", anode(cv, nd, nd, k));
  out.add("crit", num(crit));
  out.add("inside", vec(ins));
  out.add("D", mnode(D0));
  out.add("stress", num(st0));
  out.add("bstress", vec(sts));
  out.add("level", num(lev));
  out.add("nboot", ival(nb));
  return true;
}

// --- generalised Procrustes analysis ------------------------------------------------

bool k_gproc(const Node &a, Node &out, std::string &err) {
  const Node *xl = a.at("X");
  int mi;
  double tol;
  bool sc;
  if (!geti(a, "maxit", mi, err, 1) || !getd(a, "tol", tol, err, 0, HUGE_VAL) || !getb(a, "scale", sc, err)) {
    return false;
  }
  std::vector<Mat> X;
  if (xl && xl->k == Node::LIST) {
    for (const Node &e : xl->l) {
      Node t = list();
      t.add("X", e);
      Mat m;
      if (!getm(t, "X", m, err)) return false;
      X.push_back(m);
    }
  } else if (xl && xl->k == Node::NUM && xl->dim.size() == 3) {
    // K by n by m, as the JSON layer makes a list of matrices (and indscl
    // reads its D); R passes a list
    const int K = xl->dim[0], r = xl->dim[1], c = xl->dim[2];
    for (int k = 0; k < K; ++k) {
      Mat m(r, c);
      for (int j = 0; j < c; ++j) {
        for (int i = 0; i < r; ++i) m(i, j) = xl->d[zb(k) + zb(K) * (zb(i) + zb(r) * zb(j))];
      }
      X.push_back(m);
    }
  }
  if (X.size() < 2) {
    err = "`X` must be a list of two configurations at least (or an n by m by K array).";
    return false;
  }
  const int K = static_cast<int>(X.size()), n = X[0].r, m = X[0].c;
  for (Mat &x : X) {
    if (x.r != n || x.c != m || n < 2) {
      err = "`X` must hold configurations of one size, two points at least.";
      return false;
    }
    for (double e : x.v) {
      if (!std::isfinite(e)) {
        err = "`X` must hold finite numbers with no missing values.";
        return false;
      }
    }
    for (int k = 0; k < m; ++k) {
      double s = 0;
      for (int i = 0; i < n; ++i) s += x(i, k) / n;
      for (int i = 0; i < n; ++i) x(i, k) -= s;
    }
  }
  std::vector<double> nr(zb(K));
  double ta = 0;
  for (int k = 0; k < K; ++k) {
    for (double e : X[zb(k)].v) nr[zb(k)] += e * e;
    if (!(nr[zb(k)] > 0)) {
      err = msg("configuration %d has all its points at one place.", k + 1);
      return false;
    }
    ta += nr[zb(k)];
  }
  std::vector<Mat> T(zb(K), eye(m)), F(X);
  std::vector<double> s(zb(K), 1.0);
  auto loss = [&]() {
    // GPA (21.1) = sum_{k<l} ||F_k - F_l||^2 = K sum_k ||F_k - Z||^2
    Mat Zc(n, m);
    for (const Mat &f : F) {
      for (std::size_t e = 0; e < Zc.v.size(); ++e) Zc.v[e] += f.v[e] / K;
    }
    double r = 0;
    for (const Mat &f : F) {
      for (std::size_t e = 0; e < Zc.v.size(); ++e) r += (f.v[e] - Zc.v[e]) * (f.v[e] - Zc.v[e]);
    }
    return r;
  };
  double old = loss();
  int it = 0;
  bool conv = false;
  for (it = 1; it <= mi; ++it) {
    if (kutil::stop(static_cast<double>(K) * K * n * m)) {
      err.clear();
      return false;
    }
    for (int k = 0; k < K; ++k) {
      // rotate X_k onto the mean Y of the others: X_k'Y = U Phi V', T = U V'
      Mat Y(n, m);
      for (int l = 0; l < K; ++l) {
        if (l == k) continue;
        for (std::size_t e = 0; e < Y.v.size(); ++e) Y.v[e] += F[zb(l)].v[e] / (K - 1);
      }
      Mat U, W;
      std::vector<double> ph;
      svd(tmul(X[zb(k)], Y), U, ph, W);
      T[zb(k)] = mult(U, W);
      F[zb(k)] = mul(X[zb(k)], T[zb(k)]);
      for (double &e : F[zb(k)].v) e *= s[zb(k)];
    }
    if (sc) {
      // s_k = sqrt(sum_l a_l / a_k) q_k, q the leading eigenvector of
      // r_kl = tr (X_k T_k)'(X_l T_l) / sqrt(a_k a_l), a_k = ||X_k||^2
      Mat R(K, K);
      std::vector<Mat> XT(zb(K));
      for (int k = 0; k < K; ++k) XT[zb(k)] = mul(X[zb(k)], T[zb(k)]);
      for (int k = 0; k < K; ++k) {
        kutil::intr(static_cast<double>(K));
        for (int l = 0; l < K; ++l) {
          double t = 0;
          for (std::size_t e = 0; e < XT[zb(k)].v.size(); ++e) t += XT[zb(k)].v[e] * XT[zb(l)].v[e];
          R(k, l) = t / std::sqrt(nr[zb(k)] * nr[zb(l)]);
        }
      }
      std::vector<double> ev;
      Mat q;
      eigsym(R, ev, q);
      double sg = 0;
      for (int k = 0; k < K; ++k) sg += q(k, 0);
      sg = sg < 0 ? -1.0 : 1.0;
      for (int k = 0; k < K; ++k) {
        s[zb(k)] = std::sqrt(ta / nr[zb(k)]) * sg * q(k, 0);
        F[zb(k)] = XT[zb(k)];
        for (double &e : F[zb(k)].v) e *= s[zb(k)];
      }
    }
    const double nw = loss();
    // the loss is known to the rounding of the coordinates only (about
    // eps^2 ta): at an exact fit its changes are rounding, so the fall is
    // measured against 1e-20 ta at least and the sweep count does not
    // depend on the platform
    const bool done = old - nw <= tol * std::max(old, 1e-20 * ta);
    old = nw;
    if (done) {
      conv = true;
      break;
    }
  }
  if (it > mi) it = mi;
  Mat Zc(n, m);
  for (const Mat &f : F) {
    for (std::size_t e = 0; e < Zc.v.size(); ++e) Zc.v[e] += f.v[e] / K;
  }
  std::vector<double> fv, tv, rk(zb(K));
  for (int k = 0; k < K; ++k) {
    fv.insert(fv.end(), F[zb(k)].v.begin(), F[zb(k)].v.end());
    tv.insert(tv.end(), T[zb(k)].v.begin(), T[zb(k)].v.end());
    for (std::size_t e = 0; e < Zc.v.size(); ++e) rk[zb(k)] += (F[zb(k)].v[e] - Zc.v[e]) * (F[zb(k)].v[e] - Zc.v[e]);
  }
  out.add("fitted", anode(fv, n, m, K));
  out.add("centroid", mnode(Zc));
  out.add("scale", vec(s));
  out.add("rotation", anode(tv, m, m, K));
  out.add("gpa", num(K * old));
  out.add("rss", num(old));
  out.add("rssk", vec(rk));
  out.add("iter", ival(it));
  out.add("conv", lgl(conv));
  return true;
}

}  // namespace svk
