// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
// libcrimlab, learning: svrfit(), epsilon support vector regression
// (Berk 2016, sec. 7.2.4; Vapnik 1995; Smola and Schoelkopf 2004):
// f(x) = sum_i (a_i - a*_i) K(x_i, x) + b from the dual
//   min 1/2 (a - a*)' K (a - a*) + eps sum (a + a*) - sum y (a - a*)
//   subject to 0 <= a, a* <= C, sum (a - a*) = 0,
// written as LIBSVM writes it, one problem in 2n variables with labels
// +1 (a) and -1 (a*), and solved by sequential minimal optimisation with
// the second-order working set of Fan, Chen and Lin (2005). Kernel
// values computed when needed (no cache): O(n p) per iteration.
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "svk.h"

namespace svk {

namespace {

inline std::size_t z(int i) { return static_cast<std::size_t>(i); }

struct Kp {
  int kind = 0;  // 0 radial, 1 linear, 2 polynomial
  double g = 1, c0 = 0;
  int deg = 3;
};

double kv(const Kp &k, const Mat &a, int i, const Mat &b, int j) {
  double s = 0;
  for (int c = 0; c < a.c; ++c) {
    if (k.kind == 0) {
      const double d = a(i, c) - b(j, c);
      s += d * d;
    } else {
      s += a(i, c) * b(j, c);
    }
  }
  if (k.kind == 0) return std::exp(-k.g * s);
  return k.kind == 1 ? s : std::pow(k.g * s + k.c0, k.deg);
}

}  // namespace

bool k_svrfit(const Node &a, Node &out, std::string &err) {
  Mat x, nx;
  std::vector<double> y;
  double C = 0, ep = 0, tol = 0;
  int mxit = 0;
  Kp k;
  if (!getm(a, "x", x, err) || !getv(a, "y", y, err) || !getm(a, "newx", nx, err, false, true) ||
      !getd(a, "cost", C, err, 0.0, HUGE_VAL) || !getd(a, "epsilon", ep, err, 0.0, HUGE_VAL) ||
      !getd(a, "gamma", k.g, err, 0.0, HUGE_VAL) || !getd(a, "coef0", k.c0, err, -HUGE_VAL, HUGE_VAL) ||
      !geti(a, "degree", k.deg, err, 1) || !getd(a, "eps", tol, err, 0.0, HUGE_VAL) ||
      !geti(a, "maxit", mxit, err, 1)) {
    return false;
  }
  const Node *kn = a.at("kern");
  static const char *const ks[] = {"radial", "linear", "polynomial"};
  k.kind = -1;
  for (int q = 0; q < 3; ++q) {
    if (kn && kn->k == Node::STR && kn->s.size() == 1 && kn->s[0] == ks[q]) k.kind = q;
  }
  if (k.kind < 0) {
    err = "`kern` must be one of \"radial\", \"linear\", \"polynomial\".";
    return false;
  }
  const int n = x.r, m = 2 * n;
  if (static_cast<int>(y.size()) != n || n < 2) {
    err = msg("`y` must have one value per row of `x`, %d, at least 2.", n);
    return false;
  }
  if (!(C > 0) || !(tol > 0) || (k.kind != 1 && !(k.g > 0))) {
    err = "`cost`, `eps` and `gamma` must be positive.";
    return false;
  }
  if (nx.r > 0 && nx.c != x.c) {
    err = msg("`newx` must have the %d columns of `x`.", x.c);
    return false;
  }
  std::vector<double> al(z(m), 0.0), G(z(m)), yy(z(m)), kd(z(n)), ki(z(n)), kj(z(n));
  for (int t = 0; t < m; ++t) {
    yy[z(t)] = t < n ? 1.0 : -1.0;
    G[z(t)] = t < n ? ep - y[z(t)] : ep + y[z(t - n)];
  }
  for (int r = 0; r < n; ++r) kd[z(r)] = kv(k, x, r, x, r);
  auto up = [&](int t) { return yy[z(t)] > 0 ? al[z(t)] < C : al[z(t)] > 0; };
  auto low = [&](int t) { return yy[z(t)] > 0 ? al[z(t)] > 0 : al[z(t)] < C; };
  int it = 0;
  bool conv = false;
  for (; it < mxit; ++it) {
    double gm = -HUGE_VAL, gm2 = -HUGE_VAL, om = HUGE_VAL;
    int i = -1, j = -1;
    for (int t = 0; t < m; ++t) {
      if (up(t) && -yy[z(t)] * G[z(t)] >= gm) gm = -yy[z(t)] * G[z(t)], i = t;
    }
    if (i < 0) {
      conv = true;
      break;
    }
    const int ri = i % n;
    for (int r = 0; r < n; ++r) ki[z(r)] = kv(k, x, ri, x, r);
    for (int t = 0; t < m; ++t) {
      if (!low(t)) continue;
      const double v = yy[z(t)] * G[z(t)], gd = gm + v;
      gm2 = std::max(gm2, v);
      if (gd > 0) {
        double q = kd[z(ri)] + kd[z(t % n)] - 2 * ki[z(t % n)];
        if (q <= 0) q = 1e-12;
        if (-gd * gd / q <= om) om = -gd * gd / q, j = t;
      }
    }
    if (gm + gm2 < tol || j < 0) {
      conv = true;
      break;
    }
    const int rj = j % n;
    for (int r = 0; r < n; ++r) kj[z(r)] = kv(k, x, rj, x, r);
    const double qij = yy[z(i)] * yy[z(j)] * ki[z(rj)], ai = al[z(i)], aj = al[z(j)];
    double &a1 = al[z(i)], &a2 = al[z(j)];
    if (yy[z(i)] != yy[z(j)]) {
      double q = kd[z(ri)] + kd[z(rj)] + 2 * qij;
      if (q <= 0) q = 1e-12;
      const double dl = (-G[z(i)] - G[z(j)]) / q, df = ai - aj;
      a1 += dl, a2 += dl;
      if (df > 0) {
        if (a2 < 0) a2 = 0, a1 = df;
      } else if (a1 < 0) {
        a1 = 0, a2 = -df;
      }
      if (df > 0) {
        if (a1 > C) a1 = C, a2 = C - df;
      } else if (a2 > C) {
        a2 = C, a1 = C + df;
      }
    } else {
      double q = kd[z(ri)] + kd[z(rj)] - 2 * qij;
      if (q <= 0) q = 1e-12;
      const double dl = (G[z(i)] - G[z(j)]) / q, sm = ai + aj;
      a1 -= dl, a2 += dl;
      if (sm > C) {
        if (a1 > C) a1 = C, a2 = sm - C;
      } else if (a2 < 0) {
        a2 = 0, a1 = sm;
      }
      if (sm > C) {
        if (a2 > C) a2 = C, a1 = sm - C;
      } else if (a1 < 0) {
        a1 = 0, a2 = sm;
      }
    }
    const double di = a1 - ai, dj = a2 - aj;
    for (int t = 0; t < m; ++t) {
      const double yt = yy[z(t)];
      G[z(t)] += yt * (yy[z(i)] * ki[z(t % n)] * di + yy[z(j)] * kj[z(t % n)] * dj);
    }
  }
  double ub = HUGE_VAL, lb = -HUGE_VAL, sf = 0, obj = 0;
  int nfr = 0;
  for (int t = 0; t < m; ++t) {
    const double v = yy[z(t)] * G[z(t)];
    const double pt = t < n ? ep - y[z(t)] : ep + y[z(t - n)];
    obj += 0.5 * al[z(t)] * (G[z(t)] + pt);
    if (al[z(t)] >= C) {
      (yy[z(t)] < 0 ? ub : lb) = yy[z(t)] < 0 ? std::min(ub, v) : std::max(lb, v);
    } else if (al[z(t)] <= 0) {
      (yy[z(t)] > 0 ? ub : lb) = yy[z(t)] > 0 ? std::min(ub, v) : std::max(lb, v);
    } else {
      sf += v, ++nfr;
    }
  }
  const double rho = nfr > 0 ? sf / nfr : 0.5 * (ub + lb);
  std::vector<double> coef(z(n)), fit(z(n)), pr, sv;
  for (int r = 0; r < n; ++r) coef[z(r)] = al[z(r)] - al[z(r + n)];
  auto dec = [&](const Mat &zm, int q) {
    double s = -rho;
    for (int r = 0; r < n; ++r) {
      if (coef[z(r)] != 0) s += coef[z(r)] * kv(k, x, r, zm, q);
    }
    return s;
  };
  for (int r = 0; r < n; ++r) fit[z(r)] = dec(x, r);
  for (int q = 0; q < nx.r; ++q) pr.push_back(dec(nx, q));
  for (int r = 0; r < n; ++r) {
    if (coef[z(r)] != 0) sv.push_back(r + 1);
  }
  out.add("fit", vec(fit));
  out.add("pred", vec(pr));
  out.add("coef", vec(coef));
  out.add("sv", ivec(sv));
  out.add("b", num(-rho));
  out.add("obj", num(obj));
  out.add("iter", ival(it));
  out.add("conv", lgl(conv));
  return true;
}

}  // namespace svk
