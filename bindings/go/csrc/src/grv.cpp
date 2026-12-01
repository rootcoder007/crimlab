// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// grvty(): the gravity model of trip distribution (Levine 2015, CrimeStat
// IV ch. 28; Wilson 1970; Ortuzar and Willumsen 2011 ch. 5): trips between
// zones T_ij in proportion to the productions, the attractions and an
// impedance function of the cost of travel, constrained to the origin
// totals, the destination totals or both (doubly constrained, balanced by
// the Furness iteration).
#include <algorithm>
#include <cmath>
#include <limits>

#include "sp4.h"

namespace svk {

bool k_grvty(const Node &a, Node &out, std::string &err) {
  using sp4::z;
  std::vector<double> o, d, par;
  Mat c, im;
  if (!getv(a, "o", o, err) || !getv(a, "d", d, err) || !getm(a, "cost", c, err, false, true) ||
      !getm(a, "imp", im, err, false, true) || !getv(a, "par", par, err, false, true)) {
    return false;
  }
  const int ni = static_cast<int>(o.size()), nj = static_cast<int>(d.size());
  std::string fn, cn;
  double lam = 1, tau = 1, tol = 0;
  int mi = 0;
  if (!sp4::getsx(a, "fun", "negexp power", fn, err) || !sp4::getsx(a, "cons", "both origin dest", cn, err) ||
      !getd(a, "lam", lam, err, 0, HUGE_VAL) || !getd(a, "tau", tau, err, 0, HUGE_VAL) ||
      !getd(a, "tol", tol, err, 0, 1) || !geti(a, "maxit", mi, err, 1)) {
    return false;
  }
  double so = 0, sd = 0;
  for (double e : o) {
    if (e < 0) {
      err = "`o` must hold productions from 0.";
      return false;
    }
    so += e;
  }
  for (double e : d) {
    if (e < 0) {
      err = "`d` must hold attractions from 0.";
      return false;
    }
    sd += e;
  }
  if (!(so > 0) || !(sd > 0)) {
    err = "`o` and `d` must each have a positive total.";
    return false;
  }
  if (c.r > 0 && (c.r != ni || c.c != nj)) {
    err = msg("`cost` must be %d by %d (origins by destinations).", ni, nj);
    return false;
  }
  // the impedance I_ij: given, or f(c_ij) = exp(-b c) or c^(-b)
  Mat I(ni, nj);
  if (im.r > 0) {
    if (im.r != ni || im.c != nj) {
      err = msg("`imp` must be %d by %d (origins by destinations).", ni, nj);
      return false;
    }
    for (double e : im.v) {
      if (e < 0) {
        err = "`imp` must hold impedances from 0.";
        return false;
      }
    }
    I = im;
  } else {
    if (c.r != ni || c.c != nj) {
      err = "give `cost` or `imp`.";
      return false;
    }
    if (par.size() != 1 || !(par[0] >= 0)) {
      err = "`par` must be one decay parameter from 0.";
      return false;
    }
    for (std::size_t q = 0; q < c.v.size(); ++q) {
      const double e = c.v[q];
      if (e < 0 || (fn == "power" && !(e > 0))) {
        err = fn == "power" ? "`cost` must be positive for the power function." : "`cost` must be from 0.";
        return false;
      }
      I.v[q] = fn == "negexp" ? std::exp(-par[0] * e) : std::pow(e, -par[0]);
    }
  }
  std::vector<double> A(z(ni), 1.0), B(z(nj), 1.0);
  Mat T(ni, nj);
  int it = 0;
  bool conv = true;
  const double sc = cn == "both" ? so / sd : 1.0;
  if (cn == "origin") {
    for (int i = 0; i < ni; ++i) {
      double s = 0;
      for (int j = 0; j < nj; ++j) s += std::pow(d[z(j)], tau) * I(i, j);
      if (o[z(i)] > 0 && !(s > 0)) {
        err = msg("origin %d reaches no attraction: its impedances or the attractions are 0.", i + 1);
        return false;
      }
      A[z(i)] = s > 0 ? 1.0 / s : 0.0;
      for (int j = 0; j < nj; ++j) T(i, j) = o[z(i)] * A[z(i)] * std::pow(d[z(j)], tau) * I(i, j);
    }
  } else if (cn == "dest") {
    for (int j = 0; j < nj; ++j) {
      double s = 0;
      for (int i = 0; i < ni; ++i) s += std::pow(o[z(i)], lam) * I(i, j);
      if (d[z(j)] > 0 && !(s > 0)) {
        err = msg("destination %d is reached by no production: its impedances or the productions are 0.", j + 1);
        return false;
      }
      B[z(j)] = s > 0 ? 1.0 / s : 0.0;
      for (int i = 0; i < ni; ++i) T(i, j) = d[z(j)] * B[z(j)] * std::pow(o[z(i)], lam) * I(i, j);
    }
  } else {
    // Furness: A_i = 1 / sum_j B_j D_j I_ij, B_j = 1 / sum_i A_i O_i I_ij,
    // T_ij = A_i O_i B_j D_j I_ij with D = d so / sd
    std::vector<double> D(z(nj));
    for (int j = 0; j < nj; ++j) D[z(j)] = d[z(j)] * sc;
    conv = false;
    for (it = 1; it <= mi && !conv; ++it) {
      for (int i = 0; i < ni; ++i) {
        double s = 0;
        for (int j = 0; j < nj; ++j) s += B[z(j)] * D[z(j)] * I(i, j);
        if (o[z(i)] > 0 && !(s > 0)) {
          err = msg("origin %d reaches no attraction: the totals cannot be balanced.", i + 1);
          return false;
        }
        A[z(i)] = s > 0 ? 1.0 / s : 0.0;
      }
      for (int j = 0; j < nj; ++j) {
        double s = 0;
        for (int i = 0; i < ni; ++i) s += A[z(i)] * o[z(i)] * I(i, j);
        if (D[z(j)] > 0 && !(s > 0)) {
          err = msg("destination %d is reached by no production: the totals cannot be balanced.", j + 1);
          return false;
        }
        B[z(j)] = s > 0 ? 1.0 / s : 0.0;
      }
      double e = 0;
      for (int i = 0; i < ni; ++i) {
        double r = 0;
        for (int j = 0; j < nj; ++j) r += A[z(i)] * o[z(i)] * B[z(j)] * D[z(j)] * I(i, j);
        e = std::max(e, std::fabs(r - o[z(i)]));
      }
      conv = e <= tol * so;
    }
    --it;
    for (int i = 0; i < ni; ++i) {
      for (int j = 0; j < nj; ++j) T(i, j) = A[z(i)] * o[z(i)] * B[z(j)] * D[z(j)] * I(i, j);
    }
  }
  double st = 0, stc = 0;
  for (std::size_t q = 0; q < T.v.size(); ++q) {
    st += T.v[q];
    if (c.r > 0) stc += T.v[q] * c.v[q];
  }
  std::vector<double> rs(z(ni), 0.0), cs(z(nj), 0.0);
  for (int i = 0; i < ni; ++i) {
    for (int j = 0; j < nj; ++j) {
      rs[z(i)] += T(i, j);
      cs[z(j)] += T(i, j);
    }
  }
  out.add("trips", mnode(T));
  out.add("a", vec(A));
  out.add("b", vec(B));
  out.add("orig", vec(rs));
  out.add("dest", vec(cs));
  out.add("scale", num(sc));
  out.add("mcost", num(c.r > 0 && st > 0 ? stc / st : std::numeric_limits<double>::quiet_NaN()));
  out.add("iter", num(it));
  out.add("conv", lgl(conv));
  out.add("cons", str(cn));
  return true;
}

}  // namespace svk
