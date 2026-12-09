// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The kernel of gbtrj() (R/pnl.R) for .Call(C_clab_r_svk): R checks the
// arguments, lays out the periods and the result; the fit is src/gbt.h's,
// which clab_jrun() computes too.
#include <cmath>
#include <string>
#include <vector>

#include "gbt.h"
#include "svk.h"
#include "kutil.h"

namespace svk {

// y X pi (the person of each period, from 1) n model lo hi k starts maxit
// tol; half FALSE takes no step (a test of the stall warning). The best
// start's fit: b (q x k), g, phi, pi, tau (n x k), ll, iter, conv, stall,
// start, v (the parameters as one vector) and vc (their covariance, left
// out when the Hessian cannot be inverted).
bool k_gbtrj(const Node &a, Node &out, std::string &) {
  static const char *const md[] = {"poisson", "zip", "logit", "cnorm"};
  gbt::Gb m;
  for (int i = 0; i < 4; ++i) {
    if (a.at("model")->s[0] == md[i]) m.model = i;
  }
  m.y = a.at("y")->d;
  const Node *x = a.at("X");
  const std::size_t no = m.y.size(), q = x->d.size() / no;
  m.q = static_cast<int>(q);
  for (std::size_t p = 0; p < q; ++p) m.X.emplace_back(x->d.begin() + p * no, x->d.begin() + (p + 1) * no);
  for (double e : a.at("pi")->d) m.pi.push_back(static_cast<int>(e) - 1);
  m.n = static_cast<int>(a.at("n")->d[0]);
  m.lo = a.at("lo")->d[0];
  m.hi = a.at("hi")->d[0];
  const int k = static_cast<int>(a.at("k")->d[0]), ns = static_cast<int>(a.at("starts")->d[0]);
  const int mx = static_cast<int>(std::fmin(a.at("maxit")->d[0], 2147483647.0));
  const double tol = a.at("tol")->d[0];
  const bool half = !has(a, "half") || a.at("half")->d[0] != 0;
  gbt::Gbfit f;
  for (int s = 1; s <= ns; ++s) {
    gbt::Gbfit e = gbt::gbem(m, k, s, mx, tol, half);
    if (s == 1 || e.ll > f.ll) f = std::move(e);
  }
  std::vector<double> b, tau;
  for (const std::vector<double> &c : f.p.b) b.insert(b.end(), c.begin(), c.end());
  for (const std::vector<double> &c : f.tau) tau.insert(tau.end(), c.begin(), c.end());
  Node bn = vec(b), tn = vec(tau);
  bn.dim = {m.q, k};
  tn.dim = {m.n, k};
  out.add("b", bn);
  out.add("g", vec(f.p.g));
  out.add("phi", num(f.p.phi));
  out.add("pi", vec(f.p.pi));
  out.add("tau", tn);
  out.add("ll", num(f.ll));
  out.add("iter", num(f.iter));
  out.add("conv", num(f.conv));
  out.add("stall", lgl(f.stall));
  out.add("start", num(f.start));
  const std::vector<double> v = gbt::gbvec(m, f.p);
  out.add("v", vec(v));
  std::vector<std::vector<double>> vc;
  if (gbt::gbvcov(m, f.p, vc)) {
    const std::size_t np = v.size();
    std::vector<double> c(np * np);
    for (std::size_t r = 0; r < np; ++r) {
      kutil::intr(static_cast<double>(np));
      for (std::size_t j = 0; j < np; ++j) c[r + np * j] = vc[r][j];
    }
    Node cn = vec(c);
    cn.dim = {static_cast<int>(np), static_cast<int>(np)};
    out.add("vc", cn);
  }
  return true;
}

}  // namespace svk
