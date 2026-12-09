// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// svmkr(): support vector machines with the radial, linear, polynomial or
// sigmoid kernel, several classes by one-vs-one voting (Knerr, Personnaz
// and Dreyfus 1990; Hsu and Lin 2002): one C-classification machine per
// pair of classes, each solved by lrx::svmfit() (sequential minimal
// optimisation with the second-order working set of Fan, Chen and Lin
// 2005, as LIBSVM), each row's class the one with the most votes (the
// first of equals). No random draw.
#include <algorithm>
#include <cmath>

#include "crimlab.h"
#include "lrn.h"
#include "lrn2.h"
#include "kutil.h"

namespace lr2 {

namespace {

const char *const kerns[] = {"radial", "linear", "polynomial", "sigmoid"};

// the support vectors of pair q as a column-major ns x p matrix
void svq(const std::vector<double> &sv, int at, int ns, int p, std::vector<double> &o) {
  o.assign(static_cast<std::size_t>(ns) * p, 0.0);
  for (int s = 0; s < ns; ++s) {
    for (int j = 0; j < p; ++j) o[static_cast<std::size_t>(j) * ns + s] = sv[static_cast<std::size_t>(at + s) * p + j];
  }
}

}  // namespace

bool psvmkr(const Node &m, const Mat &z, const std::string &type, Node &out, std::string &err) {
  static const char *const ty[] = {"class", "dec"};
  Node tn = svk::list();
  if (!type.empty()) tn.add("type", svk::str(type));
  int tk = 0, kern = 0;
  if (!getch(tn, "type", ty, 2, tk, err) || !getch(m, "kernel", kerns, 4, kern, err)) return false;
  const Node *lv = m.at("lev");
  if (!lv || lv->k != Node::STR || lv->s.size() < 2) {
    err = "`mdl$lev` must name at least two classes.";
    return false;
  }
  const int K = static_cast<int>(lv->s.size()), np = K * (K - 1) / 2, p = z.c, nz = z.r;
  std::vector<double> g, c0, dg, nsv, sv, ay, rho;
  if (!mnum(m, "gamma", 1, g, err) || !mnum(m, "coef0", 1, c0, err) || !mnum(m, "degree", 1, dg, err) ||
      !mnum(m, "nsv", np, nsv, err) || !mnum(m, "rho", np, rho, err) || !mnum(m, "ay", -1, ay, err) ||
      !mnum(m, "sv", -1, sv, err)) {
    return false;
  }
  double S = 0;
  for (double v : nsv) S += v >= 0 && v == std::floor(v) ? v : NAN;
  if (!(S == static_cast<double>(ay.size())) || sv.size() != ay.size() * static_cast<std::size_t>(p)) {
    err = "`mdl$sv` and `mdl$ay` must hold the support vectors that `mdl$nsv` counts.";
    return false;
  }
  Mat D(nz, np);
  std::vector<double> sq, d(static_cast<std::size_t>(nz));
  std::vector<int> id;
  int at = 0;
  for (int q = 0; q < np; ++q) {
    const int ns = static_cast<int>(nsv[q]);
    svq(sv, at, ns, p, sq);
    id.resize(static_cast<std::size_t>(ns));
    for (int s = 0; s < ns; ++s) id[s] = s;
    lrx::svmrunk(sq.data(), ns, p, id.data(), ns, ay.data() + at, rho[q], kern, g[0], c0[0],
                 static_cast<int>(dg[0]), z.v.data(), nz, d.data());
    for (int i = 0; i < nz; ++i) D(i, q) = d[i];
    at += ns;
  }
  out.add("lev", *lv);
  if (tk == 1) {
    out.add("pred", svk::mnode(D));
    return true;
  }
  std::vector<std::string> cl(static_cast<std::size_t>(nz));
  std::vector<int> win(static_cast<std::size_t>(K));
  for (int i = 0; i < nz; ++i) {
    std::fill(win.begin(), win.end(), 0);
    int q = 0;
    for (int a = 0; a < K; ++a) {
      for (int b = a + 1; b < K; ++b, ++q) ++win[D(i, q) > 0 ? b : a];
    }
    int best = 0;
    for (int k = 1; k < K; ++k) {
      if (win[k] > win[best]) best = k;
    }
    cl[i] = lv->s[best];
  }
  out.add("pred", svec(cl));
  return true;
}

}  // namespace lr2

namespace svk {

// svmkr: x y kernel cost gamma? coef0 degree eps maxit lev? nm? newx?
bool k_svmkr(const Node &a, Node &out, std::string &err) {
  Mat x, z;
  std::vector<int> k;
  std::vector<std::string> lev;
  int kern = 0, deg = 3, mx = 1;
  double cost = 1, g = 0, c0 = 0, eps = 0;
  if (!lr2::getx(a, x, z, err) || !lr2::getcls(a, x.r, k, lev, err) ||
      !lr2::getch(a, "kernel", lr2::kerns, 4, kern, err) || !getd(a, "cost", cost, err, 1e-300, HUGE_VAL) ||
      !getd(a, "coef0", c0, err, -HUGE_VAL, HUGE_VAL) || !geti(a, "degree", deg, err, 1) ||
      !getd(a, "eps", eps, err, 1e-300, HUGE_VAL) || !geti(a, "maxit", mx, err, 1)) {
    return false;
  }
  g = 1.0 / x.c;
  if (a.at("gamma") && !getd(a, "gamma", g, err, 1e-300, HUGE_VAL)) return false;
  const int K = static_cast<int>(lev.size()), n = x.r, p = x.c;
  if (K < 2) {
    err = "`y` is constant.";
    return false;
  }
  Node m = lr2::mhead("svmkr", p, a);
  m.add("lev", lr2::svec(lev));
  m.add("kernel", str(lr2::kerns[kern]));
  m.add("gamma", num(g));
  m.add("coef0", num(c0));
  m.add("degree", ival(deg));
  std::vector<double> nsv, sv, ay, rho, it, cv, svr;
  for (int ca = 0; ca < K; ++ca) {
    kutil::intr(static_cast<double>(K - ca));
    for (int cb = ca + 1; cb < K; ++cb) {
      std::vector<int> r, y;
      for (int i = 0; i < n; ++i) {
        if (k[i] == ca || k[i] == cb) r.push_back(i);
      }
      const int m2 = static_cast<int>(r.size());
      std::vector<double> xs(static_cast<std::size_t>(m2) * p), c(static_cast<std::size_t>(m2), cost);
      for (int s = 0; s < m2; ++s) {
        y.push_back(k[r[s]] == cb ? 1 : -1);
        for (int j = 0; j < p; ++j) xs[static_cast<std::size_t>(j) * m2 + s] = x(r[s], j);
      }
      lrx::SvmIn in = {xs.data(), m2, p, y.data(), c.data(), g, eps, mx};
      in.kern = kern;
      in.coef0 = c0;
      in.degree = deg;
      lrx::SvmOut o;
      const int rc = lrx::svmfit(in, o);
      if (rc == CLAB_EINTR) {
        err.clear();
        return false;
      }
      if (rc != CLAB_OK) {
        err = "a machine could not be fitted: each pair of classes needs two rows.";
        return false;
      }
      nsv.push_back(static_cast<double>(o.sv.size()));
      for (std::size_t s = 0; s < o.sv.size(); ++s) {
        svr.push_back(r[o.sv[s]] + 1.0);
        ay.push_back(o.coef[s]);
        for (int j = 0; j < p; ++j) sv.push_back(x(r[o.sv[s]], j));
      }
      rho.push_back(o.rho);
      it.push_back(o.iter);
      cv.push_back(o.conv);
    }
  }
  m.add("nsv", ivec(nsv));
  m.add("sv", vec(sv));
  m.add("ay", vec(ay));
  m.add("rho", vec(rho));
  Node f = list();
  if (!lr2::psvmkr(m, x, "", f, err)) return false;
  out.add("kernel", str(lr2::kerns[kern]));
  out.add("gamma", num(g));
  out.add("coef0", num(c0));
  out.add("degree", ival(deg));
  out.add("cost", num(cost));
  out.add("lev", lr2::svec(lev));
  out.add("nsv", ivec(nsv));
  out.add("svrow", ivec(svr));
  out.add("ay", vec(ay));
  out.add("rho", vec(rho));
  out.add("iter", ivec(it));
  Node cn = ivec(cv);
  cn.k = Node::LGL;
  out.add("conv", cn);
  out.add("class", *f.at("pred"));
  if (!z.v.empty()) {
    Node pz = list();
    if (!lr2::psvmkr(m, z, "", pz, err)) return false;
    out.add("pred", *pz.at("pred"));
  }
  out.add("port", m);
  return true;
}

}  // namespace svk
