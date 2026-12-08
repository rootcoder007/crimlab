// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// The search of .etsfit1() (R/etsfit.R): the Nelder-Mead minimisation of
// hwf::nmin() (the .nmin() of R/hwfc.R) over the parameters unpacked as
// .etsunp() did, each likelihood from the kernel svk::k_etsrk() that
// .etsrun() called. R keeps the starting states and the result's layout.
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include <Rinternals.h>  // R only: CMakeLists.txt leaves out a file that includes R
#include "f3r.h"
#include "hwf.h"
#include "svk.h"

namespace etf {
struct Unp {
  std::vector<double> p;
  double l0 = 0, b0 = 0;
};
// .etsunp(): alpha, beta, gamma, phi (NA where the model has none) and
// the starting level and trend from the search's z (from 0)
inline Unp unp(const std::vector<double> &z, bool tr, bool se, bool d, double sc) {
  const auto lg = [](double v) { return 1 / (1 + std::exp(-v)); };
  const double a = lg(z[0]);
  const std::size_t ib = tr ? 1 : 0, ig = ib + (se ? 1 : 0), ip = ig + (d ? 1 : 0);
  Unp u;
  u.p = {a, tr ? a * lg(z[ib]) : NA_REAL, se ? (1 - a) * lg(z[ig]) : NA_REAL,
         d ? 0.8 + 0.18 * lg(z[ip]) : tr ? 1 : NA_REAL};
  u.l0 = z[ip + 1] * sc;
  u.b0 = tr ? z[ip + 2] * sc : 0;
  return u;
}
}  // namespace etf

extern "C" {

// y, m (1 without a season), e, t, d, s, the start z0, the scale sc, the
// seasonal states s0: list(par, conv, p, l0, b0, r) with r the list of
// .etsrun() at the minimum (m2l alone when a mean left its range).
SEXP C_clab_r_etsft(SEXP y_, SEXP m_, SEXP e_, SEXP t_, SEXP d_, SEXP s_, SEXP z0_, SEXP sc_, SEXP s0_) {
  using svk::Node;
  const std::string e = CHAR(STRING_ELT(e_, 0)), t = CHAR(STRING_ELT(t_, 0)), s = CHAR(STRING_ELT(s_, 0));
  const bool d = Rf_asLogical(d_) == TRUE, tr = t != "N", se = s != "N";
  const double sc = Rf_asReal(sc_);
  Node a = svk::list();
  a.add("y", svk::vec(std::vector<double>(REAL(y_), REAL(y_) + XLENGTH(y_))));
  a.add("m", svk::num(Rf_asReal(m_)));
  a.add("e", svk::str(e));
  a.add("t", svk::str(t));
  a.add("s", svk::str(s));
  a.add("p", svk::vec(std::vector<double>(4)));
  a.add("l0", svk::num(0));
  a.add("b0", svk::num(0));
  a.add("s0", svk::vec(std::vector<double>(REAL(s0_), REAL(s0_) + XLENGTH(s0_))));
  std::string err;
  const auto run = [&](const etf::Unp &u, Node &out) {
    for (std::size_t i = 0; i < a.nm.size(); ++i) {
      if (a.nm[i] == "p") a.l[i].d = u.p;
      if (a.nm[i] == "l0") a.l[i].d[0] = u.l0;
      if (a.nm[i] == "b0") a.l[i].d[0] = u.b0;
    }
    if (!svk::k_etsrk(a, out, err)) throw std::runtime_error(err);
  };
  const auto obj = [&](const std::vector<double> &z) {
    Node out;
    run(etf::unp(z, tr, se, d, sc), out);
    return out.at("m2l")->d[0];
  };
  const hwf::Nm o = hwf::nmin(obj, std::vector<double>(REAL(z0_), REAL(z0_) + XLENGTH(z0_)));
  const etf::Unp u = etf::unp(o.par, tr, se, d, sc);
  Node r;
  run(u, r);
  f3r::Out out({"par", "conv", "p", "l0", "b0", "r"});
  out.set(0, f3r::dvec(o.par));
  out.set(1, Rf_ScalarLogical(o.conv));
  out.set(2, f3r::dvec(u.p));
  out.set(3, Rf_ScalarReal(u.l0));
  out.set(4, Rf_ScalarReal(u.b0));
  const bool ok = r.at("ok")->d[0] != 0;
  if (!ok) {
    f3r::Out q({"m2l"});
    q.set(0, Rf_ScalarReal(R_PosInf));
    out.set(5, q.done());
    return out.done();
  }
  f3r::Out q({"m2l", "fit", "res", "s2", "l", "b", "s"});
  const char *nm[] = {"m2l", "fit", "res", "s2", "l", "b", "s"};
  for (int i = 0; i < 7; ++i) q.set(i, f3r::dvec(r.at(nm[i])->d));
  out.set(5, q.done());
  return out.done();
}

}  // extern "C"
