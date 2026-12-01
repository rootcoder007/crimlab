// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
//
// rpois() of R's nmath (Ahrens and Dieter 1982, doi:10.1145/355993.355997)
// on any generator rg with R's unif(), norm() and expo(): table lookup
// below mu = 10, the normal approximation with its corrections from 10
// up. The state R keeps in static variables is St, one per generator, so
// a draw depends only on the generator's stream. Used by igh::Rng and
// svk::rng.
#ifndef CLAB_RPOIS_H
#define CLAB_RPOIS_H

#include <algorithm>
#include <cmath>

namespace rpo {

struct St {
  double muprev = 0, muprev2 = 0, s = 0, d = 0, bigl = 0, omega = 0, b1 = 0, b2 = 0, c = 0, c0 = 0, c1 = 0,
         c2 = 0, c3 = 0, pp[36] = {}, p0 = 0, p = 0, q = 0;
  int l = 0, m = 0;
};

template <class G>
double pois(G &rg, St &st, double mu) {
  static const double a0 = -0.5, a1 = 0.3333333, a2 = -0.2500068, a3 = 0.2000118, a4 = -0.1661269,
                      a5 = 0.1421878, a6 = -0.1384794, a7 = 0.1250060;
  static const double one_7 = 0.1428571428571428571, one_12 = 0.0833333333333333333,
                      one_24 = 0.0416666666666666667;
  static const double fact[] = {1., 1., 2., 6., 24., 120., 720., 5040., 40320., 362880.};
  const double sq2pi = 0.398942280401432677939946059934;
  double del, difmuk = 0., E = 0., fk = 0., fx, fy, g, omega, px, py, t, u = 0., v, x, xx, pois = -1.;
  int j, k, kflag;
  bool newbig = false;
  if (!std::isfinite(mu) || mu < 0) return std::nan("");
  if (mu <= 0.) return 0.;
  const bool big = mu >= 10.;
  if (!(big && mu == st.muprev)) {
    if (big) {
      newbig = true;
      st.muprev = mu;
      st.s = std::sqrt(mu);
      st.d = 6. * mu * mu;
      st.bigl = std::floor(mu - 1.1484);
    } else {
      if (mu != st.muprev) {
        st.muprev = mu;
        st.m = std::max(1, static_cast<int>(mu));
        st.l = 0;
        st.q = st.p0 = st.p = std::exp(-mu);
      }
      for (;;) {
        u = rg.unif();
        if (u <= st.p0) return 0.;
        if (st.l > 0) {
          j = (u > 0.458) ? std::min(st.l, st.m) : 1;
          for (k = j; k <= st.l; k++) {
            if (u <= st.pp[k]) return static_cast<double>(k);
          }
          if (st.l == 35) continue;
        }
        st.l++;
        for (k = st.l; k <= 35; k++) {
          st.p *= mu / k;
          st.q += st.p;
          st.pp[k] = st.q;
          if (u <= st.q) {
            st.l = k;
            return static_cast<double>(k);
          }
        }
        st.l = 35;
      }
    }
  }
  g = mu + st.s * rg.norm();
  if (g >= 0.) {
    pois = std::floor(g);
    if (pois >= st.bigl) return pois;
    fk = pois;
    difmuk = mu - fk;
    u = rg.unif();
    if (st.d * u >= difmuk * difmuk * difmuk) return pois;
  }
  if (newbig || mu != st.muprev2) {
    st.muprev2 = mu;
    st.omega = sq2pi / st.s;
    st.b1 = one_24 / mu;
    st.b2 = 0.3 * st.b1 * st.b1;
    st.c3 = one_7 * st.b1 * st.b2;
    st.c2 = st.b2 - 15. * st.c3;
    st.c1 = st.b1 - 6. * st.b2 + 45. * st.c3;
    st.c0 = 1. - st.b1 + 3. * st.b2 - 324. * st.c3;
    st.c = 0.1069 / mu;
  }
  omega = st.omega;
  bool fstep = false;
  if (g >= 0.) {
    kflag = 0;
    fstep = true;
  }
  for (;;) {
    if (!fstep) {
      E = rg.expo();
      u = 2 * rg.unif() - 1.;
      t = 1.8 + (u >= 0 ? std::fabs(E) : -std::fabs(E));
      if (!(t > -0.6744)) continue;
      pois = std::floor(mu + st.s * t);
      fk = pois;
      difmuk = mu - fk;
      kflag = 1;
    }
    fstep = false;
    if (pois < 10) {
      px = -mu;
      py = std::pow(mu, pois) / fact[static_cast<int>(pois)];
    } else {
      del = one_12 / fk;
      del = del * (1. - 4.8 * del * del);
      v = difmuk / fk;
      if (std::fabs(v) <= 0.25) {
        px = fk * v * v * (((((((a7 * v + a6) * v + a5) * v + a4) * v + a3) * v + a2) * v + a1) * v + a0) - del;
      } else {
        px = fk * std::log(1. + v) - difmuk - del;
      }
      py = sq2pi / std::sqrt(fk);
    }
    x = (0.5 - difmuk) / st.s;
    xx = x * x;
    fx = -0.5 * xx;
    fy = omega * (((st.c3 * xx + st.c2) * xx + st.c1) * xx + st.c0);
    if (kflag > 0) {
      if (st.c * std::fabs(u) <= py * std::exp(px + E) - fy * std::exp(fx + E)) break;
    } else if (fy - u * fy <= py * std::exp(px - fx)) {
      break;
    }
  }
  return pois;
}

}  // namespace rpo

#endif
